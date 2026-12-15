#!/bin/bash
# Recurring GenBank release check for FTOL.
#
# Streams the GenBank plant division one file at a time, filters to fern +
# outgroup accessions, and rebuilds the restez database only when NCBI
# publishes a new release. Most days there is no new release, so the run
# exits non-zero within seconds (release_check errors) and builds nothing --
# that is normal, not a failure. On any non-zero exit this script prints the
# errors of the targets that failed in that run, so the log says why (usually
# "No new GenBank data available"), or says that tar_make() died before any
# target ran.
#
# Invoked from jnitta's crontab under flock (see below). Full write-up:
# docs/nittalab_gb_download.md
#
#   0 0 * * * /usr/bin/flock -n /home/jnitta/ftol/.gb_download.lock \
#     /home/jnitta/ftol/gb_download_cron.sh \
#     >> /home/jnitta/ftol/logs/gb_download_cron.log 2>&1

set -uo pipefail

FTOL_DIR=/home/jnitta/ftol
STORE="${FTOL_DIR}/_targets_gb_store"
# If the pipeline's progress file was touched more recently than this, assume
# a run is already in flight (possibly a manual run in another container,
# which targets' own PID-based guard does NOT see across PID namespaces) and
# skip this tick. flock in the crontab only covers cron-vs-cron overlap.
# Generous window so a long single target (DB build, tar, taxdmp) mid-run
# isn't mistaken for idle; a hard crash blocks the next tick by at most this.
ACTIVE_WINDOW_SECS=3600

cd "${FTOL_DIR}" || exit 1

echo "=== gb_download cron start: $(date -u '+%Y-%m-%d %H:%M:%S UTC') ==="

# Hold: while this file exists, never start a run (e.g. while running this
# pipeline by hand, or while the server is being worked on). Simpler than
# commenting out the crontab line. Its text, if any, is the reason. Same
# mechanism as main_pipeline_cron.sh (.main_pipeline_hold).
HOLD_FILE="${GB_DOWNLOAD_HOLD_FILE:-${FTOL_DIR}/_targets/user/.gb_download_hold}"
if [ -e "${HOLD_FILE}" ]; then
  echo "gb_download: on hold (${HOLD_FILE}: $(head -c 200 "${HOLD_FILE}"))." \
       "Remove that file to resume. Skipping this tick."
  echo "=== gb_download cron end (exit 0, on hold): $(date -u '+%Y-%m-%d %H:%M:%S UTC') ==="
  exit 0
fi

progress="${STORE}/meta/progress"
if [ -f "${progress}" ]; then
  age=$(( $(date +%s) - $(stat -c %Y "${progress}") ))
  if [ "${age}" -lt "${ACTIVE_WINDOW_SECS}" ]; then
    echo "gb_download: ${progress} modified ${age}s ago (< ${ACTIVE_WINDOW_SECS}s):" \
         "a pipeline run appears active. Skipping this tick."
    echo "=== gb_download cron end (exit 0, skipped): $(date -u '+%Y-%m-%d %H:%M:%S UTC') ==="
    exit 0
  fi
fi

# Image: the IMAGE_TAG pinned in run.sh (bumped by hand per release), so this
# job runs on the same image as the main pipeline. Never :latest, which is
# moved by hand and can lag behind (fernphy/ftol#50).
image_tag=$(grep -oP '(?<=^IMAGE_TAG=)\S+' "${FTOL_DIR}/run.sh" | head -1)
if [ -z "${image_tag}" ]; then
  echo "gb_download: could not read IMAGE_TAG from run.sh. Skipping this tick."
  echo "=== gb_download cron end (exit 1): $(date -u '+%Y-%m-%d %H:%M:%S UTC') ==="
  exit 1
fi

# The ftol.job label lets main_pipeline_cron.sh tell this job's containers
# from a main pipeline run on the same image.
docker_run() {
  docker run --rm --label ftol.job=gb_download \
    -v "${FTOL_DIR}":/wd -w /wd \
    -e HOST_UID="$(id -u)" -e HOST_GID="$(id -g)" \
    -e TAR_PROJECT=gb_download \
    -v /mnt/jnitta/project_data/ftol_genbank_raw:/archive \
    -e GB_DL_ARCHIVE_DIR=/archive \
    "${image_tag}" \
    Rscript -e "$1"
}

run_start=$(date +%s)
docker_run 'targets::tar_make()'
status=$?

# On failure, report only the targets that errored in THIS run. tar_meta()
# alone also returns errors left over from earlier runs, which once made a
# month of runs that died before reaching release_check (a targets version
# prompt, 2026-11-16 to 2026-12-15) look like normal "no new release" days.
if [ "${status}" -ne 0 ]; then
  echo "--- target errors from this run (exit ${status}) ---"
  if [ -f "${progress}" ] && \
     [ "$(stat -c %Y "${progress}")" -ge "${run_start}" ]; then
    docker_run 'p <- targets::tar_progress(); e <- targets::tar_meta(fields = "error", complete_only = TRUE); e <- e[e$name %in% p$name[p$progress == "errored"], c("name", "error")]; if (nrow(e)) print(e, n = Inf) else cat("No target errored: tar_make() itself failed, see output above.\n")'
  else
    echo "tar_make() failed before running any target (store progress not" \
         "updated this run): see the output above. release_check did NOT run."
  fi
fi

echo "=== gb_download cron end (exit ${status}): $(date -u '+%Y-%m-%d %H:%M:%S UTC') ==="
exit "${status}"
