#!/bin/bash
# Recurring SRA plastid scan for FTOL (fernphy/ftol#44).
#
# Re-queries NCBI SRA for fern WGS / targeted-capture runs, streams and baits
# only the runs not scanned before, assembles them, and refreshes
# data_raw/sra/. Per-run results are kept for good on the NAS
# (/mnt/jnitta/project_data/ftol_sra), so most weeks only a handful of new
# runs are processed. The first scan takes several days.
#
# Invoked from jnitta's crontab under flock (see below). Full write-up:
# docs/nittalab_sra_scan.md
#
#   0 6 * * 6 /usr/bin/flock -n /home/jnitta/ftol/.sra_scan.lock \
#     /home/jnitta/ftol/sra_scan_cron.sh \
#     >> /home/jnitta/ftol/logs/sra_scan_cron.log 2>&1

set -uo pipefail

FTOL_DIR=/home/jnitta/ftol
STORE="${FTOL_DIR}/_targets_sra_store"
ARCHIVE=/mnt/jnitta/project_data/ftol_sra
# Skip this tick if the store was touched recently: a run (maybe a manual one
# in another container, which targets' PID guard can't see) is in flight.
ACTIVE_WINDOW_SECS=3600

cd "${FTOL_DIR}" || exit 1

echo "=== sra_scan cron start: $(date -u '+%Y-%m-%d %H:%M:%S UTC') ==="

if [ ! -d "${ARCHIVE}" ]; then
  echo "sra_scan: archive ${ARCHIVE} not found (NAS not mounted?). Skipping."
  exit 1
fi

# SRA_FORCE=1 skips this check, for restarting by hand right after a run
# was stopped (the flock still prevents two copies from running at once)
progress="${STORE}/meta/progress"
if [ -f "${progress}" ] && [ "${SRA_FORCE:-0}" != "1" ]; then
  age=$(( $(date +%s) - $(stat -c %Y "${progress}") ))
  if [ "${age}" -lt "${ACTIVE_WINDOW_SECS}" ]; then
    echo "sra_scan: ${progress} modified ${age}s ago: a run appears active." \
         "Skipping this tick."
    exit 0
  fi
fi

# Image: the IMAGE_TAG pinned in run.sh (bumped by hand per release), so this
# job runs on the same image as the main pipeline. Never :latest, which is
# moved by hand and can lag behind (fernphy/ftol#50).
image_tag=$(grep -oP '(?<=^IMAGE_TAG=)\S+' "${FTOL_DIR}/run.sh" | head -1)
if [ -z "${image_tag}" ]; then
  echo "sra_scan: could not read IMAGE_TAG from run.sh. Skipping this tick."
  exit 1
fi

# The ftol.job label lets main_pipeline_cron.sh tell this job's containers
# from a main pipeline run on the same image.
docker_run() {
  docker run --rm --label ftol.job=sra_scan \
    -v "${FTOL_DIR}":/wd -w /wd \
    -e HOST_UID="$(id -u)" -e HOST_GID="$(id -g)" \
    -e TAR_PROJECT=sra_scan \
    -v "${ARCHIVE}":/archive \
    -e SRA_ARCHIVE_DIR=/archive \
    "${image_tag}" \
    Rscript -e "$1"
}

docker_run 'targets::tar_make()'
status=$?

# With error = "null" (_targets_sra.R), failing runs don't make tar_make()
# exit non-zero, so always list them. A run that keeps failing here belongs
# in data_raw/sra_runs_exclude.csv.
echo "--- recorded target errors (tar_make exit ${status}) ---"
docker_run 'e <- targets::tar_meta(fields = "error", complete_only = TRUE); if (nrow(e)) print(e[, c("name", "error")], n = Inf) else cat("none\n")'
# targets only records "missing files" for those; bait_one_run() writes the
# real reason for each failing run here
for f in "${ARCHIVE}"/failures/*.log; do
  [ -e "${f}" ] || continue
  echo "--- ${f} ---"
  head -5 "${f}"
done

echo "=== sra_scan cron end (exit ${status}): $(date -u '+%Y-%m-%d %H:%M:%S UTC') ==="
exit "${status}"
