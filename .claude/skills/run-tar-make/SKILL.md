---
name: run-tar-make
description: Launch `targets::tar_make()` for the FTOL pipeline — a full run or up to one specific target — log it consistently under `logs/`, and monitor it through to completion or the next error. Use whenever asked to run/kick off/relaunch/resume the pipeline, run tar_make, "run it up to `<target>`", or to check on a pipeline that's already running. Covers the log naming convention (shared with `run.sh`), launching in the background, monitoring progress, and recovering from a stale `_targets/meta/process` lock or a leftover zombie process. For diagnosing *why* a run fails on a taxonomy-related target, use the `ppg-taxonomy-update` skill instead — this skill is purely about the mechanics of launching and watching a run.
user-invocable: true
---

# run-tar-make — launch and monitor the FTOL pipeline

## Two execution contexts — figure out which one you're in first

This pipeline gets run from two genuinely different places, and they call for different
behavior:

- **Interactive dev container** — this environment (or an equivalent devcontainer session
  on nittalab), with Claude or Joel driving `tar_make()` directly for development: testing
  a fix, checking one target, iterating on a taxonomy update, etc. Detect it with
  `[ -f /.dockerenv ] && [ -z "$IMAGE_TAG" ]` — inside *a* container, but not one `run.sh`
  launched for this run. In this context: just call `tar_make()` (or
  `tar_make(names = "<target>")`) directly as below, in the background, logged under
  `logs/` — no need to touch Docker at all, you're already inside the image. This is
  **never** the pathway for producing an official release: `image_tag` records a
  placeholder here (see below), and `snapshot_ftol_data.R` refuses to publish a snapshot
  built from one.
- **nittalab server, bare host, via `run.sh`** — the production pathway. `run.sh` launches
  a *fresh* container specifically for that one pipeline run and passes it `IMAGE_TAG`, so
  the resulting `image_tag` target is trustworthy provenance for a release (see
  `docs/updating.md`). Detect it by the *absence* of `/.dockerenv` — a bare shell on the
  host, not already inside any container. In this context, if asked to run the real/
  official/production pipeline (or to prep for a data release), invoke `bash run.sh` and
  read its logging output — do **not** hand-roll an equivalent `docker run
  ... Rscript -e 'targets::tar_make()'` call; `run.sh` already sets `IMAGE_TAG` and the
  `logs/` convention correctly, and reimplementing it risks getting one of those wrong.

The rest of this skill (logging, launching, monitoring) applies the same way in the dev
container case; for the `run.sh` case, `run.sh` already handles logging/launching itself —
this skill's job there is mainly monitoring the log it produces and recovering from a
stale lock or zombie if something got interrupted.

## Logs: always under `logs/`, one naming scheme

**Every `tar_make()` log lives in `logs/`, named `logs/tar_make_<YYYYMMDD_HHMMSS>.log`.**
`logs/tar_make_latest.log` always symlinks to the most recent one, so "what's the current
log" never requires globbing dates. `run.sh` (the container/Docker entry point) follows the
same convention — this is the one place to look regardless of how the run was started.
`logs/` also holds unrelated `gb_download_*`/`gb_fix_*` logs from the separate GenBank
download pipeline (`_targets_gb.R`) — leave those alone, they're a different naming scheme
for a different pipeline.

Before starting a run:

```bash
mkdir -p logs
LOG="logs/tar_make_$(date +%Y%m%d_%H%M%S).log"
ln -sf "$(basename "$LOG")" logs/tar_make_latest.log
```

## Log maintenance (keep `logs/` to what is current)

`logs/` should hold only what is active: the three cron logs (`gb_download_cron.log`,
`main_pipeline_cron.log`, `sra_scan_cron.log`), the log of the run in progress and the `tar_make_latest.log`
symlink. Everything else is history.

- **Cron logs are rotated monthly by `logrotate`**, run from jnitta's crontab daily at
  04:30 (no root needed; config in `logrotate_ftol.conf` in the repo root, state in
  `logs/rotated/logrotate.state`). Rotated, compressed copies land in `logs/rotated/`
  (6 kept). `copytruncate` makes it safe while a job is appending, and `minsize 1M`
  leaves the small `main_pipeline_cron.log` alone (you want its text when troubleshooting
  a run) until it really grows. Test a config change with `logrotate -d -s <tmp state>
  logrotate_ftol.conf` (`-d` changes nothing).
- **Finished run logs go to `logs/saved_logs/`** (move, don't delete) once they are
  superseded: failed attempts (they are the evidence for an incident, e.g. the 10-15
  `date_cutoff` mismatch and the 10-22 `plastome_metadata_renamed` stop), and the
  provenance run + `publish_figshare_*` log of an already released version. Keep the
  names (they carry the timestamp). Small, so keep them; delete only on the user's say-so.
- **Never touch a file a running job holds open**: the log of the run in progress, the
  file `tar_make_latest.log` points to, and the two cron logs (use `logrotate`, not
  `mv`, for those). Check `docker ps` / `tmux ls` first. A run can take ~10 days.
- When a run ends, move its log (and the previous attempts') to `saved_logs/` only after
  the release it produced is done and anything you want to cite (in an issue or commit)
  has been copied into it.

## Before launching a run for a NEW GenBank release: fetch the latest PPG and pin it

Always do this first (`ppg-taxonomy-update` skill, "Step 0"): compare
`gh api repos/pteridogroup/ppg/releases/latest --jq .tag_name` with
`grep -n 'load_ppg(ver' _targets.R`, bump the pin if a newer tag exists, and run that
skill's `unroll_modify_ppg.R` / `check_ppg.R` pre-checks. Otherwise the run fails an hour
in at the name-resolution gates, or worse, silently uses outdated taxonomy.

## Launching

Run from the project root (`/home/rstudio/ftol/ftol`) so `renv` is picked up, in the
background so it survives past this turn:

```bash
nohup Rscript -e 'targets::tar_make(reporter = "verbose_positives")' > "$LOG" 2>&1 &
```

No target needs excluding for a dev-container run: `image_tag` (docker image provenance,
used only when publishing a release — see `get_docker_tag()`) returns a placeholder rather
than erroring when `IMAGE_TAG` isn't set, so a plain `tar_make()` always succeeds here. That
env var is only ever set by `run.sh`, which launches a fresh container specifically for
that run.

For a **narrower run** — e.g. rebuilding just far enough to check one target after a fix —
pass `names = "<target>"`; `tar_make()` still builds every upstream dependency, it just
stops once that target is done:

```bash
nohup Rscript -e 'targets::tar_make(names = "non_mono_check",
  reporter = "verbose_positives")' > "$LOG" 2>&1 &
```

## Monitoring

Name resolution / taxonomy targets finish within minutes; alignment and tree-building are
the long compute phase (hours+). `tar_make()` stops dispatching new targets at the first
error but lets already-running ones finish, so the `_targets` store stays safe to inspect
mid-run (`tar_meta(fields = "error")`, `tar_progress()`, `tar_workspace(<target>)`).

- Quick look: `tail -f logs/tar_make_latest.log`, or grep it for
  `completed target|errored|Execution halted`.
- For a standing watch across turns, use the `Monitor` tool on
  `tail -n 0 -f logs/tar_make_latest.log | grep -E --line-buffered "..."` — filter tightly
  (errors, `Execution halted`, and only the milestone targets you care about) since the
  full target list is chatty; a filter that's too broad gets auto-throttled.
- To know when the run itself ends (success or error), a background `Bash` loop works
  better than watching the log, since state can go quiet without the process exiting:
  ```bash
  while pids=$(pgrep -f 'targets::tar_make'); do
    alive=0
    for p in $pids; do
      st=$(ps -o stat= -p "$p" 2>/dev/null | tr -d ' ')
      case "$st" in Z|"") ;; *) alive=1;; esac
    done
    [ "$alive" -eq 0 ] && break
    sleep 30
  done
  echo "tar_make finished"
  ```
  Match on `stat` rather than plain existence — see the zombie note below.

## Recovering from an interrupted run

- **Stale process lock**: `tar_make()` refuses to start ("Process ID … is already running
  a {targets} pipeline") if `_targets/meta/process` names a pid from a run that got killed
  or whose container/session ended without cleanup. Check whether that pid is actually
  alive (`ps -p <pid>`); if not, `rm -f _targets/meta/process` before relaunching.
- **Zombie processes**: this container's PID 1 is `sleep infinity`, which does not reap
  children, so a killed run's process can sit as a `Z` (defunct) zombie indefinitely — it's
  harmless (holds no real resources) but `tail --pid=<pid>` and `kill -0 <pid>` both still
  "succeed" against a zombie, so waiters built on those hang forever. Match on
  `pgrep -f 'targets::tar_make'` plus `ps -o stat=` not equal to `Z` instead (as in the
  monitoring loop above).
- To actually stop a run: kill the outer `Rscript` pid and its `crew`/`mirai` children
  (`pkill -f 'mirai::dispatcher'`, `pkill -f 'crew::crew_worker'`), then clear the process
  lock as above before relaunching.

## Pausing a run partway (e.g. to free the CPUs for another project)

A full run takes ~10 days, almost all of it the 10 `sanger_ml_tree_rep`
IQ-TREE replicates (6 threads each, ~15 GB RAM each), so the server sometimes
has to be given back mid-run. IQ-TREE can resume, but only if everything below
is in place -- otherwise the days of tree search are thrown away.

- **Why it works:** each `iqtree/sanger_N/` dir holds a `sanger_alignment.phy.
  ckp.gz` (~24 MB), rewritten every few minutes. The `sanger_ml_tree_rep`
  target calls `iqtree_resume()` (`R/functions.R`), which decides by itself
  (since 2026-12-01; there is no `redo` setting in `_targets.R` any more,
  because changing it changed the target's code and so rebuilt it). It writes
  a fingerprint of the run (MD5 of the alignment and constraint tree, plus the
  IQ-TREE settings except threads) to `sanger_alignment.phy.fingerprint`, then:
  same fingerprint + unfinished run with a checkpoint -> resume (IQ-TREE logs
  `CHECKPOINT: Resuming analysis from ...ckp.gz`); same fingerprint + finished
  run -> read the trees, no IQ-TREE; anything else (new data, or a finished
  checkpoint from old data, which IQ-TREE refuses to resume) -> `--redo`.
  So a pause/resume needs no code edits, and new data never resumes an old
  checkpoint. Don't edit `iqtree()` itself for this: `mpcheck_tree` depends on
  it (via `build_tree_from_alignment_df()`), and through it `plastome_tree`.
- **Pause:**
  1. Put cron on hold: `echo "<reason>" > _targets/user/.main_pipeline_hold`
     (`main_pipeline_cron.sh` skips every tick while it exists). Otherwise
     the 03:00 tick relaunches the pipeline as soon as
     `_targets/meta/progress` is >1 h old. No crontab edit needed.
  2. Back up the checkpoints (`cp -p` each `sanger_N/*.ckp.gz` to a dir
     outside the repo, ~230 MB), in case one is half-written at kill time.
  3. Find the container (`docker ps`; `docker top <id> | grep -c iqtree2`
     is > 0 only for the pipeline one -- other containers on the server are
     other people's/projects') and `docker stop -t 30 <id>`. You lose at most
     a few minutes per replicate (time since its last checkpoint write).
  4. Confirm with `top`/`ps` that no `iqtree2 ... sanger_N` is left. Other
     users' jobs will still show; those aren't yours.
- **Resume:**
  1. `rm -f _targets/meta/process` -- it holds a pid from inside the dead
     container (check with `ps -p`; on the host it's usually an unrelated
     kernel thread).
  2. `bash run.sh` (production pathway; the detached container survives a
     VPN drop, so no tmux needed).
  3. Verify, a minute or two in: each `sanger_N/sanger_alignment.phy.log`
     has `CHECKPOINT: Resuming analysis` and `grep '^Iteration' ... | tail`
     continues from the old count instead of starting at 1. The
     `Command-line differs from checkpoint` warnings are expected (the
     checkpoint stored the old `--redo` command line) and harmless.
  4. **Leave the hold file in place until the run has finished.**
     Re-enabling cron mid-run once launched a duplicate pipeline at 03:00 (the
     old progress-file guard goes quiet for hours during the IQ-TREE phase),
     two runs then shared one set of checkpoints. The script now also skips
     when a container from the `run.sh` image is running, but treat that as a
     backstop. After a duplicate: `docker stop` the newer container, and check
     `gzip -t` on each `sanger_N/*.ckp.gz`; the surviving run keeps its state
     in memory and rewrites the checkpoint at its next save.
  5. Delete the checkpoint backup once the run looks healthy.
- The earlier targets (taxonomy, alignment, `sanger_fast`) are checkpointed by
  targets itself: a pause there only costs the target in flight.

## After a clean run: snapshotting and publishing (docs/updating.md steps 5-9)

Once `tar_make()` finishes without error, three follow-on scripts turn the pipeline output
into a release-ready state — none of these are targets themselves (they mutate git repos
and external services, which don't belong in the `_targets` store).

**Context matters here too, same as launching `tar_make()` itself.** In the interactive
dev container, `R`/`renv` are already the shell you're in -- just run the `Rscript ...`
commands below directly. **On the bare nittalab host, the `ftol` project's renv library
is not installed** (the pipeline's package set lives in the Docker image), so these two
scripts run in a `docker run`, matching what `main_pipeline_cron.sh` does (don't hand-roll
a different invocation). Docker is for these image-bound scripts only; everything after
them (`release.R`, the sibling-repo scripts, `git push`, `gh`) runs on the host.

```bash
# Same image as the pipeline run (never :latest, which can lag behind)
IMAGE=$(grep -oP '(?<=^IMAGE_TAG=)\S+' run.sh)
docker run --rm \
  -e HOST_UID=$(id -u) -e HOST_GID=$(id -g) \
  -v /home/jnitta/ftol:/wd -w /wd \
  -v /home/jnitta/.gitconfig:/etc/gitconfig_persisted:ro \
  -e GIT_CONFIG_GLOBAL=/etc/gitconfig_persisted \
  $IMAGE \
  Rscript -e "source('R/publish_figshare.R'); source('R/snapshot_ftol_data.R')"

# The container can't push (the image has no `gh`, and no credentials are
# mounted): the snapshot commits, then prints a reminder. Push from the host:
git -C ftol_data push origin main
```

- `HOST_UID`/`HOST_GID` make `entrypoint.sh` run the script as your user (via `gosu`), so
  files written into the bind-mounted repos (`ftol_data/.git`, `_targets`, ...) are owned
  by you, not root. Without them the container runs as root and leaves root-owned objects
  behind (issue #38).
- The gitconfig is mounted at `/etc/...` (not `/root/...`, which the remapped user can't
  read) read-only, only for the commit author.
- `FIGSHARE_TOKEN` comes from `.Renviron` in the mounted repo -- no extra mount needed.

(Split into two separate `docker run` calls, or two `source()` calls in one, either
works -- the example above matches `main_pipeline_cron.sh`'s single-container form.)

- **`Rscript R/publish_figshare.R`** — uploads `restez_sql_db.tar.gz`, `taxdmp.zip`,
  `README.genbank`, and the rendered input-data README (renamed `README.txt`) to the FTOL
  input-data FigShare deposit (`19474316`) via `upload_to_figshare_verified()`
  (`R/functions.R`). `overwrite` semantics mean there's no separate delete step, no manual
  SFTP-to-Desktop detour. This does *not* go through `deposits::deposit_upload_file()` for
  the actual transfer — that package has a confirmed-still-open upstream bug
  (`upload_figshare_file()` PUTs the whole original file to every chunk's URL instead of
  that chunk's own byte range, broken-piping on anything large enough to need more than one
  part; small single-part files are unaffected, which is why it looked fine in testing).
  `figshare_upload_file_chunked()` implements FigShare's chunked-upload API directly
  instead, and `upload_to_figshare_verified()` wraps it with checksum verification and
  retry (cleaning up any stale partial upload first) since neither a "success" message nor
  an absence of one can be trusted at face value.
- **`Rscript R/snapshot_ftol_data.R`** — commits and pushes the new data files to
  `ftol_data`. "Interactive is recommended" in `docs/updating.md` predates this script's
  five `assert_that()` checks, which already gate it automatically:
  1. `tar_git_status_targets()` — errors if anything besides `image_tag` is outdated (stale
     build; rerun `tar_make()`).
  2. `tar_git_status_code()` — errors if this repo has uncommitted changes; commit first.
  3. `image_tag` must not start with `"unknown"` — the run must have come from `run.sh`
     (fresh, provenance-tracked container), not an interactive dev-container `tar_make()`.
  4. Two `content_id()` hash checks against `ref_aln_archive`/`restez_sql_db_archive` — if
     one of these legitimately changed (new reference alignments prepped, or a new GenBank
     release), the assertion failure message tells you to run `content_id(ref_aln_archive)`
     (or the restez one) and paste the new hash into the literal constant in the script.
     This is the one check that needs a human/Claude judgment call, not just a rerun.
  5. `renv::status()$synchronized` must be `TRUE` — run `renv::snapshot()` if not.

  If all five pass, it pulls `ftol_data`, adds the changed files plus a freshly-written
  `LICENSE`, and pushes — safe to run non-interactively once these checks are green.
- Only once both of the above succeed is it safe to move on to the cross-repo release
  steps (`ftol_data`/`ftolr`/`ftol_vis`/`ftol_shiny`/website) — see the `release-ftol`
  skill.

## Fixed hang to know about: `mpcheck_monophy`

Historically `check_monophy()` (target `mpcheck_monophy`) hung indefinitely — one core
pegged, no progress for hours, "fixed" only by re-running. Cause: it ran with `deployment =
"main"` (executing in the `tar_make` controller process itself) and spun up a
`future::multisession` PSOCK cluster there, which deadlocks against `crew`'s `mirai` event
loop sharing that process; `deployment = "main"` also froze every other crew branch
meanwhile. Fixed 2026-09 by removing `deployment = "main"` and the internal
`future`/`furrr` (now plain `purrr::map_lgl` — `ape::is.monophyletic()` is ~0.02–0.2 s/call,
so a whole locus is seconds to ~3 min, and `crew` parallelizes across the 7 loci). If this
exact hang reappears on an old checkout, that's the fix to reapply. More generally: **never
nest `future::multisession` inside a `deployment = "main"` target** — let `crew` do the
parallelism instead. The other `future::multisession` calls in the codebase
(`parse_gb_gene` / `parse_gb_spacer` / `extract_ncbi_names`) run inside isolated crew
workers rather than the controller, so they're lower-risk, but are candidates for the same
fix if one of them ever hangs too.
