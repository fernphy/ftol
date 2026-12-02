# Setting up automated main-pipeline runs on the nittalab server

This is a guide for Claude (or a human) enabling `main_pipeline_cron.sh` — the
cron job that chains the main FTOL pipeline (`run.sh`) and the data
snapshot/FigShare publish steps after `gb_download_cron.sh` has pulled a new
GenBank release. Companion to `docs/nittalab_gb_download.md`, which covers
the download-only job this one is chained after.

## Why this exists

`gb_download_cron.sh` (see `docs/nittalab_gb_download.md`) only runs the
`gb_download` project (`_targets_gb.R`). Nothing currently triggers the
`main` project (`_targets.R`, i.e. `run.sh`'s target) automatically — a human
has to notice a new release and run `run.sh` by hand, then separately run
`R/publish_figshare.R` and `R/snapshot_ftol_data.R`. `main_pipeline_cron.sh`
closes that gap, stopping right before the point a human decision is
actually needed (bumping/releasing versions in `ftol_data`, `ftolr`,
`ftol_vis`, `ftol_shiny`, or the website — see `docs/updating.md` /
the `release-ftol` skill).

## One-time setup

1. Confirm the **host** can push to GitHub non-interactively, since the host
   (not the container) pushes `ftol_data` after the snapshot: `gh auth
   status` should show a login, and `~/.gitconfig` should have the
   `credential.helper = !/usr/bin/gh auth git-credential` entries (from
   `gh auth setup-git`, with git protocol `https`) so `git push` needs no SSH
   agent or live terminal. Verify with `git -C ftol_data push --dry-run
   origin main` from a plain shell (the cron environment uses the same
   `~/.gitconfig`; a VS Code terminal can mask gaps via its own SSH agent
   forwarding).

   The release container gets none of these credentials: it has no `gh`, and
   mounts `~/.gitconfig` read-only at `/etc/gitconfig_persisted`
   (`GIT_CONFIG_GLOBAL`) only so commits carry the right author. That file
   should also contain `[safe] directory = *` (a fresh container has no
   other safe.directory entries for the mounted repos). The persisted
   `/home/jnitta/.gh_config` (`GH_CONFIG_DIR`) is only used by the dev
   container (see `docker-compose.yml`), not by this cron job.
2. Confirm `FIGSHARE_TOKEN` is present in `.Renviron` (already required for
   `R/publish_figshare.R`, already used by the pre-existing
   `upload_to_figshare()` helper).
3. Confirm `.secrets/` (gmailr OAuth credentials) is present — same
   credentials `gb_download_cron.sh` already uses for its start/finish
   emails, reused here by `send_release_ready_email()`
   (`R/setup_gb_functions.R`).
4. **Before enabling the crontab entry below, check for a job nobody
   remembered**: this container can't read `root`'s or another user's
   crontab (`sudo crontab -l` / `sudo ls /var/spool/cron/crontabs` needs a
   human on the host). Confirmed so far: `jnitta`'s crontab only runs
   `gb_download_cron.sh`; the `main` project has no visible cron/timer.

## Host crontab entry

Scheduled a few hours after the existing `gb_download_cron.sh` tick (daily
`0 0 * * *` JST) to let it finish first — most days it exits in ~2.5 min, but
budget for the rare multi-day GenBank-release-processing run:

```cron
0 3 * * * /usr/bin/flock -n /home/jnitta/ftol/.main_pipeline.lock /home/jnitta/ftol/main_pipeline_cron.sh >> /home/jnitta/ftol/logs/main_pipeline_cron.log 2>&1
```

`logs/` must exist and be writable by `jnitta` (gitignored, shared with
`gb_download_cron.sh`'s log). `flock` creates `.main_pipeline.lock` on first
run (gitignored) — a separate lock file from `gb_download_cron.sh`'s, since
these are two independent jobs.

[`main_pipeline_cron.sh`](../main_pipeline_cron.sh) (repo root, committed
alongside `run.sh`/`gb_download_cron.sh`):

1. Skips the tick (exit 0) while the hold file
   `_targets/user/.main_pipeline_hold` exists (gitignored; its text is the
   reason, shown in the cron log). **Create it before running the pipeline
   by hand** (`echo "<reason>" > _targets/user/.main_pipeline_hold`) and
   remove it only once the run has finished: no crontab edit needed. It is
   also how to stop cron from moving on after a partial run that you want
   to check first.
2. Skips the tick if `_targets/meta/progress` was touched in the last hour
   — same cross-container staleness guard as `gb_download_cron.sh`. The
   progress file goes quiet for hours during the long IQ-TREE replicates,
   so it also skips if any container from the `run.sh` image is running,
   except the `gb_download` and `sra_scan` jobs: they use the same image
   (the `IMAGE_TAG` in `run.sh`, fernphy/ftol#50) but carry an `ftol.job`
   label. An unlabelled container (e.g. a hand-rolled `docker run`) counts
   as a pipeline run. These are backstops, not a substitute for the hold
   file (a duplicate run once started at 03:00 and shared the IQ-TREE
   checkpoints).
3. Compares `tar_read(current_release, store = "_targets_gb_store")` (the
   release `gb_download` has actually pulled) against the **last fully
   processed release**, kept in `_targets/user/.last_processed_gb_release`
   (gitignored, so it can't dirty the repo). Equal → exit 0 (the common case).
   The marker is written only at the very end of a good run (pipeline +
   FigShare publish + snapshot + host push all succeeded), so a run that fails
   partway is simply retried on the next tick (`targets` resumes from cache).
   The main store's own `gb_release` target is deliberately **not** used: it
   completes in the first seconds of any run, so after a mid-run failure it
   already looks "processed" (this silently stopped all retries after the
   GenBank 274 failure). If the marker is missing the job refuses to guess
   and exits 1 -- seed it once with the last release that was fully
   processed and released, e.g.
   `echo 273 > _targets/user/.last_processed_gb_release`.
   **After processing a release by hand** (e.g. running `run.sh` and the
   release steps yourself), update the marker the same way, otherwise the next
   tick re-runs the pipeline and re-publishes.
   For testing, `MAIN_PIPELINE_DRY_RUN=1` makes the job decide and report
   without starting a run, and `MAIN_PIPELINE_STATE_FILE=<path>` overrides the
   marker location.
4. Diverge → `bash run.sh` (reads `IMAGE_TAG` out of `run.sh` itself rather
   than duplicating it), waits for the detached container to exit by
   polling `docker ps`, then checks `tar_meta(fields = "error")` for a clean
   finish.
5. Clean finish → runs `R/publish_figshare.R` and `R/snapshot_ftol_data.R` in
   one container, as the host user (`HOST_UID`/`HOST_GID`, so nothing in the
   repo ends up root-owned) with the gitconfig mounted read-only at
   `/etc/gitconfig_persisted` (commit author only). The container has no `gh`
   and no credentials, so the snapshot **commits but does not push**; the
   script then pushes `ftol_data` from the host
   (`git -C ftol_data push origin main`), which has the `gh` credentials.
6. Either way, emails `joelnitta@gmail.com` via `send_release_ready_email()`
   — `"ready"` (snapshot + FigShare succeeded, your turn to review/release),
   `"publish_failed"` (pipeline succeeded but the snapshot/FigShare step
   errored), or `"pipeline_failed"` (`run.sh` itself errored).

## Log rotation

`logs/gb_download_cron.log` grows ~0.3 MB per nightly tick (progress output) and
`logs/main_pipeline_cron.log` accumulates the wrapper's output. A third crontab entry
rotates them monthly with `logrotate` (no root needed; config `logrotate_ftol.conf` in
the repo root; rotated copies in `logs/rotated/`, 6 kept; `copytruncate`, so it is safe
while a job is appending; `minsize 1M` keeps the small main-pipeline log until it grows):

```cron
30 4 * * * /usr/sbin/logrotate -s /home/jnitta/ftol/logs/rotated/logrotate.state /home/jnitta/ftol/logrotate_ftol.conf >> /home/jnitta/ftol/logs/rotated/logrotate.cron.log 2>&1
```

It runs daily (idempotent) so a month is not skipped if the server was down on the 1st.
The first run only records today's date; the first real rotation is at the next month
boundary. See the `run-tar-make` skill ("Log maintenance") for what to keep in `logs/`.

## Pausing and resuming the job

To pause, use the hold file (step 1 above), not the crontab:

```bash
# Pause (the text is the reason, printed in the cron log at each tick)
echo "<date>: <reason>" > _targets/user/.main_pipeline_hold
# Resume (the next 03:00 tick runs as normal)
rm _targets/user/.main_pipeline_hold
```

Only to remove the job for good (e.g. moving it to another server), comment
out its crontab line with the recipe in `docs/nittalab_gb_download.md`
("Removing the job from the crontab"), substituting the schedule line
(`0 3 * * *`).

## What to expect

- Most days: exits fast, "gb_release unchanged," nothing built — the
  `gb_download` project rarely has anything new for the `main` pipeline to
  pick up.
- When it does run: expect the same order-of-a-day-or-two runtime as a
  manual `run.sh` invocation (the `main` pipeline itself doesn't get faster
  by being cron-triggered), then a few more minutes for the publish step.
- An email always goes out on the "new data found" path — success, or
  either failure mode — so a silent multi-day gap here means it's still on
  the "unchanged" fast path, not stuck.
