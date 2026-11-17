# sra_scan: scan public fern SRA runs for off-target plastid reads
# (fernphy/ftol#44). Run with TAR_PROJECT=sra_scan, e.g. sra_scan_cron.sh.
#
# Unlike gb_download, this project persists across GenBank releases and has
# no release gate. Each SRA run is one dynamic branch keyed by its accession,
# so a tar_make() only streams runs it has never seen. Streaming + baiting
# (slow, network) and trimming + assembly (fast, local) are separate targets:
# changing assembly settings never re-downloads anything.
#
# The main pipeline (_targets.R) reads only the exported files in
# data_raw/sra/, never this store.

library(targets)
library(tarchetypes)
library(crew)
library(assertthat)
source("R/packages.R")
source("R/functions.R")
source("R/setup_gb_functions.R") # send_gb_email()
source("R/setup_sra_functions.R")

Sys.setenv(TAR_PROJECT = "sra_scan")

# Settings (all overridable for dry runs) ----

# Official raw data folder, read by _targets.R
data_raw <- Sys.getenv("SRA_DATA_RAW", "_targets/user/data_raw")

# Permanent per-run storage of baited reads and contigs. This is the only
# copy of what has been scanned, so it lives on the NAS in production.
archive_dir <- Sys.getenv("SRA_ARCHIVE_DIR", "/archive")

# Local scratch space for temporary files (deleted after each run)
scratch_dir <- Sys.getenv("SRA_SCRATCH", "scratch/sra")

# Bait file. Never changes once written (see ensure_sra_baits()); point this
# at a new file name to re-bait every run on purpose.
baits_path <- Sys.getenv(
  "SRA_BAITS", fs::path(archive_dir, "baits", "sra_baits_v1.fasta")
)

# Directory with fastq-dump, bbduk.sh and spades.py
tools_bin <- Sys.getenv("SRA_TOOLS_BIN", "/env/sra/bin")

# Cap on spots (read pairs) streamed per run. Bounds the cost of huge runs;
# 20 M pairs is plenty of plastid coverage for genome skims.
max_spots <- as.numeric(Sys.getenv("SRA_MAX_SPOTS", 2e7))

# Most BioSamples scanned per NCBI taxon
max_biosamples <- as.numeric(Sys.getenv("SRA_MAX_BIOSAMPLES", 3))

# Optional cap on the number of runs, for dry runs
run_cap <- as.numeric(Sys.getenv("SRA_RUN_CAP", NA))

send_email_setting <- as.logical(Sys.getenv("SRA_SEND_EMAIL", "TRUE"))

# Options ----
# - 6 workers: streaming is network-bound (~3 Mbases/s per stream from NCBI
#   in the #44 prototype) and SPAdes on baited reads takes about a minute
# - error = "null": an errored branch (e.g. a withdrawn run) returns NULL so
#   that downstream targets still build from the branches that worked;
#   targets keeps it outdated, so every later tar_make() retries it. With
#   "continue", one failing run would block sra_export indefinitely.
tar_option_set(
  error = "null",
  controller = crew_controller_local(workers = 6)
)

tar_plan(
  # Baits ----
  tar_target(
    sra_baits_file,
    ensure_sra_baits(fs::path(data_raw, "ref_aln"), baits_path),
    format = "file"
  ),

  # Choose runs ----
  # Re-query NCBI on every invocation, since this watches external state
  tar_target(
    sra_runinfo_all,
    fetch_sra_runinfo(),
    cue = tar_cue(mode = "always")
  ),
  tar_file_read(
    sra_runs_exclude,
    fs::path(data_raw, "sra_runs_exclude.csv"),
    read_csv(!!.x, col_types = "cc")
  ),
  sra_runinfo = select_sra_runs(
    sra_runinfo_all, sra_runs_exclude$run, max_biosamples
  ),
  # A plain character vector, so a branch's hash depends only on its
  # accession and not on runinfo fields that NCBI may revise
  sra_runs = {
    runs <- sort(sra_runinfo$Run)
    if (!is.na(run_cap)) runs <- head(runs, run_cap)
    runs
  },

  # Stream + bait (one branch per run) ----
  tar_target(
    sra_baited,
    bait_one_run(
      sra_runs, sra_baits_file, archive_dir, scratch_dir,
      max_spots = max_spots, tools_bin = tools_bin
    ),
    pattern = map(sra_runs)
  ),

  # Trim + assemble (one branch per run) ----
  tar_target(
    sra_assembled,
    assemble_one_run(
      sra_baited, archive_dir, scratch_dir, tools_bin = tools_bin
    ),
    pattern = map(sra_baited)
  ),

  # Export for the main pipeline ----
  # deployment = "main" for the same reason as gb_db_path in _targets_gb.R:
  # it aggregates thousands of branches
  tar_target(
    sra_export,
    export_sra_contigs(
      sra_assembled, sra_baited, sra_runinfo, fs::path(data_raw, "sra")
    ),
    format = "file",
    deployment = "main"
  ),

  # Notify only when the export changed (i.e. new runs were scanned)
  done_email = if (send_email_setting) {
    send_sra_done_email(sra_assembled, depends = sra_export)
  }
)
