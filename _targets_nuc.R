# nuclear: nuclear loci of ferns from public data, for a nuclear species tree
# alongside FTOL. Run with TAR_PROJECT=nuclear.
#
# Phase 1, this file: GoFlag-compatible targeted-capture runs from SRA.
#   1. Query SRA for fern capture runs (every invocation).
#   2. BioProjects without a curated decision (data_raw/nuc/
#      nuc_bioprojects.csv) are screened automatically: HybPiper on their
#      2 largest runs, accepted if the median is >= 200 of the 401 loci.
#   3. Every run of an accepted BioProject is processed (stream, fastp,
#      HybPiper with bwa). One dynamic branch per run, keyed by accession,
#      so only new runs are processed; results live on the NAS.
# Later phases (RNA-seq, assemblies, alignment, trees, conflict report) are
# in the plan; see scratch/nuc_proto/FINDINGS.md for the evidence behind
# the method choices.
#
# Like sra_scan, this project persists across GenBank releases and never
# runs inside the main pipeline's tar_make().

library(targets)
library(tarchetypes)
library(crew)
library(assertthat)
source("R/packages.R")
source("R/functions.R")
source("R/setup_gb_functions.R") # send_gb_email()
source("R/setup_sra_functions.R") # fetch_sra_runinfo(), readLines_safe()
source("R/setup_nuc_functions.R")

Sys.setenv(TAR_PROJECT = "nuclear")

# Settings (all overridable, e.g. for dry runs) ----

data_raw <- Sys.getenv("NUC_DATA_RAW", "_targets/user/data_raw")
results_dir <- Sys.getenv("NUC_RESULTS", "_targets/user/results")

# Permanent per-run storage (NAS in production)
archive_dir <- Sys.getenv("NUC_ARCHIVE_DIR", "/archive")

# Local scratch space; each run's reads live here only while it is processed
scratch_dir <- Sys.getenv("NUC_SCRATCH", "scratch/nuc")

nuc_bin <- Sys.getenv("NUC_TOOLS_BIN", "/env/nuc/bin")
sra_bin <- Sys.getenv("SRA_TOOLS_BIN", "/env/sra/bin")

# Workers x threads; the defaults (6 x 8) leave room for one other job
workers <- as.integer(Sys.getenv("NUC_WORKERS", 6))
threads <- as.integer(Sys.getenv("NUC_THREADS", 8))

# Most BioSamples kept per NCBI taxon (one per species is chosen later)
max_biosamples <- as.integer(Sys.getenv("NUC_MAX_BIOSAMPLES", 3))

# BioProject screen
n_trial <- as.integer(Sys.getenv("NUC_N_TRIAL", 2))
min_trial_loci <- as.numeric(Sys.getenv("NUC_MIN_TRIAL_LOCI", 200))

# Optional caps, for dry runs: runs processed, and BioProjects screened
run_cap <- as.numeric(Sys.getenv("NUC_RUN_CAP", NA))
trial_cap <- as.numeric(Sys.getenv("NUC_TRIAL_CAP", NA))

send_email_setting <- as.logical(Sys.getenv("NUC_SEND_EMAIL", "TRUE"))

# Options ----
# error = "null": a failed run (e.g. withdrawn from SRA) returns NULL so the
# summary still builds from the others; targets keeps it outdated, so it is
# retried on the next tar_make(). Its reason is in <archive>/failures/.
tar_option_set(
  error = "null",
  controller = crew_controller_local(workers = workers)
)

tar_plan(
  # Unit tests ----
  # Own directory: tests/testthat/ is run by the main pipeline, which does
  # not load these functions. The run selection waits for the tests to pass.
  tar_files_input(
    nuc_test_files,
    sort(list.files("tests/nuclear", pattern = "^test-.*\\.R$",
                    full.names = TRUE))
  ),
  # error = "stop": with the project-wide error = "null", a failed test
  # would only return NULL and let everything downstream run
  tar_target(
    nuc_unit_tests,
    run_unit_tests(
      nuc_test_files,
      fns = list(
        nuc_select_capture_runs = nuc_select_capture_runs,
        nuc_trial_runs = nuc_trial_runs,
        nuc_screen_bioprojects = nuc_screen_bioprojects,
        nuc_empty_capture_stats = nuc_empty_capture_stats
      )
    ),
    error = "stop"
  ),

  # Inputs ----
  tar_file(
    nuc_targets_fasta,
    fs::path(data_raw, "nuc_ref", "nuclear_targets.fasta")
  ),
  tar_file_read(
    nuc_bioproject_decisions,
    fs::path(data_raw, "nuc", "nuc_bioprojects.csv"),
    nuc_read_bioproject_decisions(!!.x)
  ),
  tar_file_read(
    nuc_runs_exclude,
    fs::path(data_raw, "nuc", "nuc_runs_exclude.csv"),
    readr::read_csv(!!.x, col_types = "cc")
  ),

  # Candidate capture runs ----
  # Re-query NCBI on every invocation, since this watches external state
  tar_target(
    nuc_capture_runinfo_all,
    fetch_sra_runinfo(nuc_capture_query),
    cue = tar_cue(mode = "always")
  ),
  nuc_capture_runinfo = {
    nuc_unit_tests
    nuc_select_capture_runs(
      nuc_capture_runinfo_all, nuc_runs_exclude$run, max_biosamples
    )
  },

  # Screen BioProjects without a curated decision ----
  nuc_trial_run_ids = {
    runs <- nuc_trial_runs(
      nuc_capture_runinfo, nuc_bioproject_decisions, n_trial
    )
    if (!is.na(trial_cap)) runs <- head(runs, trial_cap)
    runs
  },
  tar_target(
    nuc_trial,
    nuc_capture_one_run(
      nuc_trial_run_ids, nuc_targets_fasta, archive_dir, scratch_dir,
      nuc_bin = nuc_bin, sra_bin = sra_bin, threads = threads
    ),
    pattern = map(nuc_trial_run_ids)
  ),
  nuc_bioproject_screen = nuc_screen_bioprojects(
    nuc_capture_runinfo, nuc_bioproject_decisions,
    # bind_rows() drops the NULLs of failed branches; starting from an empty
    # tibble keeps the columns when every trial failed or there were none
    dplyr::bind_rows(nuc_empty_capture_stats(), nuc_trial),
    min_loci = min_trial_loci
  ),

  # Process every run of an accepted BioProject ----
  # A plain character vector, so a branch's hash depends only on its
  # accession, not on runinfo fields NCBI may revise
  nuc_capture_run_ids = {
    accepted <- nuc_bioproject_screen$bioproject[
      nuc_bioproject_screen$decision == "accept"
    ]
    runs <- sort(
      nuc_capture_runinfo$Run[nuc_capture_runinfo$BioProject %in% accepted]
    )
    if (!is.na(run_cap)) runs <- head(runs, run_cap)
    runs
  },
  tar_target(
    nuc_capture,
    nuc_capture_one_run(
      nuc_capture_run_ids, nuc_targets_fasta, archive_dir, scratch_dir,
      nuc_bin = nuc_bin, sra_bin = sra_bin, threads = threads
    ),
    pattern = map(nuc_capture_run_ids)
  ),

  # Summaries for review ----
  # deployment = "main": these aggregate every branch
  tar_target(
    nuc_capture_summary_file,
    nuc_write_capture_summary(
      nuc_capture, nuc_capture_runinfo, nuc_bioproject_screen,
      fs::path(results_dir, "nuc_capture_runs.csv")
    ),
    format = "file",
    deployment = "main"
  ),
  tar_target(
    nuc_bioproject_screen_file,
    {
      path <- fs::path(results_dir, "nuc_bioproject_screen.csv")
      fs::dir_create(fs::path_dir(path))
      readr::write_csv(nuc_bioproject_screen, path)
      as.character(path)
    },
    format = "file",
    deployment = "main"
  ),

  # Notify only when the run summary changed (i.e. new runs were processed)
  nuc_done_email = if (send_email_setting) {
    counts <- dplyr::count(nuc_capture, status)
    send_gb_email(
      subject = "FTOL nuclear capture scan updated",
      body_html = glue::glue(
        "The FTOL nuclear capture scan finished on {Sys.time()}. ",
        "Runs by status: ",
        "{paste(counts$status, counts$n, sep = ': ', collapse = ', ')}. ",
        "Median loci per run: {stats::median(nuc_capture$n_loci)}. ",
        "BioProjects pending or rejected: ",
        "{sum(nuc_bioproject_screen$decision != 'accept')}.",
        .na = "NA"
      )
    )
  } else {
    NULL
  }
)
