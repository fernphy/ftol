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

# Data freeze: TRUE limits the capture runs to those already finished in the
# archive, so the trees can be built without waiting for the whole scan
freeze <- as.logical(Sys.getenv("NUC_FREEZE", "FALSE"))

# Main pipeline store (read-only), for ncbi_accepted_names_map
main_store <- Sys.getenv("NUC_MAIN_STORE", "/main_store")

# Phase 2 thresholds (see nuc_choose_samples(), nuc_filter_loci())
min_sample_loci <- as.numeric(Sys.getenv("NUC_MIN_SAMPLE_LOCI", 80))
max_paralog_frac <- as.numeric(Sys.getenv("NUC_MAX_PARALOG_FRAC", 0.25))
concat_threads <- as.integer(Sys.getenv("NUC_CONCAT_THREADS", 16))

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
        nuc_empty_capture_stats = nuc_empty_capture_stats,
        nuc_root_tree = nuc_root_tree,
        nuc_names_to_review = nuc_names_to_review,
        nuc_names_map = nuc_names_map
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
    runs <- nuc_capture_runinfo$Run[
      nuc_capture_runinfo$BioProject %in% accepted
    ]
    # Breadth first, so a scan stopped early still covers the most taxa
    runs <- nuc_order_runs_by_breadth(nuc_capture_runinfo, runs)
    if (!is.na(run_cap)) runs <- head(runs, run_cap)
    if (freeze) {
      runs <- runs[fs::file_exists(
        fs::path(archive_dir, "runs", runs, "stats.tsv")
      )]
    }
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

  # Phase 2: assemblies (fern genomes and seed-plant outgroups) ----
  tar_file(
    nuc_targets_faa,
    fs::path(data_raw, "nuc_ref", "nuclear_targets.faa")
  ),
  tar_file_read(
    nuc_assemblies,
    fs::path(data_raw, "nuc", "nuc_assemblies.csv"),
    nuc_read_assemblies(!!.x)
  ),
  nuc_assembly_ids = nuc_assemblies$accession,
  tar_target(
    nuc_assembly,
    nuc_assembly_one(
      nuc_assembly_ids,
      nuc_assemblies$source[nuc_assemblies$accession == nuc_assembly_ids],
      nuc_targets_faa, archive_dir, scratch_dir, nuc_bin = nuc_bin,
      threads = threads
    ),
    pattern = map(nuc_assembly_ids)
  ),

  # Phase 2: samples, one per species ----
  tar_file(
    nuc_name_map_file,
    fs::path(main_store, "objects", "ncbi_accepted_names_map")
  ),
  # Names: the main map covers only taxids with GenBank data, so resolve
  # every ingroup taxid to PPG with taxastand, as the main pipeline does
  # NCBI taxonomy: our own copy, since SRA taxids can be newer than the main
  # pipeline's dump. Refreshed weekly, except in freeze mode.
  if (freeze) {
    tar_target(
      nuc_taxdump_file,
      fs::path(archive_dir, "taxonomy", "taxdmp.zip"),
      format = "file", deployment = "main"
    )
  } else {
    tar_age(
      nuc_taxdump_file,
      download_taxdmp(fs::path(archive_dir, "taxonomy", "taxdmp.zip")),
      age = as.difftime(7, units = "days"),
      format = "file", deployment = "main"
    )
  },
  # PPG reference from the main store, prepared with this image's taxastand
  tar_file(nuc_ppg_db_file, fs::path(main_store, "objects", "ppg_db")),
  nuc_ppg_ref = taxastand::ts_optimize_ref(readRDS(nuc_ppg_db_file)),
  tar_file(
    nuc_manual_matches_file, fs::path(main_store, "objects", "manual_matches")
  ),
  # Ingroup taxa: capture runs and ingroup assemblies, with the name SRA or
  # the assembly gives (used when NCBI has deleted the taxid)
  nuc_taxa = dplyr::bind_rows(
    dplyr::transmute(
      nuc_capture_runinfo,
      taxid = as.character(TaxID), ncbi_name = ScientificName
    ),
    dplyr::bind_rows(nuc_assembly) |>
      dplyr::filter(
        accession %in% nuc_assemblies$accession[
          nuc_assemblies$role == "ingroup"
        ]
      ) |>
      dplyr::transmute(taxid = as.character(taxid), ncbi_name = organism)
  ) |>
    dplyr::distinct(taxid, .keep_all = TRUE),
  nuc_names_resolved = nuc_resolve_names(
    nuc_taxa, nuc_taxdump_file, nuc_ppg_ref,
    readRDS(nuc_manual_matches_file), define_varieties_to_keep()
  ),
  nuc_names_review = nuc_names_to_review(nuc_names_resolved),
  tar_file(
    nuc_names_review_file,
    {
      path <- fs::path(results_dir, "nuc_names_review.csv")
      readr::write_csv(nuc_names_review, path)
      as.character(path)
    }
  ),
  nuc_name_map = nuc_names_map(
    nuc_names_resolved, readRDS(nuc_name_map_file)
  ),
  nuc_samples = nuc_choose_samples(
    nuc_capture, nuc_capture_runinfo,
    dplyr::bind_rows(nuc_assembly), nuc_assemblies,
    nuc_name_map, archive_dir, min_loci = min_sample_loci
  ),
  nuc_outgroups = gsub(
    " ", "_", nuc_assemblies$species[nuc_assemblies$role == "outgroup"]
  ),

  # Phase 2: loci ----
  nuc_exons = nuc_collect_exons(nuc_samples),
  nuc_paralogs = nuc_paralog_rates(nuc_samples, archive_dir),
  nuc_exons_filtered = nuc_filter_loci(
    nuc_exons, nuc_paralogs, nuc_outgroups,
    max_paralog_frac = max_paralog_frac
  ),
  tar_group_by(nuc_exons_by_locus, nuc_exons_filtered, locus),
  tar_target(
    nuc_alignments,
    nuc_align_locus(nuc_exons_by_locus, fs::path(results_dir, "nuc_aln")),
    pattern = map(nuc_exons_by_locus)
  ),

  # Phase 2: trees ----
  tar_target(
    nuc_gene_trees,
    nuc_gene_tree(
      nuc_alignments$path, fs::path(results_dir, "nuc_genetrees")
    ),
    pattern = map(nuc_alignments)
  ),
  tar_file(
    nuc_astral_tree_file,
    nuc_wastral(
      nuc_gene_trees, fs::path(results_dir, "nuc_trees", "nuc_wastral.tre"),
      threads = concat_threads
    ),
    deployment = "main"
  ),
  tar_file(
    nuc_concat_tree_file,
    nuc_concat_tree(
      nuc_alignments, fs::path(results_dir, "nuc_trees", "concat"),
      threads = concat_threads
    ),
    deployment = "main"
  ),
  tar_file(
    nuc_astral_rooted_file,
    nuc_root_tree(
      nuc_astral_tree_file, nuc_outgroups,
      fs::path(results_dir, "nuc_trees", "nuc_wastral_rooted.tre")
    )
  ),
  tar_file(
    nuc_concat_rooted_file,
    nuc_root_tree(
      nuc_concat_tree_file, nuc_outgroups,
      fs::path(results_dir, "nuc_trees", "nuc_concat_rooted.tre")
    )
  ),
  tar_file(
    nuc_samples_file,
    {
      path <- fs::path(results_dir, "nuc_samples.csv")
      readr::write_csv(nuc_samples, path)
      as.character(path)
    }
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
