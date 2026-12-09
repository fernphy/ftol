# Functions for the `nuclear` targets project (_targets_nuc.R): a nuclear
# species tree of ferns built from public data (targeted capture, WGS and
# RNA-seq reads on SRA; assembled genomes and transcriptomes) on the 401
# low-copy nuclear loci shared by the GoFlag and fermilies probe sets.
#
# The reference and FASTA helpers are ported from the fermilies project
# (~/fermilies/R/functions.R). They carry a `nuc_` prefix so they never
# clash with functions of the same purpose in R/functions.R.

# FASTA helpers ----

#' Read a FASTA file into a named character vector
#'
#' @param path Character; FASTA file.
#'
#' @return Named character vector of sequences (names are full headers).
nuc_read_fasta <- function(path) {
  lines <- readr::read_lines(path)
  lines <- lines[nzchar(lines)]
  is_header <- startsWith(lines, ">")
  assertthat::assert_that(
    isTRUE(is_header[1]),
    msg = sprintf("Not a FASTA file (no leading header): %s", path)
  )
  seq_id <- cumsum(is_header)
  seqs <- tapply(lines[!is_header], seq_id[!is_header], paste, collapse = "")
  headers <- sub("^>", "", lines[is_header])
  assertthat::assert_that(
    length(seqs) == length(headers),
    msg = sprintf("Header without sequence in %s", path)
  )
  stats::setNames(as.character(seqs), headers)
}

#' Write a named character vector of sequences to FASTA
#'
#' @param seqs Named character vector of sequences.
#' @param path Character; output FASTA.
#'
#' @return Character; `path`.
nuc_write_fasta <- function(seqs, path) {
  fs::dir_create(fs::path_dir(path), recurse = TRUE)
  readr::write_lines(
    as.vector(rbind(paste0(">", names(seqs)), unname(seqs))),
    path
  )
  as.character(path)
}

# Reference (401 shared GoFlag / fermilies loci) ----

#' Check HybPiper target headers
#'
#' HybPiper takes the gene name from the text after the last hyphen, so each
#' header must contain exactly one hyphen and be unique.
#'
#' @param seqs Named character vector of target sequences.
#'
#' @return `seqs`, invisibly.
nuc_check_target_headers <- function(seqs) {
  assertthat::assert_that(
    all(stringr::str_count(names(seqs), "-") == 1),
    msg = "Target headers must contain exactly one hyphen (taxon-gene)"
  )
  assertthat::assert_that(
    !anyDuplicated(names(seqs)),
    msg = "Duplicate target headers"
  )
  invisible(seqs)
}

#' Drop curated reference sequences from a fermilies target set
#'
#' @param seqs Named character vector (fermilies target FASTA).
#' @param exclude_file Character; CSV with column `header`
#'   (fermilies `data_local/targets_excluded.csv`).
#'
#' @return `seqs` without the excluded headers.
nuc_drop_target_sequences <- function(seqs, exclude_file) {
  drop <- readr::read_csv(exclude_file, show_col_types = FALSE)
  assertthat::assert_that(
    all(drop$header %in% names(seqs)),
    msg = paste(
      "Excluded sequences not in the target file:",
      paste(setdiff(drop$header, names(seqs)), collapse = ", ")
    )
  )
  seqs[!names(seqs) %in% drop$header]
}

#' Find the GoFlag loci shared by the fermilies and GoFlag target sets
#'
#' fermilies loci carried over from GoFlag are named `L<N>_OG<digits>`
#' (gene name after the hyphen); GoFlag loci are the `ref/L<N>.fa` stems.
#'
#' @param seqs Named character vector (fermilies target sequences).
#' @param goflag_ref_files Character vector; GoFlag `ref/L<N>.fa` files.
#'
#' @return Character vector of shared `L<N>` locus IDs, sorted.
nuc_shared_goflag_loci <- function(seqs, goflag_ref_files) {
  fermilies_loci <- names(seqs) |>
    stringr::str_match("-(L[0-9]+)_OG[0-9]+$") |>
    magrittr::extract(, 2) |>
    stats::na.omit() |>
    unique()
  goflag_loci <- fs::path_ext_remove(fs::path_file(goflag_ref_files))
  shared <- intersect(fermilies_loci, goflag_loci)
  message(sprintf(
    "%d shared loci (fermilies L-loci: %d; GoFlag loci: %d)",
    length(shared), length(fermilies_loci), length(goflag_loci)
  ))
  assertthat::assert_that(length(shared) > 0, msg = "No shared loci")
  stringr::str_sort(shared, numeric = TRUE)
}

#' Restrict fermilies targets to shared loci and rename genes to `L<N>`
#'
#' @param seqs Named character vector (fermilies target sequences).
#' @param loci Character vector; `L<N>` locus IDs to keep.
#'
#' @return Named character vector, headers `taxon-L<N>`.
nuc_format_shared_targets <- function(seqs, loci) {
  locus <- stringr::str_match(names(seqs), "-(L[0-9]+)_OG[0-9]+$")[, 2]
  seqs <- seqs[!is.na(locus) & locus %in% loci]
  names(seqs) <- stringr::str_replace(
    names(seqs), "-(L[0-9]+)_OG[0-9]+$", "-\\1"
  )
  nuc_check_target_headers(seqs)
}

#' Translate in-frame CDS target sequences to protein
#'
#' The fermilies targets are CDS in frame 1 (length a multiple of 3, no
#' internal stop codons); this is asserted, so a frame problem in a future
#' reference stops the build instead of producing a wrong protein set.
#'
#' @param seqs Named character vector of DNA sequences.
#'
#' @return Named character vector of protein sequences (terminal stop
#'   removed).
nuc_translate_targets <- function(seqs) {
  dna <- toupper(gsub("-", "", seqs, fixed = TRUE))
  assertthat::assert_that(
    all(nchar(dna) %% 3 == 0),
    msg = "Some target sequences are not a multiple of 3 long"
  )
  aa <- ape::trans(ape::as.DNAbin(strsplit(tolower(dna), "")), code = 1) |>
    as.character() |>
    purrr::map_chr(paste, collapse = "") |>
    toupper() |>
    sub(pattern = "\\*$", replacement = "")
  assertthat::assert_that(
    !any(grepl("*", aa, fixed = TRUE)),
    msg = "Internal stop codons in translated targets"
  )
  stats::setNames(aa, names(seqs))
}

#' Build the frozen nuclear reference (DNA + protein + manifest)
#'
#' One-off build (`R/build_nuc_ref.R`); the outputs are committed under
#' `_targets/user/data_raw/nuc_ref/` and tracked by `_targets_nuc.R`, so the
#' nuclear pipeline never reads from the fermilies project.
#'
#' @param fermilies_dir Character; fermilies repository.
#' @param goflag_ref_dir Character; directory of GoFlag `L<N>.fa` files.
#' @param out_dir Character; output directory.
#'
#' @return Character vector of written files.
nuc_build_reference <- function(fermilies_dir, goflag_ref_dir, out_dir) {
  src_fasta <- fs::path(
    fermilies_dir, "data_local/fermaily_perfamily2hybpiper.fasta"
  )
  exclude_file <- fs::path(fermilies_dir, "data_local/targets_excluded.csv")
  goflag_ref_files <- fs::dir_ls(goflag_ref_dir, glob = "*.fa")

  seqs <- nuc_read_fasta(src_fasta) |>
    nuc_drop_target_sequences(exclude_file)
  loci <- nuc_shared_goflag_loci(seqs, goflag_ref_files)
  dna <- nuc_format_shared_targets(seqs, loci)
  aa <- nuc_translate_targets(dna)

  dna_path <- nuc_write_fasta(dna, fs::path(out_dir, "nuclear_targets.fasta"))
  aa_path <- nuc_write_fasta(aa, fs::path(out_dir, "nuclear_targets.faa"))

  fermilies_commit <- tryCatch(
    system2(
      "git", c("-C", fermilies_dir, "rev-parse", "HEAD"),
      stdout = TRUE, stderr = FALSE
    ),
    error = function(e) NA_character_,
    warning = function(w) NA_character_
  )
  if (length(fermilies_commit) == 0) fermilies_commit <- NA_character_
  md5 <- function(f) unname(tools::md5sum(f))
  manifest <- tibble::tibble(
    item = c(
      "built", "fermilies_commit", "fermilies_targets_md5",
      "targets_excluded_md5", "goflag_ref_dir", "goflag_ref_n_files",
      "n_loci", "n_sequences", "nuclear_targets_fasta_md5",
      "nuclear_targets_faa_md5"
    ),
    value = c(
      format(Sys.Date()), fermilies_commit[1], md5(src_fasta),
      md5(exclude_file), as.character(goflag_ref_dir),
      length(goflag_ref_files), length(loci), length(dna),
      md5(dna_path), md5(aa_path)
    )
  )
  manifest_path <- fs::path(out_dir, "nuc_ref_manifest.csv")
  readr::write_csv(manifest, manifest_path)
  c(dna_path, aa_path, as.character(manifest_path))
}

# Assemblies (genomes, transcriptome assemblies) ----

#' Write the nuclear protein reference with miniprot-style headers
#'
#' parse_miniprot_gff() (R/functions.R) takes the gene name as the text
#' before the first "|", so HybPiper-style `taxon-L<N>` headers are rewritten
#' as `L<N>|taxon`.
#'
#' @param ref_faa Character; nuclear protein reference (`taxon-L<N>`).
#' @param path Character; output FASTA.
#'
#' @return Character; `path`.
nuc_write_miniprot_ref <- function(ref_faa, path) {
  aa <- nuc_read_fasta(ref_faa)
  taxon <- sub("-[^-]*$", "", names(aa))
  locus <- sub(".*-", "", names(aa))
  names(aa) <- paste0(locus, "|", gsub("|", "_", taxon, fixed = TRUE))
  nuc_write_fasta(aa, path)
}

#' Extract nuclear loci from one assembly with miniprot
#'
#' Runs miniprot on the assembly file (not through R memory, so multi-Gbp
#' genomes are fine), loads only the contigs with hits, and reuses
#' parse_miniprot_gff() (R/functions.R) to splice the CDS. The best hit
#' (score, then identity) is kept per locus; other hits of the same locus
#' on other contigs scoring >= `near_best` x the best are counted as
#' paralog evidence (`n_near_best`).
#'
#' @param assembly Character; assembly FASTA (may be gzipped).
#' @param ref_faa Character; protein reference with `L<N>|taxon` headers
#'   (nuc_write_miniprot_ref()).
#' @param threads Integer; miniprot threads.
#' @param near_best Numeric; score ratio for counting near-best hits.
#' @param miniprot Character; miniprot binary.
#'
#' @return Tibble, one row per locus: target, contig, ref, score, identity,
#'   positive, q_len, q_cov, n_fs, n_stop, n_hits, n_near_best, cds.
nuc_extract_assembly <- function(assembly, ref_faa, threads = 8,
                                 near_best = 0.9,
                                 miniprot = "/env/cs/bin/miniprot") {
  res <- processx::run(
    miniprot,
    c("-t", threads, "--gff", "-N", "5", assembly, ref_faa),
    error_on_status = TRUE
  )
  gff <- strsplit(res$stdout, "\n")[[1]]
  hit_contigs <- unique(vapply(
    strsplit(gff[!startsWith(gff, "#") & gff != ""], "\t"), `[`, "", 1
  ))
  if (length(hit_contigs) == 0) {
    return(parse_miniprot_gff(character(), character()) |>
      dplyr::mutate(n_hits = integer(), n_near_best = integer()))
  }
  # Load only the contigs with hits
  all_seqs <- Biostrings::readDNAStringSet(assembly)
  names(all_seqs) <- sub(" .*", "", names(all_seqs))
  genomes <- as.character(all_seqs[hit_contigs])
  rm(all_seqs)
  hits <- parse_miniprot_gff(gff, genomes)
  hits |>
    dplyr::group_by(target) |>
    dplyr::arrange(dplyr::desc(score), dplyr::desc(identity), .by_group = TRUE) |>
    dplyr::mutate(
      n_hits = dplyr::n(),
      n_near_best = sum(score >= near_best * dplyr::first(score)) - 1L
    ) |>
    dplyr::slice(1) |>
    dplyr::ungroup()
}

# Capture runs: discovery and selection ----

#' NCBI SRA query for fern targeted-capture runs
nuc_capture_query <- paste(
  'Polypodiopsida[ORGN] AND "genomic"[Source] AND',
  '"targeted capture"[Strategy] AND',
  '"illumina"[Platform] AND "public"[Access]'
)

#' Choose which capture runs are candidates
#'
#' Same rules as select_sra_runs() (R/setup_sra_functions.R), for capture
#' runs only: paired-end Illumina, one run per BioSample (the one with the
#' most bases), and at most `max_biosamples` BioSamples per NCBI taxon,
#' earliest release first so the choice stays stable as new runs appear.
#' Several per taxon are kept on purpose: one sample per species is chosen
#' later, from the extraction results.
#'
#' @param runinfo Output of fetch_sra_runinfo(nuc_capture_query)
#' @param exclude Character vector of runs never to process
#' @param max_biosamples Maximum BioSamples per TaxID
#' @return Tibble subset of runinfo
nuc_select_capture_runs <- function(runinfo, exclude = character(0),
                                    max_biosamples = 3) {
  runinfo |>
    dplyr::filter(
      LibraryLayout == "PAIRED",
      Platform == "ILLUMINA",
      LibraryStrategy == "Targeted-Capture",
      spots > 0,
      !Run %in% exclude
    ) |>
    dplyr::group_by(BioSample) |>
    dplyr::slice_max(bases, n = 1, with_ties = FALSE) |>
    dplyr::ungroup() |>
    dplyr::arrange(TaxID, ReleaseDate, dplyr::desc(bases)) |>
    dplyr::group_by(TaxID) |>
    dplyr::slice_head(n = max_biosamples) |>
    dplyr::ungroup() |>
    dplyr::arrange(Run)
}

#' Read the curated BioProject decisions
#'
#' `nuc_bioprojects.csv` has columns bioproject, decision ("accept",
#' "reject" or empty), note. Empty means "not decided": such BioProjects,
#' and any BioProject not in the file, are screened automatically
#' (nuc_screen_bioprojects()). A curated decision always wins over the
#' screen.
#'
#' @param path Path to nuc_bioprojects.csv
#' @return Tibble with columns bioproject, decision, note
nuc_read_bioproject_decisions <- function(path) {
  d <- readr::read_csv(
    path, col_types = readr::cols(.default = readr::col_character())
  )
  assertthat::assert_that(
    all(c("bioproject", "decision", "note") %in% names(d)),
    !anyDuplicated(d$bioproject),
    all(is.na(d$decision) | d$decision %in% c("accept", "reject")),
    msg = "nuc_bioprojects.csv: bad columns, duplicates or decisions"
  )
  d
}

#' Pick trial runs for BioProjects without a curated decision
#'
#' The runs with the most bases, so a failed screen is not just a thin
#' library. Sorted by run, so the choice is stable.
#'
#' @param runinfo Candidate capture runs (nuc_select_capture_runs())
#' @param decisions Output of nuc_read_bioproject_decisions()
#' @param n_trial Trial runs per BioProject
#' @return Character vector of run accessions
nuc_trial_runs <- function(runinfo, decisions, n_trial = 2) {
  decided <- decisions$bioproject[!is.na(decisions$decision)]
  runinfo |>
    dplyr::filter(!BioProject %in% decided) |>
    dplyr::group_by(BioProject) |>
    dplyr::slice_max(bases, n = n_trial, with_ties = FALSE) |>
    dplyr::ungroup() |>
    dplyr::pull(Run) |>
    sort()
}

# Capture runs: extraction ----

#' Environment for subprocesses that use the nuclear tools
#'
#' @param nuc_bin Directory with hybpiper and fastp (/env/nuc/bin)
#' @param sra_bin Directory with fastq-dump (/env/sra/bin)
#' @return Named character vector for processx's `env` argument
nuc_tools_env <- function(nuc_bin, sra_bin) {
  c("current", PATH = paste(nuc_bin, sra_bin, Sys.getenv("PATH"), sep = ":"))
}

#' Column types of a capture run's stats.tsv (see nuc_capture_one_run())
nuc_capture_stats_cols <- readr::cols(
  run = "c", status = "c", pairs = "d", reads_trimmed = "d",
  reads_mapped = "d", n_loci = "i", exon_bp = "d", n_paralog_long = "i",
  n_paralog_depth = "i", targets_md5 = "c", seconds = "d", date = "c"
)

#' Empty tibble with the columns of nuc_capture_one_run() results
nuc_empty_capture_stats <- function() {
  tibble::tibble(
    run = character(), status = character(), pairs = double(),
    reads_trimmed = double(), reads_mapped = double(), n_loci = integer(),
    exon_bp = double(), n_paralog_long = integer(),
    n_paralog_depth = integer(), targets_md5 = character(),
    seconds = double(), date = character()
  )
}

#' Extract the nuclear loci from one SRA capture run
#'
#' Runs R/nuc_capture_run.sh (stream, fastp, HybPiper with bwa) in a scratch
#' folder, then moves the compact outputs to `<archive_dir>/runs/<run>/`.
#' If that folder already holds a finished result (stats.tsv), it is reused
#' without downloading again (e.g. a run already processed as a BioProject
#' trial, or a rebuilt store), as long as it was made with the same target
#' file.
#'
#' Errors after `max_tries` attempts, so the branch is retried on the next
#' tar_make(); the reason goes to `<archive_dir>/failures/<run>.log`.
#'
#' @param run SRA run accession
#' @param targets_fasta HybPiper DNA target file
#' @param archive_dir Permanent per-run storage (NAS)
#' @param scratch_dir Local scratch space
#' @param nuc_bin,sra_bin Tool directories (see nuc_tools_env())
#' @param threads Threads for fastp and HybPiper
#' @param max_tries Attempts before giving up
#' @return One-row tibble (columns in nuc_capture_stats_cols)
nuc_capture_one_run <- function(run, targets_fasta, archive_dir, scratch_dir,
                                nuc_bin = "/env/nuc/bin",
                                sra_bin = "/env/sra/bin",
                                threads = 8, max_tries = 3) {
  run_dir <- fs::path(archive_dir, "runs", run)
  stats_path <- fs::path(run_dir, "stats.tsv")
  targets_md5 <- unname(tools::md5sum(targets_fasta))
  if (fs::file_exists(stats_path)) {
    s <- readr::read_tsv(
      stats_path, col_types = nuc_capture_stats_cols, progress = FALSE
    )
    if (identical(s$targets_md5, targets_md5)) {
      return(tibble::as_tibble(as.list(s)))
    }
  }

  work_dir <- fs::path(scratch_dir, paste0(run, ".partial"))
  on.exit(if (fs::dir_exists(work_dir)) fs::dir_delete(work_dir), add = TRUE)
  script <- normalizePath("R/nuc_capture_run.sh")
  env <- nuc_tools_env(nuc_bin, sra_bin)

  tries <- 0
  repeat {
    if (fs::dir_exists(work_dir)) fs::dir_delete(work_dir)
    fs::dir_create(work_dir)
    start <- Sys.time()
    res <- processx::run(
      "bash", c(script, run, normalizePath(targets_fasta), work_dir, threads),
      env = env, error_on_status = FALSE
    )
    if (res$status == 0) break
    tries <- tries + 1
    err <- paste(
      c(res$stderr,
        tail(readLines_safe(fs::path(work_dir, "fastq-dump.err")), 5),
        tail(readLines_safe(fs::path(work_dir, "hybpiper.log")), 5)),
      collapse = "\n"
    )
    message(glue::glue("Capture run {run} failed (try {tries}): {err}"))
    if (tries >= max_tries) {
      fail_log <- fs::path(archive_dir, "failures", paste0(run, ".log"))
      fs::dir_create(fs::path_dir(fail_log))
      writeLines(c(format(Sys.time()), err), fail_log)
      stop(glue::glue("Failed to process {run} after {max_tries} tries"))
    }
    Sys.sleep(30 * 2^tries)
  }
  seconds <- as.numeric(difftime(Sys.time(), start, units = "secs"))

  pairing <- readr::read_tsv(
    fs::path(work_dir, "pairing.log"), col_names = c("key", "value"),
    col_types = "cd"
  )
  fastp <- jsonlite::read_json(fs::path(work_dir, "fastp.json"))
  counts <- readr::read_tsv(
    fs::path(work_dir, "gene_read_counts.tsv"),
    col_names = c("gene", "reads"), col_types = "cd"
  )
  exons <- if (fs::file_size(fs::path(work_dir, "exons.fasta")) > 0) {
    nuc_read_fasta(fs::path(work_dir, "exons.fasta"))
  } else {
    character(0)
  }
  n_lines <- function(f) length(readLines_safe(fs::path(work_dir, f)))
  stats <- tibble::tibble(
    run = run,
    status = if (length(exons) > 0) "ok" else "no_loci",
    pairs = pairing$value[pairing$key == "pairs"],
    reads_trimmed = fastp$summary$after_filtering$total_reads,
    reads_mapped = sum(counts$reads),
    n_loci = length(exons),
    exon_bp = sum(nchar(exons)),
    n_paralog_long = n_lines("paralog_long.txt"),
    n_paralog_depth = n_lines("paralog_depth.txt"),
    targets_md5 = targets_md5,
    seconds = round(seconds),
    date = as.character(Sys.Date())
  )
  readr::write_tsv(stats, fs::path(work_dir, "stats.tsv"))

  # Copy, then rename within the archive, so the move is atomic even when
  # the archive is on another file system (the NAS)
  fs::dir_create(fs::path_dir(run_dir))
  tmp_dir <- fs::path(fs::path_dir(run_dir), paste0(run, ".tmp"))
  if (fs::dir_exists(tmp_dir)) fs::dir_delete(tmp_dir)
  fs::dir_copy(work_dir, tmp_dir)
  if (fs::dir_exists(run_dir)) fs::dir_delete(run_dir)
  fs::file_move(tmp_dir, run_dir)
  fail_log <- fs::path(archive_dir, "failures", paste0(run, ".log"))
  if (fs::file_exists(fail_log)) fs::file_delete(fail_log)
  stats
}

# BioProject screening ----

#' Decide which capture BioProjects are compatible with the 401 loci
#'
#' Curated decisions (nuc_bioprojects.csv) are used as they are. Every
#' other BioProject is accepted if its trial runs recover a median of at
#' least `min_loci` loci; otherwise it is rejected. A BioProject whose trial
#' runs all failed is left undecided ("pending") and retried next time.
#'
#' @param runinfo Candidate capture runs
#' @param decisions Output of nuc_read_bioproject_decisions()
#' @param trials Tibble of nuc_capture_one_run() results for trial runs
#' @param min_loci Minimum median loci to accept
#' @return Tibble: bioproject, decision, source ("curated" or "screen"),
#'   n_runs, n_trial_ok, median_trial_loci
nuc_screen_bioprojects <- function(runinfo, decisions, trials,
                                   min_loci = 200) {
  bp <- dplyr::count(runinfo, bioproject = BioProject, name = "n_runs")
  screened <- runinfo |>
    dplyr::select(run = Run, bioproject = BioProject) |>
    dplyr::inner_join(
      dplyr::filter(trials, status %in% c("ok", "no_loci")), by = "run"
    ) |>
    dplyr::group_by(bioproject) |>
    dplyr::summarize(
      n_trial_ok = dplyr::n(),
      median_trial_loci = stats::median(n_loci),
      .groups = "drop"
    )
  curated <- dplyr::filter(decisions, !is.na(decision))
  bp |>
    dplyr::left_join(screened, by = "bioproject") |>
    dplyr::left_join(
      dplyr::select(curated, bioproject, curated = decision),
      by = "bioproject"
    ) |>
    dplyr::mutate(
      n_trial_ok = dplyr::coalesce(n_trial_ok, 0L),
      source = dplyr::if_else(!is.na(curated), "curated", "screen"),
      decision = dplyr::case_when(
        !is.na(curated) ~ curated,
        n_trial_ok == 0 ~ "pending",
        median_trial_loci >= min_loci ~ "accept",
        TRUE ~ "reject"
      )
    ) |>
    dplyr::select(
      bioproject, decision, source, n_runs, n_trial_ok, median_trial_loci
    ) |>
    dplyr::arrange(bioproject)
}

# Reporting ----

#' Write the per-run capture summary for review
#'
#' @param results Tibble of nuc_capture_one_run() results
#' @param runinfo Candidate capture runs
#' @param screen Output of nuc_screen_bioprojects()
#' @param path Output CSV
#' @return `path`
nuc_write_capture_summary <- function(results, runinfo, screen, path) {
  out <- runinfo |>
    dplyr::select(
      run = Run, bioproject = BioProject, biosample = BioSample,
      taxid = TaxID, scientific_name = ScientificName, bases, release_date =
        ReleaseDate
    ) |>
    dplyr::inner_join(results, by = "run") |>
    dplyr::left_join(
      dplyr::select(screen, bioproject, bioproject_decision = decision),
      by = "bioproject"
    ) |>
    dplyr::arrange(scientific_name, run)
  fs::dir_create(fs::path_dir(path))
  readr::write_csv(out, path)
  as.character(path)
}

#' Order capture runs so taxonomic breadth comes first
#'
#' Branches are dispatched in this order, so if the scan is stopped early
#' (e.g. a data freeze), the finished runs span as many taxa as possible:
#' first one run per taxon (TaxID), genera with the fewest candidate runs
#' first, so a single large project doesn't fill the first days; then the
#' second run per taxon, and so on. Reordering never redoes a finished run:
#' a branch is identified by its run accession, not its position.
#'
#' @param runinfo Candidate capture runs (nuc_select_capture_runs())
#' @param runs Run accessions to order (a subset of runinfo$Run)
#' @return `runs`, reordered
nuc_order_runs_by_breadth <- function(runinfo, runs) {
  runinfo |>
    dplyr::filter(Run %in% runs) |>
    dplyr::mutate(genus = sub(" .*", "", ScientificName)) |>
    dplyr::arrange(TaxID, ReleaseDate, dplyr::desc(bases)) |>
    dplyr::group_by(TaxID) |>
    dplyr::mutate(taxon_rank = dplyr::row_number()) |>
    dplyr::group_by(genus) |>
    dplyr::mutate(genus_n = dplyr::n()) |>
    dplyr::ungroup() |>
    dplyr::arrange(taxon_rank, genus_n, genus, Run) |>
    dplyr::pull(Run)
}

# Phase 2: assemblies (fern genomes and seed-plant outgroups) ----

#' Read the list of assemblies to include
#'
#' `nuc_assemblies.csv`: accession, species, role ("ingroup" or
#' "outgroup"), source ("cds": the annotated CDS file, small; or "genome":
#' the whole assembly, for unannotated genomes), note.
#'
#' @param path Path to nuc_assemblies.csv
#' @return Tibble
nuc_read_assemblies <- function(path) {
  a <- readr::read_csv(
    path, col_types = readr::cols(.default = readr::col_character())
  )
  assertthat::assert_that(
    !anyDuplicated(a$accession),
    all(a$role %in% c("ingroup", "outgroup")),
    all(a$source %in% c("cds", "genome")),
    msg = "nuc_assemblies.csv: duplicates, bad role or bad source"
  )
  a
}

#' Column types of an assembly's stats.tsv
nuc_assembly_stats_cols <- readr::cols(
  accession = "c", taxid = "c", organism = "c", status = "c", n_loci = "i",
  exon_bp = "d", n_near_best = "i", ref_md5 = "c", seconds = "d", date = "c"
)

#' Extract the nuclear loci from one NCBI assembly
#'
#' Downloads the CDS (annotated assemblies) or the whole genome with NCBI
#' `datasets`, runs nuc_extract_assembly() (miniprot), and keeps hits that
#' cover >= `min_qcov` of the reference protein with no frameshift or
#' in-frame stop, so every kept CDS can be codon-aligned. Results are cached
#' in `<archive_dir>/assemblies/<accession>/` (exons.fasta, hits.tsv,
#' stats.tsv); the download is deleted.
#'
#' @param accession NCBI assembly accession
#' @param source "cds" or "genome"
#' @param ref_faa Protein reference (nuclear_targets.faa)
#' @param archive_dir Permanent storage
#' @param scratch_dir Local scratch space
#' @param nuc_bin Directory with `datasets`
#' @param miniprot miniprot binary
#' @param threads miniprot threads
#' @param min_qcov Minimum fraction of the reference protein covered
#' @return One-row tibble (columns in nuc_assembly_stats_cols)
nuc_assembly_one <- function(accession, source, ref_faa, archive_dir,
                             scratch_dir, nuc_bin = "/env/nuc/bin",
                             miniprot = "/env/cs/bin/miniprot",
                             threads = 8, min_qcov = 0.5) {
  out_dir <- fs::path(archive_dir, "assemblies", accession)
  stats_path <- fs::path(out_dir, "stats.tsv")
  ref_md5 <- unname(tools::md5sum(ref_faa))
  if (fs::file_exists(stats_path)) {
    s <- readr::read_tsv(
      stats_path, col_types = nuc_assembly_stats_cols, progress = FALSE
    )
    if (identical(s$ref_md5, ref_md5)) return(tibble::as_tibble(as.list(s)))
  }
  start <- Sys.time()
  work <- fs::path(scratch_dir, paste0(accession, ".assembly"))
  if (fs::dir_exists(work)) fs::dir_delete(work)
  fs::dir_create(work)
  on.exit(fs::dir_delete(work), add = TRUE)
  datasets <- fs::path(nuc_bin, "datasets")

  # Organism and taxid
  meta <- processx::run(
    datasets,
    c("summary", "genome", "accession", accession, "--as-json-lines"),
    error_on_status = TRUE
  )
  meta <- jsonlite::fromJSON(meta$stdout)
  taxid <- as.character(meta$organism$tax_id)
  organism <- meta$organism$organism_name

  # Download
  zip <- fs::path(work, "pkg.zip")
  processx::run(
    datasets,
    c("download", "genome", "accession", accession,
      "--include", source, "--filename", zip),
    error_on_status = TRUE
  )
  utils::unzip(zip, exdir = work)
  fna <- fs::dir_ls(work, recurse = TRUE, regexp = "\\.fna$")
  assertthat::assert_that(
    length(fna) == 1, msg = glue::glue("{accession}: expected one .fna file")
  )

  # Extract with miniprot (best hit per locus)
  mp_ref <- nuc_write_miniprot_ref(ref_faa, fs::path(work, "ref.faa"))
  hits <- nuc_extract_assembly(fna, mp_ref, threads = threads,
                               miniprot = miniprot)
  keep <- hits |>
    dplyr::filter(
      q_cov >= min_qcov, n_fs == 0, n_stop == 0, nchar(cds) %% 3 == 0
    )

  fs::dir_create(out_dir)
  readr::write_tsv(dplyr::select(hits, -cds), fs::path(out_dir, "hits.tsv"))
  nuc_write_fasta(
    stats::setNames(toupper(keep$cds), keep$target),
    fs::path(out_dir, "exons.fasta")
  )
  stats <- tibble::tibble(
    accession = accession, taxid = taxid, organism = organism,
    status = if (nrow(keep) > 0) "ok" else "no_loci",
    n_loci = nrow(keep), exon_bp = sum(nchar(keep$cds)),
    n_near_best = sum(keep$n_near_best > 0), ref_md5 = ref_md5,
    seconds = round(as.numeric(difftime(Sys.time(), start, units = "secs"))),
    date = as.character(Sys.Date())
  )
  readr::write_tsv(stats, stats_path)
  stats
}

# Phase 2: samples, one per species ----

#' Resolve the NCBI names of nuclear samples to PPG with taxastand
#'
#' The main pipeline's `ncbi_accepted_names_map` only covers taxids with
#' GenBank sequences, but most GoFlag taxa have only SRA data. This repeats
#' the main pipeline's three matching rounds (NCBI accepted names with author,
#' NCBI synonyms with author, then names without author) for every ingroup
#' taxid, with the same PPG reference and manual matches.
#'
#' SRA keeps taxids that NCBI has since deleted (in delnodes.dmp, not in
#' names.dmp); for those, the name SRA gives is matched without author.
#'
#' @param taxa Tibble with taxid and ncbi_name (the name SRA or the assembly
#'   gives), one row per taxid
#' @param taxdump_zip_file NCBI taxonomy zip (must contain names.dmp)
#' @param ppg_ref Output of taxastand::ts_optimize_ref() on the PPG database
#'   (built with the same taxastand version; the main store's may be older)
#' @param manual_matches Manual matches used by the main pipeline
#' @param varieties_to_keep Output of define_varieties_to_keep()
#' @return Output of combined_match_results(): one row per matched query,
#'   with taxid, query, match_type, matched_name and resolved_name
nuc_resolve_names <- function(taxa, taxdump_zip_file, ppg_ref,
                              manual_matches, varieties_to_keep) {
  taxa <- dplyr::distinct(
    dplyr::mutate(taxa, taxid = as.character(taxid)), taxid, .keep_all = TRUE
  )
  ncbi <- suppressWarnings(extract_ncbi_names(
    taxdump_zip_file,
    taxid_keep = dplyr::select(taxa, taxid),
    names_exclude = ncbi_db_names_to_exclude(),
    workers = 2
  )) |>
    clean_ncbi_names()
  deleted <- taxa |>
    dplyr::filter(!taxid %in% ncbi$taxid) |>
    dplyr::transmute(taxid, species = ncbi_name, accepted = TRUE,
                     scientific_name = NA_character_)
  query <- dplyr::bind_rows(ncbi, deleted) |>
    exclude_invalid_ncbi_names()
  match_round <- function(names) {
    if (length(names) == 0) return(NULL)
    taxastand::ts_match_names(
      query = names, ref = ppg_ref, manual_match = manual_matches,
      max_dist = 5, match_canon = TRUE, match_autonyms = TRUE,
      match_autonyms_exclude = varieties_to_keep
    ) |>
      taxastand::ts_resolve_names(ppg_ref) |>
      # One query can give several rows: PPG has records with the same name
      # (e.g. Dryopteris goldieana is both an accepted name and a synonym of
      # itself), and a query can match several records (taxastand #105).
      # Identical results are kept once; different ones go to
      # nuc_names_to_review()
      dplyr::distinct(query, matched_name, resolved_name, .keep_all = TRUE)
  }
  # Rounds as in select_ncbi_names_round_1/2/3(), written here because those
  # assert on an empty selection, which happens with few taxids
  unresolved_taxids <- function(...) {
    done <- dplyr::bind_rows(...) |>
      dplyr::filter(!is.na(resolved_name)) |>
      dplyr::pull(query)
    setdiff(
      query$taxid,
      query$taxid[query$scientific_name %in% done | query$species %in% done]
    )
  }
  r1 <- match_round(unique(stats::na.omit(
    query$scientific_name[query$accepted]
  )))
  left <- unresolved_taxids(r1)
  r2 <- match_round(unique(stats::na.omit(query$scientific_name[
    query$taxid %in% left & !query$accepted
  ])))
  left <- unresolved_taxids(r1, r2)
  r3 <- match_round(unique(
    query$species[query$taxid %in% left & is.na(query$scientific_name)]
  ))
  combined_match_results(query, r1, r2, r3)
}

#' Map nuclear-sample taxids to PPG species names
#'
#' Taxids in the main pipeline's reviewed map keep that name. Others take the
#' taxastand result from nuc_resolve_names(), except fuzzy matches to a
#' different species (not just a different author), which need review and
#' are left out (see nuc_names_to_review()).
#'
#' @param resolved Output of nuc_resolve_names()
#' @param main_map ncbi_accepted_names_map from the main store
#' @return Tibble with taxid, species and name_source ("ftol_map" or
#'   "taxastand"), one row per taxid
nuc_names_map <- function(resolved, main_map) {
  main <- main_map |>
    dplyr::distinct(taxid, .keep_all = TRUE) |>
    dplyr::transmute(taxid = as.character(taxid), species,
                     name_source = "ftol_map")
  ok <- resolved |>
    dplyr::anti_join(nuc_names_to_review(resolved), by = "taxid")
  new <- make_ncbi_accepted_names_map(ok, NULL, strict = FALSE) |>
    dplyr::transmute(taxid = as.character(taxid), species,
                     name_source = "taxastand") |>
    dplyr::filter(!taxid %in% main$taxid)
  dplyr::bind_rows(main, new)
}

#' Names from nuc_resolve_names() that need review before use
#'
#' Fuzzy matches whose canonical name differs from the query (a spelling
#' difference in the name itself, not only in the author), taxids that
#' resolve to more than one PPG name, and taxids that matched nothing in PPG.
#' None of these are used for tip names.
#'
#' @param resolved Output of nuc_resolve_names()
#' @return Tibble with taxid, query, match_type, matched_name,
#'   resolved_name, problem
nuc_names_to_review <- function(resolved) {
  canon <- function(x) {
    out <- rep(NA_character_, length(x))
    keep <- !is.na(x)
    out[keep] <- rgnparser::gn_parse_tidy(x[keep])$canonicalsimple
    out
  }
  fuzzy <- resolved |>
    dplyr::filter(match_type %in% c("fuzzy", "fuzzy_canonical")) |>
    dplyr::filter(canon(query) != canon(matched_name)) |>
    dplyr::mutate(problem = "fuzzy match to a different name")
  rest <- dplyr::filter(resolved, !query %in% fuzzy$query)
  ambiguous <- rest |>
    dplyr::filter(!is.na(resolved_name)) |>
    dplyr::group_by(taxid) |>
    dplyr::filter(dplyr::n_distinct(resolved_name) > 1) |>
    dplyr::ungroup() |>
    dplyr::mutate(problem = "resolves to more than one PPG name")
  none <- rest |>
    dplyr::group_by(taxid) |>
    dplyr::filter(all(is.na(resolved_name))) |>
    dplyr::ungroup() |>
    dplyr::mutate(problem = "no match in PPG")
  dplyr::bind_rows(fuzzy, ambiguous, none) |>
    dplyr::select(taxid, query, match_type, matched_name, resolved_name,
                  problem)
}

#' Build the table of usable samples and choose one per species
#'
#' Capture runs and ingroup assemblies are named with a taxid-to-PPG map
#' (nuc_names_map(): the main pipeline's reviewed map plus taxastand results
#' for the other taxids), so tips match FTOL. Ingroup samples whose taxid is
#' not in the map keep their NCBI name, with `name_status` "unresolved"
#' (informal names, and names needing review; see fernphy/ftol#57).
#' Outgroups keep the name in nuc_assemblies.csv. Samples below `min_loci` are dropped;
#' then one sample per species is kept: the most loci, assemblies first on
#' ties.
#'
#' @param capture Tibble of nuc_capture_one_run() results
#' @param capture_runinfo Candidate capture runs
#' @param assembly_stats Tibble of nuc_assembly_one() results
#' @param assemblies Output of nuc_read_assemblies()
#' @param name_map Output of nuc_names_map()
#' @param archive_dir Permanent storage
#' @param min_loci Minimum loci for a sample to be used
#' @return Tibble, one row per sample considered: sample_id, source, role,
#'   taxid, ncbi_name, species, name_status ("ppg", "unresolved" or
#'   "outgroup"), n_loci, exons_path, selected (logical), reason (why not
#'   selected)
nuc_choose_samples <- function(capture, capture_runinfo, assembly_stats,
                               assemblies, name_map, archive_dir,
                               min_loci = 80) {
  cap <- capture |>
    dplyr::filter(status == "ok") |>
    dplyr::inner_join(
      dplyr::select(capture_runinfo, run = Run, taxid = TaxID,
                    ncbi_name = ScientificName),
      by = "run"
    ) |>
    dplyr::transmute(
      sample_id = run, source = "capture", role = "ingroup",
      taxid = as.character(taxid), ncbi_name, n_loci,
      exons_path = as.character(
        fs::path(archive_dir, "runs", run, "exons.fasta")
      )
    )
  asm <- assembly_stats |>
    dplyr::filter(status == "ok") |>
    dplyr::inner_join(
      dplyr::select(assemblies, accession, species_csv = species, role),
      by = "accession"
    ) |>
    dplyr::transmute(
      sample_id = accession, source = "assembly", role, taxid,
      ncbi_name = organism, n_loci, species_csv,
      exons_path = as.character(
        fs::path(archive_dir, "assemblies", accession, "exons.fasta")
      )
    )
  map <- dplyr::distinct(
    dplyr::select(name_map, taxid, species), taxid, .keep_all = TRUE
  )
  dplyr::bind_rows(cap, asm) |>
    dplyr::left_join(map, by = "taxid") |>
    dplyr::mutate(
      name_status = dplyr::case_when(
        role == "outgroup" ~ "outgroup",
        is.na(species) ~ "unresolved",
        TRUE ~ "ppg"
      ),
      species = dplyr::case_when(
        role == "outgroup" ~ gsub(" ", "_", species_csv),
        is.na(species) ~ gsub(" ", "_", ncbi_name),
        TRUE ~ species
      ),
      reason = dplyr::if_else(
        n_loci < min_loci, glue::glue("fewer than {min_loci} loci"),
        NA_character_
      )
    ) |>
    dplyr::select(-species_csv) |>
    dplyr::arrange(species, dplyr::desc(n_loci), source != "assembly") |>
    dplyr::group_by(species) |>
    dplyr::mutate(
      reason = dplyr::if_else(
        is.na(reason) & cumsum(is.na(reason)) > 1,
        "another sample of the species has more loci", reason
      )
    ) |>
    dplyr::ungroup() |>
    dplyr::mutate(selected = is.na(reason))
}

# Phase 2: loci ----

#' Gather the exon sequences of the selected samples, one row per locus
#'
#' Drops sequences with internal stop codons (0.9% of HybPiper exons in the
#' prototype) and sequences shorter than `min_len_frac` of the locus median.
#'
#' @param samples Output of nuc_choose_samples()
#' @param min_len_frac Minimum length relative to the locus median
#' @return Tibble: species, locus, seq
nuc_collect_exons <- function(samples, min_len_frac = 0.5) {
  sel <- dplyr::filter(samples, selected)
  seqs <- purrr::map2_dfr(sel$species, sel$exons_path, function(sp, path) {
    s <- nuc_read_fasta(path)
    tibble::tibble(species = sp, locus = names(s), seq = toupper(unname(s)))
  })
  aa <- nuc_translate_dna(seqs$seq)
  seqs |>
    dplyr::mutate(internal_stop = grepl("*", sub("\\*$", "", aa),
                                        fixed = TRUE)) |>
    dplyr::filter(!internal_stop) |>
    dplyr::group_by(locus) |>
    dplyr::filter(nchar(seq) >= min_len_frac * stats::median(nchar(seq))) |>
    dplyr::ungroup() |>
    dplyr::select(species, locus, seq)
}

#' Translate in-frame DNA (standard code), no assertions
#'
#' @param dna Character vector of in-frame DNA
#' @return Character vector of protein sequences
nuc_translate_dna <- function(dna) {
  dna <- substr(dna, 1, nchar(dna) %/% 3 * 3)
  ape::trans(ape::as.DNAbin(strsplit(tolower(dna), "")), code = 1) |>
    as.character() |>
    purrr::map_chr(paste, collapse = "") |>
    toupper()
}

#' Fraction of capture samples flagged for long paralogs, per locus
#'
#' @param samples Output of nuc_choose_samples()
#' @param archive_dir Permanent storage
#' @return Tibble: locus, n_recovered, n_flagged, frac_flagged
nuc_paralog_rates <- function(samples, archive_dir) {
  cap <- dplyr::filter(samples, selected, source == "capture")
  flagged <- purrr::map_dfr(cap$sample_id, function(run) {
    f <- fs::path(archive_dir, "runs", run, "paralog_long.txt")
    tibble::tibble(sample_id = run, locus = readLines_safe(f))
  })
  recovered <- purrr::map_dfr(seq_len(nrow(cap)), function(i) {
    tibble::tibble(
      sample_id = cap$sample_id[i],
      locus = names(nuc_read_fasta(cap$exons_path[i]))
    )
  })
  recovered |>
    dplyr::mutate(flag = paste(sample_id, locus) %in%
                    paste(flagged$sample_id, flagged$locus)) |>
    dplyr::group_by(locus) |>
    dplyr::summarize(
      n_recovered = dplyr::n(), n_flagged = sum(flag),
      frac_flagged = n_flagged / n_recovered, .groups = "drop"
    )
}

#' Filter loci and samples on paralogy and occupancy
#'
#' Drops loci flagged as paralogous in more than `max_paralog_frac` of the
#' capture samples that have them, then loci in fewer than `min_locus_taxa`
#' species or `min_locus_frac` of species, then species with fewer than
#' `min_species_frac` of the remaining loci. Outgroups are always kept.
#'
#' @param exons Output of nuc_collect_exons()
#' @param paralog_rates Output of nuc_paralog_rates()
#' @param outgroups Outgroup species names
#' @return Filtered `exons`, with attribute "dropped" (a tibble of what was
#'   dropped and why)
nuc_filter_loci <- function(exons, paralog_rates, outgroups,
                            max_paralog_frac = 0.25, min_locus_taxa = 4,
                            min_locus_frac = 0.25, min_species_frac = 0.2) {
  n_sp <- dplyr::n_distinct(exons$species)
  par_drop <- paralog_rates$locus[paralog_rates$frac_flagged > max_paralog_frac]
  occ <- dplyr::count(exons, locus)
  occ_drop <- occ$locus[occ$n < max(min_locus_taxa, min_locus_frac * n_sp)]
  kept <- dplyr::filter(exons, !locus %in% c(par_drop, occ_drop))
  n_loci <- dplyr::n_distinct(kept$locus)
  sp_n <- dplyr::count(kept, species)
  sp_drop <- sp_n$species[
    sp_n$n < min_species_frac * n_loci & !sp_n$species %in% outgroups
  ]
  kept <- dplyr::filter(kept, !species %in% sp_drop)
  attr(kept, "dropped") <- dplyr::bind_rows(
    tibble::tibble(what = "locus", id = par_drop,
                   reason = glue::glue("paralog flags > {max_paralog_frac}")),
    tibble::tibble(what = "locus", id = setdiff(occ_drop, par_drop),
                   reason = "low occupancy"),
    tibble::tibble(what = "species", id = sp_drop,
                   reason = glue::glue("< {min_species_frac} of loci"))
  )
  kept
}

#' Codon-align one locus and write it to FASTA
#'
#' Uses align_codons() (R/functions.R): MAFFT on amino acids, back-translated.
#' Amino-acid columns in fewer than `min_occupancy` of sequences are dropped.
#'
#' @param exons_locus Rows of nuc_filter_loci() output for one locus
#' @param out_dir Directory for the alignments
#' @param min_occupancy Passed to align_codons()
#' @return Tibble: locus, n_seqs, n_sites, path
nuc_align_locus <- function(exons_locus, out_dir, min_occupancy = 0.3) {
  locus <- unique(exons_locus$locus)
  assertthat::assert_that(length(locus) == 1)
  seqs <- stats::setNames(exons_locus$seq, exons_locus$species)
  aln <- align_codons(seqs, nt = 1, min_occupancy = min_occupancy)
  path <- fs::path(out_dir, paste0(locus, ".fasta"))
  fs::dir_create(out_dir)
  nuc_write_fasta(
    stats::setNames(apply(aln, 1, paste, collapse = ""), rownames(aln)), path
  )
  tibble::tibble(locus = locus, n_seqs = nrow(aln), n_sites = ncol(aln),
                 path = as.character(path))
}

# Phase 2: trees ----

#' Infer one gene tree with IQ-TREE (ModelFinder + UFBoot)
#'
#' @param aln_path Codon alignment (FASTA)
#' @param out_dir Directory for IQ-TREE output
#' @param threads IQ-TREE threads
#' @return Tibble: locus, newick (ML tree with UFBoot support labels)
nuc_gene_tree <- function(aln_path, out_dir, threads = 1) {
  locus <- fs::path_ext_remove(fs::path_file(aln_path))
  fs::dir_create(out_dir)
  prefix <- fs::path(out_dir, locus)
  res <- processx::run(
    "iqtree2",
    c("-s", aln_path, "-m", "MFP", "-B", "1000", "-T", threads,
      "--prefix", prefix, "--redo", "--quiet", "--seed", "20261203"),
    error_on_status = FALSE
  )
  if (res$status != 0) {
    stop("IQ-TREE failed for ", locus, ":\n",
         paste(tail(readLines_safe(paste0(prefix, ".log")), 20),
               collapse = "\n"))
  }
  tibble::tibble(
    locus = locus,
    newick = readLines(paste0(prefix, ".treefile"))[1]
  )
}

#' Weighted ASTRAL species tree from gene trees
#'
#' wASTRAL (ASTER) in its default bootstrap-support mode (UFBoot 0–100).
#'
#' @param gene_trees Tibble with column newick
#' @param out_path Output Newick path
#' @param threads wASTRAL threads
#' @param wastral wASTRAL binary
#' @return `out_path`
nuc_wastral <- function(gene_trees, out_path, threads = 8,
                        wastral = "/env/phylo/bin/wastral") {
  fs::dir_create(fs::path_dir(out_path))
  in_path <- paste0(out_path, ".genetrees.tre")
  writeLines(gene_trees$newick, in_path)
  processx::run(
    wastral, c("-t", threads, "-o", out_path, in_path),
    error_on_status = TRUE
  )
  as.character(out_path)
}

#' Concatenated ML tree (IQ-TREE -fast, GTR+G, SH-aLRT)
#'
#' @param alignments Tibble from nuc_align_locus() (column path)
#' @param out_dir Output directory
#' @param threads IQ-TREE threads
#' @return Path to the .treefile
nuc_concat_tree <- function(alignments, out_dir, threads = 16) {
  fs::dir_create(out_dir)
  mats <- purrr::map(alignments$path, function(p) {
    s <- nuc_read_fasta(p)
    m <- do.call(rbind, strsplit(s, ""))
    rownames(m) <- names(s)
    m
  })
  taxa <- sort(unique(unlist(purrr::map(mats, rownames))))
  full <- purrr::map(mats, function(m) {
    out <- matrix("-", length(taxa), ncol(m), dimnames = list(taxa, NULL))
    out[rownames(m), ] <- m
    out
  }) |>
    do.call(what = cbind)
  aln_path <- fs::path(out_dir, "nuc_concat.fasta")
  nuc_write_fasta(
    stats::setNames(apply(full, 1, paste, collapse = ""), taxa), aln_path
  )
  prefix <- fs::path(out_dir, "nuc_concat")
  processx::run(
    "iqtree2",
    c("-s", aln_path, "-m", "GTR+G", "-fast", "-alrt", "1000",
      "-T", threads, "--prefix", prefix, "--redo", "--quiet",
      "--seed", "20261203"),
    error_on_status = TRUE
  )
  paste0(prefix, ".treefile")
}

#' Root a tree on the outgroups
#'
#' Roots on the outgroup clade if the outgroups are monophyletic; otherwise
#' on the first outgroup present, with a warning (as the plastid trees are
#' rooted on one taxon).
#'
#' @param tree_path Newick file
#' @param outgroups Outgroup species names
#' @param out_path Output Newick path
#' @return `out_path`
nuc_root_tree <- function(tree_path, outgroups, out_path) {
  tr <- ape::read.tree(tree_path)
  og <- intersect(outgroups, tr$tip.label)
  assertthat::assert_that(length(og) > 0, msg = "No outgroup in the tree")
  rooted <- if (ape::is.monophyletic(tr, og)) {
    ape::root(tr, outgroup = og, resolve.root = TRUE, edgelabel = TRUE)
  } else {
    warning("Outgroups not monophyletic in ", tree_path,
            "; rooting on ", og[1])
    ape::root(tr, outgroup = og[1], resolve.root = TRUE, edgelabel = TRUE)
  }
  ape::write.tree(ape::ladderize(rooted, right = FALSE), out_path)
  as.character(out_path)
}
