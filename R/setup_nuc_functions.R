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
