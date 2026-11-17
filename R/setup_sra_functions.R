# Functions for the sra_scan targets project (_targets_sra.R), which scans
# public fern SRA runs (WGS + targeted capture) for plastid reads and
# assembles them into contigs for the main pipeline's plastome track.
# See fernphy/ftol#44 and docs/nittalab_sra_scan.md.
#
# External tools (sra-tools, bbmap, SPAdes) come from the conda env baked into
# the Docker image at /env/sra (override with SRA_TOOLS_BIN). They are put on
# the PATH of each subprocess only, so they can't shadow anything the rest of
# the pipeline uses.

# Columns of NCBI's SRA runinfo CSV. The E-utilities sometimes return each
# batch with this header and sometimes without, so the header is fixed here
# and any header lines in the body are dropped.
sra_runinfo_cols <- c(
  "Run", "ReleaseDate", "LoadDate", "spots", "bases", "spots_with_mates",
  "avgLength", "size_MB", "AssemblyName", "download_path", "Experiment",
  "LibraryName", "LibraryStrategy", "LibrarySelection", "LibrarySource",
  "LibraryLayout", "InsertSize", "InsertDev", "Platform", "Model", "SRAStudy",
  "BioProject", "Study_Pubmed_id", "ProjectID", "Sample", "BioSample",
  "SampleType", "TaxID", "ScientificName", "SampleName", "g1k_pop_code",
  "source", "g1k_analysis_group", "Subject_ID", "Sex", "Disease", "Tumor",
  "Affection_Status", "Analyte_Type", "Histological_Type", "Body_Site",
  "CenterName", "Submission", "dbgap_study_accession", "Consent", "RunHash",
  "ReadHash"
)

#' Default NCBI SRA query for fern genomic WGS / targeted-capture runs
sra_default_query <- paste(
  'Polypodiopsida[ORGN] AND "genomic"[Source] AND',
  '("wgs"[Strategy] OR "targeted capture"[Strategy]) AND',
  '"illumina"[Platform] AND "public"[Access]'
)

#' Environment for subprocesses that use the SRA tools
#'
#' @param tools_bin Directory holding fastq-dump, bbduk.sh, spades.py
#' @return Named character vector for processx's `env` argument
sra_tools_env <- function(tools_bin) {
  c("current", PATH = paste(tools_bin, Sys.getenv("PATH"), sep = ":"))
}

#' Write the k-mer bait file once, then never change it
#'
#' The baits are the 79 plastome reference alignments (data_raw/ref_aln)
#' with gaps removed, one record per sequence, named `<locus>__<name>`.
#' Changing the baits would mean re-streaming every SRA run, so if
#' `out_path` already exists it is returned untouched even when the
#' reference alignments have since changed. To re-bait deliberately, point
#' SRA_BAITS at a new file name (e.g. sra_baits_v2.fasta).
#'
#' @param ref_aln_dir Directory with ref_aln_<locus>.fasta alignments
#' @param out_path Path to write the baits FASTA
#' @return out_path
ensure_sra_baits <- function(ref_aln_dir, out_path) {
  if (fs::file_exists(out_path)) {
    return(out_path)
  }
  ref_files <- list.files(ref_aln_dir, pattern = "\\.fasta$", full.names = TRUE)
  assertthat::assert_that(
    length(ref_files) > 0,
    msg = glue::glue("No reference alignments found in {ref_aln_dir}")
  )
  baits <- load_ref_aln(ref_files) %>%
    mutate(
      seqs = map2(align_trimmed, target, function(aln, locus) {
        seqs <- ape::del.gaps(aln)
        names(seqs) <- paste(locus, names(seqs), sep = "__")
        seqs
      })
    ) %>%
    pull(seqs) %>%
    do.call(c, .)
  fs::dir_create(fs::path_dir(out_path))
  tmp <- paste0(out_path, ".tmp")
  ape::write.FASTA(baits, tmp)
  fs::file_move(tmp, out_path)
  out_path
}

#' Fetch NCBI SRA runinfo for all runs matching a query
#'
#' @param query Entrez query for db = "sra"
#' @param batch_size Number of records per efetch call
#' @return Tibble with one row per run (columns in `sra_runinfo_cols`)
fetch_sra_runinfo <- function(query = sra_default_query, batch_size = 500) {
  search <- rentrez::entrez_search(
    db = "sra", term = query, use_history = TRUE, retmax = 0
  )
  n <- as.numeric(search$count)
  assertthat::assert_that(n > 0, msg = "SRA query returned no runs")
  starts <- seq(0, n - 1, by = batch_size)
  txt <- map_chr(starts, function(start) {
    tries <- 0
    repeat {
      res <- tryCatch(
        rentrez::entrez_fetch(
          db = "sra", web_history = search$web_history,
          rettype = "runinfo", retmode = "text",
          retstart = start, retmax = batch_size
        ),
        error = function(e) e
      )
      if (!inherits(res, "error")) return(res)
      tries <- tries + 1
      if (tries >= 5) stop(res)
      Sys.sleep(2^tries)
    }
  })
  lines <- unlist(strsplit(txt, "\n"))
  lines <- lines[nzchar(lines) & !grepl("^Run,", lines)]
  runinfo <- readr::read_csv(
    I(paste(lines, collapse = "\n")),
    col_names = sra_runinfo_cols,
    col_types = readr::cols(.default = readr::col_character())
  ) %>%
    mutate(
      across(c(spots, bases, spots_with_mates, avgLength, size_MB), as.numeric),
      TaxID = as.integer(TaxID)
    ) %>%
    distinct(Run, .keep_all = TRUE)
  # Lose no more than a handful of records to paging glitches
  assertthat::assert_that(
    nrow(runinfo) >= 0.99 * n,
    msg = glue::glue("Got runinfo for {nrow(runinfo)} of {n} SRA records")
  )
  runinfo
}

#' Choose which SRA runs to scan
#'
#' Keeps paired-end genomic Illumina WGS / targeted-capture runs, then:
#' - one run per BioSample (the one with the most bases): the unit of
#'   analysis is the run, and runs are never pooled across BioSamples since
#'   some BioSamples mix individuals;
#' - at most `max_biosamples` BioSamples per NCBI taxon, preferring WGS
#'   (more plastid reads), then the earliest release, then the most bases.
#'   Preferring earlier releases keeps the choice stable as new runs appear,
#'   so already-scanned runs aren't dropped.
#'
#' @param runinfo Output of fetch_sra_runinfo()
#' @param exclude Character vector of runs never to scan
#' @param max_biosamples Maximum BioSamples per TaxID
#' @return Tibble subset of runinfo
select_sra_runs <- function(runinfo, exclude = character(0),
                            max_biosamples = 3) {
  runinfo %>%
    filter(
      LibraryLayout == "PAIRED",
      Platform == "ILLUMINA",
      LibrarySource == "GENOMIC",
      LibraryStrategy %in% c("WGS", "Targeted-Capture"),
      spots > 0,
      !Run %in% exclude
    ) %>%
    group_by(BioSample) %>%
    slice_max(bases, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    arrange(
      TaxID, LibraryStrategy != "WGS", ReleaseDate, desc(bases)
    ) %>%
    group_by(TaxID) %>%
    slice_head(n = max_biosamples) %>%
    ungroup() %>%
    arrange(Run)
}

#' Read a value from a bbduk log
#'
#' @param log Lines of a bbduk stderr log
#' @param label Line label, e.g. "Input:" or "Contaminants:"
#' @return Number of reads, or NA
parse_bbduk_reads <- function(log, label) {
  line <- log[startsWith(log, label)][1]
  if (is.na(line)) return(NA_real_)
  as.numeric(stringr::str_match(line, paste0("^", label, "\\s+([0-9]+)"))[, 2])
}

#' Stream one SRA run and keep only reads matching the plastid baits
#'
#' Reads are streamed with fastq-dump straight into bbduk (see
#' R/sra_stream_bait.sh); only the baited reads (typically <2% of the run)
#' reach disk. They are written to a scratch folder first, then moved to
#' `<archive_dir>/<run>/` so a crash never leaves a half-written result.
#' If that folder already holds a finished result (stats.tsv), it is reused
#' without streaming again, e.g. if the targets store is rebuilt.
#'
#' Errors after `max_tries` failed attempts, so the branch is retried on
#' the next tar_make(); the reason is written to
#' `<archive_dir>/failures/<run>.log` (removed once the run succeeds). Runs
#' that always fail go in sra_runs_exclude.csv.
#'
#' @param run SRA run accession
#' @param baits_path Path to the bait FASTA
#' @param archive_dir Permanent per-run storage
#' @param scratch_dir Local scratch space
#' @param max_spots Cap on spots (read pairs) streamed per run
#' @param tools_bin Directory with the SRA tools
#' @param threads bbduk threads
#' @param max_tries Attempts before giving up
#' @return One-row tibble describing the baited reads
bait_one_run <- function(run, baits_path, archive_dir, scratch_dir,
                         max_spots = 2e7, tools_bin = "/env/sra/bin",
                         threads = 4, max_tries = 3) {
  run_dir <- fs::path(archive_dir, "runs", run)
  stats_path <- fs::path(run_dir, "stats.tsv")
  if (fs::file_exists(stats_path)) {
    # Rebuild exactly the tibble a fresh run returns (same column types, no
    # readr attributes), so reusing a result doesn't change the branch's
    # hash and trigger re-assembly downstream
    s <- readr::read_tsv(
      stats_path, col_types = "cdddcdc", progress = FALSE
    )
    return(tibble::tibble(
      run = s$run, spots_read = s$spots_read,
      reads_baited = s$reads_baited, max_spots = s$max_spots,
      baits_md5 = s$baits_md5, seconds = s$seconds, date = s$date
    ))
  }

  work_dir <- fs::path(scratch_dir, paste0(run, ".partial"))
  on.exit(if (fs::dir_exists(work_dir)) fs::dir_delete(work_dir), add = TRUE)
  script <- normalizePath("R/sra_stream_bait.sh")
  baits_md5 <- unname(tools::md5sum(baits_path))

  tries <- 0
  repeat {
    if (fs::dir_exists(work_dir)) fs::dir_delete(work_dir)
    fs::dir_create(work_dir)
    start <- Sys.time()
    res <- processx::run(
      "bash",
      c(script, run, format(max_spots, scientific = FALSE),
        normalizePath(baits_path), work_dir, threads),
      env = sra_tools_env(tools_bin), error_on_status = FALSE
    )
    if (res$status == 0) break
    tries <- tries + 1
    err <- paste(
      c(res$stderr, tail(readLines_safe(fs::path(work_dir, "fastq-dump.err")),
                         5)),
      collapse = "\n"
    )
    message(glue::glue("Streaming {run} failed (try {tries}): {err}"))
    if (tries >= max_tries) {
      # With error = "null" targets records only "missing files" for an
      # errored branch, so keep the real reason (and the tool logs) here
      fail_log <- fs::path(archive_dir, "failures", paste0(run, ".log"))
      fs::dir_create(fs::path_dir(fail_log))
      writeLines(
        c(format(Sys.time()), err, "--- bait.log (tail) ---",
          tail(readLines_safe(fs::path(work_dir, "bait.log")), 20)),
        fail_log
      )
      stop(glue::glue("Failed to stream {run} after {max_tries} tries: {err}"))
    }
    Sys.sleep(30 * 2^tries)
  }
  seconds <- as.numeric(difftime(Sys.time(), start, units = "secs"))

  log <- readLines(fs::path(work_dir, "bait.log"))
  stats <- tibble::tibble(
    run = run,
    # bbduk counts reads, two per spot
    spots_read = parse_bbduk_reads(log, "Input:") / 2,
    reads_baited = parse_bbduk_reads(log, "Contaminants:"),
    max_spots = max_spots,
    baits_md5 = baits_md5,
    seconds = round(seconds),
    date = as.character(Sys.Date())
  )
  readr::write_tsv(stats, fs::path(work_dir, "stats.tsv"))
  fs::dir_create(fs::path_dir(run_dir))
  if (fs::dir_exists(run_dir)) fs::dir_delete(run_dir)
  # Copy then rename within the archive, so the move is atomic even when the
  # archive is on another file system (the NAS)
  tmp_dir <- fs::path(fs::path_dir(run_dir), paste0(run, ".tmp"))
  if (fs::dir_exists(tmp_dir)) fs::dir_delete(tmp_dir)
  fs::dir_copy(work_dir, tmp_dir)
  fs::file_move(tmp_dir, run_dir)
  fail_log <- fs::path(archive_dir, "failures", paste0(run, ".log"))
  if (fs::file_exists(fail_log)) fs::file_delete(fail_log)
  stats
}

#' readLines() that returns character(0) for a missing file
readLines_safe <- function(path) {
  if (fs::file_exists(path)) readLines(path, warn = FALSE) else character(0)
}

#' Trim and assemble one run's baited reads with SPAdes
#'
#' Steps (all local; nothing is downloaded):
#' 1. bbduk adapter, poly-G and quality trimming. SRA reads are often
#'    untrimmed and baiting keeps adapter read-through, which wrecks
#'    assembly (fernphy/ftol#44).
#' 2. SPAdes (`--careful`), which beat GetOrganelle and SORTER2 HaplOMiner
#'    on baited reads in the #44 prototype.
#' 3. Keep scaffolds >= `min_len` bp, named `<run>_c<i>`, in
#'    `<archive_dir>/runs/<run>/contigs.fa`.
#'
#' Runs with fewer than `min_reads` baited reads are skipped. An assembly
#' failure is recorded in `status`, not raised, since rerunning would fail
#' the same way.
#'
#' `baited` is NULL when that run's sra_baited branch errored (error =
#' "null" in _targets_sra.R); NULL is passed through so the run is just
#' left out of this export and retried on the next tar_make().
#'
#' @param baited One-row tibble from bait_one_run(), or NULL
#' @param archive_dir Permanent per-run storage
#' @param scratch_dir Local scratch space
#' @param tools_bin Directory with the SRA tools
#' @param threads Threads for bbduk and SPAdes
#' @param min_reads Minimum baited reads to attempt an assembly
#' @param min_len Minimum contig length kept
#' @param timeout_secs Time limit for SPAdes
#' @return One-row tibble describing the assembly, or NULL
assemble_one_run <- function(baited, archive_dir, scratch_dir,
                             tools_bin = "/env/sra/bin", threads = 6,
                             min_reads = 2000, min_len = 200,
                             timeout_secs = 7200) {
  if (is.null(baited) || nrow(baited) == 0) return(NULL)
  run <- baited$run
  run_dir <- fs::path(archive_dir, "runs", run)
  contigs_path <- fs::path(run_dir, "contigs.fa")
  out <- tibble::tibble(
    run = run, status = NA_character_, reads_trimmed = NA_real_,
    n_contigs = 0L, contig_bp = 0, contigs_path = NA_character_
  )
  if (is.na(baited$reads_baited) || baited$reads_baited < min_reads) {
    out$status <- "too_few_reads"
    return(out)
  }

  work_dir <- fs::path(scratch_dir, paste0(run, ".assemble"))
  if (fs::dir_exists(work_dir)) fs::dir_delete(work_dir)
  fs::dir_create(work_dir)
  on.exit(fs::dir_delete(work_dir), add = TRUE)
  env <- sra_tools_env(tools_bin)

  # 1. Trim
  adapters <- Sys.glob(
    fs::path(tools_bin, "..", "opt", "bbmap-*", "resources", "adapters.fa")
  )[1]
  assertthat::assert_that(
    !is.na(adapters), msg = "bbmap adapters.fa not found"
  )
  trim <- processx::run(
    "bbduk.sh",
    c("-Xmx2g",
      paste0("in1=", fs::path(run_dir, "R1.fq.gz")),
      paste0("in2=", fs::path(run_dir, "R2.fq.gz")),
      paste0("out1=", fs::path(work_dir, "R1.fq.gz")),
      paste0("out2=", fs::path(work_dir, "R2.fq.gz")),
      paste0("ref=", adapters),
      "ktrim=r", "k=23", "mink=11", "hdist=1", "tpe", "tbo",
      "trimpolyg=10", "qtrim=rl", "trimq=10", "minlen=40",
      paste0("threads=", threads), "overwrite=t"),
    env = env, error_on_status = FALSE
  )
  if (trim$status != 0) {
    out$status <- "trim_failed"
    return(out)
  }
  out$reads_trimmed <- parse_bbduk_reads(
    strsplit(trim$stderr, "\n")[[1]], "Result:"
  )
  if (is.na(out$reads_trimmed) || out$reads_trimmed < min_reads) {
    out$status <- "too_few_reads"
    return(out)
  }

  # 2. Assemble
  spades_dir <- fs::path(work_dir, "spades")
  spades <- tryCatch(
    processx::run(
      "spades.py",
      c("-1", fs::path(work_dir, "R1.fq.gz"),
        "-2", fs::path(work_dir, "R2.fq.gz"),
        "-k", "21,33,55,77", "--careful",
        "-t", threads, "-m", "32", "-o", spades_dir),
      env = env, error_on_status = FALSE, timeout = timeout_secs
    ),
    error = function(e) list(status = -1, timeout = TRUE)
  )
  scaffolds <- fs::path(spades_dir, "scaffolds.fasta")
  if (spades$status != 0 || !fs::file_exists(scaffolds)) {
    out$status <- if (isTRUE(spades$timeout)) "timeout" else "assembly_failed"
    return(out)
  }

  # 3. Keep long contigs
  contigs <- ape::read.FASTA(scaffolds)
  contigs <- contigs[lengths(contigs) >= min_len]
  if (length(contigs) == 0) {
    out$status <- "no_contigs"
    return(out)
  }
  names(contigs) <- paste0(run, "_c", seq_along(contigs))
  tmp <- paste0(contigs_path, ".tmp")
  ape::write.FASTA(contigs, tmp)
  fs::file_move(tmp, contigs_path)
  out$status <- "ok"
  out$n_contigs <- length(contigs)
  out$contig_bp <- sum(lengths(contigs))
  out$contigs_path <- as.character(contigs_path)
  out
}

#' Export all SRA contigs and their metadata for the main pipeline
#'
#' Writes `sra_plastid_contigs.fasta` (headers `<run>_c<i>`) and
#' `sra_plastid_metadata.csv` (runinfo plus baiting and assembly stats, one
#' row per scanned run) to `out_dir`, each via a temp file and rename.
#'
#' @param assembled Tibble of assemble_one_run() results
#' @param baited Tibble of bait_one_run() results
#' @param runinfo Tibble of selected runinfo
#' @param out_dir Destination directory (data_raw/sra)
#' @return Paths to the two files
export_sra_contigs <- function(assembled, baited, runinfo, out_dir) {
  fs::dir_create(out_dir)
  ok <- filter(assembled, status == "ok")
  contigs <- do.call(c, map(ok$contigs_path, ape::read.FASTA))
  fasta_path <- fs::path(out_dir, "sra_plastid_contigs.fasta")
  meta_path <- fs::path(out_dir, "sra_plastid_metadata.csv")

  meta <- runinfo %>%
    select(
      Run, ReleaseDate, LibraryStrategy, LibraryName, spots, bases,
      Experiment, SRAStudy, BioProject, BioSample, TaxID, ScientificName,
      SampleName, CenterName
    ) %>%
    inner_join(
      select(baited, run, spots_read, reads_baited, baits_md5),
      by = c("Run" = "run")
    ) %>%
    left_join(
      select(assembled, run, status, reads_trimmed, n_contigs, contig_bp),
      by = c("Run" = "run")
    )

  tmp_fa <- paste0(fasta_path, ".tmp")
  tmp_csv <- paste0(meta_path, ".tmp")
  ape::write.FASTA(contigs, tmp_fa)
  readr::write_csv(meta, tmp_csv)
  fs::file_move(tmp_fa, fasta_path)
  fs::file_move(tmp_csv, meta_path)
  c(fasta_path, meta_path)
}

#' Email a summary of an SRA scan that produced new results
#'
#' @param assembled Tibble of assemble_one_run() results
#' @param depends Dummy argument to force a {targets} dependency edge; unused
#' @return Invisible NULL
send_sra_done_email <- function(assembled, depends = NULL) {
  counts <- dplyr::count(assembled, status)
  rows <- paste0(
    "<li>", counts$status, ": ", counts$n, "</li>", collapse = ""
  )
  send_gb_email(
    subject = "FTOL SRA scan updated",
    body_html = glue::glue(
      "The FTOL SRA plastid scan finished on {Sys.time()} and updated ",
      "data_raw/sra/. Runs by assembly status:<ul>{rows}</ul>"
    )
  )
}
