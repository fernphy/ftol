# Tests for the nuclear capture-run selection and the BioProject screen:
# nuc_select_capture_runs(), nuc_trial_runs(), nuc_screen_bioprojects().
# Run by the nuc_unit_tests target in _targets_nuc.R.

ri <- function(run, biosample, taxid, bioproject, bases, release = "2024-01-01",
               strategy = "Targeted-Capture", layout = "PAIRED") {
  tibble::tibble(
    Run = run, BioSample = biosample, TaxID = taxid, BioProject = bioproject,
    bases = bases, spots = bases / 300, ReleaseDate = release,
    LibraryStrategy = strategy, LibraryLayout = layout, Platform = "ILLUMINA"
  )
}

# .env$: the empty tibble has columns with the same names as the arguments
stats <- function(run, n_loci, status = "ok") {
  dplyr::mutate(
    nuc_empty_capture_stats()[NA_integer_, ],
    run = .env$run, status = .env$status, n_loci = as.integer(.env$n_loci)
  )
}

test_that("one run per BioSample, the one with the most bases", {
  x <- dplyr::bind_rows(
    ri("R1", "S1", 1L, "P1", 1e8),
    ri("R2", "S1", 1L, "P1", 3e8),
    ri("R3", "S2", 2L, "P1", 1e8)
  )
  expect_equal(nuc_select_capture_runs(x)$Run, c("R2", "R3"))
})

test_that("at most max_biosamples per taxon, earliest release first", {
  x <- dplyr::bind_rows(
    ri("R1", "S1", 1L, "P1", 1e8, "2020-01-01"),
    ri("R2", "S2", 1L, "P1", 9e8, "2025-01-01"),
    ri("R3", "S3", 1L, "P1", 1e8, "2021-01-01")
  )
  expect_equal(nuc_select_capture_runs(x, max_biosamples = 2)$Run,
               c("R1", "R3"))
})

test_that("non-capture, single-end and excluded runs are dropped", {
  x <- dplyr::bind_rows(
    ri("R1", "S1", 1L, "P1", 1e8),
    ri("R2", "S2", 2L, "P1", 1e8, strategy = "WGS"),
    ri("R3", "S3", 3L, "P1", 1e8, layout = "SINGLE"),
    ri("R4", "S4", 4L, "P1", 1e8)
  )
  expect_equal(nuc_select_capture_runs(x, exclude = "R4")$Run, "R1")
})

decisions <- tibble::tibble(
  bioproject = c("PA", "PR", "PU"),
  decision = c("accept", "reject", NA),
  note = ""
)

test_that("trial runs: only undecided BioProjects, largest runs", {
  x <- dplyr::bind_rows(
    ri("A1", "a1", 1L, "PA", 9e8),
    ri("R1", "r1", 2L, "PR", 9e8),
    ri("U1", "u1", 3L, "PU", 1e8),
    ri("U2", "u2", 4L, "PU", 5e8),
    ri("U3", "u3", 5L, "PU", 3e8),
    ri("N1", "n1", 6L, "PN", 2e8)
  )
  expect_equal(nuc_trial_runs(x, decisions, n_trial = 2),
               c("N1", "U2", "U3"))
})

test_that("screen: curated wins, median threshold, failed trials pending", {
  x <- dplyr::bind_rows(
    ri("A1", "a1", 1L, "PA", 1e8),
    ri("R1", "r1", 2L, "PR", 1e8),
    ri("U1", "u1", 3L, "PU", 1e8),
    ri("U2", "u2", 4L, "PU", 1e8),
    ri("N1", "n1", 5L, "PN", 1e8),
    ri("F1", "f1", 6L, "PF", 1e8)
  )
  trials <- dplyr::bind_rows(
    stats("R1", 400),   # curated reject stays rejected
    stats("U1", 350),
    stats("U2", 150),   # median 250 >= 200: accept
    stats("N1", 12)     # reject
  )                     # PF: no trial result: pending
  s <- nuc_screen_bioprojects(x, decisions, trials, min_loci = 200)
  got <- setNames(s$decision, s$bioproject)
  expect_equal(
    got[c("PA", "PR", "PU", "PN", "PF")],
    c(PA = "accept", PR = "reject", PU = "accept", PN = "reject",
      PF = "pending")
  )
  expect_equal(s$source[s$bioproject == "PR"], "curated")
  expect_equal(s$source[s$bioproject == "PU"], "screen")
})
