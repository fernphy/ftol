# Tests for the plastome CDS QC: qc_plastome_cds(), drop_paralog_shadows()
# and find_reciprocal_paralogs(). Run by the unit_tests target.

# Random in-frame DNA of n codons
rand_cds <- function(n, seed) {
  set.seed(seed)
  paste(sample(c("A", "C", "G", "T"), 3 * n, replace = TRUE), collapse = "")
}

hit <- function(accession, target, cds, score, identity, n_fs = 0L,
                n_stop = 0L) {
  tibble::tibble(
    accession = accession, target = target, cds = cds, score = score,
    identity = identity, q_cov = 1, n_fs = n_fs, n_stop = n_stop
  )
}

psab <- rand_cds(100, 1)  # a psaB gene
psaa <- rand_cds(100, 2)  # a psaA gene
psaa_gb <- rand_cds(100, 3)
psab_gb <- rand_cds(100, 4)
rbcl_1 <- rand_cds(100, 5)
rbcl_2 <- rand_cds(100, 6)
psbc <- rand_cds(100, 7)
psbd_part <- substr(psbc, 151, 300)  # psbD fragment lying inside psbC

kept_cds <- function(res, acc, gene) {
  g <- dplyr::filter(res$genes, accession == acc, target == gene)
  if (nrow(g) == 0) return(NA_character_)
  toupper(paste(as.character(g$seq[[1]])[[1]], collapse = ""))
}

test_that("a paralog shadow on the same contig is dropped", {
  hits <- dplyr::bind_rows(
    hit("GB1", "psaB", psab, 1000, 0.99),
    hit("GB1", "psaA", psab, 400, 0.48)  # psaA protein on the psaB gene
  )
  res <- qc_plastome_cds(hits)
  expect_equal(kept_cds(res, "GB1", "psaB"), psab)
  expect_true(is.na(kept_cds(res, "GB1", "psaA")))
  qa <- dplyr::filter(res$qc, target == "psaA")
  expect_equal(qa$keep_reason, "paralog shadow")
  expect_equal(qa$shadow_of, "psaB")
})

test_that("genuinely overlapping genes (psbD/psbC) are both kept", {
  # psbD scores lower but has the higher identity: not a shadow
  hits <- dplyr::bind_rows(
    hit("GB2", "psbC", psbc, 900, 0.93),
    hit("GB2", "psbD", psbd_part, 300, 1)
  )
  res <- qc_plastome_cds(hits)
  expect_equal(kept_cds(res, "GB2", "psbC"), psbc)
  expect_equal(kept_cds(res, "GB2", "psbD"), psbd_part)
})

test_that("a shadow doesn't hide the real gene on another SRA contig", {
  hits <- dplyr::bind_rows(
    hit("SRR1_c1", "psaB", psab, 1000, 0.99),
    hit("SRR1_c1", "psaA", psab, 400, 0.48),
    hit("SRR1_c2", "psaA", psaa, 300, 0.99)
  )
  res <- qc_plastome_cds(hits)
  expect_equal(kept_cds(res, "SRR1", "psaA"), psaa)
  expect_equal(
    dplyr::filter(res$qc, accession == "SRR1", target == "psaA")$contig,
    "SRR1_c2"
  )
})

test_that("a failing best hit doesn't hide a passing one", {
  hits <- dplyr::bind_rows(
    hit("SRR2_c1", "rbcL", rbcl_1, 900, 0.99, n_fs = 1L),
    hit("SRR2_c2", "rbcL", rbcl_2, 500, 0.98)
  )
  res <- qc_plastome_cds(hits)
  expect_equal(kept_cds(res, "SRR2", "rbcL"), rbcl_2)
})

test_that("a gene with only failing hits is absent, with its reason", {
  hits <- dplyr::bind_rows(
    hit("SRR3_c1", "rbcL", rbcl_1, 900, 0.99, n_fs = 1L),
    hit("GB3", "rbcL", rbcl_2, 900, 0.99)
  )
  res <- qc_plastome_cds(hits)
  expect_true(is.na(kept_cds(res, "SRR3", "rbcL")))
  expect_equal(
    dplyr::filter(res$qc, accession == "SRR3")$keep_reason, "frameshift"
  )
})

test_that("a plastome with distinct psaA and psaB keeps both", {
  hits <- dplyr::bind_rows(
    hit("GB4", "psaA", psaa_gb, 1000, 0.99),
    hit("GB4", "psaB", psab_gb, 990, 0.99)
  )
  res <- qc_plastome_cds(hits)
  expect_equal(kept_cds(res, "GB4", "psaA"), psaa_gb)
  expect_equal(kept_cds(res, "GB4", "psaB"), psab_gb)
  expect_true(all(is.na(res$qc$shadow_of)))
})

test_that("CDS shorter than k are never called shadows", {
  short <- "ATGGCTAAACGTTTAGCA"  # 18 nt
  hits <- dplyr::bind_rows(
    hit("GB5", "psbB", short, 100, 0.99),
    hit("GB5", "psbT", short, 50, 0.5)
  )
  expect_true(all(is.na(drop_paralog_shadows(hits)$shadow_of)))
})

test_that("genes has one row per accession and gene", {
  hits <- dplyr::bind_rows(
    hit("SRR4_c1", "rbcL", rbcl_1, 900, 0.99),
    hit("SRR4_c2", "rbcL", rbcl_2, 800, 0.99),
    hit("SRR4_c3", "rbcL", rbcl_2, 800, 0.99)
  )
  res <- qc_plastome_cds(hits)
  expect_equal(nrow(dplyr::filter(res$genes, accession == "SRR4")), 1)
  expect_equal(kept_cds(res, "SRR4", "rbcL"), rbcl_1)
})

# Reciprocal test on real CDS (needs miniprot and the reference proteins)
ref_proteins <- normalizePath(
  file.path(
    "..", "..", "_targets", "user", "data_raw", "ref_proteins",
    "plastid_ref_proteins.faa"
  ),
  mustWork = FALSE
)

test_that("a CDS that another gene's protein fits better is flagged", {
  skip_if_not(file.exists("/env/cs/bin/miniprot"), "miniprot not found")
  skip_if_not(file.exists(ref_proteins), "reference proteins not found")
  fx <- readr::read_csv(
    test_path("fixtures", "reciprocal_cds.csv"), show_col_types = FALSE
  ) %>%
    dplyr::mutate(id = paste(accession, target, sep = "|"))
  res <- find_reciprocal_paralogs(
    dplyr::select(fx, id, target, cds, score, identity), ref_proteins,
    threads = 2
  )
  # psaA fragment that only carried a psaB hit
  expect_equal(unname(res["SRR18496710_c8|psaB"]), "psaA")
  # genuine psaB fragment
  expect_true(is.na(res["SRR18496710_c76|psaB"]))
  # poor ndhF hit, but no other gene fits better
  expect_true(is.na(res["KX258660|ndhF"]))
})
