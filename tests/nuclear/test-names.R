# Name review rules for taxastand results of SRA taxids (nuc_resolve_names())
resolved <- tibble::tribble(
  ~taxid, ~query, ~match_type, ~matched_name, ~resolved_name,
  # author-only fuzzy difference: usable
  "1", "Dryopteris cristata (L.) A. Grey", "fuzzy",
  "Dryopteris cristata (L.) A.Gray", "Dryopteris cristata (L.) A.Gray",
  # fuzzy match to another species: review
  "2", "Lophosoria christii", "fuzzy_canonical",
  "Lophosoria caesia Fée", "Lophosoria quadripinnata (J.F.Gmel.) C.Chr.",
  # no match: review
  "3", "Lophosoria revoluta", "no_match", NA, NA,
  # one query, two resolved names: review
  "4", "Foo bar L.", "exact", "Foo bar L.", "Foo bar L.",
  "4", "Foo bar L.", "exact", "Foo bar L.", "Foo baz Sw.",
  # plain exact match: usable
  "5", "Abacopteris nitida (Holttum) Y.H.Chang", "canonical",
  "Abacopteris nitida (Holttum) S.E.Fawc. & A.R.Sm. ex Kovalchuk",
  "Abacopteris nitida (Holttum) S.E.Fawc. & A.R.Sm. ex Kovalchuk"
)

test_that("nuc_names_to_review flags fuzzy, ambiguous and unmatched names", {
  rev <- nuc_names_to_review(resolved)
  expect_setequal(unique(rev$taxid), c("2", "3", "4"))
  expect_equal(
    unique(rev$problem[rev$taxid == "2"]), "fuzzy match to a different name"
  )
  expect_equal(unique(rev$problem[rev$taxid == "3"]), "no match in PPG")
  expect_equal(
    unique(rev$problem[rev$taxid == "4"]),
    "resolves to more than one PPG name"
  )
})

test_that("nuc_names_map prefers the reviewed FTOL map, then taxastand", {
  main_map <- tibble::tibble(taxid = "5", species = "Abacopteris_reviewed")
  map <- nuc_names_map(resolved, main_map)
  expect_setequal(map$taxid, c("1", "5"))
  expect_equal(map$species[map$taxid == "5"], "Abacopteris_reviewed")
  expect_equal(map$name_source[map$taxid == "5"], "ftol_map")
  expect_equal(map$species[map$taxid == "1"], "Dryopteris_cristata")
  expect_equal(map$name_source[map$taxid == "1"], "taxastand")
})
