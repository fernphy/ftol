# Support values are edge properties: rerooting must keep each value on the
# same bipartition (ape::root() without edgelabel = TRUE moves them)
test_that("nuc_root_tree keeps support values on their bipartitions", {
  tmp <- tempfile(fileext = ".tre")
  out <- tempfile(fileext = ".tre")
  # Unrooted, drawn with an ingroup tip as the base; outgroup = O1, O2
  writeLines("(A,(B,((C,D)0.7,(E,(O1,O2)0.9)0.5)0.8),F);", tmp)
  nuc_root_tree(tmp, c("O1", "O2"), out)
  tr <- ape::read.tree(out)
  support_of <- function(tips) {
    node <- ape::getMRCA(tr, tips)
    tr$node.label[node - ape::Ntip(tr)]
  }
  # Bipartition {C,D} | rest
  expect_equal(support_of(c("C", "D")), "0.7")
  # {A,B,C,D,F} | {E,O1,O2}: in the rooted tree, the ingroup minus E
  expect_equal(support_of(c("A", "B", "C", "D", "F")), "0.5")
  # {A,B,F} | {C,D,E,O1,O2}
  expect_equal(support_of(c("A", "B", "F")), "0.8")
  # {O1,O2} | rest is the root edge: its value goes on the ingroup
  expect_equal(support_of(c("A", "B", "C", "D", "E", "F")), "0.9")
  # Ingroup and outgroup each form a clade
  expect_true(ape::is.monophyletic(tr, c("O1", "O2")))
})
