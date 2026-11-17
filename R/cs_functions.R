# Functions for the C-S investigation (_targets_cs.R): why the plastome
# backbone recovers Cyatheales sister to Salviniales. See
# docs/cs_investigation_plan.md.

#' Choose the exemplar taxa for the C-S investigation
#'
#' Keeps GenBank plastomes only (annotations are needed later; SRA contigs
#' have none): every outgroup, every Cyatheales and Salviniales species, and
#' for all other genera the accession with the most bases.
#'
#' @param loci_selected Tibble; one row per species x accession x locus with
#'   `slen` (non-missing bases), as frozen from plastome_seqs_combined_filtered.
#' @param plastome_meta Tibble; plastome_metadata_renamed (accession,
#'   outgroup).
#' @param ppg_taxonomy Tibble; genus, family, order.
#' @param dense_orders Orders in which every species is kept.
#' @param far_outgroup_genera Genera of the distant outgroups (bryophytes and
#'   algae), flagged so analyses can be run without them.
#'
#' @return Tibble with one row per exemplar taxon.
#'
select_cs_taxa <- function(
  loci_selected,
  plastome_meta,
  ppg_taxonomy,
  dense_orders = c("Cyatheales", "Salviniales"),
  far_outgroup_genera = c(
    "Anthoceros", "Marchantia", "Physcomitrium", "Zygnema"
  )
) {
  acc <- loci_selected %>%
    group_by(species, accession) %>%
    summarise(
      n_loci = n_distinct(target), bases = sum(slen), .groups = "drop"
    ) %>%
    filter(!is_sra_run(accession)) %>%
    mutate(genus = str_remove(species, "_.*")) %>%
    left_join(select(plastome_meta, accession, outgroup), by = "accession") %>%
    left_join(select(ppg_taxonomy, genus, family, order), by = "genus") %>%
    assert(not_na, outgroup)

  bind_rows(
    filter(acc, outgroup),
    filter(acc, !outgroup, order %in% dense_orders),
    filter(acc, !outgroup, !order %in% dense_orders) %>%
      group_by(genus) %>%
      slice_max(bases, n = 1, with_ties = FALSE) %>%
      ungroup()
  ) %>%
    distinct(accession, .keep_all = TRUE) %>%
    mutate(far_outgroup = genus %in% far_outgroup_genera) %>%
    assert(is_uniq, species, accession) %>%
    arrange(outgroup, order, family, species)
}

#' Subset an alignment to taxa, dropping columns with no data left
#'
#' @param aln DNAbin matrix.
#' @param taxa Character vector of row names to keep.
#' @param parts Tibble with locus, start, end for `aln`.
#'
#' @return List with the subset alignment (`aln`) and its parts table
#'   (`parts`).
#'
subset_alignment <- function(aln, taxa, parts) {
  assertthat::assert_that(all(taxa %in% rownames(aln)))
  assertthat::assert_that(max(parts$end) == ncol(aln))
  sub <- aln[taxa, ]
  chars <- as.character(sub)
  is_data <- matrix(!chars %in% c("-", "n", "?"), nrow = nrow(chars))
  has_data <- colSums(is_data) > 0
  # Track which locus each kept column came from
  locus_of_col <- rep(NA_character_, ncol(aln))
  for (i in seq_len(nrow(parts))) {
    locus_of_col[parts$start[i]:parts$end[i]] <- parts$locus[i]
  }
  kept <- locus_of_col[has_data]
  new_parts <- tibble(locus = kept, pos = seq_along(kept)) %>%
    group_by(locus) %>%
    summarise(start = min(pos), end = max(pos), .groups = "drop") %>%
    arrange(start)
  list(aln = sub[, has_data], parts = new_parts)
}

#' Run IQ-TREE for one C-S analysis, creating its working directory
#'
#' Thin wrapper on iqtree() that creates `wd` first (iqtree() checks that it
#' exists) and returns the ML tree and the log.
#'
#' @param wd Working directory for this analysis.
#' @param ... Passed to iqtree().
#'
#' @return List with `tree` (ML tree with support labels) and `log`
#'   (character vector).
#'
run_cs_iqtree <- function(alignment, wd, ...) {
  fs::dir_create(wd, recurse = TRUE)
  tree <- iqtree(alignment = alignment, wd = wd, ...)
  log <- readLines(fs::dir_ls(wd, glob = "*.log")[[1]])
  list(tree = tree, log = log)
}

#' Summarise the C-S node and the backbone in a tree
#'
#' @param tree Phylogeny with UFBoot (or "SH-aLRT/UFBoot") node labels.
#' @param taxa Tibble from select_cs_taxa() (species, order).
#' @param analysis Name of the analysis.
#'
#' @return One-row tibble: which order is sister to Cyatheales and to
#'   Salviniales, support for those clades, and whether Equisetales is
#'   sister to the other ferns.
#'
summarise_cs_tree <- function(tree, taxa, analysis) {
  tips <- tibble(species = tree$tip.label) %>%
    left_join(select(taxa, species, order), by = "species")
  # Root on the most distant outgroup present
  roots <- c(
    "Zygnema_circumcarinatum", "Marchantia_polymorpha",
    "Physcomitrium_patens", "Anthoceros_angustus"
  )
  lyc <- tips$species[tips$order %in% c(
    "Lycopodiales", "Isoetales", "Selaginellales"
  )]
  root_on <- intersect(roots, tree$tip.label)
  tree <- if (length(root_on) > 0) {
    ape::root(tree, root_on[1], resolve.root = TRUE)
  } else {
    ape::root(tree, lyc, resolve.root = TRUE)
  }
  support_of <- function(sp) {
    if (!ape::is.monophyletic(tree, sp)) return(NA_character_)
    tree$node.label[ape::getMRCA(tree, sp) - ape::Ntip(tree)]
  }
  sister_of <- function(ord) {
    sp <- tips$species[tips$order %in% ord]
    node <- ape::getMRCA(tree, sp)
    parent <- tree$edge[tree$edge[, 2] == node, 1]
    sis <- setdiff(tree$edge[tree$edge[, 1] == parent, 2], node)
    sis_tips <- unlist(lapply(sis, function(s) {
      if (s <= ape::Ntip(tree)) tree$tip.label[s]
      else ape::extract.clade(tree, s)$tip.label
    }))
    paste(sort(unique(tips$order[tips$species %in% sis_tips])), collapse = "+")
  }
  sp_of <- function(ords) tips$species[tips$order %in% ords]
  ferns <- c(
    "Psilotales", "Ophioglossales", "Marattiales", "Osmundales",
    "Hymenophyllales", "Gleicheniales", "Matoniales", "Schizaeales",
    "Salviniales", "Cyatheales", "Polypodiales"
  )
  tibble(
    analysis = analysis,
    n_tips = ape::Ntip(tree),
    sister_cyatheales = sister_of("Cyatheales"),
    sister_salviniales = sister_of("Salviniales"),
    supp_c_s = support_of(sp_of(c("Cyatheales", "Salviniales"))),
    supp_c_p = support_of(sp_of(c("Cyatheales", "Polypodiales"))),
    supp_c_s_p = support_of(
      sp_of(c("Cyatheales", "Salviniales", "Polypodiales"))
    ),
    supp_ferns_minus_equisetales = support_of(sp_of(ferns))
  )
}
