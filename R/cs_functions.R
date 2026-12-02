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

# Step 3: annotation-based loci ----

#' Read a file of concatenated GenBank flat-file records
#'
#' @param path Path to a (possibly gzipped) GenBank flat file.
#'
#' @return Character vector, one element per record.
#'
read_genbank_flat <- function(path) {
  txt <- paste(readLines(path), collapse = "\n")
  recs <- strsplit(txt, "\n//\n?")[[1]]
  recs <- recs[grepl("^\\s*LOCUS", recs)]
  sub("^\\s+", "", recs)
}

#' Extract the sequence a GenBank location string refers to
#'
#' Handles complement(), join(), order(), ranges with partial markers (<, >)
#' and single bases. Returns NA for locations that refer to other records.
#'
#' @param loc Location string, e.g. "complement(join(9..776,1650..2375))".
#' @param seq Full record sequence (Biostrings::DNAString).
#'
#' @return Biostrings::DNAString or NA.
#'
gb_location_seq <- function(loc, seq) {
  loc <- gsub("\\s", "", loc)
  if (grepl(":", loc)) return(NA)
  split_top <- function(x) {
    # split on commas that are not inside parentheses
    depth <- 0
    parts <- character()
    cur <- ""
    for (ch in strsplit(x, "")[[1]]) {
      if (ch == "(") depth <- depth + 1
      if (ch == ")") depth <- depth - 1
      if (ch == "," && depth == 0) {
        parts <- c(parts, cur)
        cur <- ""
      } else {
        cur <- paste0(cur, ch)
      }
    }
    c(parts, cur)
  }
  inner <- function(x) sub("^[a-z]+\\((.*)\\)$", "\\1", x)
  if (startsWith(loc, "complement(")) {
    s <- gb_location_seq(inner(loc), seq)
    if (!inherits(s, "DNAString")) return(NA)
    return(Biostrings::reverseComplement(s))
  }
  if (startsWith(loc, "join(") || startsWith(loc, "order(")) {
    parts <- lapply(split_top(inner(loc)), gb_location_seq, seq = seq)
    if (any(!vapply(parts, inherits, logical(1), "DNAString"))) return(NA)
    return(do.call(c, parts))
  }
  pos <- as.integer(strsplit(gsub("[<>]", "", loc), "\\.\\.|\\^")[[1]])
  if (anyNA(pos) || max(pos) > length(seq)) return(NA)
  if (length(pos) == 1) pos <- c(pos, pos)
  Biostrings::subseq(seq, pos[1], pos[2])
}

#' Parse the CDS features of one GenBank record
#'
#' @param rec One GenBank flat-file record (character).
#'
#' @return Tibble with one row per CDS: accession, gene (as annotated),
#'   product, location, pseudo, codon_start, transl_except, exception,
#'   translation (annotated protein) and seq (DNA, character).
#'
parse_gb_cds <- function(rec) {
  lines <- strsplit(rec, "\n")[[1]]
  acc <- sub("^LOCUS +(\\S+).*", "\\1", lines[1])
  f_start <- grep("^FEATURES", lines)
  o_start <- grep("^ORIGIN", lines)
  if (length(f_start) != 1 || length(o_start) != 1) {
    stop("Record ", acc, " lacks a FEATURES or ORIGIN section")
  }
  seq <- toupper(gsub("[^A-Za-z]", "", paste(
    lines[(o_start + 1):length(lines)], collapse = ""
  )))
  seq <- Biostrings::DNAString(gsub("[^ACGTRYKMSWBDHVN]", "N", seq))
  feat <- lines[(f_start + 1):(o_start - 1)]
  # Features start with a key in columns 6-20; qualifiers and continuations
  # start in column 22
  is_key <- grepl("^     \\S", feat)
  feat_id <- cumsum(is_key)
  blocks <- split(feat, feat_id)
  keys <- vapply(blocks, function(b) sub("^ +(\\S+).*", "\\1", b[1]), "")
  blocks <- blocks[keys == "CDS"]
  purrr::map_dfr(blocks, function(b) {
    body <- sub("^ {21}", "", b[-1])
    in_quals <- cumsum(grepl("^/", body)) > 0
    loc_lines <- c(sub("^ +\\S+ +", "", b[1]), body[!in_quals])
    quals <- body[in_quals]
    q_id <- cumsum(grepl("^/", quals))
    q <- vapply(split(quals, q_id), function(x) {
      # translations wrap without spaces; other qualifiers wrap with spaces
      if (startsWith(x[1], "/translation")) paste(x, collapse = "")
      else paste(x, collapse = " ")
    }, "")
    q_name <- sub("^/([^=]+).*", "\\1", q)
    q_val <- ifelse(
      grepl("=", q), gsub('^"|"$', "", sub("^/[^=]+=", "", q)), ""
    )
    get_q <- function(n) {
      v <- q_val[q_name == n]
      if (length(v) == 0) NA_character_ else paste(v, collapse = "; ")
    }
    loc <- paste(loc_lines, collapse = "")
    s <- gb_location_seq(loc, seq)
    tibble(
      accession = acc,
      gene = get_q("gene"),
      product = get_q("product"),
      location = loc,
      pseudo = any(q_name %in% c("pseudo", "pseudogene")),
      codon_start = as.integer(dplyr::coalesce(get_q("codon_start"), "1")),
      transl_except = get_q("transl_except"),
      exception = get_q("exception"),
      translation = get_q("translation"),
      seq = if (inherits(s, "DNAString")) as.character(s) else NA_character_
    )
  })
}

#' Map annotated plastid gene names to FTOL target gene names
#'
#' Case-insensitive, with common synonyms (e.g. pafI = ycf3, ycf9 = psbZ).
#'
#' @param gene Character vector of annotated gene names.
#' @param targets Character vector of target gene names.
#'
#' @return Character vector of target names (NA if no match).
#'
map_cs_gene_names <- function(gene, targets) {
  syn <- c(
    pafi = "ycf3", pafii = "ycf4", ycf9 = "psbZ", lhba = "psbZ",
    ycf10 = "cemA", ycf5 = "ccsA", ycf6 = "petN", ycf7 = "petL",
    ycf8 = "psbT", pbf1 = "psbN", psb30 = "ycf12", frxc = "chlL",
    clpp1 = "clpP"
  )
  g <- tolower(trimws(gene))
  g <- dplyr::coalesce(unname(syn[g]), g)
  targets[match(g, tolower(targets))]
}

#' Extract and check the annotated CDS of target genes
#'
#' Uses the standard plastid genetic code (11). Fern plastomes have RNA
#' editing in both directions, so internal stops and non-ATG starts in the
#' DNA are recorded, not treated as errors.
#'
#' @param records Character vector of GenBank records.
#' @param target_genes Character vector of target gene names.
#'
#' @return Tibble, one row per accession x target gene (first copy if the
#'   gene is annotated more than once), with the DNA sequence and QC
#'   columns.
#'
extract_cs_cds <- function(records, target_genes) {
  code <- Biostrings::getGeneticCode("11")
  cds <- purrr::map_dfr(records, parse_gb_cds) %>%
    mutate(
      target = map_cs_gene_names(gene, target_genes),
      product_key = tolower(stringr::str_squish(product))
    )
  # Some records (e.g. the Azolla/Salvinia plastomes MF177089-MF177095) have
  # CDS with a /product but no /gene. Name those from the product, using the
  # gene most often given that product in the other records.
  product_map <- cds %>%
    filter(!is.na(target), !is.na(product_key)) %>%
    count(product_key, target) %>%
    group_by(product_key) %>%
    slice_max(n, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    select(product_key, target_from_product = target)
  cds <- cds %>%
    left_join(product_map, by = "product_key") %>%
    mutate(
      gene_from = dplyr::case_when(
        !is.na(target) ~ "gene",
        is.na(gene) & !is.na(target_from_product) ~ "product"
      ),
      target = dplyr::coalesce(
        target, dplyr::if_else(is.na(gene), target_from_product, NA_character_)
      )
    ) %>%
    filter(!is.na(target))
  cds %>%
    group_by(accession, target) %>%
    mutate(
      n_copies = n(),
      copies_identical = n_distinct(seq) == 1
    ) %>%
    # prefer a non-pseudo copy with a sequence
    arrange(pseudo, is.na(seq), .by_group = TRUE) %>%
    slice(1) %>%
    ungroup() %>%
    mutate(
      cds = ifelse(
        is.na(seq), NA_character_,
        substring(seq, codon_start)
      ),
      len = nchar(cds),
      frame_ok = len %% 3 == 0,
      start_codon = substr(cds, 1, 3),
      stop_codon = substring(cds, len - 2),
      has_stop = stop_codon %in% c("TAA", "TAG", "TGA"),
      protein = purrr::map_chr(cds, function(x) {
        if (is.na(x) || nchar(x) < 3) return(NA_character_)
        x <- substr(x, 1, nchar(x) - nchar(x) %% 3)
        as.character(suppressWarnings(Biostrings::translate(
          Biostrings::DNAString(x), genetic.code = code,
          if.fuzzy.codon = "X"
        )))
      }),
      internal_stops = stringr::str_count(
        stringr::str_remove(protein, "\\*$"), stringr::fixed("*")
      ),
      # identity of our translation to the annotated protein (same length
      # only; editing-aware annotations differ at edited sites)
      prot_match = purrr::map2_dbl(
        stringr::str_remove(protein, "\\*$"), translation,
        function(a, b) {
          if (is.na(a) || is.na(b) || nchar(a) != nchar(b)) return(NA_real_)
          mean(strsplit(a, "")[[1]] == strsplit(b, "")[[1]])
        }
      )
    ) %>%
    group_by(target) %>%
    mutate(len_rel = len / median(len, na.rm = TRUE)) %>%
    ungroup() %>%
    select(
      accession, target, gene, gene_from, product, location, pseudo, n_copies,
      copies_identical, codon_start, len, len_rel, frame_ok, start_codon,
      has_stop, internal_stops, prot_match, transl_except, exception, cds
    )
}

#' Compare annotated CDS with the superCRUNCH loci of the same accessions
#'
#' @param cs_cds Output of extract_cs_cds().
#' @param loci_selected Frozen superCRUNCH loci (species, accession, target,
#'   slen).
#' @param cs_taxa Output of select_cs_taxa().
#'
#' @return Tibble, one row per exemplar accession x target gene present in
#'   either source, with both lengths and their ratio.
#'
compare_cs_extraction <- function(cs_cds, loci_selected, cs_taxa) {
  sc <- loci_selected %>%
    filter(accession %in% cs_taxa$accession) %>%
    select(accession, target, supercrunch_len = slen)
  an <- cs_cds %>%
    filter(!pseudo) %>%
    select(accession, target, cds_len = len)
  full_join(an, sc, by = c("accession", "target")) %>%
    left_join(select(cs_taxa, accession, species, order), by = "accession") %>%
    mutate(
      source = case_when(
        is.na(cds_len) ~ "superCRUNCH only",
        is.na(supercrunch_len) ~ "annotation only",
        TRUE ~ "both"
      ),
      len_ratio = supercrunch_len / cds_len
    )
}

#' Annotation status of GenBank records
#'
#' @param records Character vector of GenBank records.
#'
#' @return Tibble: accession, unverified (KEYWORDS has UNVERIFIED) and n_cds
#'   (number of CDS features).
#'
gb_annotation_status <- function(records) {
  tibble(
    accession = sub("^LOCUS +(\\S+).*", "\\1", sub("\n.*", "", records)),
    unverified = grepl("\nKEYWORDS[^\n]*UNVERIFIED", records),
    n_cds = stringr::str_count(records, "\n {5}CDS {13}")
  )
}

#' Fetch GenBank records from the local restez database and save them
#'
#' @param accessions Character vector of accessions.
#' @param restez_path Path containing the restez database.
#' @param out_file Path of the gzipped flat file to write.
#'
#' @return `out_file`.
#'
fetch_genbank_records <- function(accessions, restez_path, out_file) {
  restez::restez_path_set(restez_path)
  recs <- restez::gb_record_get(accessions)
  ids <- sub("^LOCUS +(\\S+).*", "\\1", sub("\n.*", "", recs))
  missing <- setdiff(accessions, ids)
  assertthat::assert_that(
    length(missing) == 0,
    msg = paste("Not in the restez database:", paste(missing, collapse = " "))
  )
  con <- gzfile(out_file, "w")
  on.exit(close(con))
  writeLines(recs, con, sep = "\n")
  out_file
}

# Step 4: codon-aware alignment ----

#' Choose the annotated CDS to align
#'
#' Keeps one CDS per species x gene. Drops pseudogenes, CDS that are not a
#' whole number of codons, and CDS less than half or more than 1.5 times the
#' median length of that gene (likely mis-annotations). RNA editing means
#' internal stops are kept.
#'
#' @param cs_cds Output of extract_cs_cds().
#' @param cs_taxa Output of select_cs_taxa().
#'
#' @return Tibble with columns species, accession, target, cds and
#'   keep_reason ("ok" or why the CDS was dropped).
#'
select_codon_cds <- function(cs_cds, cs_taxa) {
  cs_cds %>%
    inner_join(select(cs_taxa, accession, species), by = "accession") %>%
    mutate(
      cds = toupper(cds),
      keep_reason = dplyr::case_when(
        pseudo ~ "pseudogene",
        is.na(cds) ~ "no sequence",
        !frame_ok ~ "not in frame",
        len_rel < 0.5 ~ "too short",
        len_rel > 1.5 ~ "too long",
        TRUE ~ "ok"
      )
    ) %>%
    select(species, accession, target, cds, len, len_rel, keep_reason)
}

#' Codon-aware alignment of one gene
#'
#' Translates each CDS (code 11; stops, including edited internal ones, as
#' X), aligns the amino acids with MAFFT L-INS-i and threads the codons back
#' onto the amino-acid alignment (pal2nal-style). Columns of the amino-acid
#' alignment with sequence in fewer than `min_occupancy` of the sequences
#' are dropped, with their codons, so the codon frame is kept.
#'
#' @param seqs Named character vector of in-frame CDS (names = species).
#' @param nt Number of MAFFT threads.
#' @param min_occupancy Minimum fraction of sequences with a residue for an
#'   alignment column to be kept.
#'
#' @return List: aa (character matrix) and nt (character matrix, 3 columns
#'   per amino-acid column), rows named by species.
#'
codon_align_gene <- function(seqs, nt = 1, min_occupancy = 0.1) {
  code <- Biostrings::getGeneticCode("11")
  # Drop the terminal stop codon
  last <- substring(seqs, nchar(seqs) - 2)
  has_stop <- last %in% c("TAA", "TAG", "TGA")
  seqs[has_stop] <- substr(seqs[has_stop], 1, nchar(seqs[has_stop]) - 3)
  aa <- as.character(suppressWarnings(Biostrings::translate(
    Biostrings::DNAStringSet(seqs), genetic.code = code,
    if.fuzzy.codon = "X"
  )))
  aa <- chartr("*", "X", aa)
  in_f <- tempfile(fileext = ".fa")
  out_f <- tempfile(fileext = ".fa")
  on.exit(unlink(c(in_f, out_f)))
  Biostrings::writeXStringSet(Biostrings::AAStringSet(aa), in_f)
  status <- system2(
    "mafft",
    c("--localpair", "--maxiterate", "1000", "--amino", "--quiet",
      "--thread", nt, in_f),
    stdout = out_f
  )
  assertthat::assert_that(status == 0, msg = "MAFFT failed")
  aln <- Biostrings::readAAStringSet(out_f)
  aa_mat <- do.call(rbind, strsplit(as.character(aln), ""))
  rownames(aa_mat) <- names(aln)
  assertthat::assert_that(setequal(rownames(aa_mat), names(seqs)))

  nt_mat <- matrix(
    "-", nrow(aa_mat), 3 * ncol(aa_mat),
    dimnames = list(rownames(aa_mat), NULL)
  )
  for (sp in rownames(aa_mat)) {
    s <- seqs[[sp]]
    starts <- seq(1, nchar(s), by = 3)
    codons <- substring(s, starts, starts + 2)
    pos <- which(aa_mat[sp, ] != "-")
    assertthat::assert_that(
      length(pos) == length(codons),
      msg = paste("Codon count does not match the alignment for", sp)
    )
    cod_chars <- do.call(rbind, strsplit(codons, ""))
    nt_mat[sp, as.vector(rbind(3 * pos - 2, 3 * pos - 1, 3 * pos))] <-
      as.vector(t(cod_chars))
  }

  keep <- colMeans(aa_mat != "-") >= min_occupancy
  list(aa = aa_mat[, keep, drop = FALSE], nt = nt_mat[, rep(keep, each = 3),
    drop = FALSE])
}

#' Build the concatenated codon and amino-acid matrices
#'
#' @param codon_cds Output of select_codon_cds().
#' @param nt Number of MAFFT threads.
#' @param min_occupancy Passed to codon_align_gene().
#'
#' @return List: nt (DNAbin matrix), aa (character matrix), nt_parts and
#'   aa_parts (tibbles of locus, start, end) and gene_stats (per gene:
#'   number of sequences, aligned and kept amino-acid columns).
#'
build_codon_matrix <- function(codon_cds, nt = 1, min_occupancy = 0.1) {
  ok <- filter(codon_cds, keep_reason == "ok")
  genes <- sort(unique(ok$target))
  species <- sort(unique(ok$species))
  alns <- purrr::map(genes, function(g) {
    d <- filter(ok, target == g)
    codon_align_gene(
      rlang::set_names(d$cds, d$species), nt = nt,
      min_occupancy = min_occupancy
    )
  }) %>% rlang::set_names(genes)

  # Pad each gene to all species (missing = gap)
  pad <- function(m) {
    out <- matrix("-", length(species), ncol(m),
      dimnames = list(species, NULL))
    out[rownames(m), ] <- m
    out
  }
  aa <- do.call(cbind, purrr::map(alns, ~ pad(.x$aa)))
  nt_chr <- do.call(cbind, purrr::map(alns, ~ pad(.x$nt)))
  parts_of <- function(widths) {
    tibble(locus = genes, end = cumsum(widths)) %>%
      mutate(start = end - widths + 1) %>%
      select(locus, start, end)
  }
  list(
    nt = ape::as.DNAbin(tolower(nt_chr)),
    aa = aa,
    nt_parts = parts_of(purrr::map_int(alns, ~ ncol(.x$nt))),
    aa_parts = parts_of(purrr::map_int(alns, ~ ncol(.x$aa))),
    gene_stats = tibble(
      locus = genes,
      n_seqs = purrr::map_int(alns, ~ nrow(.x$aa)),
      aa_cols = purrr::map_int(alns, ~ ncol(.x$aa))
    )
  )
}

#' Write the Step 4 alignments and partition files
#'
#' @param codon_matrix Output of build_codon_matrix().
#' @param out_dir Directory to write to.
#'
#' @return Paths of the files written.
#'
write_codon_matrix <- function(codon_matrix, out_dir) {
  fs::dir_create(out_dir)
  nt_file <- fs::path(out_dir, "step4_codon_alignment.fasta")
  aa_file <- fs::path(out_dir, "step4_aa_alignment.fasta")
  nt_nex <- fs::path(out_dir, "step4_codon_partitions.nex")
  aa_nex <- fs::path(out_dir, "step4_aa_partitions.nex")
  ape::write.FASTA(codon_matrix$nt, nt_file)
  aa <- codon_matrix$aa
  writeLines(
    paste0(">", rownames(aa), "\n", apply(aa, 1, paste, collapse = "")),
    aa_file
  )
  # Gene x codon position
  p <- codon_matrix$nt_parts
  writeLines(c(
    "#nexus", "begin sets;",
    unlist(purrr::pmap(p, function(locus, start, end) {
      sprintf("  charset %s_%d = %d-%d\\3;", locus, 1:3, start + 0:2, end)
    })),
    "end;"
  ), nt_nex)
  p <- codon_matrix$aa_parts
  writeLines(c(
    "#nexus", "begin sets;",
    sprintf("  charset %s = %d-%d;", p$locus, p$start, p$end),
    "end;"
  ), aa_nex)
  c(nt_file, aa_file, nt_nex, aa_nex)
}

# Step 5: partitioned and LBA-robust models ----

#' Codon position of each column of the codon matrix
#'
#' @param nt_parts Gene table from build_codon_matrix() (locus, start, end).
#'
#' @return Tibble with one row per column: col, locus, pos (1, 2 or 3).
#'
codon_columns <- function(nt_parts) {
  purrr::pmap_dfr(nt_parts, function(locus, start, end) {
    tibble(
      col = start:end, locus = locus, pos = ((start:end) - start) %% 3 + 1
    )
  })
}

#' Columns as an IQ-TREE charset range
#'
#' @param x Increasing column numbers.
#'
#' @return "start-end\\step" if x is evenly spaced (step 1 written as
#'   "start-end"), else the columns separated by spaces.
#'
col_ranges <- function(x) {
  d <- unique(diff(x))
  if (length(x) == 1) return(as.character(x))
  if (length(d) != 1) return(paste(x, collapse = " "))
  if (d == 1) sprintf("%d-%d", x[1], x[length(x)])
  else sprintf("%d-%d\\%d", x[1], x[length(x)], d)
}

#' Write a nexus partition file
#'
#' @param charsets Named character vector: name = IQ-TREE charset
#'   definition (e.g. "aln.fasta: 1-30").
#' @param path File to write.
#'
#' @return path
#'
write_charsets <- function(charsets, path) {
  writeLines(c(
    "#nexus", "begin sets;",
    sprintf("  charset %s = %s;", names(charsets), charsets),
    "end;"
  ), path)
  path
}

#' Write a matrix of characters as FASTA
#'
#' @param m Character matrix, rownames are tip names.
#' @param path File to write.
#'
#' @return path
#'
write_chr_fasta <- function(m, path) {
  writeLines(
    paste0(">", rownames(m), "\n", apply(m, 1, paste, collapse = "")),
    path
  )
  path
}

#' Write the input files of the Step 5 runs
#'
#' Each run gets a directory with its alignment(s) and partition file, so
#' that IQ-TREE can be run on files (the iqtree() wrapper takes only one
#' DNAbin alignment).
#'
#' - a: all positions, gene x codon position partitions
#' - b: positions 1+2 only, gene x codon position partitions
#' - c: positions 1+2 as nucleotides (gene x position), 3rd positions
#'   RY-coded as binary (R = 0, Y = 1), one partition
#' - d, e: amino acids (unpartitioned for d, by gene for e)
#'
#' @param codon_matrix Output of build_codon_matrix().
#' @param out_dir Directory to write to (one subdirectory per run).
#'
#' @return Paths of the files written.
#'
write_step5_inputs <- function(codon_matrix, out_dir) {
  nt <- codon_matrix$nt
  class(nt) <- "DNAbin"
  nt <- as.character(nt)
  nt[] <- toupper(nt)
  cols <- codon_columns(codon_matrix$nt_parts)
  stopifnot(nrow(cols) == ncol(nt))
  dirs <- fs::path(out_dir, c("a", "b", "c", "d", "e"))
  fs::dir_create(dirs)
  # Charsets of gene x position in an alignment made of columns `keep`
  gene_pos_sets <- function(keep, file) {
    sub <- cols[keep, ] %>% mutate(new_col = row_number())
    sets <- sub %>%
      group_by(locus, pos) %>%
      summarise(def = col_ranges(new_col), .groups = "drop") %>%
      arrange(match(locus, codon_matrix$nt_parts$locus), pos)
    purrr::set_names(
      paste0(file, ": ", sets$def), paste0(sets$locus, "_", sets$pos)
    )
  }
  out <- character()
  # a
  f <- write_chr_fasta(nt, fs::path(dirs[1], "nt.fasta"))
  out <- c(out, f, write_charsets(
    gene_pos_sets(seq_len(ncol(nt)), "nt.fasta"),
    fs::path(dirs[1], "partitions.nex")
  ))
  # b and c share the 1+2 alignment
  keep12 <- cols$pos != 3
  for (d in dirs[2:3]) {
    out <- c(out, write_chr_fasta(nt[, keep12], fs::path(d, "nt12.fasta")))
  }
  out <- c(out, write_charsets(
    gene_pos_sets(which(keep12), "nt12.fasta"),
    fs::path(dirs[2], "partitions.nex")
  ))
  # c: 3rd positions RY-coded
  third <- nt[, cols$pos == 3]
  ry <- matrix("-", nrow(third), ncol(third), dimnames = dimnames(third))
  ry[third %in% c("A", "G", "R")] <- "0"
  ry[third %in% c("C", "T", "Y")] <- "1"
  # Drop columns with no variation or only gaps after recoding
  informative <- apply(ry, 2, function(x) length(unique(x[x != "-"])) > 1)
  ry <- ry[, informative]
  out <- c(out, write_chr_fasta(ry, fs::path(dirs[3], "ry3.fasta")))
  out <- c(out, write_charsets(
    c(gene_pos_sets(which(keep12), "nt12.fasta"),
      ry3 = "ry3.fasta: *"),
    fs::path(dirs[3], "partitions.nex")
  ))
  # d and e
  aa <- codon_matrix$aa
  for (d in dirs[4:5]) {
    out <- c(out, write_chr_fasta(aa, fs::path(d, "aa.fasta")))
  }
  p <- codon_matrix$aa_parts
  out <- c(out, write_charsets(
    purrr::set_names(sprintf("aa.fasta: %d-%d", p$start, p$end), p$locus),
    fs::path(dirs[5], "partitions.nex")
  ))
  unname(out)
}

#' Run IQ-TREE on input files
#'
#' @param wd Directory with the input files; IQ-TREE runs there.
#' @param args Character vector of IQ-TREE arguments (without -pre, -nt).
#' @param prefix Output prefix.
#' @param nt Number of threads.
#' @param inputs Paths of the input files (only for targets to track them).
#'
#' @return List: tree (the .treefile, with SH-aLRT/UFBoot labels if
#'   computed), log (lines of the .log) and the best score from .iqtree.
#'
run_cs_iqtree_files <- function(wd, args, prefix, nt, inputs = NULL) {
  res <- processx::run(
    "iqtree2",
    c(args, "-pre", prefix, "-nt", nt, "-redo", "-quiet"),
    wd = wd, error_on_status = FALSE
  )
  log_file <- fs::path(wd, paste0(prefix, ".log"))
  log <- if (fs::file_exists(log_file)) readLines(log_file) else character()
  if (res$status != 0) {
    stop(
      "IQ-TREE failed in ", wd, ":\n",
      paste(tail(c(res$stderr, log), 30), collapse = "\n")
    )
  }
  iq <- readLines(fs::path(wd, paste0(prefix, ".iqtree")))
  list(
    tree = ape::read.tree(fs::path(wd, paste0(prefix, ".treefile"))),
    log = log,
    lnl = iq_number(iq, "^Log-likelihood of the tree: "),
    bic = iq_number(iq, "^Bayesian information criterion \\(BIC\\) score: ")
  )
}

#' First number after a label in a .iqtree report
#'
#' @param iq Lines of the .iqtree file.
#' @param label Regular expression of the label.
#'
#' @return Number (NA if the label is not found).
#'
iq_number <- function(iq, label) {
  x <- grep(label, iq, value = TRUE)[1]
  as.numeric(stringr::str_extract(sub(label, "", x), "^-?[0-9.]+"))
}

# Step 7: signal diagnostics ----

#' Write constraint trees for the three arrangements of C, S and P
#'
#' Unrooted constraints over all tips: each of Cyatheales (C), Salviniales
#' (S) and Polypodiales (P) monophyletic, the two named orders together,
#' and the rest (O) unresolved, i.e. ((X,Y),Z,O).
#'
#' @param cs_taxa Tibble from select_cs_taxa() (species, order).
#' @param tips Tip labels of the alignment.
#' @param out_dir Directory to write to.
#'
#' @return Named paths: h1 = C-S, h2 = C-P (Salviniales sister to C+P),
#'   h3 = S-P.
#'
write_cs_constraints <- function(cs_taxa, tips, out_dir) {
  fs::dir_create(out_dir)
  grp <- function(ord) {
    sp <- intersect(cs_taxa$species[cs_taxa$order == ord], tips)
    stopifnot(length(sp) > 0)
    if (length(sp) == 1) sp else paste0("(", paste(sp, collapse = ","), ")")
  }
  C <- grp("Cyatheales"); S <- grp("Salviniales"); P <- grp("Polypodiales")
  other <- setdiff(
    tips,
    cs_taxa$species[cs_taxa$order %in% c(
      "Cyatheales", "Salviniales", "Polypodiales"
    )]
  )
  O <- paste0("(", paste(other, collapse = ","), ")")
  nwk <- c(
    h1 = sprintf("((%s,%s),%s,%s);", C, S, P, O),
    h2 = sprintf("((%s,%s),%s,%s);", C, P, S, O),
    h3 = sprintf("((%s,%s),%s,%s);", S, P, C, O)
  )
  paths <- fs::path(out_dir, paste0(names(nwk), ".tre"))
  purrr::walk2(nwk, paths, writeLines)
  purrr::set_names(as.character(paths), names(nwk))
}

#' Run IQ-TREE and return the paths of its output files
#'
#' Like run_cs_iqtree_files(), without assuming which outputs there are.
#'
#' @inheritParams run_cs_iqtree_files
#'
#' @return Named character vector of output files (by extension after the
#'   prefix, e.g. "iqtree", "treefile", "sitelh").
#'
run_cs_iqtree_raw <- function(wd, args, prefix, nt, inputs = NULL) {
  res <- processx::run(
    "iqtree2",
    c(args, "-pre", prefix, "-nt", nt, "-redo", "-quiet"),
    wd = wd, error_on_status = FALSE
  )
  log_file <- fs::path(wd, paste0(prefix, ".log"))
  if (res$status != 0) {
    log <- if (fs::file_exists(log_file)) readLines(log_file) else character()
    stop(
      "IQ-TREE failed in ", wd, ":\n",
      paste(tail(c(res$stderr, log), 30), collapse = "\n")
    )
  }
  files <- fs::dir_ls(wd, regexp = paste0("/", prefix, "\\.[^/]+$"))
  purrr::set_names(
    as.character(files), sub(paste0("^", prefix, "\\."), "", basename(files))
  )
}

#' Read the AU test table from a .iqtree report
#'
#' @param iqtree_file Path to the .iqtree file of a -z ... -au run.
#' @param hyps Names of the trees, in the order of the -z file.
#'
#' @return Tibble: hyp, logl, delta_l, p_kh, p_sh, c_elw, p_au.
#'
read_au_table <- function(iqtree_file, hyps) {
  iq <- readLines(iqtree_file)
  start <- grep("^Tree +logL +deltaL", iq)
  stopifnot(length(start) == 1)
  rows <- iq[(start + 2):(start + 1 + length(hyps))]
  # Strip the +/- significance marks, then split on whitespace
  f <- strsplit(trimws(gsub("[+-]\\s", " ", paste0(rows, " "))), "\\s+")
  tibble(
    hyp = hyps,
    logl = as.numeric(purrr::map_chr(f, 2)),
    delta_l = as.numeric(purrr::map_chr(f, 3)),
    p_kh = as.numeric(purrr::map_chr(f, 5)),
    p_sh = as.numeric(purrr::map_chr(f, 6)),
    c_elw = as.numeric(purrr::map_chr(f, 7)),
    p_au = as.numeric(purrr::map_chr(f, 8))
  )
}

#' Gene and codon position of each column of the Step 5 alignments
#'
#' Same recoding as write_step5_inputs() (keep the two in step).
#'
#' @param codon_matrix Output of build_codon_matrix().
#'
#' @return Tibble: file, file_col, locus, pos (NA for amino acids).
#'
step5_site_map <- function(codon_matrix) {
  cols <- codon_columns(codon_matrix$nt_parts)
  nt <- codon_matrix$nt
  class(nt) <- "DNAbin"
  nt <- as.character(nt)
  nt[] <- toupper(nt)
  third <- nt[, cols$pos == 3]
  ry <- matrix("-", nrow(third), ncol(third))
  ry[third %in% c("A", "G", "R")] <- "0"
  ry[third %in% c("C", "T", "Y")] <- "1"
  informative <- apply(ry, 2, function(x) length(unique(x[x != "-"])) > 1)
  aa_cols <- purrr::pmap_dfr(codon_matrix$aa_parts, function(locus, start, end) {
    tibble(locus = locus, pos = NA_real_, n = end - start + 1)
  }) %>% tidyr::uncount(n)
  bind_rows(
    mutate(cols, file = "nt.fasta"),
    mutate(cols[cols$pos != 3, ], file = "nt12.fasta"),
    mutate(cols[cols$pos == 3, ][informative, ], file = "ry3.fasta"),
    mutate(aa_cols, file = "aa.fasta")
  ) %>%
    group_by(file) %>%
    mutate(file_col = row_number()) %>%
    ungroup() %>%
    select(file, file_col, locus, pos)
}

#' Expand an IQ-TREE charset definition into (file, column) pairs
#'
#' @param def Text after "=" in a charset line, e.g.
#'   "nt.fasta: , 1-943\\3  5158-5899\\3".
#' @param file_ncol Named vector of the number of columns per file (for
#'   "*").
#'
#' @return Tibble: file, file_col.
#'
expand_charset <- function(def, file_ncol) {
  file <- trimws(sub(":.*", "", def))
  toks <- strsplit(trimws(sub("^[^:]*:\\s*,?", "", def)), "\\s+")[[1]]
  toks <- toks[toks != ""]
  cols <- unlist(lapply(toks, function(t) {
    if (t == "*") return(seq_len(file_ncol[[file]]))
    step <- if (grepl("\\\\", t)) as.integer(sub(".*\\\\", "", t)) else 1L
    r <- as.integer(strsplit(sub("\\\\.*", "", t), "-")[[1]])
    if (length(r) == 1) r else seq(r[1], r[2], by = step)
  }))
  tibble(file = file, file_col = cols)
}

#' Per-site log-likelihood differences between the hypotheses
#'
#' Maps the .sitelh of an AU run to genes and codon positions. In a
#' partitioned run IQ-TREE writes the sites partition by partition, so the
#' sites are mapped through the charsets of the partition file; the sums
#' per partition are checked against the .partlh.
#'
#' @param au Output of run_cs_iqtree_raw() for the AU run.
#' @param part_file Partition file of the run (NULL if unpartitioned).
#' @param aln_file Alignment file name of an unpartitioned run.
#' @param site_map Output of step5_site_map().
#' @param hyps Names of the trees in the .sitelh.
#'
#' @return Tibble: locus, pos, n_sites, and the summed log-likelihood of
#'   each hypothesis.
#'
site_lnl_by_gene <- function(au, part_file, aln_file, site_map, hyps) {
  sl <- readLines(au[["sitelh"]])
  vals <- lapply(strsplit(trimws(sl[-1]), "\\s+"), function(x) {
    as.numeric(x[-1])
  })
  lnl <- do.call(cbind, vals)
  colnames(lnl) <- hyps
  file_ncol <- table(site_map$file)
  if (is.null(part_file)) {
    sites <- tibble(file = aln_file, file_col = seq_len(nrow(lnl)),
                    part = 1L)
  } else {
    pl <- readLines(part_file)
    cs <- grep("^\\s*charset ", pl, value = TRUE)
    defs <- sub("^[^=]*=\\s*", "", sub(";\\s*$", "", cs))
    sites <- purrr::imap_dfr(defs, function(d, i) {
      mutate(expand_charset(d, file_ncol), part = i)
    })
    # Check: sum per partition against the partition log-likelihoods
    plh <- readLines(au[["partlh"]])
    p1 <- as.numeric(strsplit(trimws(plh[2]), "\\s+")[[1]][-1])
    s1 <- tapply(lnl[, 1], sites$part, sum)
    stopifnot(nrow(sites) == nrow(lnl), length(p1) == length(s1))
    # (.partlh has only 6 significant digits; a wrong site order would be
    # off by hundreds)
    if (max(abs(p1 - s1)) > 0.5) {
      stop("Site log-likelihoods do not add up to the partition ones")
    }
  }
  stopifnot(nrow(sites) == nrow(lnl))
  bind_cols(sites, as_tibble(lnl)) %>%
    left_join(site_map, by = c("file", "file_col")) %>%
    assertr::assert(assertr::not_na, locus) %>%
    group_by(locus, pos) %>%
    summarise(
      n_sites = n(), across(all_of(hyps), sum), .groups = "drop"
    )
}

#' Gene and site concordance factors on one tree
#'
#' IQ-TREE 2.2.2 can't combine --gcf with --scfl, so these are two runs.
#'
#' @param wd Run directory.
#' @param tree Tree file (relative to wd).
#' @param loci Gene tree file (relative to wd).
#' @param model Model arguments (alignment and partition model).
#' @param prefix Output prefix; the runs use <prefix>_gcf and <prefix>_scf.
#' @param nt Number of threads.
#' @param inputs For targets to track dependencies only.
#'
#' @return List: gcf and scf (outputs of run_cs_iqtree_raw()).
#'
run_cs_concordance <- function(wd, tree, loci, model, prefix, nt,
                               inputs = NULL) {
  list(
    gcf = run_cs_iqtree_raw(
      wd, c("-t", tree, "--gcf", loci), paste0(prefix, "_gcf"), nt
    ),
    scf = run_cs_iqtree_raw(
      wd, c("-te", tree, model, "--scfl", "100", "-seed", "20261118"),
      paste0(prefix, "_scf"), nt
    )
  )
}

#' Concordance factors for the C, S and P branches
#'
#' @param cf Output of run_cs_concordance().
#' @param cs_taxa Tibble from select_cs_taxa().
#'
#' @return Tibble with the gCF and sCF (and discordance factors) of the
#'   branch subtending each of C+S, C+P and S+P present in the tree.
#'
cs_concordance <- function(cf, cs_taxa) {
  read_stat <- function(f) {
    read.delim(f, comment.char = "#") %>% as_tibble()
  }
  g <- read_stat(cf$gcf[["cf.stat"]]) %>%
    select(ID, starts_with("gCF"), starts_with("gDF"), starts_with("gN"))
  sc <- read_stat(cf$scf[["cf.stat"]]) %>%
    select(ID, starts_with("sCF"), starts_with("sDF"), starts_with("sN"))
  # Same input tree, so the branch IDs match; check on the topologies
  tg <- ape::read.tree(cf$gcf[["cf.branch"]])
  ts <- ape::read.tree(cf$scf[["cf.branch"]])
  stopifnot(ape::all.equal.phylo(tg, ts, use.edge.length = FALSE))
  stat <- left_join(g, sc, by = "ID")
  pairs <- list(
    c_s = c("Cyatheales", "Salviniales"),
    c_p = c("Cyatheales", "Polypodiales"),
    s_p = c("Salviniales", "Polypodiales")
  )
  # Branch IDs are edge labels, so keep them on their edges when rooting
  tr <- ape::root(
    tg, intersect("Zygnema_circumcarinatum", tg$tip.label),
    resolve.root = TRUE, edgelabel = TRUE
  )
  purrr::imap_dfr(pairs, function(ords, nm) {
    sp <- intersect(cs_taxa$species[cs_taxa$order %in% ords], tr$tip.label)
    if (!ape::is.monophyletic(tr, sp)) return(NULL)
    node <- ape::getMRCA(tr, sp)
    id <- tr$node.label[node - ape::Ntip(tr)]
    filter(stat, ID == as.integer(id)) %>% mutate(clade = nm, .before = 1)
  })
}

#' Run the AU test of the hypothesis trees of one data type
#'
#' @param wd Run directory (a Step 5 directory).
#' @param model Model arguments of the data type.
#' @param ml Best (unconstrained) tree file, used with -te.
#' @param hyps Hypothesis names; trees are read from
#'   step7_<hyp>.treefile in wd.
#' @param partitioned Whether the model is partitioned (adds -wpl).
#' @param nt Number of threads.
#' @param inputs For targets to track dependencies only.
#'
#' @return List: files (output paths) and au (read_au_table()).
#'
run_cs_au <- function(wd, model, ml, hyps, partitioned, nt, inputs = NULL) {
  trees <- unlist(lapply(
    fs::path(wd, paste0("step7_", hyps, ".treefile")), readLines
  ))
  writeLines(trees, fs::path(wd, "step7_hyps.tre"))
  files <- run_cs_iqtree_raw(
    wd,
    c(model, "-te", ml, "-z", "step7_hyps.tre", "-zb", "10000", "-au",
      "-wsl", if (partitioned) "-wpl", "-seed", "20261118"),
    prefix = "step7_au", nt = nt
  )
  list(files = files, au = read_au_table(files[["iqtree"]], hyps))
}

#' Clean an IQ-TREE best_model.nex so that IQ-TREE can read it back
#'
#' IQ-TREE 2.2.2 writes multi-range charsets as "file: , 1-9\\3  2-9\\3",
#' which it then fails to parse ("Expecting integer").
#'
#' @param in_file The .best_model.nex file.
#' @param out_file File to write.
#'
#' @return out_file
#'
clean_best_model <- function(in_file, out_file) {
  x <- readLines(in_file)
  x <- sub("(charset [^=]+= [^:]+:)\\s*,\\s*", "\\1 ", x)
  writeLines(x, out_file)
  out_file
}

# Step 8: main-pipeline CDS method on the exemplar set ----

#' Genome sequences of GenBank flat-file records, as plastome_fasta
#'
#' @param records Character vector of GenBank flat-file records.
#'
#' @return Tibble: accession, seq (list of DNAbin).
#'
gb_records_to_fasta_tbl <- function(records) {
  purrr::map_dfr(records, function(r) {
    l <- strsplit(r, "\n")[[1]]
    acc <- sub("^LOCUS\\s+(\\S+).*", "\\1", l[1])
    o <- grep("^ORIGIN", l)
    s <- tolower(gsub("[^A-Za-z]", "", paste(l[(o + 1):length(l)],
      collapse = ""
    )))
    tibble(
      accession = acc,
      seq = list(ape::as.DNAbin(strsplit(s, "")[[1]]))
    )
  })
}
