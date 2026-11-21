# cs_investigation: why does the plastome backbone recover Cyatheales sister
# to Salviniales ("C-S")? Plan and decision points:
# docs/cs_investigation_plan.md.
#
# Separate from the main pipeline: it never reads the main store (rebuilt
# during a main run), only frozen copies of main-store results in
# data_raw/cs/, plus a few shared inputs in data_raw/ (the restez GenBank
# database, target_coding_genes.txt, and the main pipeline's frozen
# reference proteins and partition scheme, used in Step 8). The main
# pipeline reads nothing from this project directly: the reference proteins
# written here (results/cs/plastid_ref_proteins.faa) and the Step 5 c
# partition scheme were copied by hand into data_raw/ to freeze them.
#
# Run with TAR_PROJECT=cs_investigation, at low priority while a main run is
# going, e.g.
#   docker run --rm -e HOST_UID=$(id -u) -e HOST_GID=$(id -g) \
#     -v $PWD:/wd -w /wd joelnitta/ftol:2026-11-19 \
#     nice -n 19 Rscript -e 'targets::tar_make()'
# with TAR_PROJECT set (-e TAR_PROJECT=cs_investigation).

library(targets)
library(tarchetypes)
source("R/packages.R")
source("R/functions.R")
source("R/cs_functions.R")

Sys.setenv(TAR_PROJECT = "cs_investigation")

cs_raw <- "_targets/user/data_raw/cs"
cs_dir <- "_targets/user/intermediates/cs"
cs_results <- "_targets/user/results/cs"
fs::dir_create(cs_results)

# Threads per IQ-TREE run: kept low so a main run keeps most of the CPU
cs_nt <- 8
# Threads for the slow site-heterogeneous run (Step 5 d)
cs_nt_big <- 16

# Up to 3 IQ-TREE runs at once (3 x 8-16 threads, with a main run's 12 on
# 56 cores)
tar_option_set(controller = crew::crew_controller_local(workers = 3))

tar_plan(
  # Frozen inputs ----
  tar_file_read(
    loci_selected,
    fs::path(cs_raw, "plastome_loci_selected.csv"),
    read_csv(!!.x, show_col_types = FALSE)
  ),
  tar_file_read(
    plastome_meta,
    fs::path(cs_raw, "plastome_metadata_renamed.csv"),
    read_csv(!!.x, show_col_types = FALSE)
  ),
  tar_file_read(
    ppg_taxonomy,
    fs::path(cs_raw, "ppg_taxonomy.csv"),
    read_csv(!!.x, show_col_types = FALSE)
  ),
  # FTOL plastome alignment as built by the main pipeline on 2026-11-18
  # (current method: superCRUNCH loci, MAFFT), with its parts table
  tar_file_read(
    ftol_aln,
    fs::path(cs_raw, "plastome_alignment_20261118.fasta.gz"),
    ape::read.FASTA(!!.x) %>% as.matrix()
  ),
  tar_file_read(
    ftol_parts,
    fs::path(cs_raw, "plastome_parts_20261118.csv"),
    read_csv(!!.x, show_col_types = FALSE)
  ),

  # Step 1: exemplar taxa ----
  cs_taxa = select_cs_taxa(loci_selected, plastome_meta, ppg_taxonomy),

  # Step 2: baseline (current FTOL method on the exemplar set) ----
  # - with all outgroups, and without the far ones (bryophytes, algae)
  # - and only with plastomes that have gene annotations (GenBank marks
  #   most unannotated ones UNVERIFIED)
  baseline_sets = list(
    all_og = cs_taxa$species,
    near_og = cs_taxa$species[!cs_taxa$far_outgroup],
    annotated = cs_taxa$species[
      cs_taxa$accession %in%
        cs_annotation_status$accession[cs_annotation_status$n_cds > 0]
    ]
  ),
  tar_target(
    baseline_aln,
    subset_alignment(ftol_aln, baseline_sets[[1]], ftol_parts),
    pattern = map(baseline_sets),
    iteration = "list"
  ),
  tar_target(
    baseline_tree,
    run_cs_iqtree(
      alignment = baseline_aln$aln,
      wd = fs::path(cs_dir, "baseline", names(baseline_sets)),
      m = "MFP",
      bb = 1000,
      alrt = 1000,
      nt = cs_nt,
      seed = 20261118,
      redo = TRUE,
      echo = FALSE,
      other_args = c("-mset", "GTR", "-mrate", "E,I,G,I+G", "-t", "PARS")
    ),
    pattern = map(baseline_aln, baseline_sets),
    iteration = "list"
  ),
  tar_target(
    baseline_summary,
    summarise_cs_tree(
      baseline_tree$tree, cs_taxa, paste0("baseline_", names(baseline_sets))
    ),
    pattern = map(baseline_tree, baseline_sets)
  ),

  # Step 3: annotation-based loci ----
  # GenBank flat files of the exemplar accessions, from the local restez
  # database (GenBank release 274; only read, and not rebuilt during a main
  # run's tree phase), saved to a file for reference
  tar_file(
    genbank_records_file,
    fetch_genbank_records(
      cs_taxa$accession, "_targets/user/data_raw",
      fs::path(cs_raw, "exemplar_genbank_records.gb.gz")
    )
  ),
  genbank_records = read_genbank_flat(genbank_records_file),
  tar_file_read(
    target_genes,
    "_targets/user/data_raw/target_coding_genes.txt",
    readLines(!!.x)
  ),
  cs_annotation_status = gb_annotation_status(genbank_records),
  # Annotated CDS of the target genes, with QC columns
  cs_cds = extract_cs_cds(genbank_records, target_genes),
  # Annotated CDS vs. the superCRUNCH loci the current method uses
  cs_extraction_cmp = compare_cs_extraction(cs_cds, loci_selected, cs_taxa),
  tar_file(
    cs_cds_qc_file,
    write_csv_tar(
      select(cs_cds, -cds),
      fs::path(cs_results, "step3_cds_qc.csv")
    )
  ),
  tar_file(
    cs_extraction_cmp_file,
    write_csv_tar(
      cs_extraction_cmp,
      fs::path(cs_results, "step3_extraction_comparison.csv")
    )
  ),

  # Step 4: codon-aware alignment of the annotated CDS ----
  # Only plastomes with annotations for now (the "annotated" baseline set);
  # unannotated ones join once they are annotated with miniprot.
  codon_cds = select_codon_cds(cs_cds, cs_taxa),
  codon_matrix = build_codon_matrix(codon_cds, nt = cs_nt),
  tar_file(
    codon_matrix_files,
    write_codon_matrix(codon_matrix, cs_results)
  ),
  tar_file(
    codon_qc_file,
    write_csv_tar(
      select(codon_cds, -cds),
      fs::path(cs_results, "step4_cds_used.csv")
    )
  ),
  # Same model and settings as the baselines, on the codon matrix: compare
  # with baseline_annotated to see the effect of the matrix alone
  codon_tree_unpart = run_cs_iqtree(
    alignment = codon_matrix$nt,
    wd = fs::path(cs_dir, "codon", "unpartitioned"),
    m = "MFP",
    bb = 1000,
    alrt = 1000,
    nt = cs_nt,
    seed = 20261118,
    redo = TRUE,
    echo = FALSE,
    other_args = c("-mset", "GTR", "-mrate", "E,I,G,I+G", "-t", "PARS")
  ),
  codon_unpart_summary = summarise_cs_tree(
    codon_tree_unpart$tree, cs_taxa, "codon_unpartitioned"
  ),

  # Step 5: partitioned and LBA-robust models, on the codon matrix ----
  # (The superCRUNCH matrix has no codon frame, so it can't be partitioned
  # by codon position or translated.) One directory per run, a-e as in
  # docs/cs_investigation_plan.md.
  tar_file(
    step5_inputs,
    write_step5_inputs(codon_matrix, fs::path(cs_dir, "step5"))
  ),
  step5_args = list(
    a = c("-s", "nt.fasta", "-p", "partitions.nex"),
    b = c("-s", "nt12.fasta", "-p", "partitions.nex"),
    c = c("-p", "partitions.nex"),
    e = c("-s", "aa.fasta", "-p", "partitions.nex")
  ),
  # a, b, c, e: best model per partition, similar partitions merged
  tar_target(
    step5_tree,
    run_cs_iqtree_files(
      wd = fs::path(cs_dir, "step5", names(step5_args)),
      args = c(
        step5_args[[1]], "-m", "MFP+MERGE", "-rcluster", "10",
        "-mrate", "E,I,G,I+G", "-B", "1000", "-alrt", "1000",
        "-seed", "20261118"
      ),
      prefix = "run", nt = cs_nt, inputs = step5_inputs
    ),
    pattern = map(step5_args),
    iteration = "list"
  ),
  # d: site-heterogeneous LG+C60+F+G, approximated with PMSF (site
  # frequencies from a LG+F+G guide tree)
  step5_d_guide = run_cs_iqtree_files(
    wd = fs::path(cs_dir, "step5", "d"),
    args = c("-s", "aa.fasta", "-m", "LG+F+G", "-seed", "20261118"),
    prefix = "guide", nt = cs_nt_big, inputs = step5_inputs
  ),
  step5_d_tree = run_cs_iqtree_files(
    wd = fs::path(cs_dir, "step5", "d"),
    args = c(
      "-s", "aa.fasta", "-m", "LG+C60+F+G", "-ft", "guide.treefile",
      "-B", "1000", "-alrt", "1000", "-seed", "20261118"
    ),
    prefix = "pmsf", nt = cs_nt_big,
    inputs = c(step5_inputs, step5_d_guide$lnl)
  ),
  # d2: as d, but with run e's tree (conventional S-(C+P)) as the PMSF
  # guide tree, to test whether d's result depends on its guide tree (the
  # LG+F+G guide tree has C-S)
  step5_d2_tree = run_cs_iqtree_files(
    wd = fs::path(cs_dir, "step5", "d"),
    args = c(
      "-s", "aa.fasta", "-m", "LG+C60+F+G", "-ft", "../e/run.treefile",
      "-B", "1000", "-alrt", "1000", "-seed", "20261118"
    ),
    prefix = "pmsf_eguide", nt = cs_nt_big,
    inputs = c(step5_inputs, step5_tree[[4]]$lnl)
  ),
  step5_summary = bind_rows(
    purrr::map2_dfr(
      step5_tree, names(step5_args),
      ~ summarise_cs_tree(.x$tree, cs_taxa, paste0("step5_", .y)) %>%
        mutate(lnl = .x$lnl, bic = .x$bic)
    ),
    summarise_cs_tree(step5_d_tree$tree, cs_taxa, "step5_d") %>%
      mutate(lnl = step5_d_tree$lnl, bic = step5_d_tree$bic),
    summarise_cs_tree(step5_d2_tree$tree, cs_taxa, "step5_d2") %>%
      mutate(lnl = step5_d2_tree$lnl, bic = step5_d2_tree$bic)
  ),
  # Reference proteins for the main pipeline's miniprot extraction ----
  # Annotated CDS that passed the Step 4 QC and are within 5% of their
  # gene's median length (longer or shorter annotations made miniprot
  # over-extend or clip genes). Frozen by copying the file to
  # _targets/user/data_raw/ref_proteins/ (see docs/plastome_cds_plan.md).
  tar_file(
    ref_proteins_file,
    write_ref_proteins(
      filter(codon_cds, keep_reason == "ok", abs(len_rel - 1) <= 0.05),
      fs::path(cs_results, "plastid_ref_proteins.faa")
    )
  ),

  # Step 7: signal diagnostics ----
  # Constrained searches for the three arrangements of Cyatheales (C),
  # Salviniales (S) and Polypodiales (P) under each Step 5 data type and
  # model (models fixed to the Step 5 best fit), AU tests, site-likelihood
  # differences by gene and codon position, and gene/site concordance.
  tar_file(
    step7_constraints,
    write_cs_constraints(
      cs_taxa, rownames(codon_matrix$nt), fs::path(cs_dir, "step7")
    )
  ),
  step7_hyp = c("h1", "h2", "h3"),
  # Step 5 best-fit partition models, in a form IQ-TREE reads back
  tar_file(
    step7_models,
    purrr::map_chr(c("a", "b", "c", "e"), function(d) {
      clean_best_model(
        fs::path(cs_dir, "step5", d, "run.best_model.nex"),
        fs::path(cs_dir, "step5", d, "step7_model.nex")
      )
    })
  ),
  step7_ds = list(
    a = list(model = c("-p", "step7_model.nex"), ml = "run.treefile"),
    b = list(model = c("-p", "step7_model.nex"), ml = "run.treefile"),
    c = list(model = c("-p", "step7_model.nex"), ml = "run.treefile"),
    d = list(
      model = c(
        "-s", "aa.fasta", "-m", "LG+C60+F+G", "-fs", "pmsf.sitefreq"
      ),
      ml = "pmsf.treefile"
    ),
    e = list(model = c("-p", "step7_model.nex"), ml = "run.treefile")
  ),
  tar_target(
    step7_tree,
    run_cs_iqtree_raw(
      wd = fs::path(cs_dir, "step5", names(step7_ds)),
      args = c(
        step7_ds[[1]]$model,
        "-g", fs::path("..", "..", "step7", paste0(step7_hyp, ".tre")),
        "-seed", "20261118"
      ),
      prefix = paste0("step7_", step7_hyp),
      nt = if (names(step7_ds) == "d") cs_nt_big else cs_nt,
      inputs = c(step7_constraints, step7_models)
    ),
    pattern = cross(step7_ds, step7_hyp),
    iteration = "list"
  ),
  tar_target(
    step7_au,
    run_cs_au(
      wd = fs::path(cs_dir, "step5", names(step7_ds)),
      model = step7_ds[[1]]$model,
      ml = step7_ds[[1]]$ml,
      hyps = step7_hyp,
      partitioned = names(step7_ds) != "d",
      nt = if (names(step7_ds) == "d") cs_nt_big else cs_nt,
      inputs = step7_tree
    ),
    pattern = map(step7_ds),
    iteration = "list"
  ),
  step7_site_map = step5_site_map(codon_matrix),
  tar_target(
    step7_site_lnl,
    site_lnl_by_gene(
      au = step7_au$files,
      part_file = if (names(step7_ds) == "d") NULL else fs::path(
        cs_dir, "step5", names(step7_ds), "step7_model.nex"
      ),
      aln_file = "aa.fasta",
      site_map = step7_site_map,
      hyps = step7_hyp
    ) %>%
      mutate(data = names(step7_ds), .before = 1),
    pattern = map(step7_au, step7_ds)
  ),
  # Gene and site concordance factors on the hypothesis trees, for all
  # nucleotide positions (a) and amino acids (e)
  tar_file(
    step7_genes_nex,
    write_charsets(
      purrr::set_names(
        sprintf(
          "nt.fasta: %d-%d", codon_matrix$nt_parts$start,
          codon_matrix$nt_parts$end
        ),
        codon_matrix$nt_parts$locus
      ),
      fs::path(cs_dir, "step5", "a", "genes.nex")
    )
  ),
  step7_cf_ds = list(
    a = c(
      "-s", "nt.fasta", "-S", "genes.nex", "-mset", "GTR",
      "-mrate", "E,I,G,I+G"
    ),
    e = c("-s", "aa.fasta", "-S", "partitions.nex", "-mrate", "E,I,G,I+G")
  ),
  tar_target(
    step7_loci,
    run_cs_iqtree_raw(
      wd = fs::path(cs_dir, "step5", names(step7_cf_ds)),
      args = c(step7_cf_ds[[1]], "-seed", "20261118"),
      prefix = "step7_loci", nt = cs_nt,
      inputs = c(step7_genes_nex, step7_models)
    ),
    pattern = map(step7_cf_ds),
    iteration = "list"
  ),
  tar_target(
    step7_cf,
    run_cs_concordance(
      wd = fs::path(cs_dir, "step5", names(step7_cf_ds)),
      tree = paste0("step7_", step7_hyp, ".treefile"),
      loci = "step7_loci.treefile",
      model = c(
        if (names(step7_cf_ds) == "a") c("-s", "nt.fasta") else
          c("-s", "aa.fasta"),
        "-p", "step7_model.nex"
      ),
      prefix = paste0("step7_cf_", step7_hyp), nt = cs_nt,
      inputs = c(step7_loci, step7_tree)
    ),
    pattern = cross(step7_cf_ds, step7_hyp),
    iteration = "list"
  ),
  tar_target(
    step7_cf_summary,
    cs_concordance(step7_cf, cs_taxa) %>%
      mutate(
        data = names(step7_cf_ds), tree = step7_hyp, .before = 1
      ),
    pattern = map(step7_cf, cross(step7_cf_ds, step7_hyp))
  ),
  step7_au_summary = purrr::map2_dfr(
    step7_au, names(step7_ds), ~ mutate(.x$au, data = .y, .before = 1)
  ),
  tar_file(
    step7_files,
    c(
      write_csv_tar(
        step7_au_summary, fs::path(cs_results, "step7_au_tests.csv")
      ),
      write_csv_tar(
        step7_site_lnl, fs::path(cs_results, "step7_site_lnl_by_gene.csv")
      ),
      write_csv_tar(
        step7_cf_summary, fs::path(cs_results, "step7_concordance.csv")
      )
    )
  ),
  # Step 8: the main pipeline's new plastome method on the exemplar set ----
  # (all 256 exemplars: miniprot CDS with the frozen reference proteins,
  # codon alignment, frozen partition scheme with RY-coded 3rd positions)
  step8_fasta = gb_records_to_fasta_tbl(genbank_records),
  tar_file(
    step8_ref_proteins,
    "_targets/user/data_raw/ref_proteins/plastid_ref_proteins.faa"
  ),
  step8_cds_hits = extract_cds_miniprot(
    step8_fasta, step8_ref_proteins, target_genes,
    threads = cs_nt
  ),
  step8_cds_qc = qc_plastome_cds(step8_cds_hits),
  step8_cds = step8_cds_qc$genes %>%
    inner_join(select(cs_taxa, accession, species), by = "accession"),
  step8_aln = step8_cds %>%
    group_split(target) %>%
    purrr::map_dfr(align_codons_tbl, nt = cs_nt),
  step8_matrix = concat_codon_alignments(step8_aln),
  tar_file_read(
    step8_scheme,
    "_targets/user/data_raw/plastome_partition_scheme.csv",
    read_csv(!!.x, show_col_types = FALSE)
  ),
  tar_file(
    step8_inputs,
    write_plastome_tree_inputs(
      step8_matrix, step8_scheme, fs::path(cs_dir, "step8")
    )
  ),
  step8_tree = run_iqtree_files(
    wd = fs::path(cs_dir, "step8"),
    args = c("-p", "partitions.nex", "-B", "1000", "-alrt", "1000",
             "-seed", "20261118"),
    prefix = "plastome", nt = cs_nt_big, inputs = step8_inputs
  ),
  step8_summary = summarise_cs_tree(step8_tree, cs_taxa, "step8_all_og"),
  tar_file(
    step5_summary_file,
    write_csv_tar(
      bind_rows(
        baseline_summary, codon_unpart_summary, step5_summary, step8_summary
      ),
      fs::path(cs_results, "step5_summary.csv")
    )
  )
)
