# cs_investigation: why does the plastome backbone recover Cyatheales sister
# to Salviniales ("C-S")? Plan and decision points:
# docs/cs_investigation_plan.md.
#
# Separate from the main pipeline. It reads only frozen copies of main-store
# results in data_raw/cs/ (the main store is rebuilt during a main run), and
# writes nothing the main pipeline uses.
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
  )
)
