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
#     -v $PWD:/wd -w /wd joelnitta/ftol:2026-11-16 \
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
  baseline_sets = list(
    all_og = cs_taxa$species,
    near_og = cs_taxa$species[!cs_taxa$far_outgroup]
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
  )
)
