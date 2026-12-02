# One-off build of the frozen nuclear reference for the `nuclear` project.
#
# Writes _targets/user/data_raw/nuc_ref/{nuclear_targets.fasta,
# nuclear_targets.faa, nuc_ref_manifest.csv}: the fermilies target sequences
# (minus fermilies' curated exclusions) for the loci shared with GoFlag,
# renamed to GoFlag `L<N>` IDs. Rerun only to deliberately change the
# reference; every per-sample extraction depends on it.
#
# Usage (inside the ftol image, from the repo root):
#   Rscript R/build_nuc_ref.R <fermilies_dir> <goflag_ref_dir>

args <- commandArgs(trailingOnly = TRUE)
fermilies_dir <- if (length(args) >= 1) args[1] else "/home/jnitta/fermilies"
goflag_ref_dir <- if (length(args) >= 2) {
  args[2]
} else {
  "/mnt/jnitta/project_data/goflag_filmies/ref"
}

source("R/setup_nuc_functions.R")
library(magrittr)

out <- nuc_build_reference(
  fermilies_dir = fermilies_dir,
  goflag_ref_dir = goflag_ref_dir,
  out_dir = "_targets/user/data_raw/nuc_ref"
)
print(readr::read_csv(out[3], show_col_types = FALSE), n = Inf)
