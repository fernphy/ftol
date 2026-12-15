# snapshot_ftol_data.R ----
#
# Update ftol_data (**output** of ftol workflow), commit,
# and push to github remote https://github.com/fernphy/ftol_data
#
# This should be run after the targets workflow is done and all
# code changes have been committed.

library(gert)
library(gittargets)
library(assertthat)
library(targets)
library(fs)
library(contentid)

# Define helper functions ----

#' Write out the CC0 license
#' @param path Path to write CC0 license
#' @return Path where the CC0 license was written
write_cc0 <- function(path) {
  cc0_hash <- "hash://sha256/6d489af6292662d9e36d34ce49423784984a5f6e41d7b58f49b01264df59fa03" # nolint
  # Already in place (the normal case after the first release): nothing to do.
  # resolve() can't be relied on here -- a fresh `docker run --rm` has an
  # empty contentid cache, so it finds no source for the hash.
  if (fs::file_exists(path) && contentid::content_id(path) == cc0_hash) {
    return(path)
  }
  cc0_file <- contentid::resolve(cc0_hash)
  fs::file_move(cc0_file, path)
  path
}

# Load targets ----
tar_load(
  c(
    # paths to input data files
    ref_aln_archive,
    restez_sql_db_archive,
    # docker tag
    image_tag,
    # output data to commit
    # - accessions
    acc_table_long_ftolr, acc_table_wide_ftolr,
    # - taxonomy
    sanger_sampling_ftolr,
    match_results_ftolr,
    # - trees
    plastome_tree_ftolr,
    sanger_ml_tree_ftolr, sanger_ml_tree_dated_ftolr,
    sanger_con_tree_ftolr, sanger_con_tree_dated_ftolr,
    # - alignments
    sanger_alignment_ftolr, plastome_alignment_ftolr,
    plastome_parts_table_ftolr, sanger_parts_table_ftolr,
    # - fossils
    con_fossil_calibration_tips_ftolr, ml_fossil_calibration_tips_ftolr,
    # - README
    ftol_data_readme
  )
)

# Pre-commit checks ----

# - Check targets status (no targets should be outdated)
# Uses tar_sitrep() rather than tar_outdated() (tar_git_status_targets()):
# targets with cue = "always" (image_tag, unit_test_files_files) always count
# as outdated, and tar_outdated() then also lists everything downstream of
# them (94 targets after the 2026-12 run), because it can't know whether
# their values would change. tar_sitrep() gives each target's own reasons,
# so ignore only the `always` cue.
sitrep <- tar_sitrep()
targets_status <- sitrep[
  rowSums(
    as.data.frame(dplyr::select(sitrep, -name, -always)),
    na.rm = TRUE
  ) > 0,
]

assert_that(
  nrow(targets_status) == 0,
  msg = "One or more outdated targets detected.")

# - Check code status (no uncommited changes should be present)
code_status <- tar_git_status_code()

assert_that(
  nrow(code_status) == 0,
  msg = "Code repo is not clean.")

# - Check that this was built from a known, reproducible docker image
#   (get_docker_tag() returns a placeholder starting with "unknown" instead
#   of erroring when run outside run.sh, e.g. in a dev container, so that
#   tar_make() stays runnable there -- but a release must not be published
#   without knowing which image produced it)
assert_that(
  !startsWith(image_tag, "unknown"),
  msg = paste(
    "image_tag is not a real docker image tag (got:", image_tag, "). This",
    "snapshot must come from a tar_make() run launched via run.sh with",
    "IMAGE_TAG set -- rerun the pipeline that way before snapshotting,",
    "rather than from an interactive dev-container session."
  ))

# - Check data versions
# Only need to check data files that are archived outside of this repo
# (ie, on figshare https://doi.org/10.6084/m9.figshare.19474316)
# If this fails, run content_id(ref_aln_archive) to obtain new hash.
ref_aln_hash <- "hash://sha256/d741b55e67e4b62e61f8a8e6e1c5a8849fcfa1ae78c4075d59008ef4d3428228" # nolint
assert_that(
  content_id(ref_aln_archive) == ref_aln_hash,
  msg = glue::glue("Contents of {ref_aln_archive} have changed; update hash")
)

# The restez db changes with every GenBank release, so its hash is computed
# here (and recorded in the ftol_data commit message below) rather than
# asserted against a hard-coded value that would need a hand edit + commit
# before every release. publish_figshare.R has already verified the uploaded
# FigShare copy against this same local file by checksum.
restez_sql_db_hash <- content_id(restez_sql_db_archive)

# - Check renv status (lock file is synchronized with library)
assert_that(
  isTRUE(renv::status()$synchronized),
  msg = "Renv lock file not in sync with library"
)

# Pull from origin ----
git_pull(repo = "ftol_data")

# Add files ----

# Write out CC0 license
write_cc0("ftol_data/LICENSE")

# Add files to commit
ftol_data_files <-
  path_file(
    c(
    # accessions
    acc_table_long_ftolr, acc_table_wide_ftolr,
    # taxonomy
    sanger_sampling_ftolr,
    match_results_ftolr,
    # trees
    plastome_tree_ftolr,
    sanger_ml_tree_ftolr, sanger_ml_tree_dated_ftolr,
    sanger_con_tree_ftolr, sanger_con_tree_dated_ftolr,
    # alignments
    sanger_alignment_ftolr, plastome_alignment_ftolr,
    plastome_parts_table_ftolr, sanger_parts_table_ftolr,
    # fossils
    con_fossil_calibration_tips_ftolr, ml_fossil_calibration_tips_ftolr,
    # README
    ftol_data_readme[[1]],
    "LICENSE"
    )
  )

added <- git_add(
  files = ftol_data_files,
  repo = "ftol_data"
)

# Commit changes and push ----

if (nrow(added) > 0) {
  # Format message:
  # commit hash of code repo
  # plus comment of code repo
  msg <- glue::glue("code={git_commit_info()$id}
  data_ref_aln={ref_aln_hash}
  data_restez_sql_db={restez_sql_db_hash}
  docker={image_tag}")
  # Commit
  git_commit(
    repo = "ftol_data",
    author = git_signature_default(),
    committer = git_signature_default(),
    message = msg
  )
  # Push -- only where a credential helper exists. The release image has no
  # `gh` (and runs as an unprivileged remapped user with no credentials), so
  # inside it the push is left to the host:
  #   git -C ftol_data push origin main
  if (nzchar(Sys.which("gh"))) {
    git_push(remote = "origin", repo = "ftol_data", verbose = TRUE)
  } else {
    message(
      "gh not found (expected inside the release container): committed but ",
      "NOT pushed. Push from the host with: ",
      "git -C ftol_data push origin main"
    )
  }
} else {
  print("No changes to add; nothing committed or pushed")
}
