#!/usr/bin/env Rscript
# Rule: annotation_resources -- download/refresh public gene annotation and
# gene-set collections (TERM2GENE) for the configured organism.
#
# Usage:
#   Rscript workflow/scripts/step_annotation.R --root <root> --species human \
#       [--organism-profile-b64 <json>] [--wikipathways-gmt <gmt>] [--force]

.argv <- commandArgs(trailingOnly = TRUE)
.root_idx <- which(.argv == "--root")
if (!length(.root_idx) || .root_idx == length(.argv)) stop("--root argument is required")
root <- normalizePath(.argv[.root_idx + 1L], winslash = "/", mustWork = TRUE)
source(file.path(root, "workflow", "scripts", "common.R"))
source(file.path(root, "workflow", "scripts", "annotation.R"))
source(file.path(root, "workflow", "scripts", "annotation_resources.R"))
args <- parse_cli(.argv)

species <- if (is.null(args[["species"]])) "" else args[["species"]]
org <- organism_from_cli(args, root, species)
force <- cli_flag(args, "force", default = FALSE)
gmt <- args[["wikipathways-gmt"]]
if (!is.null(gmt) && (toupper(gmt) %in% c("TRUE", "FALSE", "NULL", "NA") || !nzchar(gmt))) gmt <- NULL
if (!is.null(gmt) && !grepl("^(/|[A-Za-z]:)", gmt)) gmt <- file.path(root, gmt)

# Keep the resolved profile in the cache directory for debugging/auditing.
cache_dir <- organism_cache_dir(root, org)
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
org_hash <- tryCatch(
  digest::digest(list(
    org = org,
    custom_sources = custom_annotation_source_fingerprint(root, org)
  ), algo = "md5"),
  error = function(e) NULL
)
hash_file <- file.path(cache_dir, "organism_profile.md5")
old_hash <- if (file.exists(hash_file)) readLines(hash_file, warn = FALSE)[1] else NA_character_
if (!is.null(org_hash) && !identical(old_hash, org_hash)) {
  # Profile changed (or first run with hash tracking): rebuild annotation.tsv
  # from cached raw downloads instead of reusing the previous table.
  force <- TRUE
  writeLines(org_hash, hash_file)
}
tryCatch(write_json_file(org, file.path(cache_dir, "organism_profile.json")),
         error = function(e) NULL)

input_mode_meta <- decode_json_b64(args[["input-mode-b64"]])
mirna_cfg <- decode_json_b64(args[["mirna-annotation-b64"]])
if (identical(tolower(as.character(if (is.null(input_mode_meta$mode)) "" else input_mode_meta$mode)[1]), "mirna")) {
  build_mirna_annotation_resources(root, org, mirna_cfg = mirna_cfg, force = force)
} else {
  build_annotation_resources(root, org, gmt_path = gmt, force = force)
}
