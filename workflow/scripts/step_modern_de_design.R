#!/usr/bin/env Rscript
# Rule: modern_de_design -- stage 1 of modern_de (issue #9).
# Validates the sample table/model design and raw counts, computes or aligns
# CPMs, loads annotation, writes cpm_matrix.tsv, the design state and
# stages/modern_de_design.manifest.json.

.argv <- commandArgs(trailingOnly = TRUE)
.root_idx <- which(.argv == "--root")
if (!length(.root_idx) || .root_idx == length(.argv)) stop("--root argument is required")
root <- normalizePath(.argv[.root_idx + 1L], winslash = "/", mustWork = TRUE)
source(file.path(root, "workflow", "scripts", "common.R"))
source(file.path(root, "workflow", "scripts", "annotation.R"))
source(file.path(root, "workflow", "scripts", "count_io.R"))
source(file.path(root, "workflow", "scripts", "count_cache.R"))
source(file.path(root, "workflow", "scripts", "modern_de_shared.R"))
source(file.path(root, "workflow", "scripts", "modern_de_design_impl.R"))
args <- parse_cli(.argv)
ctx <- modern_de_parse_context(root, args, require_organism = TRUE)

# The design stage is upstream of every other modern_de stage: cleaning stale
# outputs here guarantees no old DE/gene-set/plot artifacts survive after a
# design/counts/config change.  Downstream stages are rerun by Snakemake once
# the design state/manifest changes.
removed_stale <- clean_output_dir(ctx$out_dir)
if (dir.exists(ctx$state_dir)) unlink(ctx$state_dir, recursive = TRUE, force = TRUE)
dir.create(ctx$out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(ctx$out_dir, "plots"), recursive = TRUE, showWarnings = FALSE)
if (length(removed_stale)) {
  log_msg("modern_de", sprintf("Removed %d stale output entries from %s", length(removed_stale), ctx$out_dir))
}

modern_de_design_stage(ctx)
