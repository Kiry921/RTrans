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
source(file.path(root, "workflow", "scripts", "de_method_registry.R"))
source(file.path(root, "workflow", "scripts", "modern_de_shared.R"))
source(file.path(root, "workflow", "scripts", "modern_de_design_impl.R"))
args <- parse_cli(.argv)
ctx <- modern_de_parse_context(root, args, require_organism = TRUE)

# The design stage is upstream of every other modern_de stage.  It runs in a
# staging directory and commits only after validation/computation succeeds
# (issue #63): a failed rerun leaves the previous outputs, stage manifests and
# RDS state untouched.  On success the canonical output/state directories are
# replaced atomically, which also removes stale DE/gene-set/plot artifacts from
# previous design/counts/config runs.
tx <- stage_tx_begin(ctx$out_dir, state_dir = ctx$state_dir,
                     mode = "replace", state_mode = "replace")
ctx_run <- ctx
ctx_run$out_dir <- tx$staging_out_dir
ctx_run$canonical_out_dir <- tx$out_dir
ctx_run$read_out_dir <- tx$out_dir
ctx_run$state_dir <- tx$staging_state_dir
tryCatch({
  modern_de_design_stage(ctx_run)
  stage_tx_commit(tx)
}, error = function(e) {
  stage_tx_abort(tx)
  stop(e)
})
