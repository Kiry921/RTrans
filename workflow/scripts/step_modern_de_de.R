#!/usr/bin/env Rscript
# Rule: modern_de_de -- stage 2 of modern_de (issue #9).
# Runs DESeq2/apeglm, limma-voom, limma-trend, edgeR QL F-test and the
# two-sample descriptive log2FC table using the design state from
# modern_de_design.

.argv <- commandArgs(trailingOnly = TRUE)
.root_idx <- which(.argv == "--root")
if (!length(.root_idx) || .root_idx == length(.argv)) stop("--root argument is required")
root <- normalizePath(.argv[.root_idx + 1L], winslash = "/", mustWork = TRUE)
source(file.path(root, "workflow", "scripts", "common.R"))
source(file.path(root, "workflow", "scripts", "de_method_registry.R"))
source(file.path(root, "workflow", "scripts", "modern_de_shared.R"))
source(file.path(root, "workflow", "scripts", "modern_de_de_impl.R"))
source(file.path(root, "workflow", "scripts", "modern_de_correlation_impl.R"))
args <- parse_cli(.argv)
ctx <- modern_de_parse_context(root, args, require_organism = FALSE)

design_state <- modern_de_read_state(ctx$state_dir, "design")
modern_de_assert_state(design_state, "design", ctx$model, ctx$slug)

# Stage outputs into a sibling directory; canonical DE tables, state, stage
# manifest and the upstream manifest are untouched until commit (issue #63).
tx <- stage_tx_begin(ctx$out_dir, state_dir = ctx$state_dir,
                     mode = "merge", state_mode = "merge",
                     owned_patterns = "^de_(deseq2_(apeglm|mle)|limma_voom|limma_trend|edger_ql|log2fc_only|correlation)\\.tsv$")
ctx_run <- ctx
ctx_run$out_dir <- tx$staging_out_dir
ctx_run$canonical_out_dir <- tx$out_dir
ctx_run$read_out_dir <- tx$out_dir
ctx_run$state_dir <- tx$staging_state_dir
tryCatch({
  modern_de_de_stage(ctx_run, design_state)
  stage_tx_commit(tx)
}, error = function(e) {
  stage_tx_abort(tx)
  stop(e)
})
