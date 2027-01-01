#!/usr/bin/env Rscript
# Rule: modern_de -- modern differential expression, gene set analyses and
# diagnostic plots for one model (independent of the legacy pipeline).
#
# The pipeline is split into independently rerunnable Snakemake stages
# (issue #9):
#   * modern_de_design    (step_modern_de_design.R / modern_de_design_impl.R)
#   * modern_de_de        (step_modern_de_de.R / modern_de_de_impl.R)
#   * modern_de_genesets  (step_modern_de_genesets.R / modern_de_genesets_impl.R)
#   * modern_de_plots     (step_modern_de_plots.R / modern_de_plots_impl.R)
#   * modern_de           (step_modern_de_manifest.R / modern_de_manifest_impl.R)
#
# This script remains the backward-compatible monolithic entry point: it
# cleans the output directory and runs the same stage functions in-process,
# producing identical canonical files and the same modern_de.manifest.json
# contract for direct CLI callers/tests.
#
# Analyses (controlled by --features, comma separated):
#   deseq2       DESeq2 + apeglm LFC shrinkage
#   limma_voom   limma-voom
#   limma_trend  limma-trend on log2-CPM
#   edger_ql     edgeR quasi-likelihood GLM F-test (TMM + robust dispersion)
#   fgsea        fast GSEA (MSigDB collections, default: H)
#   gsva         GSVA scores (MSigDB collections)
#   ssgsea       ssGSEA scores (MSigDB collections)
#   camera       opt-in correlation-aware competitive gene-set test (edgeR/limma)
#   fry          opt-in rotation-based competitive gene-set test (edgeR/limma)
#   roast        opt-in self-contained rotation gene-set test (edgeR/limma)
#   kegga        opt-in ORA-like KEGG pathway over-representation test
#   goana        opt-in ORA-like GO over-representation test
#   plots        volcano / MA plots for DE results
#
# Inputs: results/CPMs.tsv (normalized CPMs and filtered gene set), config
# samples table, raw counts files, cached species annotation.
# Outputs: results/models/<slug>/modern/*.tsv, plots/*.png|pdf, stages/*.manifest.json,
# modern_de.manifest.json.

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
source(file.path(root, "workflow", "scripts", "modern_de_de_impl.R"))
source(file.path(root, "workflow", "scripts", "modern_de_correlation_impl.R"))
source(file.path(root, "workflow", "scripts", "modern_de_genesets_impl.R"))
source(file.path(root, "workflow", "scripts", "modern_de_plots_impl.R"))
source(file.path(root, "workflow", "scripts", "modern_de_manifest_impl.R"))
args <- parse_cli(.argv)
ctx <- modern_de_parse_context(root, args, require_organism = TRUE)

# Run all stages in a staging output/state directory and swap the canonical
# directories only after the complete pipeline succeeds (issue #63).  A failed
# monolithic rerun (validation/model error) preserves previous outputs,
# manifests and RDS state; successful runs still drop stale files/configs.
tx <- stage_tx_begin(ctx$out_dir, state_dir = ctx$state_dir,
                     mode = "replace", state_mode = "replace")
ctx_run <- ctx
ctx_run$out_dir <- tx$staging_out_dir
ctx_run$canonical_out_dir <- tx$out_dir
ctx_run$read_out_dir <- tx$staging_out_dir
ctx_run$state_dir <- tx$staging_state_dir
tryCatch({
  modern_de_require_packages(ctx_run$features, ctx_run$org)
  design_state <- modern_de_design_stage(ctx_run)
  de_state <- modern_de_de_stage(ctx_run, design_state)
  genesets_state <- modern_de_genesets_stage(ctx_run, design_state, de_state)
  plots_state <- modern_de_plots_stage(ctx_run, design_state, de_state)
  modern_de_manifest_stage(ctx_run, design_state, de_state, genesets_state, plots_state)
  stage_tx_commit(tx)
}, error = function(e) {
  stage_tx_abort(tx)
  stop(e)
})
