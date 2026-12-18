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
#   fgsea        fast GSEA (MSigDB collections, default: H)
#   gsva         GSVA scores (MSigDB collections)
#   ssgsea       ssGSEA scores (MSigDB collections)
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
source(file.path(root, "workflow", "scripts", "modern_de_shared.R"))
source(file.path(root, "workflow", "scripts", "modern_de_design_impl.R"))
source(file.path(root, "workflow", "scripts", "modern_de_de_impl.R"))
source(file.path(root, "workflow", "scripts", "modern_de_genesets_impl.R"))
source(file.path(root, "workflow", "scripts", "modern_de_plots_impl.R"))
source(file.path(root, "workflow", "scripts", "modern_de_manifest_impl.R"))
args <- parse_cli(.argv)
ctx <- modern_de_parse_context(root, args, require_organism = TRUE)

out_dir <- ctx$out_dir
state_dir <- ctx$state_dir
# Remove stale outputs from previous runs/configs before writing new results;
# reports only use files listed in the manifest.
removed_stale <- clean_output_dir(out_dir)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "plots"), recursive = TRUE, showWarnings = FALSE)
if (dir.exists(state_dir)) unlink(state_dir, recursive = TRUE, force = TRUE)
if (length(removed_stale)) {
  log_msg("modern_de", sprintf("Removed %d stale output entries from %s", length(removed_stale), out_dir))
}

modern_de_require_packages(ctx$features, ctx$org)

design_state <- modern_de_design_stage(ctx)
de_state <- modern_de_de_stage(ctx, design_state)
genesets_state <- modern_de_genesets_stage(ctx, design_state, de_state)
plots_state <- modern_de_plots_stage(ctx, design_state, de_state)
modern_de_manifest_stage(ctx, design_state, de_state, genesets_state, plots_state)
