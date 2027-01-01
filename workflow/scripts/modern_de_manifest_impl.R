# Stage 5 / finalizer (modern_de): validates stage states/manifests and writes
# the backward-compatible results/models/<slug>/modern/modern_de.manifest.json
# by aggregating the design, DE, gene-set and plot stages (issue #9).

modern_de_stage_meta_entry <- function(out_dir, stage, model, slug) {
  p <- modern_de_stage_manifest_path(out_dir, stage)
  if (!file.exists(p)) {
    stop(sprintf("modern_de stage manifest missing for '%s': %s", stage, p), call. = FALSE)
  }
  sm <- modern_de_read_stage_manifest(out_dir, stage)
  first_chr <- function(x) {
    v <- as.character(unlist(x, use.names = FALSE))
    if (!length(v)) "" else v[1]
  }
  if (!identical(first_chr(sm$model), as.character(model)) ||
      !identical(first_chr(sm$slug), as.character(slug))) {
    stop(sprintf("modern_de stage manifest '%s' does not match model/slug (%s/%s)",
                 stage, model, slug), call. = FALSE)
  }
  list(
    stage = stage,
    manifest = sprintf("stages/modern_de_%s.manifest.json", stage),
    status = first_chr(sm$status),
    files = as.list(as.character(unlist(sm$files, use.names = FALSE)))
  )
}

modern_de_manifest_stage <- function(ctx, design_state, de_state, genesets_state, plots_state) {
  list2env(design_state, envir = environment())
  model <- design_state$model
  slug <- design_state$slug
  out_dir <- if (!is.null(ctx$out_dir)) ctx$out_dir else design_state$out_dir

  stage_states <- list(design = design_state, de = de_state,
                       genesets = genesets_state, plots = plots_state)
  for (st in names(stage_states)) {
    modern_de_assert_state(stage_states[[st]], st, model, slug)
  }

  stage_meta <- lapply(c("design", "de", "genesets", "plots"), function(st) {
    modern_de_stage_meta_entry(out_dir, st, model, slug)
  })

  produced <- as.character(unlist(list(
    design_state$produced, de_state$produced,
    genesets_state$produced, plots_state$produced
  ), use.names = FALSE))
  produced <- unique(produced[nzchar(produced)])

  collection_status_df <- genesets_state$collection_status_rows
  if (is.null(collection_status_df) || !is.data.frame(collection_status_df)) {
    collection_status_df <- data.frame()
  }
  collections <- if (nrow(collection_status_df)) {
    split(collection_status_df, seq_len(nrow(collection_status_df)))
  } else {
    list()
  }

  two_sample_groups <- de_state$two_sample_groups
  deseq2_shrinkage <- de_state$deseq2_shrinkage
  de_methods_run <- as.character(unlist(de_state$de_methods_run, use.names = FALSE))
  denull <- function(x) if (is.null(x)) NA_character_ else x
  edger_ql_info <- de_state$edger_ql
  edger_ql_version <- de_state$edger_ql_version
  edger_ql_output_file <- de_state$edger_ql_output_file
  edger_ql_effect <- de_state$edger_ql_effect
  edger_ql_coefficient <- de_state$edger_ql_coefficient
  edger_ql_contrast <- de_state$edger_ql_contrast
  msigdb_state <- genesets_state$msigdb
  msigdb_species <- if (!is.null(genesets_state$msigdb_species)) {
    genesets_state$msigdb_species
  } else if (is.list(msigdb_state) && !is.null(msigdb_state$species)) {
    msigdb_state$species
  } else NA_character_
  msigdbr_database_mode <- if (!is.null(genesets_state$msigdbr_database_mode)) {
    genesets_state$msigdbr_database_mode
  } else if (is.list(msigdb_state) && !is.null(msigdb_state$database_mode)) {
    msigdb_state$database_mode
  } else NA_character_
  analysis_method <- if (!is.null(de_state$analysis_method)) {
    de_state$analysis_method
  } else if (!is.null(design_state$analysis_method)) {
    design_state$analysis_method
  } else if (isTRUE(two_sample_mode)) {
    "two_sample_log2fc_only"
  } else {
    "deseq2/limma"
  }
  correlation_info <- de_state$correlation

  # Tested-gene universe is the set of genes in the filtered count matrix that
  # all DE methods test (rows of counts_nz == rows of every DE table).  Record
  # its deterministic hash so cross-model comparisons can verify membership
  # instead of relying on counts alone (issue #39).
  if (is.null(design_state$counts_nz) || is.null(rownames(design_state$counts_nz))) {
    stop("modern_de manifest: design state has no counts_nz gene universe; rerun the design stage",
         call. = FALSE)
  }
  universe_info <- modern_de_gene_universe_info(rownames(design_state$counts_nz))
  model_overrides_extra <- if (!is.null(ctx$model_overrides)) {
    list(model_overrides = ctx$model_overrides)
  } else {
    list()
  }

  manifest_extra <- list(
    slug = slug,
    organism = org$code,
    organism_name = if (is.null(org$name)) "" else as.character(org$name),
    method = analysis_method,
    n_samples_used = nrow(meta2),
    features = as.list(de_state$features),
    de_methods_run = as.list(de_methods_run),
    gene_sets = as.list(genesets_state$gene_set_collections),
    design_formula = design_formula_str,
    design_formula_used = design_formula_used,
    design_columns = as.list(colnames(design)),
    formula_source = formula_source,
    predictors = as.list(predictors),
    predictor_map = as.list(predictor_safe),
    predictor_info = predictor_info,
    reference_levels = if (length(ref_levels)) as.list(ref_levels) else list(),
    coefficient = if (!is.null(coef_col)) coef_col else NA_character_,
    limma_effect = if (!is.null(contrast_info)) {
      paste0(contrast_info$factor, ":", contrast_info$numerator, "_vs_", contrast_info$denominator)
    } else coef_col,
    deseq2_coefficient = if (!is.null(de_state$deseq2_coef_name)) de_state$deseq2_coef_name else NA_character_,
    deseq2_contrast = if (!is.null(de_state$deseq2_contrast_used)) as.list(de_state$deseq2_contrast_used) else NA_character_,
    deseq2_output_file = if (!is.null(de_state$deseq2_output_file)) de_state$deseq2_output_file else NA_character_,
    deseq2_shrinkage = if (!is.null(deseq2_shrinkage)) deseq2_shrinkage else NA_character_,
    de_methods_run = as.list(if (!is.null(de_state$de_methods_run)) de_state$de_methods_run else character()),
    limma_normalization = if (!is.null(de_state$limma_normalization)) de_state$limma_normalization else NA_character_,
    software_versions = if (!is.null(de_state$software_versions)) de_state$software_versions else list(),
    edger_ql = denull(edger_ql_info),
    edger_ql_version = denull(edger_ql_version),
    edger_ql_output_file = denull(edger_ql_output_file),
    edger_ql_effect = denull(edger_ql_effect),
    edger_ql_coefficient = denull(edger_ql_coefficient),
    edger_ql_contrast = denull(edger_ql_contrast),
    counts_validation = counts_validation,
    counts_cache = if (!is.null(counts_cache)) counts_cache else NA_character_,
    legacy_cpm_alignment = if (!is.null(legacy_cpm_alignment)) legacy_cpm_alignment else NA_character_,
    contrast = if (!is.null(contrast_info)) contrast_info else NA_character_,
    two_sample_groups = if (!is.null(two_sample_groups)) two_sample_groups else NA_character_,
    effect_description = de_state$effect_description,
    effect_estimable = if (exists("effect_estimable", inherits = FALSE)) isTRUE(effect_estimable) else TRUE,
    paired = if (exists("paired_info", inherits = FALSE) && !is.null(paired_info)) paired_info else list(configured = FALSE),
    samples_used = as.list(rownames(meta2)),
    counts_source = counts_source,
    input_mode = if (exists("input_mode", inherits = FALSE)) input_mode else list(mode = "mrna"),
    annotation_status = if (exists("annotation_status", inherits = FALSE)) annotation_status else NA_character_,
    feature_label = if (exists("input_mode", inherits = FALSE) &&
                         is.list(input_mode) &&
                         identical(as.character(input_mode$mode)[1], "mirna")) "gene -> miRNA" else "gene",
    n_genes_input = n_genes_input,
    n_genes_tested = n_genes_tested,
    gene_universe_hash = universe_info$gene_universe_hash,
    gene_universe_hash_algorithm = universe_info$gene_universe_hash_algorithm,
    gene_universe_size = universe_info$gene_universe_size,
    gene_universe_definition = universe_info$gene_universe_definition,
    collections = collections,
    geneset_settings = if (!is.null(genesets_state$geneset_settings)) {
      genesets_state$geneset_settings
    } else NA_character_,
    msigdb = if (!is.null(msigdb_state)) msigdb_state else NA_character_,
    msigdb_species = msigdb_species,
    msigdbr_database_mode = msigdbr_database_mode,
    created_files = as.list(produced),
    stages = stage_meta
  )
  if (!is.null(correlation_info)) {
    manifest_extra$analysis_mode <- "correlation"
    manifest_extra$correlation <- correlation_info
    manifest_extra$correlation_output_file <- "de_correlation.tsv"
  }
  write_manifest(
    file.path(out_dir, "modern_de.manifest.json"),
    step = "modern_de",
    model = model,
    files = as.list(produced),
    extra = c(manifest_extra, model_overrides_extra)
  )
  log_msg("modern_de", sprintf("Done: %d files in %s", length(produced), out_dir))
  invisible(file.path(out_dir, "modern_de.manifest.json"))
}
