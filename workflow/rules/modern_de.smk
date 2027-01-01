# Rules: modern_de -- modern DE / gene set / plot stack for one model.
# Organism-independent: reads CPMs (legacy Prepare for model organisms) or
# computes CPMs from raw counts (plants/fungi/yeast), the configured count
# files, the sample table and the cached organism annotation.
#
# Issue #9: the monolithic step is split into independently rerunnable stages:
#   modern_de_design    design/data/counts/CPM + annotation
#   modern_de_de        DE methods (DESeq2+apeglm, limma-voom, limma-trend,
#                       edgeR QL F-test, two-sample descriptive log2FC table)
#   modern_de_genesets  fgsea / GSVA / ssGSEA
#   modern_de_plots     volcano / MA / two-sample log2FC plots
#   modern_de           final comparison/manifest aggregation (compatible
#                       modern_de.manifest.json contract)
#
# The design stage is the only one reading the raw experiment inputs; DE reads
# only the design state, gene sets read design+DE, plots read design+DE (never
# gene sets), and the manifest stage reads all stage states.  Each rule lists
# exactly the R scripts/helpers it sources, so touching plot code never reruns
# design/DE/gene sets and touching DE code never recomputes CPMs/design.

def modern_de_de_inputs(wildcards):
    inputs = {
        "design_state": modern_de_stage_state(wildcards.model, "design"),
        "design_manifest": modern_de_stage_manifest(wildcards.model, "design"),
        "scripts": norm_smk_paths(script_list(
            "step_modern_de_de.R", "de_method_registry.R", "modern_de_shared.R",
            "modern_de_de_impl.R", "modern_de_correlation_impl.R", "common.R",
        )),
    }
    corr_pre = model_correlation_precomputed_inputs(wildcards.model)
    if corr_pre:
        inputs["correlation_precomputed"] = corr_pre
    return inputs


def modern_de_genesets_inputs(wildcards):
    inputs = {
        "design_state": modern_de_stage_state(wildcards.model, "design"),
        "design_manifest": modern_de_stage_manifest(wildcards.model, "design"),
        "de_state": modern_de_stage_state(wildcards.model, "de"),
        "de_manifest": modern_de_stage_manifest(wildcards.model, "de"),
        "scripts": norm_smk_paths(script_list(
            "step_modern_de_genesets.R", "modern_de_shared.R",
            "modern_de_genesets_impl.R", "common.R", "annotation.R",
        )),
    }
    if (plan_step_state("annotation_resources") or {}).get("enabled"):
        inputs["annotation"] = norm_smk_path(ANNOTATION_MANIFEST)
    return inputs


def modern_de_plots_inputs(wildcards):
    return {
        "design_state": modern_de_stage_state(wildcards.model, "design"),
        "design_manifest": modern_de_stage_manifest(wildcards.model, "design"),
        "de_state": modern_de_stage_state(wildcards.model, "de"),
        "de_manifest": modern_de_stage_manifest(wildcards.model, "de"),
        "scripts": norm_smk_paths(script_list(
            "step_modern_de_plots.R", "modern_de_shared.R",
            "modern_de_plots_impl.R", "common.R",
        )),
    }


def modern_de_final_inputs(wildcards):
    slug = wildcards.model
    inputs = {
        "config": norm_smk_path(os.path.join(ROOT, "config", "config.yaml")),
        "scripts": norm_smk_paths(script_list(
            "step_modern_de_manifest.R", "modern_de_shared.R",
            "modern_de_manifest_impl.R", "common.R",
        )),
    }
    for stage in ("design", "de", "genesets", "plots"):
        inputs[f"{stage}_state"] = modern_de_stage_state(slug, stage)
        inputs[f"{stage}_manifest"] = modern_de_stage_manifest(slug, stage)
    return inputs


rule modern_de_design:
    input:
        unpack(modern_de_inputs),
    output:
        state = modern_de_stage_state("{model}", "design"),
        stage_manifest = modern_de_stage_manifest("{model}", "design"),
    params:
        cmd = rscript("step_modern_de_design.R"),
        results_dir = RESULTS,
        species = config["species"],
        organism_b64 = ORGANISM_B64,
        input_mode_b64 = input_mode_b64(),
        model_name = lambda wildcards: SLUG_TO_MODEL[wildcards.model],
        model_spec_b64 = lambda wildcards: model_spec_b64(wildcards.model),
        paired_b64 = paired_config_b64(),
        samples = config["samples"],
        counts_dir = config.get("counts", {}).get("dir", "counts_data"),
        counts_suffix = config.get("counts", {}).get("suffix", ".txt"),
        counts_table = config.get("counts", {}).get("table") or "null",
        merge_sep = merge_samples_separator() or "none",
        fractional_policy = config.get("counts", {}).get("fractional_policy", "reject"),
        counts_cache = counts_cache_mode(),
        counts_cache_auto_max_bytes = counts_cache_auto_max_bytes(),
        tmpdir = os.path.join(ROOT, "resources", "tmp"),
    threads: config.get("resources", {}).get("modern_de_threads", 1)
    resources:
        mem_mb = config.get("resources", {}).get("modern_de_mem_mb", 16000),
    benchmark:
        os.path.join(LOGS, "benchmarks", "models", "{model}", "modern_de_design.tsv")
    log:
        os.path.join(LOGS, "models", "{model}", "modern_de_design.log"),
    shell:
        """
        mkdir -p "{params.tmpdir}" "{LOGS}/models/{wildcards.model}"
        TMPDIR={params.tmpdir:q} {params.cmd} --results-dir {params.results_dir:q} --species {params.species:q} --organism-profile-b64 {params.organism_b64} --input-mode-b64 {params.input_mode_b64:q} --model {params.model_name:q} --slug {wildcards.model:q} --model-spec-b64 {params.model_spec_b64:q} --paired-b64 {params.paired_b64:q} --samples {params.samples:q} --counts-dir {params.counts_dir:q} --counts-suffix {params.counts_suffix:q} --counts-table {params.counts_table:q} --merge-separator {params.merge_sep:q} --fractional-policy {params.fractional_policy:q} --counts-cache {params.counts_cache:q} --counts-cache-auto-max-bytes {params.counts_cache_auto_max_bytes} > {log:q} 2>&1
        """


rule modern_de_de:
    input:
        unpack(modern_de_de_inputs),
    output:
        state = modern_de_stage_state("{model}", "de"),
        stage_manifest = modern_de_stage_manifest("{model}", "de"),
    params:
        cmd = rscript("step_modern_de_de.R"),
        results_dir = RESULTS,
        model_name = lambda wildcards: SLUG_TO_MODEL[wildcards.model],
        features = lambda wildcards: ",".join(modern_de_features(wildcards.model)),
        tmpdir = os.path.join(ROOT, "resources", "tmp"),
    threads: config.get("resources", {}).get("modern_de_threads", 1)
    resources:
        mem_mb = config.get("resources", {}).get("modern_de_mem_mb", 16000),
    benchmark:
        os.path.join(LOGS, "benchmarks", "models", "{model}", "modern_de_de.tsv")
    log:
        os.path.join(LOGS, "models", "{model}", "modern_de_de.log"),
    shell:
        """
        mkdir -p "{params.tmpdir}" "{LOGS}/models/{wildcards.model}"
        TMPDIR={params.tmpdir:q} {params.cmd} --results-dir {params.results_dir:q} --model {params.model_name:q} --slug {wildcards.model:q} --features {params.features:q} > {log:q} 2>&1
        """


rule modern_de_genesets:
    input:
        unpack(modern_de_genesets_inputs),
    output:
        state = modern_de_stage_state("{model}", "genesets"),
        stage_manifest = modern_de_stage_manifest("{model}", "genesets"),
    params:
        cmd = rscript("step_modern_de_genesets.R"),
        results_dir = RESULTS,
        model_name = lambda wildcards: SLUG_TO_MODEL[wildcards.model],
        features = lambda wildcards: ",".join(modern_de_features(wildcards.model)),
        gene_sets = lambda wildcards: (",".join(modern_gene_sets(wildcards.model)) or "none"),
        tmpdir = os.path.join(ROOT, "resources", "tmp"),
    threads: config.get("resources", {}).get("modern_de_threads", 1)
    resources:
        mem_mb = config.get("resources", {}).get("modern_de_mem_mb", 16000),
    benchmark:
        os.path.join(LOGS, "benchmarks", "models", "{model}", "modern_de_genesets.tsv")
    log:
        os.path.join(LOGS, "models", "{model}", "modern_de_genesets.log"),
    shell:
        """
        mkdir -p "{params.tmpdir}" "{LOGS}/models/{wildcards.model}"
        TMPDIR={params.tmpdir:q} {params.cmd} --results-dir {params.results_dir:q} --model {params.model_name:q} --slug {wildcards.model:q} --features {params.features:q} --gene-sets {params.gene_sets:q} > {log:q} 2>&1
        """


rule modern_de_plots:
    input:
        unpack(modern_de_plots_inputs),
    output:
        state = modern_de_stage_state("{model}", "plots"),
        stage_manifest = modern_de_stage_manifest("{model}", "plots"),
    params:
        cmd = rscript("step_modern_de_plots.R"),
        results_dir = RESULTS,
        model_name = lambda wildcards: SLUG_TO_MODEL[wildcards.model],
        features = lambda wildcards: ",".join(modern_de_features(wildcards.model)),
        tmpdir = os.path.join(ROOT, "resources", "tmp"),
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("modern_de_plots_mem_mb", 4000),
    benchmark:
        os.path.join(LOGS, "benchmarks", "models", "{model}", "modern_de_plots.tsv")
    log:
        os.path.join(LOGS, "models", "{model}", "modern_de_plots.log"),
    shell:
        """
        mkdir -p "{params.tmpdir}" "{LOGS}/models/{wildcards.model}"
        TMPDIR={params.tmpdir:q} {params.cmd} --results-dir {params.results_dir:q} --model {params.model_name:q} --slug {wildcards.model:q} --features {params.features:q} > {log:q} 2>&1
        """


rule modern_de:
    input:
        unpack(modern_de_final_inputs),
    output:
        manifest = os.path.join(RESULTS, "models", "{model}", "modern", "modern_de.manifest.json"),
    params:
        cmd = rscript("step_modern_de_manifest.R"),
        results_dir = RESULTS,
        model_name = lambda wildcards: SLUG_TO_MODEL[wildcards.model],
        features = lambda wildcards: ",".join(modern_de_features(wildcards.model)),
        gene_sets = lambda wildcards: (",".join(modern_gene_sets(wildcards.model)) or "none"),
        model_overrides_b64 = lambda wildcards: model_overrides_manifest_b64(wildcards.model),
        tmpdir = os.path.join(ROOT, "resources", "tmp"),
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("modern_de_manifest_mem_mb", 2000),
    benchmark:
        os.path.join(LOGS, "benchmarks", "models", "{model}", "modern_de.tsv")
    log:
        os.path.join(LOGS, "models", "{model}", "modern_de.log"),
    shell:
        """
        mkdir -p "{params.tmpdir}" "{LOGS}/models/{wildcards.model}"
        TMPDIR={params.tmpdir:q} {params.cmd} --results-dir {params.results_dir:q} --model {params.model_name:q} --slug {wildcards.model:q} --features {params.features:q} --gene-sets {params.gene_sets:q} --model-overrides-b64 {params.model_overrides_b64:q} > {log:q} 2>&1
        """
