# Rule: merged_models -- opt-in conservative merged-model consensus tables (#82).
#
# Reads only active modern_de manifests/tables for configured members and the
# declarative `merged_models:` config, applies compatibility guards (inferential
# methods, manifest-declared tables, contrast orientation, gene identifier
# space, methods comparability) and writes:
#   * results/merged_models/merged_models.manifest.json,
#   * results/merged_models/merged_models_summary.tsv,
#   * results/merged_models/<id>/merged_de.tsv (when compatible and non-empty),
#   * results/merged_models/<id>/merged_de.manifest.json.
# Does not modify any member model output.

rule merged_models:
    input:
        unpack(merged_models_inputs),
    output:
        manifest = norm_smk_path(os.path.join(RESULTS, "merged_models", "merged_models.manifest.json")),
    params:
        root = ROOT,
        results_dir = RESULTS,
        config = os.path.join(ROOT, "config", "config.yaml"),
        out_dir = _root_path(os.path.join(RESULTS, "merged_models")),
        config_b64 = effective_config_b64(),
        models_b64 = gene_panels_models_b64(),
        log_file = os.path.join(LOGS, "merged_models.log"),
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("merged_models_mem_mb", 4000),
    benchmark:
        os.path.join(LOGS, "benchmarks", "merged_models.tsv")
    log:
        os.path.join(LOGS, "merged_models.log"),
    shell:
        """
        mkdir -p "$(dirname {params.log_file:q})"
        python3 workflow/scripts/merged_models.py --root {params.root:q} --results-dir {params.results_dir:q} --out-dir {params.out_dir:q} --config {params.config:q} --config-b64 {params.config_b64:q} --models-b64 {params.models_b64:q} > {params.log_file:q} 2>&1
        test -s {output.manifest:q}
        """
