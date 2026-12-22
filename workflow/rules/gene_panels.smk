# Rule: gene_panels -- opt-in thematic gene-panel Excel workbooks and TSVs.
#
# Reads ONLY active manifest-declared outputs: per-model modern_de manifests
# (DE + FGSEA), optional enrichplot manifests (ORA), optional gene_families
# manifest, organism annotation cache and configured custom gene-set files.
# Writes results/gene_panels/{gene_panels.manifest.json, README.txt,
# <panel>.xlsx, <panel>_*.tsv(.gz)}.  Disabled by default; enable with
# `steps.gene_panels: true` or `gene_panels.enabled: true` and optional
# `gene_panels:` options.

rule gene_panels:
    input:
        unpack(gene_panels_inputs),
    output:
        manifest = norm_smk_path(os.path.join(
            RESULTS, "gene_panels", "gene_panels.manifest.json"
        )),
    params:
        root = ROOT,
        results_dir = RESULTS,
        config = os.path.join(ROOT, "config", "config.yaml"),
        out_dir = _root_path(os.path.join(RESULTS, "gene_panels")),
        config_b64 = effective_config_b64(),
        models_b64 = gene_panels_models_b64(),
        log_file = os.path.join(LOGS, "gene_panels.log"),
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("gene_panels_mem_mb", 4000),
    benchmark:
        os.path.join(LOGS, "benchmarks", "gene_panels.tsv")
    script:
        os.path.join(SCRIPTS_DIR, "rule_gene_panels.py")
