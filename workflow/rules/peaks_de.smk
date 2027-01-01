# Rule: peaks_de -- opt-in standalone peak-level differential expression with
# peak-to-gene aggregation (#89).
#
# Reads the `peaks_de:` configuration (peak abundance table, genome GTF,
# recombination of existing or explicit peak models), writes only under
# results/peaks_de/:
#   * peaks_de/peaks_de.manifest.json, peaks_de_summary.tsv,
#   * peak_gene_mapping.tsv, unmapped_peaks.tsv, multi_mapping_peaks.tsv,
#     overlapping_peaks.tsv,
#   * models/<slug>/peak_de_<method>.tsv, gene_aggregated_<method>*.tsv,
#     enrichment_input*.tsv and peaks_de_model.manifest.json.
# Does not modify default RNA-seq inputs/outputs; absent/disabled config
# leaves the default workflow unchanged.

rule peaks_de:
    input:
        unpack(peaks_de_inputs),
    output:
        manifest = norm_smk_path(os.path.join(RESULTS, "peaks_de", "peaks_de.manifest.json")),
    params:
        root = ROOT,
        results_dir = RESULTS,
        out_dir = _root_path(os.path.join(RESULTS, "peaks_de")),
        config = os.path.join(ROOT, "config", "config.yaml"),
        config_b64 = effective_config_b64(),
        log_file = os.path.join(LOGS, "peaks_de.log"),
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("peaks_de_mem_mb", 4000),
    benchmark:
        os.path.join(LOGS, "benchmarks", "peaks_de.tsv")
    log:
        os.path.join(LOGS, "peaks_de.log"),
    shell:
        """
        mkdir -p "$(dirname {params.log_file:q})"
        python3 workflow/scripts/peaks_de.py --root {params.root:q} --results-dir {params.results_dir:q} --out-dir {params.out_dir:q} --config {params.config:q} --config-b64 {params.config_b64:q} > {params.log_file:q} 2>&1
        test -s {output.manifest:q}
        """
