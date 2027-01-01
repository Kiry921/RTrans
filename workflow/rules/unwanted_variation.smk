# Rule: unwanted_variation -- opt-in unwanted-variation factor (UVF)
# correction with before/after diagnostics (issue #81).
#
# Opt-in: runs only when a `unwanted_variation:` configuration block is
# present and steps.unwanted_variation is not false.  The configured factors
# TSV is a declared input when enabled.  Canonical raw counts, normalized
# expression and default DE outputs are never modified: correction and all
# diagnostics/optional corrected DE are written only under
# results/unwanted_variation/ with manifest status/provenance and an isolated
# exploratory corrected branch marked variant: uvf.

rule unwanted_variation:
    input:
        unpack(unwanted_variation_inputs),
        counts = counts_inputs,
    output:
        manifest = os.path.join(RESULTS, "unwanted_variation", "unwanted_variation.manifest.json"),
        html = os.path.join(RESULTS, "unwanted_variation", "unwanted_variation.html"),
        samples = os.path.join(RESULTS, "unwanted_variation", "unwanted_variation_samples.tsv"),
        factors = os.path.join(RESULTS, "unwanted_variation", "unwanted_variation_factors.tsv"),
        sample_associations = os.path.join(
            RESULTS, "unwanted_variation", "unwanted_variation_sample_associations.tsv"
        ),
        associations = os.path.join(RESULTS, "unwanted_variation", "unwanted_variation_associations.tsv"),
        gene_statistics = os.path.join(
            RESULTS, "unwanted_variation", "unwanted_variation_gene_statistics.tsv"
        ),
        corrected_log_cpm = os.path.join(
            RESULTS, "unwanted_variation", "unwanted_variation_corrected_log_cpm.tsv"
        ),
        corrected_cpm = os.path.join(
            RESULTS, "unwanted_variation", "unwanted_variation_corrected_cpm.tsv"
        ),
        pca = os.path.join(RESULTS, "unwanted_variation", "unwanted_variation_pca.tsv"),
        pca_samples = os.path.join(
            RESULTS, "unwanted_variation", "unwanted_variation_pca_samples.tsv"
        ),
        mds = os.path.join(RESULTS, "unwanted_variation", "unwanted_variation_mds.tsv"),
        dimension_summary = os.path.join(
            RESULTS, "unwanted_variation", "unwanted_variation_dimension_summary.tsv"
        ),
        methods = os.path.join(RESULTS, "unwanted_variation", "unwanted_variation_methods.tsv"),
    params:
        cmd = rscript("step_unwanted_variation.R"),
        results_dir = RESULTS,
        out_dir = os.path.join(RESULTS, "unwanted_variation"),
        samples = config["samples"],
        counts_dir = config.get("counts", {}).get("dir", "counts_data"),
        counts_suffix = config.get("counts", {}).get("suffix", ".txt"),
        counts_table = config.get("counts", {}).get("table") or "null",
        merge_sep = merge_samples_separator() or "none",
        fractional_policy = config.get("counts", {}).get("fractional_policy", "reject"),
        unwanted_variation_b64 = unwanted_variation_config_b64(),
        redaction_b64 = reporting_redaction_b64(),
        tmpdir = os.path.join(ROOT, "resources", "tmp"),
        logs = LOGS,
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("unwanted_variation_mem_mb", 8000),
    benchmark:
        os.path.join(LOGS, "benchmarks", "unwanted_variation.tsv")
    log:
        os.path.join(LOGS, "unwanted_variation.log"),
    shell:
        """
        mkdir -p {params.tmpdir:q} {params.logs:q}
        TMPDIR={params.tmpdir:q} {params.cmd} --results-dir {params.results_dir:q} --out-dir {params.out_dir:q} --samples {params.samples:q} --counts-dir {params.counts_dir:q} --counts-suffix {params.counts_suffix:q} --counts-table {params.counts_table:q} --merge-separator {params.merge_sep:q} --fractional-policy {params.fractional_policy:q} --unwanted-variation-b64 {params.unwanted_variation_b64:q} --redaction-b64 {params.redaction_b64:q} > {log:q} 2>&1
        """
