# Rule: qc -- experiment-level QC and model design diagnostics.
#
# Reads the sample table and validated raw counts (same count_io.R rules as
# modern_de/WGCNA: direct file precedence, merged sample separator, fractional
# counts policy).  Writes results/qc/: TSV tables, plots/*.png,
# qc_report.html (self-contained) and qc.manifest.json.
#
# Flagged samples and incomplete metadata are NEVER removed or imputed.

rule qc:
    input:
        unpack(qc_inputs),
        counts = counts_inputs,
    output:
        manifest = os.path.join(RESULTS, "qc", "qc.manifest.json"),
        html = os.path.join(RESULTS, "qc", "qc_report.html"),
    params:
        cmd = rscript("step_qc.R"),
        results_dir = RESULTS,
        species = config["species"],
        organism_b64 = ORGANISM_B64,
        input_mode_b64 = input_mode_b64(),
        samples = config["samples"],
        counts_dir = config.get("counts", {}).get("dir", "counts_data"),
        counts_suffix = config.get("counts", {}).get("suffix", ".txt"),
        counts_table = config.get("counts", {}).get("table") or "null",
        merge_sep = merge_samples_separator() or "none",
        fractional_policy = config.get("counts", {}).get("fractional_policy", "reject"),
        counts_cache = counts_cache_mode(),
        counts_cache_auto_max_bytes = counts_cache_auto_max_bytes(),
        models_b64 = qc_models_b64(),
        qc_b64 = qc_config_b64(),
        paired_b64 = paired_config_b64(),
        redaction_b64 = reporting_redaction_b64(),
        tmpdir = os.path.join(ROOT, "resources", "tmp"),
        logs = LOGS,
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("qc_mem_mb", 4000),
    benchmark:
        os.path.join(LOGS, "benchmarks", "qc.tsv")
    log:
        os.path.join(LOGS, "qc.log"),
    shell:
        """
        mkdir -p {params.tmpdir:q} {params.logs:q}
        TMPDIR={params.tmpdir:q} {params.cmd} --results-dir {params.results_dir:q} --species {params.species:q} --organism-profile-b64 {params.organism_b64:q} --input-mode-b64 {params.input_mode_b64:q} --samples {params.samples:q} --counts-dir {params.counts_dir:q} --counts-suffix {params.counts_suffix:q} --counts-table {params.counts_table:q} --merge-separator {params.merge_sep:q} --fractional-policy {params.fractional_policy:q} --counts-cache {params.counts_cache:q} --counts-cache-auto-max-bytes {params.counts_cache_auto_max_bytes} --models-b64 {params.models_b64:q} --qc-b64 {params.qc_b64:q} --paired-b64 {params.paired_b64:q} --redaction-b64 {params.redaction_b64:q} > {log:q} 2>&1
        """
