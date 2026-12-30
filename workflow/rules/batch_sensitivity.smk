# Rule: batch_sensitivity -- explicit batch-effect modelling and sensitivity
# analysis (issue #45).
#
# Opt-in: runs only when a `batch_sensitivity:` configuration block is present
# (and steps.batch_sensitivity is not false).  Known batch columns and optional
# guarded surrogate variables are added as design covariates only; counts and
# expression values are never modified or batch-corrected.  Writes
# results/batch_sensitivity/: samples/issues/diagnostics/confounding/design/
# surrogate/genes/summary/methods TSVs, a standalone offline HTML report and
# batch_sensitivity.manifest.json (side-by-side unadjusted vs adjusted
# sensitivity summary, explicit guards, limitations, counts_modified=false).

rule batch_sensitivity:
    input:
        unpack(batch_sensitivity_inputs),
        counts = counts_inputs,
    output:
        manifest = os.path.join(RESULTS, "batch_sensitivity", "batch_sensitivity.manifest.json"),
        html = os.path.join(RESULTS, "batch_sensitivity", "batch_sensitivity.html"),
        genes = os.path.join(RESULTS, "batch_sensitivity", "batch_sensitivity_genes.tsv"),
        summary = os.path.join(RESULTS, "batch_sensitivity", "batch_sensitivity_summary.tsv"),
    params:
        cmd = rscript("step_batch_sensitivity.R"),
        results_dir = RESULTS,
        out_dir = os.path.join(RESULTS, "batch_sensitivity"),
        samples = config["samples"],
        counts_dir = config.get("counts", {}).get("dir", "counts_data"),
        counts_suffix = config.get("counts", {}).get("suffix", ".txt"),
        counts_table = config.get("counts", {}).get("table") or "null",
        merge_sep = merge_samples_separator() or "none",
        fractional_policy = config.get("counts", {}).get("fractional_policy", "reject"),
        batch_sensitivity_b64 = batch_sensitivity_config_b64(),
        redaction_b64 = reporting_redaction_b64(),
        tmpdir = os.path.join(ROOT, "resources", "tmp"),
        logs = LOGS,
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("batch_sensitivity_mem_mb", 8000),
    benchmark:
        os.path.join(LOGS, "benchmarks", "batch_sensitivity.tsv")
    log:
        os.path.join(LOGS, "batch_sensitivity.log"),
    shell:
        """
        mkdir -p {params.tmpdir:q} {params.logs:q}
        TMPDIR={params.tmpdir:q} {params.cmd} --results-dir {params.results_dir:q} --out-dir {params.out_dir:q} --samples {params.samples:q} --counts-dir {params.counts_dir:q} --counts-suffix {params.counts_suffix:q} --counts-table {params.counts_table:q} --merge-separator {params.merge_sep:q} --fractional-policy {params.fractional_policy:q} --batch-sensitivity-b64 {params.batch_sensitivity_b64:q} --redaction-b64 {params.redaction_b64:q} > {log:q} 2>&1
        """
