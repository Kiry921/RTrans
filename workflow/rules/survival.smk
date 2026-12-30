# Rule: survival -- explicit time-to-event analysis (issue #24).
#
# Opt-in: runs only when a `survival:` configuration block is present (and
# steps.survival is not false).  Requires explicit time_column, time_unit,
# event_column, event_codes and censor_codes; follow-up duration or event
# column names never imply an event and no censoring definition is inferred.
# Reads the samples table and validated raw counts (count_io.R) and writes
# results/survival/: validated sample/issue tables, per-gene Cox proportional
# hazards associations with BH FDR, PH/EPV/separation diagnostics, optional
# pre-specified group Kaplan-Meier/log-rank tables, a standalone HTML report
# and survival.manifest.json.

rule survival:
    input:
        unpack(survival_inputs),
        counts = counts_inputs,
    output:
        manifest = os.path.join(RESULTS, "survival", "survival.manifest.json"),
        html = os.path.join(RESULTS, "survival", "survival.html"),
    params:
        cmd = rscript("step_survival.R"),
        results_dir = RESULTS,
        out_dir = os.path.join(RESULTS, "survival"),
        samples = config["samples"],
        counts_dir = config.get("counts", {}).get("dir", "counts_data"),
        counts_suffix = config.get("counts", {}).get("suffix", ".txt"),
        counts_table = config.get("counts", {}).get("table") or "null",
        merge_sep = merge_samples_separator() or "none",
        fractional_policy = config.get("counts", {}).get("fractional_policy", "reject"),
        survival_b64 = survival_config_b64(),
        redaction_b64 = reporting_redaction_b64(),
        tmpdir = os.path.join(ROOT, "resources", "tmp"),
        logs = LOGS,
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("survival_mem_mb", 8000),
    benchmark:
        os.path.join(LOGS, "benchmarks", "survival.tsv")
    log:
        os.path.join(LOGS, "survival.log"),
    shell:
        """
        mkdir -p {params.tmpdir:q} {params.logs:q}
        TMPDIR={params.tmpdir:q} {params.cmd} --results-dir {params.results_dir:q} --out-dir {params.out_dir:q} --samples {params.samples:q} --counts-dir {params.counts_dir:q} --counts-suffix {params.counts_suffix:q} --counts-table {params.counts_table:q} --merge-separator {params.merge_sep:q} --fractional-policy {params.fractional_policy:q} --survival-b64 {params.survival_b64:q} --redaction-b64 {params.redaction_b64:q} > {log:q} 2>&1
        """
