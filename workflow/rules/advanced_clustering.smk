# Rule: advanced_clustering -- opt-in advanced sample clustering with bootstrap
# branch support and deterministic automatic parameter selection (issue #84).
#
# Opt-in: runs only when an `advanced_clustering:` configuration block is
# present (and steps.advanced_clustering is not false).  Reads validated raw
# counts (count_io.R, same fractional/merge rules as other steps) and the
# sample table; default QC/DE inference and inputs are untouched.  Writes
# results/advanced_clustering/: distance matrices, dendrograms (RDS/Newick/
# TSV branches), bootstrap branch support, cluster assignments, MDS
# coordinates/plots, candidate selection table, per-scope summaries,
# diagnostics, methods table, standalone offline HTML report and
# advanced_clustering.manifest.json (seed, per-replicate seed schedule,
# R/package versions, parameters, input provenance, explicit skipped/warning
# states).

rule advanced_clustering:
    input:
        unpack(advanced_clustering_inputs),
        counts = counts_inputs,
    output:
        manifest = norm_smk_path(os.path.join(
            RESULTS, "advanced_clustering", "advanced_clustering.manifest.json"
        )),
        html = norm_smk_path(os.path.join(
            RESULTS, "advanced_clustering", "advanced_clustering.html"
        )),
    params:
        cmd = rscript("step_advanced_clustering.R"),
        root = ROOT,
        results_dir = RESULTS,
        out_dir = _root_path(os.path.join(RESULTS, "advanced_clustering")),
        samples = config["samples"],
        counts_dir = config.get("counts", {}).get("dir", "counts_data"),
        counts_suffix = config.get("counts", {}).get("suffix", ".txt"),
        counts_table = config.get("counts", {}).get("table") or "null",
        merge_sep = merge_samples_separator() or "none",
        fractional_policy = config.get("counts", {}).get("fractional_policy", "reject"),
        advanced_clustering_b64 = advanced_clustering_config_b64(),
        redaction_b64 = reporting_redaction_b64(),
        tmpdir = os.path.join(ROOT, "resources", "tmp"),
        logs = LOGS,
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("advanced_clustering_mem_mb", 8000),
    benchmark:
        os.path.join(LOGS, "benchmarks", "advanced_clustering.tsv")
    log:
        os.path.join(LOGS, "advanced_clustering.log")
    shell:
        """
        mkdir -p {params.tmpdir:q} {params.logs:q}
        TMPDIR={params.tmpdir:q} {params.cmd} --root {params.root:q} --results-dir {params.results_dir:q} --out-dir {params.out_dir:q} --samples {params.samples:q} --counts-dir {params.counts_dir:q} --counts-suffix {params.counts_suffix:q} --counts-table {params.counts_table:q} --merge-separator {params.merge_sep:q} --fractional-policy {params.fractional_policy:q} --advanced-clustering-b64 {params.advanced_clustering_b64:q} --redaction-b64 {params.redaction_b64:q} > {log:q} 2>&1
        test -s {output.manifest:q}
        """
