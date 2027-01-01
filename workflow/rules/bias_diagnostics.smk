# Rule: bias_diagnostics -- transcript-length / expression-level bias
# diagnostics and optional isolated exploratory LogFC adjustment (issue #87).
#
# Opt-in: runs only when an explicit `bias_diagnostics:` configuration block
# is present (and steps.bias_diagnostics is not false).  Diagnostics are
# read-only with respect to default DE tables, counts and sample tables:
# they write results/bias_diagnostics/: gene-level transcript-length and
# expression tables, deterministic log2-length bin tables, association and
# regression diagnostics, biological-group confounding warnings, plots, a
# standalone offline HTML report and bias_diagnostics.manifest.json.
# Optional `logfc_adjustment` writes ONLY into the separate exploratory branch
# results/bias_diagnostics/transcript_length_adjusted/ (marked
# variant=transcript_length_adjusted) and never modifies canonical DE outputs.

rule bias_diagnostics:
    input:
        unpack(bias_diagnostics_inputs),
        counts = counts_inputs,
    output:
        manifest = os.path.join(RESULTS, "bias_diagnostics", "bias_diagnostics.manifest.json"),
        html = os.path.join(RESULTS, "bias_diagnostics", "bias_diagnostics.html"),
        gene_lengths = os.path.join(RESULTS, "bias_diagnostics", "bias_diagnostics_gene_lengths.tsv"),
        expression = os.path.join(RESULTS, "bias_diagnostics", "bias_diagnostics_expression.tsv"),
        bins = os.path.join(RESULTS, "bias_diagnostics", "bias_diagnostics_bins.tsv"),
        associations = os.path.join(RESULTS, "bias_diagnostics", "bias_diagnostics_associations.tsv"),
    params:
        cmd = rscript("step_bias_diagnostics.R"),
        results_dir = RESULTS,
        out_dir = os.path.join(RESULTS, "bias_diagnostics"),
        samples = config["samples"],
        counts_dir = config.get("counts", {}).get("dir", "counts_data"),
        counts_suffix = config.get("counts", {}).get("suffix", ".txt"),
        counts_table = config.get("counts", {}).get("table") or "null",
        merge_sep = merge_samples_separator() or "none",
        fractional_policy = config.get("counts", {}).get("fractional_policy", "reject"),
        organism_b64 = ORGANISM_B64,
        bias_diagnostics_b64 = bias_diagnostics_config_b64(),
        redaction_b64 = reporting_redaction_b64(),
        tmpdir = os.path.join(ROOT, "resources", "tmp"),
        logs = LOGS,
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("bias_diagnostics_mem_mb", 8000),
    benchmark:
        os.path.join(LOGS, "benchmarks", "bias_diagnostics.tsv")
    log:
        os.path.join(LOGS, "bias_diagnostics.log"),
    shell:
        """
        mkdir -p {params.tmpdir:q} {params.logs:q}
        TMPDIR={params.tmpdir:q} {params.cmd} --results-dir {params.results_dir:q} --out-dir {params.out_dir:q} --samples {params.samples:q} --counts-dir {params.counts_dir:q} --counts-suffix {params.counts_suffix:q} --counts-table {params.counts_table:q} --merge-separator {params.merge_sep:q} --fractional-policy {params.fractional_policy:q} --organism-profile-b64 {params.organism_b64:q} --bias-diagnostics-b64 {params.bias_diagnostics_b64:q} --redaction-b64 {params.redaction_b64:q} > {log:q} 2>&1
        """
