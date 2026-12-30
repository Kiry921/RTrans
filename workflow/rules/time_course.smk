# Rule: time_course -- explicit longitudinal / time-course analysis (issue #23).
#
# Opt-in: runs only when a `time_course:` configuration block is present (and
# steps.time_course is not false).  Requires explicit time_column and
# time_unit; time values are parsed as finite numbers (units are never
# converted implicitly), optional timepoint_order must be strictly increasing,
# and repeated observations coordinate with paired.subject_column (issue #22)
# using fixed subject effects only (no random/mixed models).
# Reads the samples table and validated raw counts (count_io.R) and writes
# results/time_course/: validated timepoint/design/issue tables, gene-level
# hypothesis tests (time_effect, group_by_time, within_subject_time_effect,
# timepoint_contrasts) with BH FDR and explicit non-estimable statuses,
# trajectory summaries with t-based uncertainty and sparse/missing flags, a
# standalone offline HTML report and time_course.manifest.json.

rule time_course:
    input:
        unpack(time_course_inputs),
        counts = counts_inputs,
    output:
        manifest = os.path.join(RESULTS, "time_course", "time_course.manifest.json"),
        html = os.path.join(RESULTS, "time_course", "time_course.html"),
        trajectories_html = os.path.join(
            RESULTS, "time_course", "time_course_trajectories.html"
        ),
    params:
        cmd = rscript("step_time_course.R"),
        results_dir = RESULTS,
        out_dir = os.path.join(RESULTS, "time_course"),
        samples = config["samples"],
        counts_dir = config.get("counts", {}).get("dir", "counts_data"),
        counts_suffix = config.get("counts", {}).get("suffix", ".txt"),
        counts_table = config.get("counts", {}).get("table") or "null",
        merge_sep = merge_samples_separator() or "none",
        fractional_policy = config.get("counts", {}).get("fractional_policy", "reject"),
        time_course_b64 = time_course_config_b64(),
        redaction_b64 = reporting_redaction_b64(),
        tmpdir = os.path.join(ROOT, "resources", "tmp"),
        logs = LOGS,
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("time_course_mem_mb", 8000),
    benchmark:
        os.path.join(LOGS, "benchmarks", "time_course.tsv")
    log:
        os.path.join(LOGS, "time_course.log"),
    shell:
        """
        mkdir -p {params.tmpdir:q} {params.logs:q}
        TMPDIR={params.tmpdir:q} {params.cmd} --results-dir {params.results_dir:q} --out-dir {params.out_dir:q} --samples {params.samples:q} --counts-dir {params.counts_dir:q} --counts-suffix {params.counts_suffix:q} --counts-table {params.counts_table:q} --merge-separator {params.merge_sep:q} --fractional-policy {params.fractional_policy:q} --time-course-b64 {params.time_course_b64:q} --redaction-b64 {params.redaction_b64:q} > {log:q} 2>&1
        """
