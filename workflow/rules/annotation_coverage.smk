# Rules: annotation coverage / identifier mapping quality report.
#
# Reads the cached annotation resources produced by `annotation_resources`
# (annotation.tsv, sets/*.tsv.gz, annotation.manifest.json,
# organism_profile.json) and the configured input counts universe.  Produces a
# TSV table, identifier-mapping/resource-version sidecar tables, a standalone
# HTML report and a manifest (checked by bin/check_results.py).

rule annotation_coverage:
    input:
        unpack(annotation_coverage_inputs),
    output:
        manifest = ANNOTATION_COVERAGE_MANIFEST,
        table = os.path.join(ANNOTATION_COVERAGE_DIR, "annotation_coverage.tsv"),
        identifiers = os.path.join(ANNOTATION_COVERAGE_DIR, "identifier_mapping.tsv"),
        versions = os.path.join(ANNOTATION_COVERAGE_DIR, "resource_versions.tsv"),
        html = os.path.join(ANNOTATION_COVERAGE_DIR, "annotation_coverage.html"),
    params:
        cmd = rscript("step_annotation_coverage.R"),
        species = config["species"],
        organism_b64 = ORGANISM_B64,
        config_b64 = effective_config_b64(),
        results_dir = RESULTS,
        out_dir = (ANNOTATION_COVERAGE_DIR if os.path.isabs(ANNOTATION_COVERAGE_DIR)
                   else os.path.join(ROOT, ANNOTATION_COVERAGE_DIR)),
        min_set_size = 15,
        max_set_size = 500,
        locale = report_locale(),
        redaction_b64 = reporting_redaction_b64(),
        logs = LOGS,
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("annotation_coverage_mem_mb", 4000),
    benchmark:
        os.path.join(LOGS, "benchmarks", "annotation_coverage.tsv")
    log:
        os.path.join(LOGS, "annotation_coverage.log"),
    shell:
        """
        mkdir -p {params.out_dir:q} {params.logs:q}
        {params.cmd} --species {params.species:q} --organism-profile-b64 {params.organism_b64:q} --config-b64 {params.config_b64:q} --results-dir {params.results_dir:q} --out-dir {params.out_dir:q} --min-set-size {params.min_set_size} --max-set-size {params.max_set_size} --locale {params.locale:q} --redaction-b64 {params.redaction_b64:q} > {log:q} 2>&1
        """
