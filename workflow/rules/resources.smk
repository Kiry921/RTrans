# Rules that fetch/refresh external annotation resources.

rule wikipathways_gmt:
    input:
        script = os.path.join(SCRIPTS_DIR, "fetch_wikipathways.py"),
    output:
        gmt = WIKIPATHWAYS_GMT,
        meta = WIKIPATHWAYS_GMT + ".meta.json",
    params:
        script = os.path.join(SCRIPTS_DIR, "fetch_wikipathways.py"),
        species = wikipathways_species(),
        logs = LOGS,
    threads: 1
    resources:
        mem_mb = 2000,
    benchmark:
        os.path.join(LOGS, "benchmarks", "wikipathways_gmt.tsv")
    log:
        os.path.join(LOGS, "wikipathways_gmt.log"),
    shell:
        """
        mkdir -p "$(dirname {output.gmt:q})" {params.logs:q}
        python3 {params.script:q} --species {params.species:q} --out-gmt {output.gmt:q} --out-meta {output.meta:q} > {log:q} 2>&1
        """


rule annotation_resources:
    retries: 3
    input:
        unpack(annotation_rule_inputs),
    output:
        manifest = ANNOTATION_MANIFEST,
    params:
        cmd = rscript("step_annotation.R"),
        species = config["species"],
        organism_b64 = ORGANISM_B64,
        wp_arg = (f'--wikipathways-gmt "{WIKIPATHWAYS_GMT}"'
                  if "mirna" != (ANALYSIS_PLAN.get("input_mode") or {}).get("mode")
                  and "wikipathways" in [str(g) for g in (ORGANISM.get("gene_sets", []) or [])] else ""),
        input_mode_b64 = input_mode_b64(),
        mirna_annotation_b64 = mirna_annotation_config_b64(),
        logs = os.path.join(LOGS, "annotation"),
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("annotation_mem_mb", 16000),
    benchmark:
        os.path.join(LOGS, "benchmarks", "annotation_resources.tsv")
    log:
        os.path.join(LOGS, "annotation_resources.log"),
    shell:
        """
        mkdir -p {params.logs:q}
        {params.cmd} --species {params.species:q} --organism-profile-b64 {params.organism_b64} --input-mode-b64 {params.input_mode_b64:q} --mirna-annotation-b64 {params.mirna_annotation_b64:q} {params.wp_arg} > {log:q} 2>&1
        """
