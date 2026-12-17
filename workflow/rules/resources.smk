# Rules that fetch/refresh external annotation resources.

rule wikipathways_gmt:
    output:
        gmt = WIKIPATHWAYS_GMT,
        meta = WIKIPATHWAYS_GMT + ".meta.json",
    params:
        script = os.path.join(SCRIPTS_DIR, "fetch_wikipathways.py"),
        species = config["species"],
        logs = LOGS,
    threads: 1
    resources:
        mem_mb = 2000,
    log:
        os.path.join(LOGS, "wikipathways_gmt.log"),
    shell:
        """
        mkdir -p "$(dirname {output.gmt:q})" {params.logs:q}
        python3 {params.script:q} --species {params.species:q} --out-gmt {output.gmt:q} --out-meta {output.meta:q} > {log:q} 2>&1
        """
