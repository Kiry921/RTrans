# Rule: gene_families -- external gene-family sources and normalized tables.
#
# Resolves external gene-family resources for the active organism profile
# (HGNC Gene Groups, Ensembl BioMart paralogues, AmaranthusGDB eggNOG/PFAM,
# MapMan bins, custom/orthogroup imports), caches raw downloads with
# provenance under resources/annotation_cache/<code>/families/ and writes
# results/gene_families/{gene_families.tsv,family_index.tsv,
# gene_families.manifest.json}.  Reports consume only the manifest-declared
# normalized tables and never access the network.

rule gene_families:
    input:
        unpack(gene_families_inputs),
    output:
        manifest = norm_smk_path(os.path.join(RESULTS, "gene_families", "gene_families.manifest.json")),
        families = norm_smk_path(os.path.join(RESULTS, "gene_families", "gene_families.tsv")),
        index = norm_smk_path(os.path.join(RESULTS, "gene_families", "family_index.tsv")),
    params:
        root = ROOT,
        results_dir = RESULTS,
        out_dir = _root_path(os.path.join(RESULTS, "gene_families")),
        organism = ORGANISM,
        options = gene_families_config(),
        log_file = os.path.join(LOGS, "gene_families.log"),
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("gene_families_mem_mb", 2000),
    benchmark:
        os.path.join(LOGS, "benchmarks", "gene_families.tsv")
    script:
        os.path.join(SCRIPTS_DIR, "rule_gene_families.py")
