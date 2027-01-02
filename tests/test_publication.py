import base64
import csv
import json
import shutil
import subprocess
import sys
import tempfile
import unittest
import zipfile
import xml.etree.ElementTree as ET
from pathlib import Path

import yaml

from helpers import ROOT, load_repo_plan_fixture

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
from analysis_plan import build_analysis_plan, PUBLICATION_STEP_OUTPUTS  # noqa: E402
from config_validation import validate_workflow_config  # noqa: E402
from publication import (  # noqa: E402
    PUBLICATION_OUTPUTS,
    write_publication_outputs,
)
from publication_docx import read_docx_text  # noqa: E402

PUBLICATION_SCRIPT = ROOT / "workflow" / "scripts" / "publication.py"
CHECK_RESULTS = ROOT / "bin" / "check_results.py"


def write_manifest(base_dir: Path, step: str, model, files: dict, extra=None):
    base_dir.mkdir(parents=True, exist_ok=True)
    listed, sizes = [], {}
    for rel, content in files.items():
        p = base_dir / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        with open(p, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(content)
        listed.append(rel)
        sizes[rel] = p.stat().st_size
    manifest = {
        "step": step,
        "model": model,
        "files": listed,
        "file_sizes": sizes,
        "status": "ok",
    }
    if extra:
        manifest.update(extra)
    (base_dir / f"{step}.manifest.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    return manifest


def write_tsv(path: Path, headers, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(headers)
        for row in rows:
            w.writerow(row)


def read_tsv(path: Path):
    with open(path, "r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def bib_keys(text: str):
    import re
    return re.findall(r"@\w+\{([^,]+),", text)


def bib_balanced(text: str):
    depth = 0
    for ch in text:
        if ch == "{":
            depth += 1
        elif ch == "}":
            depth -= 1
            if depth < 0:
                return False
    return depth == 0


def make_project(tmp: Path):
    root = tmp / "project"
    (root / "workflow").mkdir(parents=True)
    shutil.copy2(ROOT / "workflow" / "organisms.yaml", root / "workflow" / "organisms.yaml")
    shutil.copytree(ROOT / "workflow" / "schemas", root / "workflow" / "schemas")
    (root / "config").mkdir(parents=True)
    write_tsv(
        root / "config" / "samples.tsv",
        ["Sample names", "Condition", "Fallback", "Desc"],
        [["s1", "ctrl", "ctrl", "A"], ["s2", "ctrl", "ctrl", "B"],
         ["s3", "trt", "trt", "A"], ["s4", "trt", "trt", "B"]],
    )
    write_tsv(
        root / "config" / "wgcna_groups.tsv",
        ["Sample names", "Trait"],
        [["s1", 0], ["s2", 1], ["s3", 0], ["s4", 1]],
    )
    counts_dir = root / "counts_data"
    counts_dir.mkdir(parents=True)
    for sample in ("s1", "s2", "s3", "s4"):
        (counts_dir / f"{sample}.txt").write_text("g1\t1\ng2\t2\n", encoding="utf-8")
    res = root / "results"
    res.mkdir()
    return root, res


def base_config(root: Path, steps: dict, models=None):
    return {
        "species": "human",
        "organism": "human",
        "results_dir": "results",
        "log_dir": "logs",
        "samples": "config/samples.tsv",
        "wgcna_groups": "config/wgcna_groups.tsv",
        "counts": {
            "dir": "counts_data", "suffix": ".txt", "table": None,
            "fractional_policy": "reject", "cache": "auto",
        },
        "models": models or [
            {"name": "Condition", "slug": "cond", "formula": "~ Condition",
             "reference_levels": {"Condition": "ctrl"}},
            {"name": "Fallback", "slug": "fallback", "formula": "~ Fallback"},
            {"name": "Desc", "slug": "desc", "formula": "~ Desc"},
        ],
        "modern_de": {
            "features": ["deseq2", "limma_voom", "limma_trend", "fgsea", "gsva",
                         "ssgsea", "plots"],
            "gene_sets": ["H"],
        },
        "steps": steps,
        "resources": {
            "de_threads": 1, "enrichment_threads": 1, "wgcna_threads": 4,
            "mem_mb": 8000,
        },
        "qc": {"max_genes": 2000, "correlation_threshold": 0.6},
        "de_comparison": {"padj_cutoff": 0.05, "lfc_cutoff": 1.0,
                          "max_upset_intersections": 20},
        "cross_model": {"padj_threshold": 0.05, "lfc_threshold": 1.0},
        "run_manifest": {"env_file": "workflow/envs/rtrans.yaml"},
    }


def write_config(root: Path, cfg: dict):
    p = root / "config" / "config.yaml"
    p.write_text(yaml.safe_dump(cfg, sort_keys=False, allow_unicode=True),
                 encoding="utf-8")
    return p


def write_full_stack_manifests(root: Path, res: Path, cfg: dict):
    # Annotation cache manifest
    ann_dir = root / "resources" / "annotation_cache" / "hsa"
    ann_dir.mkdir(parents=True, exist_ok=True)
    (ann_dir / "annotation.manifest.json").write_text(
        json.dumps({
            "step": "annotation_resources", "code": "hsa", "name": "Homo sapiens",
            "created": "2026-01-01T00:00:00Z", "n_genes": 123,
            "n_genes_with_symbol": 120, "n_genes_with_entrez": 110,
            "collections": {
                "go": {"status": "ok", "n_terms": 10, "n_genes": 80},
                "kegg": {"status": "skipped (no KO table/annotation for organism)",
                         "n_terms": 0, "n_genes": 0},
            },
        }), encoding="utf-8")

    # modern manifests
    cond_dir = res / "models" / "cond" / "modern"
    cond_files = {
        "de_deseq2_apeglm.tsv": "gene_id\tlog2FoldChange\tpadj\nG1\t1.0\t0.01\n",
        "de_limma_voom.tsv": "gene_id\tlogFC\tadj.P.Val\nG1\t1.1\t0.02\n",
        "de_limma_trend.tsv": "gene_id\tlogFC\tadj.P.Val\nG1\t1.2\t0.03\n",
        "fgsea_H.tsv": "pathway\tpval\tpadj\tNES\nH1\t0.001\t0.01\t1.5\n",
        "gsva_H.tsv": "gene_set\ts1\ts2\ts3\ts4\nH1\t0.1\t0.2\t0.3\t0.4\n",
        "ssgsea_H.tsv": "gene_set\ts1\ts2\ts3\ts4\nH1\t0.2\t0.3\t0.4\t0.5\n",
        "plots/volcano.png": "PNG",
    }
    write_manifest(
        cond_dir, "modern_de", "Condition", cond_files,
        extra={
            "slug": "cond", "organism": "hsa", "method": "deseq2/limma",
            "n_samples_used": 4, "features": cfg["modern_de"]["features"],
            "gene_sets": ["H"], "design_formula": "~ Condition",
            "design_formula_used": "~Condition",
            "predictors": ["Condition"], "reference_levels": {"Condition": "ctrl"},
            "coefficient": "Conditiontrt", "effect_description": "Condition: trt_vs_ctrl",
            "deseq2_output_file": "de_deseq2_apeglm.tsv",
            "deseq2_shrinkage": {
                "requested": "apeglm", "actual": "apeglm", "applied": True,
                "estimate": "apeglm-shrunk log2FC", "method_label": "DESeq2 + apeglm",
                "reason": None, "fallback": False,
                "output_file": "de_deseq2_apeglm.tsv",
            },
            "de_methods_run": ["deseq2", "limma_voom", "limma_trend"],
            "counts_validation": {"fractional_counts": {"policy": "reject", "n_values": 0}},
            "counts_cache": {"status": "fallback", "mode": "auto",
                             "reason": "cache entry unreadable"},
            "collections": [
                {"analysis": "fgsea", "collection": "H", "status": "ok", "n_sets": 50},
                {"analysis": "gsva", "collection": "H", "status": "ok", "n_sets": 50},
            ],
        },
    )

    fb_dir = res / "models" / "fallback" / "modern"
    write_manifest(
        fb_dir, "modern_de", "Fallback",
        {"de_deseq2_mle.tsv": "gene_id\tlog2FoldChange\tpadj\nG1\t0.9\t0.04\n"},
        extra={
            "slug": "fallback", "organism": "hsa", "method": "deseq2/limma",
            "n_samples_used": 4, "features": ["deseq2"],
            "design_formula": "~ Fallback", "design_formula_used": "~Fallback",
            "effect_description": "Fallback: trt_vs_ctrl",
            "deseq2_output_file": "de_deseq2_mle.tsv",
            "deseq2_shrinkage": {
                "requested": "apeglm", "actual": "MLE", "applied": False,
                "estimate": "MLE log2FC (unshrunken)",
                "method_label": "DESeq2 (MLE log2FC; apeglm failed)",
                "reason": "apeglm lfcShrink failed", "fallback": True,
                "output_file": "de_deseq2_mle.tsv",
            },
            "de_methods_run": ["deseq2"],
            "collections": [],
        },
    )

    desc_dir = res / "models" / "desc" / "modern"
    write_manifest(
        desc_dir, "modern_de", "Desc",
        {
            "de_log2fc_only.tsv": "gene_id\tlog2FoldChange\nG1\t0.5\n",
            "plots/two_sample.png": "PNG",
        },
        extra={
            "slug": "desc", "organism": "hsa", "method": "two_sample_log2fc_only",
            "status": "ok (two-sample log2FC-only)", "n_samples_used": 2,
            "features": cfg["modern_de"]["features"],
            "effect_description": "descriptive log2FC: B vs A (no p-values)",
            "two_sample_groups": {"numerator": "B", "denominator": "A"},
            "collections": [
                {"analysis": "fgsea", "collection": "all",
                 "status": "skipped (two-sample log2FC-only mode)"},
                {"analysis": "gsva", "collection": "all",
                 "status": "skipped (two-sample log2FC-only mode)"},
            ],
        },
    )

    # de_comparison manifests
    dc_common = {
        "thresholds": {"padj_cutoff": 0.05, "lfc_cutoff": 1.0},
        "effect_description": "log2FC",
    }
    write_manifest(
        res / "models" / "cond" / "de_comparison", "de_comparison", "Condition",
        {"de_method_overview.tsv": "method\tstatus\n", "de_comparison.html": "<html>ok</html>\n"},
        extra={
            "slug": "cond", "status": "ok (comparison performed across 3 methods)",
            "status_code": "ok", "comparison_performed": True,
            "usable_methods": ["deseq2_apeglm", "limma_voom", "limma_trend"],
            "missing_methods": [], "n_methods_usable": 3, "n_methods_candidates": 4,
            **dc_common,
        },
    )
    write_manifest(
        res / "models" / "fallback" / "de_comparison", "de_comparison", "Fallback",
        {"de_method_overview.tsv": "method\tstatus\n", "de_comparison.html": "<html>ok</html>\n"},
        extra={
            "slug": "fallback", "status": "skipped (only one usable method)",
            "status_code": "skipped", "comparison_performed": False,
            "usable_methods": ["deseq2_mle"], "missing_methods": ["limma_voom"],
            "n_methods_usable": 1, "n_methods_candidates": 4, **dc_common,
        },
    )
    write_manifest(
        res / "models" / "desc" / "de_comparison", "de_comparison", "Desc",
        {"de_comparison.html": "<html>skipped</html>\n"},
        extra={
            "slug": "desc", "status": "skipped (two-sample descriptive model)",
            "status_code": "skipped", "comparison_performed": False,
            "usable_methods": [], "missing_methods": ["deseq2_apeglm", "limma_voom"],
            "n_methods_usable": 0, "n_methods_candidates": 4, **dc_common,
        },
    )

    # enrichplot manifests
    write_manifest(
        res / "models" / "cond" / "enrichplot", "enrichplot", "Condition",
        {"ora_summary.tsv": "database\tstatus\n", "plots/ora_go.png": "PNG"},
        extra={
            "slug": "cond", "status": "ok", "de_method": "limma-voom",
            "gene_sets": ["H"], "padj_cutoff": 0.05, "lfc_cutoff": 1.0,
            "min_ora_genes": 5, "n_significant_strict": 10,
            "ora": [
                {"database": "GO", "status": "ok", "n_terms": 5},
                {"database": "Reactome", "status": "ok", "n_terms": 2},
                {"database": "Disease Ontology", "status": "skipped (no genes)"},
            ],
            "gsea_status": "ok (1 plot(s) from 1 declared fgsea table(s))",
            "fgsea_used": ["fgsea_H.tsv"],
        },
    )
    for model_name, slug in (("Fallback", "fallback"), ("Desc", "desc")):
        write_manifest(
            res / "models" / slug / "enrichplot", "enrichplot", model_name,
            {"enrichplot_skipped.txt": "skipped\n"},
            extra={
                "slug": slug,
                "status": "skipped (descriptive comparison; no inferential DE table)",
                "skip_reason": "descriptive comparison; no inferential DE table",
                "de_method_key": None, "gene_sets": [],
                "ora": [], "gsea_status": "skipped (descriptive comparison; no inferential DE table)",
            },
        )

    # qc
    write_manifest(
        res / "qc", "qc", None,
        {"qc_report.html": "<html>qc</html>\n", "qc_summary.tsv": "metric\tvalue\n"},
        extra={
            "status": "ok", "n_samples_total": 4, "n_samples_preserved": 4,
            "n_samples_flagged": 0, "samples_flagged": [], "n_genes": 100,
            "n_variable_genes": 50, "n_genes_selected": 40, "design_models": 3,
            "warning_count": 1, "warnings_by_code": {"low_library": 1},
            "thresholds": {"max_genes": 2000, "correlation_threshold": 0.6},
            "pca_status": "ok", "mds_status": "ok", "correlation_status": "ok",
            "clustering_status": "ok", "design_status": {"ok": 3},
            "counts_cache": {"status": "hit", "mode": "auto"},
        },
    )
    # annotation_coverage
    write_manifest(
        res / "annotation_coverage", "annotation_coverage", None,
        {
            "annotation_coverage.tsv": "source\tcollection\tstatus\n",
            "identifier_mapping.tsv": "metric\tvalue\n",
            "resource_versions.tsv": "component\tversion\n",
            "annotation_coverage.html": "<html>coverage</html>\n",
        },
        extra={
            "status": "ok", "n_annotation_genes": 123,
            "input_universe_status": "ok", "input_universe_genes": 95,
            "min_set_size": 15, "max_set_size": 500,
            "unavailable_sources": ["kegg"],
        },
    )
    # cross_model
    write_manifest(
        res / "cross_model", "cross_model", None,
        {"cross_model.html": "<html>cross</html>\n",
         "model_summary.tsv": "model\tslug\n"},
        extra={
            "status": "ok", "n_models_configured": 3,
            "n_models_inferential": 2, "n_models_descriptive": 1,
            "n_models_unavailable": 0, "descriptive_separated": True,
            "geneset_status": "ok", "thresholds": {"padj_threshold": 0.05,
                                                    "lfc_threshold": 1.0},
        },
    )
    # wgcna
    write_manifest(
        res / "wgcna", "wgcna", None,
        {"wgcna.tsv": "gene\tmodule\n", "module_assignments.tsv": "gene\tmodule\n"},
        extra={
            "samples": ["s1", "s2", "s3", "s4"], "traits": ["Trait"],
            "n_input_genes": 100, "n_selected_genes": 60, "max_genes": 2000,
            "min_module_size": 20, "merge_cut_height": 0.2, "soft_power": 6,
            "n_modules": 3, "scale_free_r2": 0.85,
            "counts_cache": {"status": "hit", "mode": "auto"},
        },
    )
    # reports (actual HTML outputs)
    for slug in ("cond", "fallback", "desc"):
        p = res / "models" / slug / "report" / "model_report.html"
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text("<html>model report</html>\n", encoding="utf-8")
    (res / "reports").mkdir(parents=True, exist_ok=True)
    (res / "reports" / "summary_report.html").write_text(
        "<html>summary report</html>\n", encoding="utf-8")

    # Versioned run manifest (valid minimal provenance payload)
    r_versions = {
        "DESeq2": {"status": "available", "version": "1.50.2"},
        "apeglm": {"status": "available", "version": "1.32.0"},
        "limma": {"status": "available", "version": "3.66.0"},
        "edgeR": {"status": "available", "version": "4.8.2"},
        "fgsea": {"status": "available", "version": "1.34.0"},
        "GSVA": {"status": "available", "version": "2.2.0"},
        "WGCNA": {"status": "available", "version": "1.74"},
        "clusterProfiler": {"status": "available", "version": "4.16.0"},
        "enrichplot": {"status": "available", "version": "1.26.0"},
        "ReactomePA": {"status": "available", "version": "1.52.0"},
        "DOSE": {"status": "available", "version": "4.2.0"},
        "org.Hs.eg.db": {"status": "available", "version": "3.22.0"},
    }
    run_manifest = {
        "schema_version": 1, "kind": "rtrans_run_manifest",
        "run_id": "run-test-1", "mode": "new", "status": "completed",
        "parent_run_id": None, "experiment_fingerprint": "0" * 64,
        "resolved_config": cfg, "resolved_config_sha256": "0" * 64,
        "analysis_plan": {"sha256": "0" * 64},
        "git": {"sha": "abc1234", "dirty": False},
        "environment": {
            "runtime": {
                "python": {"status": "available", "version": "3.12.1"},
                "r": {"status": "available", "version": "4.5.0"},
                "python_packages": {},
                "r_packages": {"status": "available", "packages": r_versions},
            },
            "lock": {
                "available": True, "path": "workflow/envs/rtrans.yaml",
                "dependencies": ["python=3.12", "quarto=1.11.9",
                                 "bioconductor-deseq2=1.50.2"],
            },
        },
        "package_versions": {
            "python": {
                "snakemake": {"status": "available", "version": "9.1.0"},
                "pyyaml": {"status": "available", "version": "6.0.2"},
                "jsonschema": {"status": "available", "version": "4.23.0"},
            },
            "r": r_versions,
        },
        "annotation_versions": {"organism": {"code": "hsa"}},
        "inputs": {"files": []},
        "artifacts": {"files": []},
        "timings": {"total_seconds": 12.5, "manifest_generation_seconds": 0.1},
        "warnings": [
            {"code": "qc_low_library", "source": "qc", "message": "low library warning"},
        ],
        "fallbacks": [
            {"code": "annotation_fallback", "source": "annotation_resources",
             "message": "legacy RefSeq descriptions used as annotation fallback"},
        ],
    }
    (res / "run_manifest.json").write_text(
        json.dumps(run_manifest, ensure_ascii=False, indent=2), encoding="utf-8")


FULL_STEPS = {
    "prepare": False, "de": False, "heatmaps": False, "indetails": False,
    "kegg_viz": False, "enrichment": {}, "expression_profiles": {},
    "summaries": False, "wgcna": True, "modern_de": True,
    "de_comparison": True, "enrichplot_viz": True, "cross_model": True,
    "annotation_coverage": True, "qc": True, "run_manifest": True,
    "reports": True, "publication": True, "gene_lookup": False,
    "gene_families": False, "overview": False,
    "dashboard": False, "de_excel": False,
}


class PublicationFullStackTests(unittest.TestCase):
    def test_full_stack_outputs_docx_bib_tables_and_check_results(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            root, res = make_project(tmp)
            cfg = base_config(root, FULL_STEPS)
            cfg_path = write_config(root, cfg)
            write_full_stack_manifests(root, res, cfg)

            manifest = write_publication_outputs(
                root, config=cfg, results_dir="results", plan=None
            )
            self.assertEqual(manifest["step"], "publication")
            self.assertEqual(manifest["status"], "ok")
            pub = res / "publication"
            for rel in PUBLICATION_OUTPUTS:
                self.assertTrue((res / rel).exists(), rel)
            self.assertEqual(set(PUBLICATION_OUTPUTS), set(PUBLICATION_STEP_OUTPUTS))

            # Manifest files/sizes reflect real outputs and exclude itself.
            listed = set(manifest["files"])
            self.assertEqual(
                listed,
                {rel[len("publication/"):] for rel in PUBLICATION_OUTPUTS
                 if rel != "publication/publication.manifest.json"},
            )
            for rel, size in manifest["file_sizes"].items():
                self.assertEqual((pub / rel).stat().st_size, size, rel)

            methods = (pub / "methods.md").read_text(encoding="utf-8")
            performed = methods.split("## Skipped or not performed analyses")[0]
            self.assertIn("## Descriptive two-sample models", methods)
            self.assertIn("DESeq2", performed)
            self.assertIn("limma-voom", performed)
            self.assertIn("limma-trend", performed)
            self.assertIn("fgsea", performed)
            self.assertIn("GSVA", performed)
            self.assertIn("ssGSEA", performed)
            self.assertIn("WGCNA", performed)
            self.assertIn("clusterProfiler", performed)
            self.assertIn("apeglm lfcShrink failed", performed)
            self.assertIn("MLE", performed)
            self.assertIn("no inferential p-values", performed)
            self.assertIn("descriptive two-sample", performed)
            self.assertIn("thresholds", performed.lower())
            self.assertIn("skipped", methods.lower())
            # Skipped/fallback section explicitly records the descriptive model,
            # fallback reasons and annotation collection status.
            self.assertIn("deseq2_shrinkage_mle", methods)
            self.assertIn("counts_cache_fallback", methods)
            self.assertIn("annotation_fallback", methods)
            self.assertIn("descriptive_two_sample_model", methods)
            self.assertIn("annotation_collection_kegg", methods)
            self.assertIn("ora_status", methods)

            # DOCX is a valid zip/OOXML package with the same content + tables.
            docx_path = pub / "methods.docx"
            with zipfile.ZipFile(docx_path, "r") as zf:
                self.assertIn("word/document.xml", zf.namelist())
                self.assertIn("word/styles.xml", zf.namelist())
                xml = zf.read("word/document.xml").decode("utf-8")
                self.assertIn("<w:tbl>", xml)
                self.assertIn("Methods", xml)
                # all XML parts well-formed
                for name in zf.namelist():
                    if name.endswith(".xml") or name.endswith(".rels"):
                        ET.fromstring(zf.read(name))
            docx_text = read_docx_text(docx_path)
            self.assertIn("Study design and samples", docx_text)
            self.assertIn("DESeq2", docx_text)
            self.assertIn("WGCNA", docx_text)
            self.assertIn("Skipped or not performed analyses", docx_text)
            self.assertIn("deseq2_shrinkage_mle", docx_text)

            # Software versions use recorded run_manifest values.
            sw_rows = read_tsv(pub / "software_versions.tsv")
            comp = {r["component"]: r for r in sw_rows}
            self.assertEqual(comp["Python"]["version"], "3.12.1")
            self.assertEqual(comp["Python"]["status"], "available")
            self.assertEqual(comp["R"]["version"], "4.5.0")
            self.assertEqual(comp["Snakemake"]["version"], "9.1.0")
            self.assertEqual(comp["Quarto"]["version"], "1.11.9")
            self.assertEqual(comp["Quarto"]["status"], "declared_in_env_lock")
            self.assertEqual(comp["DESeq2"]["version"], "1.50.2")
            self.assertEqual(comp["apeglm"]["version"], "1.32.0")
            self.assertEqual(comp["limma"]["version"], "3.66.0")
            self.assertEqual(comp["edgeR"]["version"], "4.8.2")
            self.assertEqual(comp["fgsea"]["version"], "1.34.0")
            self.assertEqual(comp["GSVA"]["version"], "2.2.0")
            self.assertEqual(comp["WGCNA"]["version"], "1.74")
            self.assertEqual(comp["clusterProfiler"]["version"], "4.16.0")
            self.assertIn("organism_profile", comp)
            self.assertEqual(comp["annotation_cache"]["status"], "available")

            # References: only actually used tools; skipped Disease Ontology
            # does not credit DOSE, and unused topGO/pathview are absent.
            bib = (pub / "references.bib").read_text(encoding="utf-8")
            keys = bib_keys(bib)
            self.assertEqual(len(keys), len(set(keys)))
            self.assertTrue(bib_balanced(bib))
            for key in ("love2014deseq2", "zhu2019apeglm", "ritchie2015limma",
                        "robinson2010edger", "korotkevich2019fgsea",
                        "hanzelmann2013gsva", "langfelder2008wgcna",
                        "yu2012clusterprofiler", "yu2016reactomepa",
                        "molder2021snakemake", "rcoreteam", "quarto"):
                self.assertIn(key, keys)
            self.assertNotIn("yu2015dose", keys)
            self.assertNotIn("alexa2017topgo", keys)
            self.assertNotIn("luo2013pathview", keys)

            # Supplementary tables
            de_rows = read_tsv(pub / "supplementary_tables" / "de_methods.tsv")
            keys_methods = {(r["slug"], r["method_key"], r["fallback"], r["status"])
                            for r in de_rows}
            self.assertIn(("cond", "deseq2_apeglm", "false", "ok"), keys_methods)
            self.assertIn(("cond", "limma_voom", "false", "ok"), keys_methods)
            self.assertIn(("cond", "fgsea", "false", "ok"), keys_methods)
            self.assertIn(("fallback", "deseq2_mle", "true", "fallback"), keys_methods)
            self.assertNotIn("deseq2_apeglm",
                             {r["method_key"] for r in de_rows if r["slug"] == "fallback"})
            desc_methods = [r for r in de_rows if r["slug"] == "desc"]
            self.assertEqual(len(desc_methods), 1)
            self.assertEqual(desc_methods[0]["status"], "descriptive_two_sample")
            self.assertEqual(desc_methods[0]["method_key"], "not_performed")

            groups = read_tsv(pub / "supplementary_tables" / "sample_groups.tsv")
            cond_groups = {(r["level"], r["n_samples"], r["is_reference"])
                           for r in groups if r["slug"] == "cond" and r["status"] == "ok"}
            self.assertEqual(cond_groups, {("ctrl", "2", "yes"), ("trt", "2", "no")})

            qc_rows = read_tsv(pub / "supplementary_tables" / "qc_summary.tsv")
            self.assertEqual(qc_rows[0]["n_samples_total"], "4")
            self.assertEqual(qc_rows[0]["warning_count"], "1")
            self.assertIn("max_genes", qc_rows[0]["thresholds"])

            skipped_rows = read_tsv(pub / "supplementary_tables" / "skipped_fallbacks.tsv")
            cats_codes = {(r["category"], r["code"]) for r in skipped_rows}
            self.assertIn(("fallback", "deseq2_shrinkage_mle"), cats_codes)
            self.assertIn(("fallback", "counts_cache_fallback"), cats_codes)
            self.assertIn(("fallback", "annotation_fallback"), cats_codes)
            self.assertIn(("descriptive", "descriptive_two_sample_model"), cats_codes)
            self.assertIn(("skipped", "geneset_collection_status"), cats_codes)

            res_cfg = read_tsv(pub / "supplementary_tables" / "resources_timings.tsv")
            self.assertTrue(any(r["key"] == "total_seconds" for r in res_cfg))
            self.assertTrue(any(r["category"] == "configured_resource" for r in res_cfg))
            self.assertTrue(any(r["category"] == "threshold" for r in res_cfg))
            self.assertTrue(any(r["category"] == "software" for r in res_cfg))

            # check_results in config mode validates publication + all manifests.
            r = subprocess.run(
                [sys.executable, str(CHECK_RESULTS), "--results", str(res),
                 "--config", str(cfg_path)],
                cwd=ROOT, capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            self.assertIn("(publication)", r.stdout)

            # Scan mode also checks publication directory.
            r2 = subprocess.run(
                [sys.executable, str(CHECK_RESULTS), "--results", str(res)],
                cwd=ROOT, capture_output=True, text=True,
            )
            self.assertEqual(r2.returncode, 0, r2.stdout + r2.stderr)
            self.assertIn("(publication)", r2.stdout)

            # Stale file in publication dir detected
            (pub / "stale.tsv").write_text("old\n", encoding="utf-8")
            r3 = subprocess.run(
                [sys.executable, str(CHECK_RESULTS), "--results", str(res),
                 "--config", str(cfg_path)],
                cwd=ROOT, capture_output=True, text=True,
            )
            self.assertEqual(r3.returncode, 1)
            self.assertIn("not listed in manifest", r3.stdout)

    def test_unused_methods_never_credited_when_disabled_or_missing(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            root, res = make_project(tmp)
            steps = {
                "prepare": False, "de": False, "heatmaps": False,
                "indetails": False, "kegg_viz": False, "enrichment": {},
                "expression_profiles": {}, "summaries": False, "wgcna": False,
                "modern_de": True, "de_comparison": False,
                "enrichplot_viz": False, "cross_model": False,
                "annotation_coverage": False, "qc": False, "run_manifest": False,
                "reports": False, "publication": True,
            }
            cfg = base_config(root, steps, models=[
                {"name": "Condition", "slug": "cond", "formula": "~ Condition"},
            ])
            write_config(root, cfg)
            # Config requests all features, but the manifest only records
            # DESeq2+apeglm; no fgsea/GSVA/limma/WGCNA outputs exist.
            write_manifest(
                res / "models" / "cond" / "modern", "modern_de", "Condition",
                {"de_deseq2_apeglm.tsv": "gene_id\tlog2FoldChange\tpadj\nG1\t1\t0.01\n"},
                extra={
                    "slug": "cond", "organism": "hsa", "method": "deseq2/limma",
                    "n_samples_used": 4,
                    "features": cfg["modern_de"]["features"],
                    "design_formula": "~ Condition",
                    "design_formula_used": "~Condition",
                    "deseq2_output_file": "de_deseq2_apeglm.tsv",
                    "deseq2_shrinkage": {
                        "requested": "apeglm", "actual": "apeglm",
                        "applied": True, "fallback": False,
                        "method_label": "DESeq2 + apeglm",
                        "output_file": "de_deseq2_apeglm.tsv",
                    },
                    "de_methods_run": ["deseq2"],
                    "collections": [],
                },
            )
            write_publication_outputs(root, config=cfg, results_dir="results")
            pub = res / "publication"
            methods = (pub / "methods.md").read_text(encoding="utf-8")
            performed = methods.split("## Skipped or not performed analyses")[0]
            # The only credited method is DESeq2 + apeglm.
            self.assertIn("DESeq2", performed)
            self.assertIn("apeglm", performed)
            for unused in ("fgsea", "GSVA", "ssGSEA", "limma", "WGCNA",
                           "clusterProfiler", "Reactome", "DOSE", "topGO", "pathview"):
                self.assertNotIn(unused.lower(), performed.lower(), unused)
            # Skipped steps are listed separately as NOT performed.
            skipped = methods.split("## Skipped or not performed analyses")[1]
            for sid in ("wgcna", "de_comparison", "enrichplot_viz",
                        "cross_model", "qc", "reports"):
                self.assertIn(f"step `{sid}`", skipped)
            self.assertIn("Not performed", skipped)

            bib = (pub / "references.bib").read_text(encoding="utf-8")
            keys = set(bib_keys(bib))
            self.assertIn("love2014deseq2", keys)
            self.assertIn("zhu2019apeglm", keys)
            for unused_key in ("korotkevich2019fgsea", "hanzelmann2013gsva",
                               "langfelder2008wgcna", "ritchie2015limma",
                               "robinson2010edger", "yu2012clusterprofiler",
                               "yu2016reactomepa", "yu2015dose", "quarto",
                               "alexa2017topgo", "luo2013pathview"):
                self.assertNotIn(unused_key, keys)
            sw_components = {r["component"] for r in read_tsv(pub / "software_versions.tsv")}
            for unused_pkg in ("fgsea", "GSVA", "limma", "edgeR", "WGCNA",
                               "clusterProfiler", "ReactomePA", "DOSE",
                               "topGO", "pathview", "Quarto"):
                self.assertNotIn(unused_pkg, sw_components)
            self.assertIn("DESeq2", sw_components)
            self.assertIn("apeglm", sw_components)
            # No run_manifest + no env lock in synthetic project: versions are
            # explicitly not recorded, never fabricated.
            comp = {r["component"]: r for r in read_tsv(pub / "software_versions.tsv")}
            self.assertIn(comp["DESeq2"]["version"], ("not recorded", "not available"))
            self.assertEqual(comp["DESeq2"]["status"], "not_recorded")
            self.assertEqual(comp["Python"]["status"], "not_recorded")

            # Missing/partial manifests scenario (issue acceptance d):
            # publication still produces explicit unavailable facts without
            # crashing or crediting any method.
            (res / "models" / "cond" / "modern" / "modern_de.manifest.json").unlink()
            manifest2 = write_publication_outputs(root, config=cfg, results_dir="results")
            methods2 = (res / "publication" / "methods.md").read_text(encoding="utf-8")
            self.assertIn("No inferential differential expression analysis was recorded", methods2)
            self.assertNotIn("DESeq2 was used", methods2)
            bib2 = (res / "publication" / "references.bib").read_text(encoding="utf-8")
            self.assertNotIn("love2014deseq2", set(bib_keys(bib2)))
            de_rows = read_tsv(res / "publication" / "supplementary_tables" / "de_methods.tsv")
            self.assertTrue(all(r["method_key"] == "not_performed" for r in de_rows))
            self.assertEqual(manifest2["status"], "ok")

    def test_descriptive_two_sample_model_never_credits_inferential_methods(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            root, res = make_project(tmp)
            steps = {
                "prepare": False, "de": False, "heatmaps": False,
                "indetails": False, "kegg_viz": False, "enrichment": {},
                "expression_profiles": {}, "summaries": False, "wgcna": False,
                "modern_de": True, "de_comparison": False,
                "enrichplot_viz": False, "cross_model": False,
                "annotation_coverage": False, "qc": False, "run_manifest": False,
                "reports": False, "publication": True,
            }
            cfg = base_config(root, steps, models=[
                {"name": "Desc", "slug": "desc", "formula": "~ Desc"},
            ])
            write_config(root, cfg)
            write_manifest(
                res / "models" / "desc" / "modern", "modern_de", "Desc",
                {"de_log2fc_only.tsv": "gene_id\tlog2FoldChange\nG1\t-0.5\n"},
                extra={
                    "slug": "desc", "organism": "hsa",
                    "method": "two_sample_log2fc_only",
                    "status": "ok (two-sample log2FC-only)", "n_samples_used": 2,
                    "features": cfg["modern_de"]["features"],
                    "effect_description": "descriptive log2FC: B vs A (no p-values)",
                    "two_sample_groups": {"numerator": "B", "denominator": "A"},
                    "collections": [
                        {"analysis": "fgsea", "collection": "all",
                         "status": "skipped (two-sample log2FC-only mode)"},
                        {"analysis": "gsva", "collection": "all",
                         "status": "skipped (two-sample log2FC-only mode)"},
                    ],
                },
            )
            write_publication_outputs(root, config=cfg, results_dir="results")
            pub = res / "publication"
            methods = (pub / "methods.md").read_text(encoding="utf-8")
            performed = methods.split("## Skipped or not performed analyses")[0]
            self.assertIn("Descriptive two-sample models", methods)
            self.assertIn("no inferential p-values", performed)
            self.assertIn("descriptive log2FC: B vs A", performed)
            for unused in ("DESeq2", "limma", "fgsea", "GSVA", "ssGSEA", "WGCNA"):
                self.assertNotIn(unused.lower(), performed.lower(), unused)
            keys = set(bib_keys((pub / "references.bib").read_text(encoding="utf-8")))
            for unused_key in ("love2014deseq2", "zhu2019apeglm", "ritchie2015limma",
                               "robinson2010edger", "korotkevich2019fgsea",
                               "hanzelmann2013gsva", "langfelder2008wgcna"):
                self.assertNotIn(unused_key, keys)
            sw = {r["component"] for r in read_tsv(pub / "software_versions.tsv")}
            for pkg in ("DESeq2", "apeglm", "limma", "edgeR", "fgsea", "GSVA", "WGCNA"):
                self.assertNotIn(pkg, sw)
            de_rows = read_tsv(pub / "supplementary_tables" / "de_methods.tsv")
            self.assertEqual(len(de_rows), 1)
            self.assertEqual(de_rows[0]["status"], "descriptive_two_sample")
            self.assertEqual(de_rows[0]["method_key"], "not_performed")
            skipped = read_tsv(pub / "supplementary_tables" / "skipped_fallbacks.tsv")
            self.assertTrue(any(r["category"] == "descriptive" for r in skipped))

    def test_apeglm_fallback_does_not_credit_apeglm(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            root, res = make_project(tmp)
            steps = {
                "prepare": False, "de": False, "heatmaps": False,
                "indetails": False, "kegg_viz": False, "enrichment": {},
                "expression_profiles": {}, "summaries": False, "wgcna": False,
                "modern_de": True, "de_comparison": False,
                "enrichplot_viz": False, "cross_model": False,
                "annotation_coverage": False, "qc": False, "run_manifest": False,
                "reports": False, "publication": True,
            }
            cfg = base_config(root, steps, models=[
                {"name": "Fallback", "slug": "fallback", "formula": "~ Fallback"},
            ])
            write_config(root, cfg)
            write_manifest(
                res / "models" / "fallback" / "modern", "modern_de", "Fallback",
                {"de_deseq2_mle.tsv": "gene_id\tlog2FoldChange\tpadj\nG1\t0.4\t0.04\n"},
                extra={
                    "slug": "fallback", "organism": "hsa", "method": "deseq2/limma",
                    "n_samples_used": 4, "features": ["deseq2"],
                    "design_formula": "~ Fallback", "design_formula_used": "~Fallback",
                    "effect_description": "Fallback: trt_vs_ctrl",
                    "deseq2_output_file": "de_deseq2_mle.tsv",
                    "deseq2_shrinkage": {
                        "requested": "apeglm", "actual": "MLE", "applied": False,
                        "estimate": "MLE log2FC (unshrunken)",
                        "method_label": "DESeq2 (MLE log2FC; apeglm failed)",
                        "reason": "apeglm lfcShrink failed", "fallback": True,
                        "output_file": "de_deseq2_mle.tsv",
                    },
                    "de_methods_run": ["deseq2"],
                    "collections": [],
                },
            )
            write_publication_outputs(root, config=cfg, results_dir="results")
            pub = res / "publication"
            performed = (pub / "methods.md").read_text(encoding="utf-8").split(
                "## Skipped or not performed analyses")[0]
            self.assertIn("MLE", performed)
            self.assertIn("not applied", performed)
            self.assertIn("fallback", performed.lower())
            keys = set(bib_keys((pub / "references.bib").read_text(encoding="utf-8")))
            self.assertIn("love2014deseq2", keys)
            self.assertNotIn("zhu2019apeglm", keys)
            sw_components = {r["component"] for r in read_tsv(pub / "software_versions.tsv")}
            self.assertIn("DESeq2", sw_components)
            self.assertNotIn("apeglm", sw_components)
            de_rows = read_tsv(pub / "supplementary_tables" / "de_methods.tsv")
            self.assertEqual(de_rows[0]["method_key"], "deseq2_mle")
            self.assertEqual(de_rows[0]["fallback"], "true")
            skipped = read_tsv(pub / "supplementary_tables" / "skipped_fallbacks.tsv")
            self.assertTrue(any(r["code"] == "deseq2_shrinkage_mle"
                                and r["category"] == "fallback" for r in skipped))

    def test_plan_converter_schema_and_cli_safety(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            root, res = make_project(tmp)
            cfg = base_config(root, FULL_STEPS, models=[
                {"name": "Condition", "slug": "cond", "formula": "~ Condition"},
            ])
            cfg_path = write_config(root, cfg)
            validate_workflow_config(cfg, root)
            # invalid publication flag rejected
            cfg_bad = json.loads(json.dumps(cfg))
            cfg_bad["steps"]["publication"] = "yes"
            with self.assertRaises(ValueError) as ctx:
                validate_workflow_config(cfg_bad, root)
            self.assertIn("steps.publication", str(ctx.exception))

            plan = build_analysis_plan(cfg, root)
            self.assertTrue(plan["steps"]["publication"]["enabled"])
            self.assertEqual(plan["steps"]["publication"]["kind"], "publication")
            self.assertIn("publication", plan["enabled_steps"])
            self.assertIn("run_manifest", plan["dependencies"]["publication"])
            self.assertIn("publication/publication.manifest.json",
                          plan["steps"]["publication"]["results_outputs"])
            tops = [x["path"] for x in plan["expected_outputs"]["top_manifests"]]
            self.assertIn("publication/publication.manifest.json", tops)
            self.assertLess(tops.index("run_manifest.json"),
                            tops.index("publication/publication.manifest.json"))
            cfg_off = json.loads(json.dumps(cfg))
            cfg_off["steps"]["publication"] = False
            plan_off = build_analysis_plan(cfg_off, root)
            self.assertFalse(plan_off["steps"]["publication"]["enabled"])
            self.assertEqual(plan_off["steps"]["publication"]["results_outputs"], [])
            self.assertEqual(plan_off["skip_reasons"]["publication"]["code"],
                             "disabled_by_config")
            self.assertNotIn("publication/publication.manifest.json",
                             [x["path"] for x in plan_off["expected_outputs"]["top_manifests"]])

            schema = yaml.safe_load((ROOT / "workflow" / "schemas" /
                                     "config.schema.yaml").read_text(encoding="utf-8"))
            self.assertIn("publication", schema["properties"]["steps"]["properties"])
            converter = (ROOT / "bin" / "rtrans-params-to-yaml.py").read_text(
                encoding="utf-8")
            # Step flags are registry-driven (issue #30/#48), not duplicated literals.
            self.assertIn("TOP_LEVEL_FLAG_SPECS", converter)
            from step_registry import STEP_DEFAULTS
            self.assertTrue(STEP_DEFAULTS["publication"])
            repo_cfg = yaml.safe_load((ROOT / "config" / "config.yaml").read_text(
                encoding="utf-8"))
            self.assertTrue(repo_cfg["steps"]["publication"])
            snapshot = load_repo_plan_fixture()
            self.assertIn("publication", snapshot["steps"])
            self.assertIn("publication/publication.manifest.json",
                          [x["path"] for x in snapshot["expected_outputs"]["top_manifests"]])

            snakefile = (ROOT / "Snakefile").read_text(encoding="utf-8")
            self.assertIn('workflow", "rules", "publication.smk"', snakefile)
            self.assertIn("rule publication_all:", snakefile)
            self.assertIn("publication_targets()", snakefile)
            common = (ROOT / "workflow" / "rules" / "common.smk").read_text(encoding="utf-8")
            for needle in ("def publication_targets():",
                           "def publication_inputs(wildcards=None):",
                           "publication_targets()", '"publication.py"',
                           '"publication_docx.py"',
                           'startswith("resources/")',
                           "os.path.normpath(_root_path(raw_rel))"):
                self.assertIn(needle, common)
            rule = (ROOT / "workflow" / "rules" / "publication.smk").read_text(
                encoding="utf-8")
            self.assertIn("unpack(publication_inputs)", rule)
            self.assertIn("publication.manifest.json", rule)
            self.assertIn('os.path.join(LOGS, "benchmarks", "publication.tsv")', rule)
            # publication.py is Python, not R: invoke via python3 (no Rscript)
            self.assertIn('script = os.path.join(SCRIPTS_DIR, "publication.py")', rule)
            self.assertIn("python3 {params.script:q}", rule)
            self.assertNotIn('rscript("publication.py")', rule)
            # Effective merged config must be passed to publication.py so
            # --configfile experiment overrides are reflected in methods/facts.
            self.assertIn("def effective_config_b64():", common)
            self.assertIn("config_b64 = effective_config_b64()", rule)
            self.assertIn("--config-b64 {params.config_b64:q}", rule)

            # CLI direct works and writes all files.
            out = res / "publication"
            r = subprocess.run(
                [sys.executable, str(PUBLICATION_SCRIPT), "--root", str(root),
                 "--config", str(cfg_path), "--results-dir", "results",
                 "--out-dir", str(out)],
                cwd=root, capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            self.assertTrue((out / "methods.md").exists())
            self.assertTrue((out / "supplementary_tables" / "samples.tsv").exists())
            # CLI --config-b64 (effective merged config) wins over --config
            # (base YAML) so override experiments are published accurately.
            base_cfg = json.loads(json.dumps(cfg))
            base_cfg["species"] = "mouse"
            base_cfg["organism"] = "mouse"
            base_cfg["models"] = [{"name": "WrongModel", "slug": "wrong_model"}]
            base_cfg_path = tmp / "base_config.yaml"
            base_cfg_path.write_text(yaml.safe_dump(base_cfg), encoding="utf-8")
            out_effective = tmp / "results_effective" / "publication"
            b64 = base64.b64encode(
                json.dumps(cfg, ensure_ascii=False).encode("utf-8")
            ).decode("ascii")
            r2 = subprocess.run(
                [sys.executable, str(PUBLICATION_SCRIPT), "--root", str(root),
                 "--config", str(base_cfg_path), "--config-b64", b64,
                 "--results-dir", "results",
                 "--out-dir", str(out_effective)],
                cwd=root, capture_output=True, text=True,
            )
            self.assertEqual(r2.returncode, 0, r2.stdout + r2.stderr)
            methods_eff = (out_effective / "methods.md").read_text(encoding="utf-8")
            self.assertNotIn("WrongModel", methods_eff)
            self.assertIn("Condition", methods_eff)
            sup_models = read_tsv(out_effective / "supplementary_tables" / "models_design.tsv")
            self.assertEqual(sup_models[0]["model"], "Condition")


if __name__ == "__main__":
    unittest.main()
