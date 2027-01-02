import base64
import copy
import gzip
import json
import math
import re
import shutil
import subprocess
import sys
import tempfile
import time
import unittest
from pathlib import Path

import yaml

from helpers import ROOT, counts_table_for_samples, load_repo_plan_fixture, make_workbook

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
from analysis_plan import (  # noqa: E402
    build_analysis_plan,
    resolve_organism_profile,
)
from config_validation import validate_workflow_config  # noqa: E402
import dashboard as dashboard_module  # noqa: E402
from dashboard import (  # noqa: E402
    DEFAULT_DASHBOARD_OPTIONS,
    normalize_dashboard_options,
    write_dashboard,
)

CHECK_RESULTS = ROOT / "bin" / "check_results.py"
CONVERTER = ROOT / "bin" / "rtrans-params-to-yaml.py"
DASHBOARD_SCRIPT = ROOT / "workflow" / "scripts" / "dashboard.py"
DASHBOARD_TEMPLATE = ROOT / "workflow" / "scripts" / "dashboard_template.html"


def base_cfg(models=None, steps=None, dashboard=None):
    cfg = {
        "species": "human",
        "organism": "human",
        "results_dir": "results",
        "samples": "config/samples.tsv",
        "models": models or [{"name": "M1", "slug": "m1"}],
        "steps": {
            "prepare": False, "de": False, "heatmaps": False, "indetails": False,
            "kegg_viz": False, "enrichment": {}, "expression_profiles": {},
            "summaries": False, "wgcna": False, "modern_de": True,
            "de_comparison": True, "enrichplot_viz": False,
            "cross_model": True, "annotation_coverage": False, "qc": True,
            "gene_families": False, "overview": False,
            "run_manifest": False, "reports": False, "dashboard": True,
        },
        "dashboard": dict(dashboard or {}),
    }
    if steps:
        cfg["steps"].update(steps)
    return cfg


def build_plan(cfg, root):
    profile = resolve_organism_profile(cfg, ROOT)
    return build_analysis_plan(cfg, root, profile=profile)


def write_manifest(base_dir, step, model, slug, files, status="ok", **extra):
    base_dir = Path(base_dir)
    base_dir.mkdir(parents=True, exist_ok=True)
    listed, sizes = [], {}
    for rel, content in (files or {}).items():
        p = base_dir / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        with open(p, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(content)
        listed.append(rel)
        sizes[rel] = p.stat().st_size
    manifest = {
        "step": step,
        "model": model,
        "slug": slug,
        "created": "2026-01-01T00:00:00Z",
        "status": status,
        "files": listed,
        "file_sizes": sizes,
    }
    manifest.update(extra)
    (base_dir / f"{step}.manifest.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    return manifest


def write_samples(root):
    (Path(root) / "config").mkdir(parents=True, exist_ok=True)
    (Path(root) / "config" / "samples.tsv").write_text(
        "Sample names\tCondition\tBatch\n"
        "s1\tcontrol\tB1\ns2\ttreatment\tB2\ns3\tcontrol\tB1\ns4\ttreatment\tB2\n",
        encoding="utf-8",
        newline="\n",
    )


def standard_cpm():
    return (
        "gene_id\ts1\ts2\ts3\ts4\n"
        "g1\t10\t500\t20\t600\n"
        "g2\t800\t5\t700\t4\n"
        "g4\t50\t60\t70\t80\n"
        "g5\t200\t300\t250\t350\n"
    )


def rich_fixture(tmp):
    """Mixed fixture: inferential, descriptive, skipped and missing models."""
    tmp = Path(tmp)
    write_samples(tmp)
    models = [
        {"name": "M1", "slug": "m1"},
        {"name": "M2 descriptive", "slug": "m2"},
        {"name": "M3 skipped", "slug": "m3"},
        {"name": "M4 missing", "slug": "m4"},
    ]
    cfg = base_cfg(models=models)
    plan = build_plan(cfg, tmp)
    res = tmp / "results"

    de_ap = (
        "gene_id\tsymbol\tbaseMean\tlog2FoldChange\tlfcSE\tstat\tpvalue\tpadj\tbiotype\n"
        "g1\tG1\t100\t2.5\t0.2\t4.0\t0.001\t0.01\tprotein_coding\n"
        "g2\tG2\t90\t-2.2\t0.3\t-3.5\t0.002\t0.02\tprotein_coding\n"
        "g3\tG3\t80\t0.4\t0.1\t0.6\t0.5\t0.7\tprotein_coding\n"
        "g4\tG4\t70\tNA\tNA\tNA\tNA\tNA\tprotein_coding\n"
    )
    de_voom = (
        "gene_id\tsymbol\tAveExpr\tlogFC\tt\tpvalue\tpadj\tB\n"
        "g1\tG1\t5\t2.1\t3.9\t0.001\t0.012\t1.0\n"
        "g2\tG2\t5\t-1.9\t-3.1\t0.003\t0.03\t0.5\n"
        "g5\tG5\t4\t0.1\t0.2\t0.8\t0.9\t0.0\n"
    )
    fgsea = (
        "pathway\tpathway_name\tpval\tpadj\tlog2err\tES\tNES\tsize\tleadingEdge\n"
        "HALLMARK_X\tX\t0.001\t0.01\t0.1\t0.8\t2.1\t30\tg1;g2\n"
    )
    write_manifest(
        res / "models" / "m1" / "modern", "modern_de", "M1", "m1",
        {
            "de_deseq2_apeglm.tsv": de_ap,
            "de_limma_voom.tsv": de_voom,
            "cpm_matrix.tsv": standard_cpm(),
            "fgsea_H.tsv": fgsea,
        },
        method="deseq2/limma",
        features=["deseq2", "limma_voom", "fgsea"],
        gene_sets=["H"],
        design_formula="~ Condition",
        effect_description="Condition: treatment vs control",
        n_samples_used=4,
        n_genes_tested=4,
        deseq2_output_file="de_deseq2_apeglm.tsv",
        deseq2_shrinkage={
            "requested": "apeglm", "actual": "apeglm", "applied": True,
            "fallback": False, "reason": None,
        },
        samples_used=["s1", "s2", "s3", "s4"],
        collections=[{
            "analysis": "fgsea", "collection": "H", "n_sets": 1,
            "n_genes": 2, "status": "ok", "source": "msigdb",
        }],
        counts_cache={"status": "hit", "mode": "auto", "reason": None},
        counts_validation={
            "fractional_policy": "reject",
            "fractional_counts": {"policy": "reject", "n_affected": 0},
            "merge_separator": ",",
        },
    )
    write_manifest(
        res / "models" / "m1" / "de_comparison", "de_comparison", "M1", "m1",
        {
            "de_method_overview.tsv": (
                "method_key\tmethod\tstatus\tn_tested\n"
                "deseq2_apeglm\tDESeq2\tok\t4\n"
                "limma_voom\tlimma-voom\tok\t3\n"
                "limma_trend\tlimma-trend\tnot_run\t0\n"
            ),
            "de_method_pairs.tsv": (
                "pair_id\tn_shared_genes\tpearson_lfc\n"
                "deseq2_apeglm__limma_voom\t2\t0.99\n"
            ),
            "de_comparison.html": "<html>de comparison</html>",
        },
        status="ok (comparison performed across 2 methods)",
        status_code="ok",
        comparison_performed=True,
        usable_methods=["deseq2_apeglm", "limma_voom"],
        missing_methods=["limma_trend", "two_sample_log2fc_only"],
        n_methods_candidates=4,
        n_methods_usable=2,
        thresholds={"padj_cutoff": 0.05, "lfc_cutoff": 1.0},
        direction_check={"status": "ok"},
    )

    de_two = (
        "gene_id\tsymbol\tbaseMean\tlog2FoldChange\tlfcSE\tstat\tpvalue\tpadj\tbiotype\n"
        "g1\tG1\t20\t3.1\tNA\tNA\tNA\tNA\tprotein_coding\n"
        "g2\tG2\t10\t-1.5\tNA\tNA\tNA\tNA\tprotein_coding\n"
    )
    write_manifest(
        res / "models" / "m2" / "modern", "modern_de", "M2 descriptive", "m2",
        {"de_log2fc_only.tsv": de_two, "cpm_matrix.tsv": standard_cpm()},
        status="ok (two-sample log2FC-only)",
        method="two_sample_log2fc_only",
        features=["deseq2", "limma_voom", "fgsea"],
        gene_sets=["H"],
        n_samples_used=2,
        n_genes_tested=2,
        samples_used=["s1", "s2"],
        collections=[{
            "analysis": "fgsea", "collection": "H",
            "status": "skipped (two-sample log2FC-only mode)",
        }],
    )
    write_manifest(
        res / "models" / "m2" / "de_comparison", "de_comparison", "M2 descriptive", "m2",
        {"de_method_overview.tsv": "method_key\tmethod\tstatus\ntwo_sample_log2fc_only\tdescriptive\tskipped\n"},
        status="skipped", status_code="skipped",
        status_reason="descriptive two-sample log2FC-only mode (no inferential p-values); method comparison not applicable",
        comparison_performed=False,
        usable_methods=[], missing_methods=["two_sample_log2fc_only"],
    )

    write_manifest(
        res / "models" / "m3" / "modern", "modern_de", "M3 skipped", "m3",
        {}, status="skipped (no DE features requested)",
        method="deseq2/limma", features=[], gene_sets=[],
    )
    write_manifest(
        res / "models" / "m3" / "de_comparison", "de_comparison", "M3 skipped", "m3",
        {}, status="skipped", status_code="skipped",
    )
    # m4 has no modern_de.manifest.json on disk but already has de_comparison.
    write_manifest(
        res / "models" / "m4" / "de_comparison", "de_comparison", "M4 missing", "m4",
        {}, status="skipped", status_code="skipped",
    )

    write_manifest(
        res / "qc", "qc", None, None,
        {
            "library_sizes.tsv": (
                "sample\tlibrary_size\tdetected_genes\n"
                "s1\t1000\t500\ns2\t2000\t700\n"
            ),
            "warning_summary.tsv": (
                "warning_code\tseverity\ttarget\tmessage\n"
                "low_library\twarning\ts1\tlow library size for s1\n"
            ),
            "qc_thresholds.tsv": "parameter\tvalue\nmax_genes\t2000\n",
            "qc_report.html": "<html>qc</html>",
        },
        status="ok",
        organism="hsa",
        n_samples_total=4,
        n_samples_preserved=4,
        n_samples_flagged=1,
        samples_flagged=["s1"],
        removal_policy="none; all samples preserved",
        warnings_by_code={"low_library": 1},
        thresholds={"max_genes": 2000},
    )
    write_manifest(
        res / "cross_model", "cross_model", None, None,
        {
            "model_summary.tsv": (
                "model\tslug\tmodel_class\tmethod\tmethod_key\tmanifest_status\n"
                "M1\tm1\tinferential\tdeseq2/limma\tdeseq2_apeglm\tok\n"
                "M2 descriptive\tm2\tdescriptive\ttwo_sample_log2fc_only\ttwo_sample_log2fc_only\tok\n"
                "M3 skipped\tm3\tunavailable\t\t\tok\n"
                "M4 missing\tm4\tunavailable\t\t\tinvalid\n"
            ),
            "gene_effect_matrix_inferential.tsv": (
                "gene_id\tM1\n"
                "g1\t2.5\n"
                "g2\t-2.2\n"
                "g3\tNA\n"
            ),
            "gene_effect_matrix_descriptive.tsv": (
                "gene_id\tM2 descriptive\n"
                "g1\t3.1\n"
                "g2\t-1.5\n"
            ),
            "geneset_nes_matrix.tsv": "gene_set\tM1\nHALLMARK_X\t2.1\n",
            "gene_effect_long.tsv": (
                "model\tslug\tmodel_class\tmethod_key\tgene_id\teffect_log2fc\tpadj\n"
                "M1\tm1\tinferential\tdeseq2_apeglm\tg1\t2.5\t0.01\n"
            ),
            "warnings.tsv": (
                "warning_code\tseverity\ttarget\tmessage\n"
                "descriptive_models_separated\tinfo\tdescriptive\t1 descriptive model kept separate\n"
            ),
            "cross_model.html": "<html>cross model</html>",
        },
        status="ok",
        n_models_configured=4,
        n_models_inferential=1,
        n_models_descriptive=1,
        n_models_unavailable=2,
        thresholds={"padj_threshold": 0.05, "lfc_threshold": 1.0},
        geneset_status="ok (1 inferential model; NES matrix exported)",
        warnings=[{
            "warning_code": "descriptive_models_separated",
            "severity": "info",
            "target": "descriptive",
            "message": "1 descriptive model kept separate",
        }],
    )
    return tmp, cfg, plan


class DashboardPlanAndWiringTests(unittest.TestCase):
    def test_plan_dashboard_step_options_and_snapshot(self):
        cfg = base_cfg()
        plan = build_analysis_plan(cfg, ROOT)
        st = plan["steps"]["dashboard"]
        self.assertTrue(st["enabled"])
        self.assertEqual(st["flag"], "dashboard")
        self.assertEqual(st["scope"], "global")
        self.assertEqual(st["kind"], "reports")
        self.assertEqual(
            plan["dependencies"]["dashboard"],
            ["modern_de", "de_comparison", "qc", "cross_model"],
        )
        self.assertIn("config/config.yaml", st["inputs"])
        self.assertIn("workflow/scripts/dashboard.py", st["inputs"])
        self.assertIn("workflow/scripts/dashboard_template.html", st["inputs"])
        self.assertIn("results/models/m1/modern/modern_de.manifest.json", st["inputs"])
        self.assertIn("results/qc/qc.manifest.json", st["inputs"])
        self.assertIn("results/cross_model/cross_model.manifest.json", st["inputs"])
        self.assertIn("dashboard/dashboard.manifest.json", st["results_outputs"])
        self.assertIn("dashboard/dashboard.html", st["results_outputs"])
        self.assertIn("dashboard/dashboard_data.json", st["results_outputs"])
        self.assertIn("dashboard", plan["enabled_steps"])
        self.assertIn(
            {"label": "(dashboard)", "step": "dashboard",
             "path": "dashboard/dashboard.manifest.json"},
            plan["expected_outputs"]["top_manifests"],
        )
        self.assertIn("dashboard", plan["dependencies"]["run_manifest"])
        self.assertEqual(plan["inputs"]["dashboard"], {})
        cfg_opts = base_cfg(dashboard={"max_volcano_points": 50, "padj_threshold": 0.1})
        self.assertEqual(
            build_analysis_plan(cfg_opts, ROOT)["inputs"]["dashboard"],
            {"max_volcano_points": 50, "padj_threshold": 0.1},
        )

        # Disabled explicitly -> disabled_by_config, no outputs/top manifest.
        off = build_analysis_plan(base_cfg(steps={"dashboard": False}), ROOT)
        self.assertFalse(off["steps"]["dashboard"]["enabled"])
        self.assertEqual(
            off["skip_reasons"]["dashboard"]["code"], "disabled_by_config"
        )
        self.assertEqual(off["steps"]["dashboard"]["results_outputs"], [])
        self.assertNotIn("dashboard", off["enabled_steps"])
        self.assertNotIn(
            "(dashboard)",
            [x["label"] for x in off["expected_outputs"]["top_manifests"]],
        )

        # Independent of modern_de: when modern_de is off dashboard still runs
        # and records its inputs/dependencies without modern manifests.
        nomod = build_analysis_plan(
            base_cfg(steps={"modern_de": False, "de_comparison": False,
                            "cross_model": False, "qc": False}),
            ROOT,
        )
        self.assertTrue(nomod["steps"]["dashboard"]["enabled"])
        self.assertEqual(nomod["dependencies"]["dashboard"], [])

        # Repository plan fixture includes the dashboard step/top manifest/outputs.
        snapshot = load_repo_plan_fixture()
        self.assertTrue(snapshot["steps"]["dashboard"]["enabled"])
        self.assertIn(
            "dashboard/dashboard.manifest.json",
            snapshot["expected_outputs"]["all_results_outputs"],
        )
        self.assertIn(
            "(dashboard)",
            [x["label"] for x in snapshot["expected_outputs"]["top_manifests"]],
        )

    def test_snakefile_rules_common_and_reports_wiring(self):
        snakefile = (ROOT / "Snakefile").read_text(encoding="utf-8")
        self.assertIn('workflow", "rules", "dashboard.smk"', snakefile)
        self.assertIn("rule dashboard_all:", snakefile)
        self.assertIn("dashboard_targets()", snakefile)
        smk = (ROOT / "workflow" / "rules" / "dashboard.smk").read_text(encoding="utf-8")
        for needle in (
            "rule dashboard:", "unpack(dashboard_inputs)",
            'os.path.join(RESULTS, "dashboard", "dashboard.manifest.json")',
            'os.path.join(RESULTS, "dashboard", "dashboard.html")',
            'os.path.join(RESULTS, "dashboard", "dashboard_data.json")',
            'os.path.join(SCRIPTS_DIR, "rule_dashboard.py")',
            'os.path.join(LOGS, "benchmarks", "dashboard.tsv")',
            'get("dashboard_mem_mb", 2000)',
        ):
            self.assertIn(needle, smk)
        self.assertNotIn("    run:\n", smk)
        wrapper = (ROOT / "workflow" / "scripts" / "rule_dashboard.py").read_text(
            encoding="utf-8"
        )
        self.assertIn("from dashboard import write_dashboard", wrapper)
        common = (ROOT / "workflow" / "rules" / "common.smk").read_text(encoding="utf-8")
        self.assertIn("def dashboard_targets():", common)
        self.assertIn("def dashboard_inputs(wildcards=None):", common)
        self.assertIn("def dashboard_config():", common)
        pipeline = common[common.index("def pipeline_output_targets():"):
                          common.index("def run_manifest_targets():")]
        self.assertIn("dashboard_targets()", pipeline)
        dash_inputs = common[common.index("def dashboard_inputs("):
                              common.index("def report_targets(")]
        self.assertIn("dashboard.py", dash_inputs)
        self.assertIn("dashboard_template.html", dash_inputs)
        self.assertIn("plan_model_manifests", dash_inputs)
        summary = (ROOT / "reports" / "summary_report.qmd").read_text(encoding="utf-8")
        self.assertIn("../dashboard/dashboard.html", summary)
        self.assertIn("../dashboard/dashboard_data.json", summary)

    def test_config_validation_and_converter_dashboard_options(self):
        base = yaml.safe_load((ROOT / "config" / "config.yaml").read_text(encoding="utf-8"))
        cfg = copy.deepcopy(base)
        self.assertTrue(cfg["steps"]["dashboard"])
        self.assertEqual(cfg["dashboard"]["max_volcano_points"], 1500)
        validate_workflow_config(cfg, ROOT)

        cfg["steps"]["dashboard"] = False
        validate_workflow_config(cfg, ROOT)
        cfg["steps"]["dashboard"] = "yes"
        with self.assertRaises(ValueError) as ctx:
            validate_workflow_config(cfg, ROOT)
        self.assertIn("steps.dashboard", str(ctx.exception))

        invalid_cases = [
            ("not_mapping", "fast", "dashboard"),
            ("unknown_key", {"unknown": 1}, "unknown"),
            ("padj_zero", {"padj_threshold": 0}, "dashboard.padj_threshold"),
            ("padj_high", {"padj_threshold": 1.2}, "dashboard.padj_threshold"),
            ("lfc_negative", {"lfc_threshold": -0.1}, "dashboard.lfc_threshold"),
            ("volc_low", {"max_volcano_points": 5}, "dashboard.max_volcano_points"),
            ("volc_float", {"max_volcano_points": 10.5}, "dashboard.max_volcano_points"),
            ("heat_low", {"max_heatmap_genes": 1}, "dashboard.max_heatmap_genes"),
            ("geneset_low", {"max_geneset_heatmap_rows": 0},
             "dashboard.max_geneset_heatmap_rows"),
            ("rows_low", {"max_table_rows": 1}, "dashboard.max_table_rows"),
            ("rows_bool", {"max_table_rows": True}, "dashboard.max_table_rows"),
        ]
        for label, value, needle in invalid_cases:
            with self.subTest(case=label):
                cfg = copy.deepcopy(base)
                cfg["dashboard"] = value
                with self.assertRaises(ValueError) as ctx:
                    validate_workflow_config(cfg, ROOT)
                self.assertIn(needle, str(ctx.exception))

        self.assertEqual(normalize_dashboard_options(None), DEFAULT_DASHBOARD_OPTIONS)
        with self.assertRaises(ValueError):
            normalize_dashboard_options({"max_table_rows": 1})

        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            xlsx = make_workbook(
                tmp / "params.xlsx",
                ["Sample names", "Condition"],
                [["s1", "control"], ["s2", "treatment"],
                 ["s3", "control"], ["s4", "treatment"]],
                basic_pairs=[("Species", "human"), ("Models to Test", "Condition")],
            )
            out = tmp / "config"
            r = subprocess.run(
                [sys.executable, str(CONVERTER), str(xlsx), "--out-dir", str(out)],
                cwd=ROOT, capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            conv = yaml.safe_load((out / "config.yaml").read_text(encoding="utf-8"))
            self.assertTrue(conv["steps"]["dashboard"])
            self.assertEqual(conv["dashboard"]["padj_threshold"], 0.05)
            self.assertEqual(conv["dashboard"]["max_table_rows"], 3000)
            conv_val = copy.deepcopy(conv)
            table = counts_table_for_samples(out / "samples.tsv")
            if table is not None:
                conv_val["counts"]["table"] = str(table).replace("\\", "/")
            validate_workflow_config(conv_val, ROOT)

    def test_check_results_dashboard_config_scan_stale_and_missing(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            write_samples(tmp)
            models = [{"name": "M1", "slug": "m1"}]
            cfg = base_cfg(models=models, steps={
                "de_comparison": False, "cross_model": False, "qc": False,
                "run_manifest": False, "annotation_coverage": False,
                "gene_lookup": False, "publication": False, "de_excel": False,
            })
            plan = build_plan(cfg, tmp)
            res = tmp / "results"
            write_manifest(
                res / "models" / "m1" / "modern", "modern_de", "M1", "m1",
                {
                    "de_deseq2_apeglm.tsv": (
                        "gene_id\tsymbol\tlog2FoldChange\tpadj\n"
                        "g1\tG1\t2.0\t0.01\n"
                        "g2\tG2\t-1.5\t0.02\n"
                    ),
                    "cpm_matrix.tsv": "gene_id\ts1\ts2\ng1\t10\t20\ng2\t30\t5\n",
                },
                method="deseq2/limma", features=["deseq2"],
                samples_used=["s1", "s2"], n_genes_tested=2,
            )
            result = write_dashboard(
                res / "dashboard" / "dashboard.manifest.json",
                root=tmp, results_dir="results", plan=plan,
                options=cfg["dashboard"], created="2026-01-01T00:00:00Z",
            )
            self.assertEqual(result["manifest"]["status"], "ok")
            cfg_path = tmp / "config.yaml"
            cfg_path.write_text(yaml.safe_dump(cfg), encoding="utf-8")

            def run_check(*extra):
                return subprocess.run(
                    [sys.executable, str(CHECK_RESULTS), *map(str, extra)],
                    capture_output=True, text=True,
                )

            r = run_check("--results", res)
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            self.assertIn("(dashboard)", r.stdout)
            r = run_check("--results", res, "--config", cfg_path)
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            self.assertIn("(dashboard)", r.stdout)

            # stale/foreign file in dashboard dir is detected in both modes
            stale = res / "dashboard" / "stale.tsv"
            stale.write_text("old\n", encoding="utf-8")
            r = run_check("--results", res)
            self.assertEqual(r.returncode, 1)
            self.assertIn("not listed in manifest", r.stdout)
            r = run_check("--results", res, "--config", cfg_path)
            self.assertEqual(r.returncode, 1)
            self.assertIn("not listed in manifest", r.stdout)
            stale.unlink()

            # changed size is detected in both modes
            html = res / "dashboard" / "dashboard.html"
            original = html.read_text(encoding="utf-8")
            html.write_text(original + "\nchanged", encoding="utf-8")
            r = run_check("--results", res)
            self.assertEqual(r.returncode, 1)
            self.assertIn("changed size", r.stdout)
            r = run_check("--results", res, "--config", cfg_path)
            self.assertEqual(r.returncode, 1)
            self.assertIn("changed size", r.stdout)
            html.write_text(original, encoding="utf-8", newline="\n")

            # missing dashboard manifest -> config mode reports expected missing
            manifest = res / "dashboard" / "dashboard.manifest.json"
            saved = manifest.read_text(encoding="utf-8")
            manifest.unlink()
            r = run_check("--results", res, "--config", cfg_path)
            self.assertEqual(r.returncode, 1)
            self.assertIn("dashboard/dashboard.manifest.json", r.stdout)
            manifest.write_text(saved, encoding="utf-8")

            # disabling steps.dashboard removes the config-mode expectation
            cfg_off = copy.deepcopy(cfg)
            cfg_off["steps"]["dashboard"] = False
            cfg_off_path = tmp / "config_off.yaml"
            cfg_off_path.write_text(yaml.safe_dump(cfg_off), encoding="utf-8")
            r = run_check("--results", res, "--config", cfg_off_path)
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            self.assertNotIn("(dashboard)", r.stdout)


class DashboardDataAndHtmlTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls._td = tempfile.TemporaryDirectory()
        cls.tmp = Path(cls._td.name)
        cls.fixture_tmp, cls.cfg, cls.plan = rich_fixture(cls.tmp)
        cls.result = write_dashboard(
            cls.fixture_tmp / "results" / "dashboard" / "dashboard.manifest.json",
            root=cls.fixture_tmp,
            results_dir="results",
            plan=cls.plan,
            options=cls.cfg["dashboard"],
            created="2026-01-01T00:00:00Z",
        )
        cls.manifest = cls.result["manifest"]
        cls.payload = json.loads(
            Path(cls.result["data_path"]).read_text(encoding="utf-8")
        )
        cls.html = Path(cls.result["html_path"]).read_text(encoding="utf-8")

    @classmethod
    def tearDownClass(cls):
        cls._td.cleanup()

    def test_manifest_files_sizes_status_and_inputs(self):
        base = Path(self.result["manifest_path"]).parent
        self.assertEqual(self.manifest["step"], "dashboard")
        self.assertEqual(self.manifest["status"], "partial")
        self.assertEqual(self.manifest["files"], ["dashboard.html", "dashboard_data.json"])
        for rel in self.manifest["files"]:
            self.assertEqual(
                self.manifest["file_sizes"][rel], (base / rel).stat().st_size
            )
            self.assertTrue((base / rel).exists())
        self.assertEqual(self.manifest["n_models"], 4)
        self.assertEqual(self.manifest["n_inferential"], 1)
        self.assertEqual(self.manifest["n_descriptive"], 1)
        self.assertEqual(self.manifest["n_unavailable"], 2)
        self.assertEqual(
            self.manifest["model_statuses"],
            {"m1": "ok", "m2": "ok", "m3": "skipped", "m4": "missing_manifest"},
        )
        self.assertEqual(self.manifest["options"], DEFAULT_DASHBOARD_OPTIONS)
        self.assertEqual(self.manifest["data_caps"]["max_table_rows"], 3000)
        self.assertEqual(self.manifest["n_gene_search_genes"], 5)
        self.assertEqual(self.manifest["gene_search_status"], "ok")
        self.assertIn("models/m1/modern/modern_de.manifest.json",
                      self.manifest["inputs"])
        self.assertIn("qc/qc.manifest.json", self.manifest["inputs"])
        self.assertIn("cross_model/cross_model.manifest.json",
                      self.manifest["inputs"])
        self.assertTrue(any(
            i["code"] == "modern_manifest_missing" and i["severity"] == "error"
            and i["target"] == "m4"
            for i in self.manifest["issues"]
        ))

    def test_models_methods_and_descriptive_inferential_separation(self):
        models = {m["slug"]: m for m in self.payload["models"]}
        self.assertEqual(list(models), ["m1", "m2", "m3", "m4"])

        m1 = models["m1"]
        self.assertEqual(m1["status"], "ok")
        self.assertEqual(m1["model_class"], "inferential")
        self.assertEqual(m1["method_key"], "deseq2_apeglm")
        self.assertEqual(m1["manifest_status"], "ok")
        self.assertEqual(m1["n_genes_tested"], 4)
        self.assertTrue(m1["deseq2_shrinkage"]["applied"])
        self.assertEqual(m1["counts_cache_status"]["status"], "hit")
        methods = {m["key"]: m for m in m1["methods"]}
        self.assertEqual(methods["deseq2_apeglm"]["status"], "ok")
        self.assertEqual(methods["limma_voom"]["status"], "ok")
        # DESeq2 sibling is explained, never a spurious "not declared" warning.
        self.assertEqual(methods["deseq2_mle"]["status"], "not_produced")
        self.assertTrue(methods["deseq2_mle"]["status_detail"])
        self.assertEqual(methods["limma_trend"]["status"], "not_run")
        self.assertEqual(methods["two_sample_log2fc_only"]["status"], "not_applicable")
        self.assertFalse(any(
            i["code"] == "de_table_not_declared" and i["target"].startswith("m1")
            for i in self.payload["overview"]["issues"]
        ))

        m2 = models["m2"]
        self.assertEqual(m2["status"], "ok")
        self.assertEqual(m2["model_class"], "descriptive")
        self.assertEqual(m2["method_key"], "two_sample_log2fc_only")
        m2_methods = {m["key"]: m for m in m2["methods"]}
        self.assertEqual(m2_methods["two_sample_log2fc_only"]["status"], "ok")
        for key in ("deseq2_apeglm", "deseq2_mle", "limma_voom", "limma_trend"):
            self.assertEqual(m2_methods[key]["status"], "not_applicable")
            self.assertIn("descriptive two-sample", m2_methods[key]["status_detail"])
        volc2 = m2_methods["two_sample_log2fc_only"]["volcano"]
        self.assertFalse(volc2["available"])
        self.assertIn("no p-values", volc2["reason"].lower())
        self.assertTrue(all(p[3] is None for p in volc2["points"]))
        self.assertFalse(
            volc2["counts_at_configured_thresholds"]["pvalues_available"]
        )
        self.assertIsNone(volc2["counts_at_configured_thresholds"]["up"])
        # The descriptive DE table keeps NA p-values as null, not zero.
        table2 = self.payload["tables"]["models.m2.de.two_sample_log2fc_only"]
        padj_idx = table2["columns"].index("padj")
        self.assertTrue(all(row[padj_idx] is None for row in table2["rows"]))

        m3 = models["m3"]
        self.assertEqual(m3["status"], "skipped")
        self.assertEqual(m3["model_class"], "unavailable")
        self.assertIsNone(m3["method_key"])
        self.assertTrue(m3["methods"])
        self.assertTrue(all(
            m["status"] in ("not_run", "not_applicable") for m in m3["methods"]
        ))
        self.assertIn("skipped", m3["status_detail"])
        m4 = models["m4"]
        self.assertEqual(m4["status"], "missing_manifest")
        self.assertEqual(m4["model_class"], "unavailable")
        self.assertIn("missing", m4["status_detail"].lower())

    def test_de_tables_na_volcano_points_and_heatmap_values(self):
        m1 = next(m for m in self.payload["models"] if m["slug"] == "m1")
        methods = {m["key"]: m for m in m1["methods"]}
        de = methods["deseq2_apeglm"]
        table = self.payload["tables"][de["table_id"]]
        self.assertEqual(table["status"], "ok")
        self.assertFalse(table["truncated"])
        self.assertEqual(table["total_rows"], 4)
        self.assertEqual(table["shown_rows"], 4)
        cols = {c: i for i, c in enumerate(table["columns"])}
        rows = {row[cols["gene_id"]]: row for row in table["rows"]}
        # NA stays null (never 0-filled).
        self.assertIsNone(rows["g4"][cols["log2FoldChange"]])
        self.assertIsNone(rows["g4"][cols["padj"]])
        self.assertIsNone(rows["g4"][cols["stat"]])

        volc = de["volcano"]
        self.assertTrue(volc["available"])
        self.assertEqual(volc["shown_points"], 3)  # g4 has no finite log2FC
        self.assertEqual(volc["total_points"], 3)
        self.assertFalse(volc["truncated"])
        self.assertTrue(all(len(p) == 5 for p in volc["points"]))
        counts = volc["counts_at_configured_thresholds"]
        self.assertTrue(counts["pvalues_available"])
        self.assertEqual(counts["up"], 1)
        self.assertEqual(counts["down"], 1)
        self.assertEqual(counts["not_significant"], 1)
        self.assertEqual(counts["missing_lfc"], 1)

        hm = m1["heatmap"]
        self.assertTrue(hm["available"])
        self.assertEqual(hm["samples"], ["s1", "s2", "s3", "s4"])
        self.assertGreaterEqual(len(hm["method_genes"]["deseq2_apeglm"]), 1)
        self.assertGreaterEqual(len(hm["method_genes"]["limma_voom"]), 1)
        # Values are log2(CPM + 1) from the declared cpm_matrix.tsv.
        self.assertAlmostEqual(hm["gene_values"]["g1"][0], math.log2(11.0), places=4)
        self.assertAlmostEqual(hm["gene_values"]["g1"][1], math.log2(501.0), places=4)
        # g3 is a top DE gene but absent from cpm_matrix.tsv -> explicit NA.
        self.assertIn("g3", hm["method_genes"]["deseq2_apeglm"])
        self.assertNotIn("g3", hm["gene_values"])
        self.assertIn("g3", hm["missing_cpm_genes"])
        self.assertTrue(any(
            i["code"] == "heatmap_missing_cpm_genes" and i["target"] == "m1"
            for i in self.payload["overview"]["issues"]
        ))
        self.assertEqual(hm["value_transform"], "log2(CPM + 1)")

        # Descriptive model heatmap uses descriptive log2FC annotations.
        m2 = next(m for m in self.payload["models"] if m["slug"] == "m2")
        hm2 = m2["heatmap"]
        self.assertTrue(hm2["available"])
        self.assertTrue(hm2["method_genes"]["two_sample_log2fc_only"])
        ann = hm2["gene_annotations"]["g1"]["methods"]["two_sample_log2fc_only"]
        self.assertAlmostEqual(ann["log2fc"], 3.1)
        self.assertIsNone(ann["padj"])

    def test_global_gene_search_index_and_exact_first_query_logic(self):
        gs = self.payload["gene_search"]
        self.assertEqual(gs["status"], "ok")
        self.assertIn("declared modern_de DE tables", gs["source"])
        self.assertEqual(gs["n_genes"], 5)
        self.assertEqual(gs["n_de_tables"], 3)
        self.assertEqual(gs["models"], ["m1", "m2", "m3", "m4"])
        by_id = {g[0]: g for g in gs["genes"]}
        self.assertEqual(set(by_id), {"g1", "g2", "g3", "g4", "g5"})
        self.assertEqual(by_id["g1"][1], "G1")
        self.assertEqual([gs["models"][i] for i in by_id["g1"][2]], ["m1", "m2"])
        self.assertEqual([gs["models"][i] for i in by_id["g5"][2]], ["m1"])
        self.assertEqual(
            self.payload["links"]["gene_lookup_html"],
            "../gene_lookup/gene_lookup.html",
        )
        self.assertEqual(
            self.payload["links"]["gene_lookup_data_json"],
            "../gene_lookup/gene_lookup_data.json",
        )
        # Execute the actual search-ranking helpers + TableView.filteredRows
        # extracted from the generated HTML in node (when available).
        node = shutil.which("node")
        if not node:
            return
        js_match = re.search(r"<script>\s*(.*?)</script>\s*</body>", self.html,
                             re.S)
        self.assertIsNotNone(js_match)
        script = js_match.group(1)
        helpers = script[
            script.index("function fmt(v) {"):
            script.index("function wrapCanvasText")
        ]
        fr_start = script.index("TableView.prototype.filteredRows = function")
        fr_end = script.index("TableView.prototype.exportRows", fr_start)
        filtered = script[fr_start:fr_end]
        probe = helpers + "\nfunction TableView(){}\n" + filtered + r"""
function assert(cond, msg) { if (!cond) { throw new Error(msg); } }
assert(safeStripVersion("Atlant.gene.1") === "Atlant.gene.1", "unsafe strip");
assert(safeStripVersion("Atlant.gene.10.1") === "Atlant.gene.10", "safe strip");
assert(safeStripVersion("ENSG00000141510.9") === "ENSG00000141510", "ensembl strip");
assert(textSearchRank("Atlant.gene.1", "atlant.gene.1", "atlant.gene.1", false) === 0, "exact");
assert(textSearchRank("Atlant.gene.10.1", "atlant.gene.10.1", "atlant.gene.10", true) === 0, "version-normalized exact");
assert(textSearchRank("Atlant.gene.10", "atlant.gene.10.1", "atlant.gene.10", true) === 0, "base exact");
assert(textSearchRank("Atlant.gene.101", "atlant.gene.10.1", "atlant.gene.10", true) !== 0, "101 not exact");
assert(textSearchRank("ENSG00000141510", "ensg00000141510.9", "ensg00000141510", true) === 0, "ensembl version query");
var rows = [["Atlant.gene.10", "G10", 0.1], ["Atlant.gene.1", "G1", 0.2], ["Atlant.gene.101", "G101", 0.3]];
var fake = {
  getTable: function () { return { columns: ["gene_id", "symbol", "v"], rows: rows }; },
  search: { value: "Atlant.gene.1" }, filterColumn: { value: "" },
  filterValue: { value: "" }, sortCol: null, sortDir: 1
};
var out = TableView.prototype.filteredRows.call(fake).map(function (r) { return r[0]; });
assert(out[0] === "Atlant.gene.1", "exact first, got " + out.join(","));
assert(out.length === 3, "all substring matches kept");
assert(out[1] === "Atlant.gene.10" && out[2] === "Atlant.gene.101", "prefix order " + out.join(","));
var fake2 = {
  getTable: fake.getTable, search: { value: "" }, filterColumn: { value: "" },
  filterValue: { value: "" }, sortCol: 2, sortDir: -1
};
var out2 = TableView.prototype.filteredRows.call(fake2).map(function (r) { return r[0]; });
assert(out2[0] === "Atlant.gene.101" && out2[1] === "Atlant.gene.1" && out2[2] === "Atlant.gene.10", "numeric sort desc " + out2.join(","));
"""
        with tempfile.TemporaryDirectory() as td:
            probe_path = Path(td) / "probe.js"
            probe_path.write_text(probe, encoding="utf-8")
            r = subprocess.run([node, str(probe_path)], capture_output=True,
                               text=True)
            self.assertEqual(r.returncode, 0, r.stderr)

    def test_genesets_qc_de_comparison_cross_model_tables(self):
        m1 = next(m for m in self.payload["models"] if m["slug"] == "m1")
        gs1 = {g["kind"] + "_" + g["collection_raw"]: g for g in m1["genesets"]}
        self.assertEqual(gs1["fgsea_H"]["status"], "ok")
        self.assertIn("models.m1.genesets.fgsea_H", self.payload["tables"])
        gs_tab = self.payload["tables"]["models.m1.genesets.fgsea_H"]
        self.assertEqual(gs_tab["rows"][0][0], "HALLMARK_X")
        m2 = next(m for m in self.payload["models"] if m["slug"] == "m2")
        gs2 = {g["kind"] + "_" + g["collection_raw"]: g for g in m2["genesets"]}
        self.assertEqual(gs2["fgsea_H"]["status"], "skipped")
        self.assertIn("two-sample", gs2["fgsea_H"]["status_detail"])
        self.assertIsNone(gs2["fgsea_H"]["table_id"])

        self.assertEqual(m1["de_comparison"]["status"], "ok")
        self.assertIn("models.m1.de_comparison.de_method_overview",
                      self.payload["tables"])
        self.assertIn("models.m1.de_comparison.de_method_pairs",
                      self.payload["tables"])
        self.assertEqual(
            self.payload["tables"]["models.m1.de_comparison.de_method_pairs"]["rows"][0][0],
            "deseq2_apeglm__limma_voom",
        )

        qc = self.payload["qc"]
        self.assertEqual(qc["status"], "ok")
        self.assertEqual(qc["manifest_status"], "ok")
        self.assertIn("qc.library_sizes", self.payload["tables"])
        self.assertIn("qc.warning_summary", self.payload["tables"])
        self.assertEqual(qc["summary"]["n_samples_flagged"], 1)
        self.assertTrue(any(
            i["code"] == "low_library" and i["severity"] == "warning"
            for i in self.payload["overview"]["issues"]
        ))

        cm = self.payload["cross_model"]
        self.assertEqual(cm["status"], "ok")
        self.assertIn("cross_model.model_summary", self.payload["tables"])
        hms = cm["heatmaps"]
        self.assertTrue(hms["gene_effect_inferential"]["available"])
        self.assertIsNone(hms["gene_effect_inferential"]["reason"])
        self.assertEqual(hms["gene_effect_inferential"]["rows"], ["g1", "g2", "g3"])
        self.assertEqual(hms["gene_effect_inferential"]["cols"], ["M1"])
        self.assertEqual(
            hms["gene_effect_inferential"]["col_annotations"][0]["model_class"],
            "inferential",
        )
        self.assertEqual(
            hms["gene_effect_inferential"]["values"][2][0], None
        )  # NA stays null
        self.assertTrue(hms["gene_effect_descriptive"]["available"])
        self.assertEqual(
            hms["gene_effect_descriptive"]["col_annotations"][0]["model_class"],
            "descriptive",
        )
        self.assertTrue(hms["geneset_nes"]["available"])
        self.assertEqual(hms["geneset_nes"]["rows"], ["HALLMARK_X"])

    def test_html_offline_controls_accessibility_and_static_fallback(self):
        html = self.html
        # Offline: no external URLs/CDNs/resource loads in HTML/CSS/JS.
        self.assertNotRegex(html, r"https?://")
        self.assertNotRegex(html, r"<script[^>]+\bsrc\s*=")
        self.assertNotRegex(html, r"<link[^>]+\bhref\s*=")
        self.assertNotRegex(html, r'(?:src|href)\s*=\s*["\'](?:https?:)?//')

        # Linked model/method selection and table controls.
        for needle in (
            'id="model-select"', 'id="method-select"',
            'id="de-search"', 'id="de-filter-column"', 'id="de-filter-value"',
            'id="de-export-csv"', 'id="de-export-tsv"',
            'id="models-search"', 'id="models-filter-column"',
            'id="models-export-csv"', 'id="models-export-tsv"',
            'id="explorer-search"', 'id="explorer-filter-column"',
            'id="explorer-export-csv"', 'id="explorer-export-tsv"',
            'id="table-select"',
            'id="gene-search-input"', 'id="gene-search-button"',
            'id="gene-search-status"', 'id="gene-search-results"',
            'id="heatmap-values-search"', 'id="heatmap-values-filter-column"',
            'id="heatmap-values-filter-value"', 'id="heatmap-values-export-csv"',
            'id="heatmap-values-export-tsv"', 'id="heatmap-values-prev"',
            'id="heatmap-values-next"', 'id="heatmap-values-page-info"',
            'id="heatmap-values-page-size"', 'id="heatmap-values-table-status"',
            'id="heatmap-values-table"',
        ):
            self.assertIn(needle, html)

        # Interactive volcano and zoomable heatmap controls + keyboard access.
        for needle in (
            'id="volcano-canvas"', 'tabindex="0"', 'role="img"',
            'id="volcano-padj"', 'id="volcano-lfc"', 'id="volcano-labels"',
            'id="volcano-zoom-in"', 'id="volcano-zoom-out"', 'id="volcano-reset"',
            'id="heatmap-canvas"', 'id="heatmap-zoom-in"', 'id="heatmap-zoom-out"',
            'id="heatmap-reset"', 'id="cross-heatmap-canvas"',
            'id="cross-heatmap-select"', 'id="cross-heatmap-zoom-in"',
            'id="cross-heatmap-zoom-out"', 'id="cross-heatmap-reset"',
            'id="volcano-tooltip"', 'id="heatmap-tooltip"',
            'id="static-fallback"', "<noscript>",
            'aria-live="polite"', 'aria-label=',
        ):
            self.assertIn(needle, html)
        for js_needle in (
            "addEventListener(\"keydown\"", "ArrowLeft", "ArrowRight",
            "ArrowUp", "ArrowDown", "Shift", "Escape", "Home",
            "addEventListener(\"wheel\"", "Blob(", "URL.createObjectURL",
            "link.download", "aria-sort", "data-sort-col",
            "staticFallback.hidden = true", "cross-heatmap-select",
            "safeStripVersion", "textSearchRank", "setExternalTable",
            "valuesTableView", "data-gene-fill", "gene_lookup.html?gene=",
            "setExternalTable({",
        ):
            self.assertIn(js_needle, html)

        # Embedded main JSON + lazy table chunks reconstruct dashboard_data.json
        # exactly; explicit statuses are preserved.
        m = re.search(
            r'<script type="application/json" id="rtrans-dashboard-data">(.*?)</script>',
            html, re.S,
        )
        self.assertIsNotNone(m)
        embedded = json.loads(m.group(1))
        for cm in re.finditer(
            r'<script type="application/octet-stream" class="dashboard-table-chunk" '
            r'id="dashboard-table-chunk-(\d+)" data-table-chunk="\d+" '
            r'data-encoding="gzip\+base64">(.*?)</script>',
            html, re.S,
        ):
            chunk = json.loads(
                gzip.decompress(base64.b64decode(cm.group(2))).decode("utf-8")
            )
            tid = chunk["table_id"]
            table = embedded["tables"][tid]
            self.assertEqual(table["_chunk"], int(cm.group(1)))
            table["rows"] = chunk["rows"]
            table.pop("_chunk", None)
            table.pop("_rows_loaded", None)
            table.pop("_rows_count", None)
        self.assertEqual(embedded, self.payload)
        self.assertEqual(
            json.loads(Path(self.result["data_path"]).read_text(encoding="utf-8")),
            self.payload,
        )

        # Static fallback contains visible data without JS.
        fallback = html[html.index('<div id="static-fallback"'):
                        html.index('<!-- /static-fallback -->')]
        self.assertIn("M1", fallback)
        self.assertIn("M2 descriptive", fallback)
        self.assertIn("skipped", fallback)
        self.assertIn("missing_manifest", fallback)
        self.assertIn("descriptive two-sample", fallback)
        self.assertIn("<table>", fallback)
        self.assertIn("dashboard_data.json", fallback)
        self.assertIn("Global gene search", fallback)
        self.assertIn("gene_lookup.html", fallback)

        # JS syntax check with node when available (skipped otherwise).
        node = shutil.which("node")
        if node:
            js_match = re.search(r"<script>\s*(.*?)</script>\s*</body>", html, re.S)
            self.assertIsNotNone(js_match)
            with tempfile.TemporaryDirectory() as td:
                js_path = Path(td) / "dashboard.js"
                js_path.write_text(js_match.group(1), encoding="utf-8")
                r = subprocess.run(
                    [node, "--check", str(js_path)], capture_output=True, text=True
                )
                self.assertEqual(r.returncode, 0, r.stderr)

    def test_large_tables_embedded_as_lazy_chunks(self):
        with tempfile.TemporaryDirectory() as td:
            fx, cfg, plan = rich_fixture(Path(td))
            old_threshold = dashboard_module._HTML_TABLE_CHUNK_MIN_CHARS
            try:
                dashboard_module._HTML_TABLE_CHUNK_MIN_CHARS = 1
                result = write_dashboard(
                    fx / "results" / "dashboard" / "dashboard.manifest.json",
                    root=fx, results_dir="results", plan=plan,
                    options=cfg["dashboard"], created="2026-01-01T00:00:00Z",
                )
            finally:
                dashboard_module._HTML_TABLE_CHUNK_MIN_CHARS = old_threshold
            html = Path(result["html_path"]).read_text(encoding="utf-8")
            chunks = re.findall(
                r'<script type="application/octet-stream" class="dashboard-table-chunk" '
                r'id="dashboard-table-chunk-\d+" data-table-chunk="\d+" '
                r'data-encoding="gzip\+base64">(.*?)</script>',
                html, re.S,
            )
            self.assertGreater(len(chunks), 0)
            main = json.loads(re.search(
                r'<script type="application/json" id="rtrans-dashboard-data">(.*?)</script>',
                html, re.S,
            ).group(1))
            chunked = [t for t in main["tables"].values() if "_chunk" in t]
            self.assertGreater(len(chunked), 0)
            self.assertTrue(all(t["rows"] == [] for t in chunked))
            self.assertIn("ensureTableLoaded", html)
            self.assertIn("decodeTableChunk", html)
            # Structured data file remains complete (never chunk-stripped).
            data = json.loads(Path(result["data_path"]).read_text(encoding="utf-8"))
            self.assertFalse(any("_chunk" in t for t in data["tables"].values()))
            self.assertTrue(any(t.get("rows") for t in data["tables"].values()))

    def test_static_fallback_bounded_and_local_links_relative(self):
        links = self.payload["links"]
        self.assertTrue(links["summary_report"].startswith("../"))
        self.assertEqual(links["data_json"], "dashboard_data.json")
        self.assertFalse(any(
            str(v).startswith(("http://", "https://"))
            for v in links.values() if isinstance(v, str)
        ))
        # Static fallback is bounded: model/method tables are capped, not the
        # full raw dataset, while full loaded data stays in JSON.
        fallback = self.html[self.html.index('<div id="static-fallback"'):
                             self.html.index('<!-- /static-fallback -->')]
        self.assertLess(len(fallback), 60000)

    def test_caps_and_truncation_are_explicit(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            write_samples(tmp)
            cfg = base_cfg(
                dashboard={
                    "max_volcano_points": 10,
                    "max_table_rows": 15,
                    "max_heatmap_genes": 2,
                }
            )
            cfg["steps"].update({
                "de_comparison": False, "cross_model": False, "qc": False,
            })
            plan = build_plan(cfg, tmp)
            res = tmp / "results"
            n_genes = 30
            rows = ["gene_id\tsymbol\tbaseMean\tlog2FoldChange\tlfcSE\tstat\tpvalue\tpadj"]
            for i in range(1, n_genes + 1):
                lfc = 2.0 + i * 0.1 if i <= 6 else -(1.5 + i * 0.1)
                padj = 0.001 * i
                rows.append(f"g{i}\tG{i}\t100\t{lfc:.2f}\t0.2\t{3+i/10:.2f}\t{padj:.4f}\t{padj:.4f}")
            de_text = "\n".join(rows) + "\n"
            cpm_rows = ["gene_id\ts1\ts2"]
            for i in range(1, n_genes + 1):
                cpm_rows.append(f"g{i}\t{10*i}\t{20*i}")
            write_manifest(
                res / "models" / "m1" / "modern", "modern_de", "M1", "m1",
                {
                    "de_deseq2_apeglm.tsv": de_text,
                    "de_limma_voom.tsv": de_text.replace("baseMean\tlog2FoldChange",
                                                         "AveExpr\tlogFC").replace("\tpadj", "\tpadj"),
                    "cpm_matrix.tsv": "\n".join(cpm_rows) + "\n",
                },
                method="deseq2/limma", features=["deseq2", "limma_voom"],
                samples_used=["s1", "s2"], n_genes_tested=n_genes,
            )
            result = write_dashboard(
                res / "dashboard" / "dashboard.manifest.json",
                root=tmp, results_dir="results", plan=plan,
                options=cfg["dashboard"], created="2026-01-01T00:00:00Z",
            )
            payload = result["payload"]
            # Global gene search indexes every DE row, including rows beyond
            # the embedded table cap (g16..g30 are not in table.rows).
            gs = payload["gene_search"]
            self.assertEqual(gs["status"], "ok")
            self.assertEqual(gs["n_genes"], n_genes)
            gs_ids = {g[0] for g in gs["genes"]}
            self.assertIn("g30", gs_ids)
            model = payload["models"][0]
            de = next(m for m in model["methods"] if m["key"] == "deseq2_apeglm")
            table = payload["tables"][de["table_id"]]
            self.assertNotIn("g30", {r[0] for r in table["rows"]})
            self.assertEqual(table["total_rows"], 30)
            self.assertEqual(table["shown_rows"], 15)
            self.assertTrue(table["truncated"])
            self.assertEqual(table["selection"], "first_rows_in_file_order")
            volc = de["volcano"]
            self.assertTrue(volc["available"])
            self.assertEqual(volc["total_points"], 15)  # points from loaded rows
            self.assertEqual(volc["shown_points"], 10)
            self.assertTrue(volc["truncated"])
            self.assertEqual(volc["strategy"], "deterministic_even_stride_over_loaded_rows")
            self.assertTrue(volc["table_truncated"])
            hm = model["heatmap"]
            self.assertLessEqual(len(hm["method_genes"]["deseq2_apeglm"]), 2)
            self.assertLessEqual(len(hm["method_genes"]["limma_voom"]), 2)
            self.assertEqual(hm["max_genes_per_method"], 2)
            # Truncation is explicit in the manifest/data issues/notes.
            self.assertTrue(any(
                "rows" in i["message"] and "loaded rows" in i["message"]
                for i in payload["overview"]["issues"]
            ))


class DashboardSplitStagingTests(unittest.TestCase):
    def test_split_files_staging_chunk_roundtrip_and_visible_truncation(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            write_samples(tmp)
            cfg = base_cfg(
                steps={
                    "de_comparison": False, "cross_model": False, "qc": False,
                    "annotation_coverage": False, "enrichplot_viz": False,
                },
                dashboard={
                    "max_table_rows": 10,
                    "max_volcano_points": 10,
                    "max_heatmap_genes": 2,
                    "max_geneset_heatmap_rows": 1,
                },
            )
            plan = build_plan(cfg, tmp)
            res = tmp / "results"
            n_genes = 14
            de_rows = [
                "gene_id\tsymbol\tbaseMean\tlog2FoldChange\tlfcSE\tstat\tpvalue\tpadj"
            ]
            for i in range(1, n_genes + 1):
                lfc = 2.0 + i * 0.1 if i <= 7 else -(1.5 + i * 0.1)
                padj = 0.0005 * i
                de_rows.append(
                    f"g{i:02d}\tG{i:02d}\t100\t{lfc:.2f}\t0.2\t{lfc / 0.2:.2f}\t"
                    f"{padj:.4f}\t{padj:.4f}"
                )
            cpm_rows = ["gene_id\ts1\ts2"] + [
                f"g{i:02d}\t{10 * i}\t{20 * i}" for i in range(1, n_genes + 1)
            ]
            write_manifest(
                res / "models" / "m1" / "modern", "modern_de", "M1", "m1",
                {
                    "de_deseq2_apeglm.tsv": "\n".join(de_rows) + "\n",
                    "cpm_matrix.tsv": "\n".join(cpm_rows) + "\n",
                },
                method="deseq2/limma", features=["deseq2"],
                samples_used=["s1", "s2"], n_genes_tested=n_genes,
            )
            result = write_dashboard(
                res / "dashboard" / "dashboard.manifest.json",
                root=tmp, results_dir="results", plan=plan,
                options=cfg["dashboard"], created="2026-01-01T00:00:00Z",
                split_files=True,
            )
            manifest = result["manifest"]
            payload = result["payload"]
            self.assertEqual(manifest["payload"]["mode"], "split_files")
            self.assertTrue(manifest["payload"]["table_chunks_external"])
            self.assertTrue(manifest["payload"]["rows_staged_once"])
            self.assertGreater(manifest["payload"]["table_chunk_count"], 0)
            chunk_files = manifest["payload"]["table_chunk_files"]
            self.assertTrue(chunk_files)
            self.assertIn("dashboard.html", manifest["files"])
            self.assertIn("dashboard_data.json", manifest["files"])
            for rel in manifest["files"]:
                fp = res / "dashboard" / rel
                self.assertTrue(fp.is_file(), rel)
                self.assertEqual(fp.stat().st_size, manifest["file_sizes"][rel], rel)
            for rel in chunk_files:
                self.assertIn(rel, manifest["files"])
                self.assertTrue((res / "dashboard" / rel).is_file())

            html = Path(result["html_path"]).read_text(encoding="utf-8")
            self.assertNotRegex(html, r"https?://")
            # External chunks are loaded through relative classic scripts
            # (file:// compatible), not duplicated inline.
            self.assertIn('src="dashboard_chunks/dashboard_table_00000.js"', html)
            self.assertIn('data-external="dashboard_chunks/dashboard_table_00000.js"', html)
            inline_chunk_bodies = re.findall(
                r'<script type="application/octet-stream" class="dashboard-table-chunk" '
                r'[^>]*data-encoding="gzip\+base64"[^>]*>([^<]*)</script>',
                html,
            )
            self.assertTrue(inline_chunk_bodies)
            self.assertTrue(all(body == "" for body in inline_chunk_bodies))
            # Navigation/controls and explicit truncation are still visible.
            for needle in (
                'id="model-select"', 'id="de-search"', 'id="de-export-csv"',
                'id="volcano-zoom-in"', 'id="heatmap-zoom-in"',
                'id="overview-truncation"', "overview-truncation",
                'id="static-truncation-note"',
                "Explicit data limitations", "Shown", "static-fallback",
            ):
                self.assertIn(needle, html)

            # Staged dashboard_data.json references chunk files instead of
            # duplicating table rows; chunk files reconstruct the full rows.
            data = json.loads(Path(result["data_path"]).read_text(encoding="utf-8"))
            self.assertEqual(data["payload_format"], "staged-split-v1")
            self.assertEqual(data["chunk_files"], chunk_files)
            chunked = [
                (tid, t) for tid, t in data["tables"].items()
                if isinstance(t, dict) and t.get("_chunk_file")
            ]
            self.assertGreater(len(chunked), 0)
            for _tid, t in chunked:
                self.assertEqual(t["rows"], [])
                self.assertTrue(t["_rows_loaded"] is False)
                self.assertEqual(t["_chunk_file"], chunk_files[t["_chunk"]])
                self.assertEqual(t["_rows_count"], len(payload["tables"][t["id"]]["rows"]))
            for tid, t in chunked:
                js_text = (res / "dashboard" / t["_chunk_file"]).read_text(encoding="utf-8")
                self.assertIn("window.__RTRANS_DASHBOARD_TABLE_CHUNKS__", js_text)
                b64 = re.search(
                    r'window\.__RTRANS_DASHBOARD_TABLE_CHUNKS__\['
                    + str(t["_chunk"]) + r'\] = "([^"]+)";', js_text
                ).group(1)
                chunk = json.loads(gzip.decompress(base64.b64decode(b64)).decode("utf-8"))
                self.assertEqual(chunk["format"], "dashboard-table-chunk-v1")
                self.assertEqual(chunk["table_id"], tid)
                self.assertEqual(chunk["rows"], payload["tables"][tid]["rows"])

            # Truncation summary is explicit in payload, manifest and static UI.
            trunc = payload["truncation"]
            self.assertEqual(trunc, manifest["truncation"])
            self.assertEqual(trunc, data["truncation"])
            self.assertTrue(trunc["any_truncated"])
            self.assertGreaterEqual(trunc["n_truncated_tables"], 1)
            self.assertTrue(any(
                tbl["table_id"] == "models.m1.de.deseq2_apeglm"
                and tbl["total_rows"] == n_genes and tbl["shown_rows"] == 10
                and tbl["omitted_rows"] == n_genes - 10 and tbl["cap"] == 10
                for tbl in trunc["tables"]
            ))
            self.assertTrue(trunc["n_truncated_volcano"] >= 1)
            self.assertEqual(manifest["data_caps"]["max_table_rows"], 10)
            self.assertIn("truncated tables", html)
            self.assertIn("static-truncation-note", html)

    def test_split_files_default_mode_unchanged_contract(self):
        with tempfile.TemporaryDirectory() as td:
            fx, cfg, plan = rich_fixture(Path(td))
            result = write_dashboard(
                fx / "results" / "dashboard" / "dashboard.manifest.json",
                root=fx, results_dir="results", plan=plan,
                options=cfg["dashboard"], created="2026-01-01T00:00:00Z",
            )
            self.assertEqual(
                result["manifest"]["files"], ["dashboard.html", "dashboard_data.json"]
            )
            self.assertEqual(result["manifest"]["payload"]["mode"], "inline")
            self.assertFalse(result["manifest"]["payload"]["rows_staged_once"])


class DashboardManyModelTests(unittest.TestCase):
    def test_many_model_fixture_generation_time_size_and_data(self):
        n_models = 50
        n_genes = 30
        n_methods = 2
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            write_samples(tmp)
            models = [{"name": f"Model {i:02d}", "slug": f"m{i:02d}"}
                      for i in range(n_models)]
            cfg = base_cfg(models=models, steps={
                "de_comparison": False, "cross_model": False, "qc": False,
                "annotation_coverage": False, "enrichplot_viz": False,
            })
            plan = build_plan(cfg, tmp)
            res = tmp / "results"
            cpm = ["gene_id\ts1\ts2\ts3\ts4\ts5\ts6"]
            for g in range(n_genes):
                cpm.append(f"g{g:03d}\t" + "\t".join(
                    str(10 + g + s * 7) for s in range(6)
                ))
            cpm_text = "\n".join(cpm) + "\n"
            for i, m in enumerate(models):
                rows = [
                    "gene_id\tsymbol\tbaseMean\tlog2FoldChange\tlfcSE\tstat\tpvalue\tpadj"
                ]
                for g in range(n_genes):
                    lfc = ((g % 7) - 3) * 0.8 + (i % 3) * 0.05
                    padj = max(1e-6, ((g + 1) * (i + 2)) / 5000.0)
                    rows.append(
                        f"g{g:03d}\tG{g:03d}\t{100 + g}\t{lfc:.4f}\t0.2\t"
                        f"{lfc / 0.2:.3f}\t{padj:.6f}\t{padj:.6f}"
                    )
                de_text = "\n".join(rows) + "\n"
                voom = (
                    "gene_id\tsymbol\tAveExpr\tlogFC\tt\tpvalue\tpadj\tB\n"
                    + "\n".join(
                        f"g{g:03d}\tG{g:03d}\t5\t{((g % 5) - 2) * 0.9:.4f}\t"
                        f"{((g % 5) - 2) * 3.0:.3f}\t0.01\t0.02\t1.0"
                        for g in range(n_genes)
                    ) + "\n"
                )
                write_manifest(
                    res / "models" / m["slug"] / "modern", "modern_de",
                    m["name"], m["slug"],
                    {
                        "de_deseq2_apeglm.tsv": de_text,
                        "de_limma_voom.tsv": voom,
                        "cpm_matrix.tsv": cpm_text,
                    },
                    method="deseq2/limma",
                    features=["deseq2", "limma_voom"],
                    gene_sets=["H"],
                    n_genes_tested=n_genes,
                    samples_used=["s1", "s2", "s3", "s4", "s5", "s6"],
                    collections=[],
                )
            t0 = time.perf_counter()
            result = write_dashboard(
                res / "dashboard" / "dashboard.manifest.json",
                root=tmp, results_dir="results", plan=plan,
                options=cfg["dashboard"], created="2026-01-01T00:00:00Z",
            )
            elapsed = time.perf_counter() - t0
            manifest = result["manifest"]
            payload = result["payload"]
            html_size = Path(result["html_path"]).stat().st_size
            data_size = Path(result["data_path"]).stat().st_size
            self.assertEqual(manifest["status"], "ok", manifest["issues"])
            self.assertEqual(manifest["n_models"], n_models)
            self.assertEqual(len(payload["models"]), n_models)
            self.assertEqual(
                [m["slug"] for m in payload["models"]],
                [m["slug"] for m in models],
            )
            self.assertTrue(all(m["status"] == "ok" for m in payload["models"]))
            de_tables = [
                tid for tid in payload["tables"] if ".de." in tid
            ]
            self.assertEqual(len(de_tables), n_models * n_methods)
            self.assertLess(elapsed, 20.0, f"dashboard generation took {elapsed:.2f}s")
            self.assertLess(html_size, 6 * 1024 * 1024,
                            f"dashboard.html too large: {html_size}")
            self.assertLess(data_size, 6 * 1024 * 1024,
                            f"dashboard_data.json too large: {data_size}")
            html = Path(result["html_path"]).read_text(encoding="utf-8")
            self.assertNotRegex(html, r"https?://")
            self.assertIn("m49", html)
            static = html[html.index('<div id="static-fallback"'):
                          html.index('<!-- /static-fallback -->')]
            self.assertIn("Model 49", static)
            self.assertLess(len(static), 200000)


if __name__ == "__main__":
    unittest.main()
