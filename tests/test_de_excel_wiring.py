import copy
import importlib.util
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import yaml

from helpers import ROOT, counts_table_for_samples, load_repo_plan_fixture, make_workbook

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
from analysis_plan import build_analysis_plan  # noqa: E402
from config_validation import validate_workflow_config  # noqa: E402
from run_manifest import collect_warnings_and_fallbacks  # noqa: E402

CONVERTER = ROOT / "bin" / "rtrans-params-to-yaml.py"
CHECK_RESULTS = ROOT / "bin" / "check_results.py"


def base_cfg(**extra):
    cfg = {
        "species": "human",
        "organism": "human",
        "results_dir": "results",
        "parameters_file": "examples/RTrans.parameters.xlsx",
        "models": [{"name": "M1", "slug": "m1"}],
    }
    cfg.update(extra)
    return cfg


def write_manifest(base_dir: Path, step: str, model, files: dict):
    base_dir.mkdir(parents=True, exist_ok=True)
    listed, sizes = [], {}
    for rel, content in files.items():
        p = base_dir / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(content if isinstance(content, bytes) else content.encode("utf-8"))
        listed.append(rel)
        sizes[rel] = p.stat().st_size
    manifest = {
        "step": step, "model": model, "files": listed,
        "file_sizes": sizes, "status": "ok",
    }
    (base_dir / f"{step}.manifest.json").write_text(
        json.dumps(manifest), encoding="utf-8"
    )
    return manifest


class DeExcelPlanTests(unittest.TestCase):
    def test_plan_registers_de_excel_dependencies_outputs_and_inputs(self):
        cfg = base_cfg(de_excel={"top_n": [10, 5], "padj_threshold": 0.1})
        plan = build_analysis_plan(cfg, ROOT)
        st = plan["steps"]["de_excel"]
        self.assertTrue(st["enabled"])
        self.assertEqual(st["kind"], "modern")
        self.assertEqual(st["scope"], "per_model")
        self.assertEqual(st["manifest_key"], "de_excel")
        self.assertEqual(plan["dependencies"]["de_excel"], ["modern_de"])
        self.assertIn("de_excel", plan["enabled_steps"])
        self.assertEqual(plan["inputs"]["de_excel"], {"top_n": [10, 5], "padj_threshold": 0.1})
        cfg_order = base_cfg(
            de_excel={"gene_order_file": "selection.tsv", "include_genes": ["G1"]}
        )
        plan_order = build_analysis_plan(cfg_order, ROOT)
        self.assertIn("selection.tsv", plan_order["steps"]["de_excel"]["inputs"])
        self.assertIn("selection.tsv", plan_order["inputs"]["de_excel"]["gene_order_file"])
        self.assertIn("models/m1/de_excel/de_excel.manifest.json", st["results_outputs"])
        self.assertIn("models/m1/de_excel/de_excel.xlsx", st["results_outputs"])
        self.assertIn("de_excel/de_excel.manifest.json", st["results_outputs"])
        self.assertIn("de_excel/de_excel.xlsx", st["results_outputs"])
        mp = plan["expected_outputs"]["model_manifests"]["m1"]
        self.assertEqual(mp["de_excel"], "models/m1/de_excel/de_excel.manifest.json")
        self.assertIn(
            {"label": "(de_excel)", "step": "de_excel",
             "path": "de_excel/de_excel.manifest.json"},
            plan["expected_outputs"]["top_manifests"],
        )
        self.assertIn("de_excel", plan["dependencies"]["reports"])
        self.assertIn("de_excel", plan["dependencies"]["run_manifest"])
        self.assertIn("de_excel/de_excel.manifest.json",
                      plan["expected_outputs"]["all_results_outputs"])
        self.assertIn("models/m1/de_excel/de_excel.xlsx",
                      plan["expected_outputs"]["all_results_outputs"])
        # legacy organisms declare legacy CPMs.tsv fallback inputs explicitly
        self.assertTrue(any(str(x).endswith("CPMs.tsv") for x in st["inputs"]))
        self.assertTrue(any(str(x).endswith("prepare.manifest.json") for x in st["inputs"]))
        # non-legacy organisms do not depend on prepare/CPMs.tsv
        plan_arab = build_analysis_plan(
            base_cfg(species="arabidopsis", organism="arabidopsis"), ROOT
        )
        self.assertTrue(plan_arab["steps"]["de_excel"]["enabled"])
        self.assertEqual(plan_arab["dependencies"]["de_excel"], ["modern_de"])
        self.assertFalse(any(str(x).endswith("CPMs.tsv")
                             for x in plan_arab["steps"]["de_excel"]["inputs"]))
        self.assertIn("de_excel",
                      plan_arab["expected_outputs"]["model_manifests"]["m1"])

    def test_plan_de_excel_disabled_and_missing_prerequisite(self):
        p_off = build_analysis_plan(base_cfg(steps={"de_excel": False}), ROOT)
        self.assertFalse(p_off["steps"]["de_excel"]["enabled"])
        self.assertEqual(p_off["skip_reasons"]["de_excel"]["code"], "disabled_by_config")
        self.assertEqual(p_off["steps"]["de_excel"]["results_outputs"], [])
        self.assertNotIn("de_excel", p_off["expected_outputs"]["model_manifests"]["m1"])
        self.assertNotIn("(de_excel)",
                         [x["label"] for x in p_off["expected_outputs"]["top_manifests"]])
        self.assertNotIn("de_excel", p_off["enabled_steps"])

        p_nomod = build_analysis_plan(base_cfg(steps={"modern_de": False}), ROOT)
        self.assertFalse(p_nomod["steps"]["de_excel"]["enabled"])
        self.assertEqual(p_nomod["skip_reasons"]["de_excel"]["code"], "missing_prerequisite")
        self.assertNotIn("de_excel", p_nomod["expected_outputs"]["model_manifests"]["m1"])
        self.assertNotIn("(de_excel)",
                         [x["label"] for x in p_nomod["expected_outputs"]["top_manifests"]])

    def test_repo_plan_snapshot_includes_de_excel(self):
        snapshot = load_repo_plan_fixture()
        self.assertIn("de_excel", snapshot["steps"])
        self.assertTrue(snapshot["steps"]["de_excel"]["enabled"])
        self.assertIn("de_excel",
                      snapshot["expected_outputs"]["model_manifests"]["m1c_vs_m1b"])
        self.assertIn(
            "de_excel/de_excel.manifest.json",
            [x["path"] for x in snapshot["expected_outputs"]["top_manifests"]],
        )


class DeExcelConfigTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.base_cfg = yaml.safe_load(
            (ROOT / "config" / "config.yaml").read_text(encoding="utf-8")
        )

    def test_schema_and_repo_config_include_de_excel(self):
        schema = (ROOT / "workflow" / "schemas" / "config.schema.yaml").read_text(
            encoding="utf-8"
        )
        self.assertIn("de_excel: {type: boolean}", schema)
        for needle in ("top_n:", "padj_threshold:", "lfc_threshold:",
                       "max_genes:", "max_models:", "max_formatted_cells:",
                       "include_genes:", "exclude_genes:", "gene_order_file:",
                       "group_column:", "compact_visuals:",
                       "compact_visuals_max_rows:", "compact_visuals_max_columns:"):
            self.assertIn(needle, schema)
        cfg_text = (ROOT / "config" / "config.yaml").read_text(encoding="utf-8")
        self.assertIn("de_excel: true", cfg_text)
        self.assertIn("de_excel:", cfg_text)
        self.assertIn("top_n:", cfg_text)
        self.assertIn("de_excel_config", self._report_checks(self.base_cfg))
        docs_page = ROOT / "docs" / "de_excel.md"
        self.assertTrue(docs_page.is_file())
        docs_text = docs_page.read_text(encoding="utf-8")
        for needle in ("include_genes", "exclude_genes", "gene_order_file",
                       "group_column", "compact_visuals", "compact_visuals_max_rows",
                       "compact_visuals_max_columns"):
            self.assertIn(needle, docs_text)
        readme = (ROOT / "README.md").read_text(encoding="utf-8")
        self.assertIn("docs/de_excel.md", readme)

    def _report_checks(self, cfg):
        report = validate_workflow_config(copy.deepcopy(cfg), ROOT)
        return [c["name"] for c in report["checks"]]

    def test_de_excel_config_validation(self):
        cfg = copy.deepcopy(self.base_cfg)
        cfg["de_excel"] = {
            "top_n": [5000, 1000, 100, 50],
            "padj_threshold": 0.1,
            "lfc_threshold": 0.5,
            "max_genes": 200,
            "max_models": 5,
            "max_formatted_cells": 1000,
            "include_genes": ["G1", "G2"],
            "exclude_genes": ["G3"],
            "gene_order_file": "selection.tsv",
            "group_column": "Condition",
            "compact_visuals": True,
            "compact_visuals_max_rows": 50,
            "compact_visuals_max_columns": 20,
        }
        validate_workflow_config(cfg, ROOT)
        cfg["de_excel"] = {"top_n": [10], "max_genes": None, "max_models": None}
        cfg["steps"]["de_excel"] = False
        validate_workflow_config(cfg, ROOT)

        cfg = copy.deepcopy(self.base_cfg)
        cfg["steps"]["de_excel"] = "yes"
        with self.assertRaises(ValueError) as ctx:
            validate_workflow_config(cfg, ROOT)
        self.assertIn("de_excel", str(ctx.exception))

        invalid_cases = [
            ("not_mapping", "fast", "de_excel"),
            ("unknown_key", {"unknown": 1}, "unknown"),
            ("top_n_empty", {"top_n": []}, "top_n"),
            ("top_n_dup", {"top_n": [5, 5]}, "top_n"),
            ("top_n_str", {"top_n": ["5"]}, "top_n"),
            ("top_n_zero", {"top_n": [0]}, "top_n"),
            ("padj_type", {"padj_threshold": "0.05"}, "padj_threshold"),
            ("padj_low", {"padj_threshold": -0.1}, "padj_threshold"),
            ("padj_high", {"padj_threshold": 1.5}, "padj_threshold"),
            ("lfc_negative", {"lfc_threshold": -1}, "lfc_threshold"),
            ("lfc_type", {"lfc_threshold": "1"}, "lfc_threshold"),
            ("max_genes_zero", {"max_genes": 0}, "max_genes"),
            ("max_genes_float", {"max_genes": 2.5}, "max_genes"),
            ("max_models_zero", {"max_models": 0}, "max_models"),
            ("max_cells_neg", {"max_formatted_cells": -1}, "max_formatted_cells"),
            ("include_dup", {"include_genes": ["G1", "G1"]}, "duplicate"),
            ("exclude_non_str", {"exclude_genes": [1]}, "exclude_genes"),
            ("include_empty", {"include_genes": [""]}, "include_genes"),
            ("include_not_list", {"include_genes": "G1,G2"}, "include_genes"),
            ("include_exclude_conflict",
             {"include_genes": ["G1"], "exclude_genes": ["G1"]}, "conflict"),
            ("order_file_empty", {"gene_order_file": ""}, "gene_order_file"),
            ("group_column_empty", {"group_column": "  "}, "group_column"),
            ("compact_visuals_str", {"compact_visuals": "yes"}, "compact_visuals"),
            ("compact_rows_neg", {"compact_visuals_max_rows": -1},
             "compact_visuals_max_rows"),
            ("compact_cols_bool", {"compact_visuals_max_columns": True},
             "compact_visuals_max_columns"),
        ]
        for label, value, needle in invalid_cases:
            with self.subTest(case=label):
                cfg = copy.deepcopy(self.base_cfg)
                cfg["de_excel"] = value
                with self.assertRaises(ValueError) as ctx:
                    validate_workflow_config(cfg, ROOT)
                msg = str(ctx.exception).lower()
                if needle == "duplicate":
                    self.assertTrue("duplicate" in msg or "non-unique" in msg, msg)
                else:
                    self.assertIn(needle.lower(), msg)

    def test_converter_writes_de_excel_defaults_and_plan(self):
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
            cfg = yaml.safe_load((out / "config.yaml").read_text(encoding="utf-8"))
            self.assertTrue(cfg["steps"]["de_excel"])
            self.assertEqual(cfg["de_excel"]["top_n"], [5000, 1000, 100, 50])
            self.assertEqual(cfg["de_excel"]["padj_threshold"], 0.05)
            self.assertEqual(cfg["de_excel"]["lfc_threshold"], 1.0)
            self.assertIn("max_genes", cfg["de_excel"])
            self.assertIn("max_models", cfg["de_excel"])
            cfg_val = copy.deepcopy(cfg)
            table = counts_table_for_samples(out / "samples.tsv")
            if table is not None:
                cfg_val["counts"]["table"] = str(table).replace("\\", "/")
            validate_workflow_config(cfg_val, ROOT)
            plan = json.loads((out / "analysis_plan.json").read_text(encoding="utf-8"))
            self.assertTrue(plan["steps"]["de_excel"]["enabled"])
            self.assertIn("de_excel", plan["expected_outputs"]["model_manifests"]["condition"])


class DeExcelWiringTests(unittest.TestCase):
    def test_snakefile_common_rule_reports_docs_and_ci(self):
        snake = (ROOT / "Snakefile").read_text(encoding="utf-8")
        self.assertIn('workflow", "rules", "de_excel.smk"', snake)
        self.assertIn("rule de_excel_all:", snake)
        self.assertIn("rule de_excel_joint_all:", snake)
        self.assertIn("de_excel_targets()", snake)
        self.assertIn("de_excel_joint_targets()", snake)
        common = (ROOT / "workflow" / "rules" / "common.smk").read_text(encoding="utf-8")
        for needle in (
            "def de_excel_config_b64():",
            "def de_excel_targets():",
            "def de_excel_joint_targets():",
            "def de_excel_inputs(wildcards):",
            "def de_excel_joint_inputs(wildcards=None):",
            "def de_excel_selection_inputs():",
            "gene_order_file",
            'config.get("de_excel", {})',
            'if key in ("modern", "enrichplot", "de_comparison", "de_excel"):',
            "de_excel_targets()",
        ):
            self.assertIn(needle, common)
        rule = (ROOT / "workflow" / "rules" / "de_excel.smk").read_text(encoding="utf-8")
        for needle in (
            "rule de_excel:", "rule de_excel_joint:", "de_excel_inputs",
            "de_excel_joint_inputs", 'os.path.join(SCRIPTS_DIR, "rule_de_excel.py")',
            "de_excel.xlsx", "de_excel.manifest.json",
            "de_excel_mem_mb", "de_excel_joint_mem_mb",
        ):
            self.assertIn(needle, rule)
        self.assertNotIn("    run:\n", rule)
        self.assertTrue((ROOT / "workflow" / "scripts" / "de_excel.py").exists())
        self.assertTrue((ROOT / "workflow" / "scripts" / "step_de_excel.py").exists())
        wrapper = (ROOT / "workflow" / "scripts" / "rule_de_excel.py").read_text(
            encoding="utf-8"
        )
        for needle in ("step_de_excel", "run_model_step", "run_joint_step"):
            self.assertIn(needle, wrapper)
        reports = (ROOT / "workflow" / "rules" / "reports.smk").read_text(encoding="utf-8")
        self.assertIn("de_excel_manifest", reports)
        model_qmd = (ROOT / "reports" / "model_report.qmd").read_text(encoding="utf-8")
        for needle in ("de_excel", "descriptive; no p-values", "de_excel.xlsx"):
            self.assertIn(needle, model_qmd)
        summary_qmd = (ROOT / "reports" / "summary_report.qmd").read_text(encoding="utf-8")
        for needle in ("de_excel", "Top-", "descriptive; no p-values"):
            self.assertIn(needle, summary_qmd)
        readme = (ROOT / "README.md").read_text(encoding="utf-8")
        self.assertIn("de_excel", readme)
        self.assertIn("issue #27", readme)
        docs = (ROOT / "docs" / "architecture.md").read_text(encoding="utf-8")
        self.assertIn("de_excel", docs)
        self.assertIn("issue #27", docs)
        ci = (ROOT / ".github" / "workflows" / "ci.yml").read_text(encoding="utf-8")
        self.assertIn("xlsxwriter", ci)
        defaults = (ROOT / "benchmarks" / "resource_defaults.yaml").read_text(
            encoding="utf-8"
        )
        self.assertIn("de_excel:", defaults)
        self.assertIn("de_excel_joint:", defaults)


class DeExcelCheckResultsAndManifestTests(unittest.TestCase):
    def test_check_results_expected_and_config_scan_modes(self):
        spec = importlib.util.spec_from_file_location(
            "check_results_de_excel_mod", CHECK_RESULTS
        )
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        cfg = {
            "models": [{"name": "M1", "slug": "m1"}],
            "steps": {"modern_de": True},
        }
        model_steps, tops, _ = mod.expected_from_config(cfg)
        self.assertEqual(model_steps["m1"].get("de_excel"),
                         "models/m1/de_excel/de_excel.manifest.json")
        self.assertIn(("(de_excel)", "de_excel/de_excel.manifest.json"), tops)
        cfg["steps"]["de_excel"] = False
        model_steps, tops, _ = mod.expected_from_config(cfg)
        self.assertNotIn("de_excel", model_steps["m1"])
        self.assertNotIn("(de_excel)", [x[0] for x in tops])
        cfg["steps"].pop("de_excel")
        cfg["steps"]["modern_de"] = False
        model_steps, tops, _ = mod.expected_from_config(cfg)
        self.assertNotIn("de_excel", model_steps["m1"])
        self.assertNotIn("(de_excel)", [x[0] for x in tops])

        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            res = tmp / "results"
            model_dir = res / "models" / "m1"
            write_manifest(model_dir / "modern", "modern_de", "m1",
                           {"de_limma_voom.tsv": "gene_id\tlogFC\tpadj\nG1\t1\t0.01\n"})
            de_dir = model_dir / "de_excel"
            write_manifest(de_dir, "de_excel", "m1", {"de_excel.xlsx": b"xlsx-bytes"})
            joint_dir = res / "de_excel"
            write_manifest(joint_dir, "de_excel", None, {"de_excel.xlsx": b"joint-bytes"})
            cfg = {
                "species": "human", "organism": "human",
                "results_dir": str(res), "log_dir": str(tmp / "logs"),
                "counts": {"dir": "counts", "suffix": ".txt", "table": None},
                "samples": "samples.tsv",
                "models": [{"name": "M1", "slug": "m1"}],
                "steps": {
                    "prepare": False, "de": False, "heatmaps": False,
                    "indetails": False, "kegg_viz": False, "enrichment": {},
                    "expression_profiles": {}, "summaries": False, "wgcna": False,
                    "modern_de": True, "de_comparison": False, "de_excel": True,
                    "enrichplot_viz": False, "annotation_coverage": False,
                    "qc": False, "reports": False, "run_manifest": False,
                    "cross_model": False, "gene_lookup": False,
                    "dashboard": False, "publication": False,
                    "gene_families": False, "overview": False,
                },
            }
            cfg_path = tmp / "config.yaml"
            cfg_path.write_text(yaml.safe_dump(cfg), encoding="utf-8")
            r = subprocess.run(
                [sys.executable, str(CHECK_RESULTS), "--results", str(res),
                 "--config", str(cfg_path)],
                capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            # stale file in per-model de_excel dir is detected
            stale = de_dir / "stale.xlsx"
            stale.write_bytes(b"old")
            r = subprocess.run(
                [sys.executable, str(CHECK_RESULTS), "--results", str(res),
                 "--config", str(cfg_path)],
                capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 1)
            self.assertIn("stale", r.stdout)
            stale.unlink()
            # missing workbook is detected
            (de_dir / "de_excel.xlsx").unlink()
            r = subprocess.run(
                [sys.executable, str(CHECK_RESULTS), "--results", str(res),
                 "--config", str(cfg_path)],
                capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 1)
            self.assertIn("de_excel.xlsx", r.stdout)
            (de_dir / "de_excel.xlsx").write_bytes(b"xlsx-bytes")
            # changed size is detected
            (de_dir / "de_excel.xlsx").write_bytes(b"xlsx-bytes-longer")
            r = subprocess.run(
                [sys.executable, str(CHECK_RESULTS), "--results", str(res),
                 "--config", str(cfg_path)],
                capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 1)
            self.assertIn("changed size", r.stdout)
            (de_dir / "de_excel.xlsx").write_bytes(b"xlsx-bytes")
            # scan mode checks top-level results/de_excel
            (res / "models").mkdir(parents=True, exist_ok=True)
            r = subprocess.run(
                [sys.executable, str(CHECK_RESULTS), "--results", str(res)],
                capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            (joint_dir / "stale.xlsx").write_bytes(b"old")
            r = subprocess.run(
                [sys.executable, str(CHECK_RESULTS), "--results", str(res)],
                capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 1)
            self.assertIn("not listed in manifest", r.stdout)

    def test_run_manifest_ingests_de_excel_warnings_and_fallbacks(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            res = root / "results"
            model_dir = res / "models" / "m1" / "de_excel"
            model_dir.mkdir(parents=True)
            (model_dir / "de_excel.manifest.json").write_text(json.dumps({
                "step": "de_excel", "scope": "model", "model": "M1", "slug": "m1",
                "status": "ok", "status_detail": "partial",
                "warnings": [{
                    "code": "de_method_missing", "severity": "warning",
                    "message": "deseq2: missing table", "details": {"model": "m1"},
                }],
                "fallbacks": [{
                    "code": "legacy_cpm_fallback", "message": "legacy CPMs used",
                    "details": {"model": "m1"},
                }],
            }), encoding="utf-8")
            joint_dir = res / "de_excel"
            joint_dir.mkdir(parents=True)
            (joint_dir / "de_excel.manifest.json").write_text(json.dumps({
                "step": "de_excel", "scope": "joint", "status": "ok",
                "warnings": [{
                    "code": "multiple_directions", "severity": "warning",
                    "message": "directions differ",
                }],
                "fallbacks": [],
            }), encoding="utf-8")
            plan = {
                "expected_outputs": {
                    "model_manifests": {
                        "m1": {"de_excel": "models/m1/de_excel/de_excel.manifest.json"}
                    }
                },
                "skip_reasons": {},
            }
            out = collect_warnings_and_fallbacks(
                root, {}, plan, None, res
            )
            codes = {w["code"] for w in out["warnings"]}
            self.assertIn("de_excel_de_method_missing", codes)
            self.assertIn("de_excel_multiple_directions", codes)
            fb_codes = {f["code"] for f in out["fallbacks"]}
            self.assertIn("legacy_cpm_fallback", fb_codes)
            fb = [f for f in out["fallbacks"] if f["code"] == "legacy_cpm_fallback"][0]
            self.assertEqual(fb["source"], "de_excel")


if __name__ == "__main__":
    unittest.main()
