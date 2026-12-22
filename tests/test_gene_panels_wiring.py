import copy
import importlib.util
import json
import tempfile
import unittest
from pathlib import Path

import yaml

from helpers import ROOT

import sys
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
from analysis_plan import build_analysis_plan  # noqa: E402
from config_validation import validate_workflow_config  # noqa: E402
from run_manifest import collect_warnings_and_fallbacks  # noqa: E402


def base_cfg(**extra):
    cfg = {
        "species": "human",
        "organism": "human",
        "results_dir": "results",
        "models": [{"name": "M1", "slug": "m1"}],
    }
    cfg.update(extra)
    return cfg


class GenePanelsWiringTests(unittest.TestCase):
    def test_plan_opt_in_dependencies_outputs_and_skip_reasons(self):
        default_plan = build_analysis_plan(base_cfg(), ROOT)
        self.assertFalse(default_plan["steps"]["gene_panels"]["enabled"])
        self.assertEqual(
            default_plan["skip_reasons"]["gene_panels"]["code"],
            "disabled_by_config",
        )
        self.assertNotIn("gene_panels", default_plan["enabled_steps"])
        self.assertNotIn(
            "(gene_panels)",
            [x["label"] for x in default_plan["expected_outputs"]["top_manifests"]],
        )

        cfg = base_cfg(
            steps={"gene_panels": True},
            gene_panels={
                "padj_threshold": 0.05,
                "lfc_threshold": 1.0,
                "builtin_panels": ["cell_wall", "lignin"],
            },
        )
        plan = build_analysis_plan(cfg, ROOT)
        st = plan["steps"]["gene_panels"]
        self.assertTrue(st["enabled"])
        self.assertEqual(st["kind"], "modern")
        self.assertEqual(st["scope"], "global")
        self.assertIn("modern_de", plan["dependencies"]["gene_panels"])
        self.assertIn("annotation_resources", plan["dependencies"]["gene_panels"])
        self.assertIn("gene_panels", plan["enabled_steps"])
        self.assertIn("gene_panels", plan["dependencies"]["run_manifest"])
        self.assertIn(
            "gene_panels/gene_panels.manifest.json",
            [x["path"] for x in plan["expected_outputs"]["top_manifests"]],
        )
        self.assertIn(
            {"label": "(gene_panels)", "step": "gene_panels",
             "path": "gene_panels/gene_panels.manifest.json"},
            plan["expected_outputs"]["top_manifests"],
        )
        self.assertIn("gene_panels/cell_wall.xlsx", st["results_outputs"])
        self.assertIn("gene_panels/lignin.xlsx", st["results_outputs"])
        self.assertIn("gene_panels/cell_wall_de_significant.tsv", st["results_outputs"])
        self.assertIn("gene_panels/cell_wall_de_full.tsv.gz", st["results_outputs"])
        self.assertIn("results/models/m1/modern/modern_de.manifest.json", st["inputs"])
        self.assertIn("config/config.yaml", st["inputs"])
        self.assertEqual(plan["inputs"]["gene_panels"]["builtin_panels"], ["cell_wall", "lignin"])

        # gene_panels.enabled works when steps flag is not explicit.
        cfg_enabled = base_cfg(gene_panels={"enabled": True})
        plan_e = build_analysis_plan(cfg_enabled, ROOT)
        self.assertTrue(plan_e["steps"]["gene_panels"]["enabled"])
        # explicit steps false wins over gene_panels.enabled
        cfg_off = base_cfg(
            steps={"gene_panels": False},
            gene_panels={"enabled": True},
        )
        plan_off = build_analysis_plan(cfg_off, ROOT)
        self.assertFalse(plan_off["steps"]["gene_panels"]["enabled"])
        # modern_de prerequisite
        cfg_nomod = base_cfg(steps={"modern_de": False, "gene_panels": True})
        plan_nomod = build_analysis_plan(cfg_nomod, ROOT)
        self.assertFalse(plan_nomod["steps"]["gene_panels"]["enabled"])
        self.assertEqual(
            plan_nomod["skip_reasons"]["gene_panels"]["code"],
            "missing_prerequisite",
        )

    def test_schema_config_validation_and_custom_panel(self):
        schema = (ROOT / "workflow" / "schemas" / "config.schema.yaml").read_text(
            encoding="utf-8"
        )
        self.assertIn("gene_panels: {type: boolean}", schema)
        self.assertIn("\n  gene_panels:\n", schema)
        for needle in ("padj_threshold:", "builtin_panels:", "include_full_matrix:",
                       "max_excel_rows:", "annotation_regex:"):
            self.assertIn(needle, schema)
        cfg = yaml.safe_load((ROOT / "config" / "config.yaml").read_text(encoding="utf-8"))
        validate_workflow_config(copy.deepcopy(cfg), ROOT)
        cfg_ok = copy.deepcopy(cfg)
        cfg_ok["gene_panels"] = {
            "enabled": True,
            "padj_threshold": 0.05,
            "builtin_panels": ["lignin"],
            "include_self_clusters": True,
            "include_full_matrix": False,
            "max_excel_rows": 1000,
            "panels": {
                "my_panel": {
                    "label": "My panel",
                    "annotation_regex": "laccase|expansin",
                    "go_terms": ["GO:0042545"],
                    "explicit_genes": ["g1"],
                }
            },
        }
        validate_workflow_config(copy.deepcopy(cfg_ok), ROOT)
        for bad_value, needle in [
            ({"unknown": 1}, "unknown"),
            ({"padj_threshold": 2}, "padj_threshold"),
            ({"builtin_panels": ["not_a_panel"]}, "builtin_panels"),
            ({"panels": {"bad id": {}}}, "panel"),
            ({"panels": {"x": {"annotation_regex": "["}}}, "regex"),
            ({"include_self_clusters": "yes"}, "include_self_clusters"),
        ]:
            bad = copy.deepcopy(cfg)
            bad["gene_panels"] = bad_value
            with self.subTest(bad=bad_value):
                with self.assertRaises(ValueError) as ctx:
                    validate_workflow_config(bad, ROOT)
                self.assertIn(needle, str(ctx.exception))
        bad_steps = copy.deepcopy(cfg)
        bad_steps["steps"]["gene_panels"] = "yes"
        with self.assertRaises(ValueError) as ctx:
            validate_workflow_config(bad_steps, ROOT)
        self.assertIn("steps.gene_panels", str(ctx.exception))

    def test_snakefile_rule_common_cli_and_benchmarks_wiring(self):
        snake = (ROOT / "Snakefile").read_text(encoding="utf-8")
        self.assertIn('workflow", "rules", "gene_panels.smk"', snake)
        self.assertIn("rule gene_panels_all:", snake)
        self.assertIn("gene_panels_targets()", snake)
        common = (ROOT / "workflow" / "rules" / "common.smk").read_text(encoding="utf-8")
        for needle in (
            "def gene_panels_config():",
            "def gene_panels_config_b64():",
            "def gene_panels_models_b64():",
            "def gene_panels_targets():",
            "def gene_panels_inputs(wildcards=None):",
            "+ gene_panels_targets()",
        ):
            self.assertIn(needle, common)
        rule = (ROOT / "workflow" / "rules" / "gene_panels.smk").read_text(encoding="utf-8")
        for needle in (
            "rule gene_panels:", "gene_panels_inputs", "gene_panels.manifest.json",
            "rule_gene_panels.py", "gene_panels_mem_mb", "gene_panels.tsv",
        ):
            self.assertIn(needle, rule)
        self.assertTrue((ROOT / "workflow" / "scripts" / "gene_panels.py").is_file())
        self.assertTrue((ROOT / "workflow" / "scripts" / "rule_gene_panels.py").is_file())
        self.assertTrue((ROOT / "bin" / "rtrans-gene-panel").is_file())
        defaults = yaml.safe_load(
            (ROOT / "benchmarks" / "resource_defaults.yaml").read_text(encoding="utf-8")
        )
        self.assertIn("gene_panels", defaults["defaults"])
        bench = (ROOT / "benchmarks" / "README.md").read_text(encoding="utf-8")
        self.assertIn("gene_panels", bench)
        check = (ROOT / "bin" / "check_results.py").read_text(encoding="utf-8")
        self.assertIn('res / "gene_panels"', check)
        self.assertIn('("(gene_panels)", "gene_panels"', check)

    def test_expected_from_config_check_results_and_run_manifest_warning(self):
        spec = importlib.util.spec_from_file_location(
            "check_results_gp_mod", ROOT / "bin" / "check_results.py"
        )
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        cfg = base_cfg(
            steps={"modern_de": True, "gene_panels": True},
            gene_panels={"builtin_panels": ["cell_wall"]},
        )
        model_steps, tops, _ = mod.expected_from_config(cfg, root=ROOT)
        self.assertIn(("(gene_panels)", "gene_panels/gene_panels.manifest.json"), tops)
        cfg["steps"]["gene_panels"] = False
        _, tops_off, _ = mod.expected_from_config(cfg, root=ROOT)
        self.assertNotIn("(gene_panels)", [t[0] for t in tops_off])

        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            res = root / "results"
            gp = res / "gene_panels"
            gp.mkdir(parents=True)
            (gp / "gene_panels.manifest.json").write_text(json.dumps({
                "step": "gene_panels", "status": "ok",
                "warnings": [{
                    "code": "de_full_sheet_skipped_row_limit",
                    "severity": "warning",
                    "message": "too many rows",
                    "details": {"panel": "cell_wall"},
                }],
                "fallbacks": [],
            }), encoding="utf-8")
            plan = {"expected_outputs": {"model_manifests": {}}, "skip_reasons": {}}
            out = collect_warnings_and_fallbacks(root, {}, plan, None, res)
            codes = {w["code"] for w in out["warnings"]}
            self.assertIn("gene_panels_de_full_sheet_skipped_row_limit", codes)


if __name__ == "__main__":
    unittest.main()
