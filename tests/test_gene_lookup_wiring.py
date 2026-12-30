import base64
import copy
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import yaml

from helpers import ROOT, load_repo_plan_fixture, make_workbook

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
from analysis_plan import build_analysis_plan  # noqa: E402
from config_validation import validate_workflow_config  # noqa: E402

CONVERTER = ROOT / "bin" / "rtrans-params-to-yaml.py"


class GeneLookupWiringTests(unittest.TestCase):
    def test_snakefile_rule_target_and_common_helpers(self):
        text = (ROOT / "Snakefile").read_text(encoding="utf-8")
        self.assertIn('workflow", "rules", "gene_lookup.smk"', text)
        self.assertIn("rule gene_lookup_all:", text)
        self.assertIn("gene_lookup_targets()", text)
        all_block = text[text.index("rule all:"):]
        self.assertIn("all_targets()", all_block)

        common = (ROOT / "workflow" / "rules" / "common.smk").read_text(
            encoding="utf-8"
        )
        self.assertIn("def gene_lookup_models_b64():", common)
        self.assertIn("def gene_lookup_targets():", common)
        pipeline = common[common.index("def pipeline_output_targets():"):
                          common.index("def run_manifest_targets():")]
        self.assertIn("gene_lookup_targets()", pipeline)

        rule_text = (ROOT / "workflow" / "rules" / "gene_lookup.smk").read_text(
            encoding="utf-8"
        )
        for needle in (
            "rule gene_lookup:",
            "step_gene_lookup.py",
            "gene_lookup.manifest.json",
            "gene_lookup.html",
            "python3",
            "--organism-b64",
            "--models-b64",
            "--results-dir",
            "modern_de.manifest.json",
            "de_comparison.manifest.json",
            "gene_panels.manifest.json",
            "wgcna.manifest.json",
            "ANNOTATION_COVERAGE_MANIFEST",
            "ANNOTATION_MANIFEST",
            "LOGS",
            '"gene_lookup.tsv"',
        ):
            self.assertIn(needle, rule_text, needle)
        self.assertTrue((ROOT / "workflow" / "scripts" / "gene_lookup.py").exists())
        self.assertTrue((ROOT / "workflow" / "scripts" / "step_gene_lookup.py").exists())
        bench = (ROOT / "benchmarks" / "README.md").read_text(encoding="utf-8")
        self.assertIn("gene_lookup", bench)

    def test_common_helpers_execute_with_stubs(self):
        common = (ROOT / "workflow" / "rules" / "common.smk").read_text(
            encoding="utf-8"
        )
        start = common.index("def gene_lookup_models_b64():")
        end = common.index("def wgcna_targets():")
        ns = {
            "base64": base64,
            "json": json,
            "os": os,
            "ROOT": str(ROOT),
            "RESULTS": "results",
            "MODELS": [{"name": "M1", "slug": "m1"}],
            "step_enabled": lambda key, default=True: default,
            "plan_step_state": lambda key: {"enabled": True},
            "norm_smk_path": lambda p: str(p).replace("\\", "/"),
        }
        exec(common[start:end], ns)  # noqa: S102
        self.assertEqual(
            ns["gene_lookup_targets"](),
            ["results/gene_lookup/gene_lookup.manifest.json"],
        )
        decoded = json.loads(
            base64.b64decode(ns["gene_lookup_models_b64"]()).decode("utf-8")
        )
        self.assertEqual(decoded, [{"name": "M1", "slug": "m1"}])
        ns["plan_step_state"] = lambda key: {"enabled": False}
        self.assertEqual(ns["gene_lookup_targets"](), [])
        ns["plan_step_state"] = lambda key: None
        ns["step_enabled"] = lambda key, default=True: False
        self.assertEqual(ns["gene_lookup_targets"](), [])

    def test_plan_gene_lookup_dependencies_outputs_and_skip_reasons(self):
        cfg = {
            "species": "human",
            "organism": "human",
            "results_dir": "results",
            "models": [{"name": "M1", "slug": "m1"}],
        }
        plan = build_analysis_plan(cfg, ROOT)
        st = plan["steps"]["gene_lookup"]
        self.assertTrue(st["enabled"])
        self.assertEqual(st["kind"], "modern")
        self.assertEqual(st["scope"], "global")
        self.assertEqual(st["flag"], "gene_lookup")
        self.assertIn("modern_de", plan["dependencies"]["gene_lookup"])
        self.assertIn("de_comparison", plan["dependencies"]["gene_lookup"])
        self.assertIn("annotation_resources", plan["dependencies"]["gene_lookup"])
        self.assertIn("annotation_coverage", plan["dependencies"]["gene_lookup"])
        self.assertNotIn("wgcna", plan["dependencies"]["gene_lookup"])
        self.assertIn("results/models/m1/modern/modern_de.manifest.json", st["inputs"])
        self.assertIn("resources/annotation_cache/hsa/annotation.manifest.json", st["inputs"])
        self.assertIn("gene_lookup/gene_lookup.manifest.json", st["results_outputs"])
        self.assertIn("gene_lookup/gene_lookup.html", st["results_outputs"])
        self.assertIn("gene_lookup", plan["enabled_steps"])
        self.assertIn("gene_lookup", plan["dependencies"]["reports"])
        self.assertIn("gene_lookup", plan["dependencies"]["run_manifest"])
        self.assertIn(
            {"label": "(gene_lookup)", "step": "gene_lookup",
             "path": "gene_lookup/gene_lookup.manifest.json"},
            plan["expected_outputs"]["top_manifests"],
        )
        self.assertIn(
            "gene_lookup/gene_lookup.manifest.json",
            [x["path"] for x in plan["expected_outputs"]["top_manifests"]],
        )

        # WGCNA enabled adds wgcna as an optional dependency/input.
        cfg_w = copy.deepcopy(cfg)
        cfg_w["steps"] = {"wgcna": True}
        cfg_w["wgcna_groups"] = "wg.tsv"
        plan_w = build_analysis_plan(cfg_w, ROOT)
        self.assertIn("wgcna", plan_w["dependencies"]["gene_lookup"])
        self.assertIn("results/wgcna/wgcna.manifest.json",
                      plan_w["steps"]["gene_lookup"]["inputs"])

        # gene_panels enabled adds the declared panel manifest as input/dependency.
        cfg_gp = copy.deepcopy(cfg)
        cfg_gp["steps"] = {"gene_panels": True}
        plan_gp = build_analysis_plan(cfg_gp, ROOT)
        self.assertIn("gene_panels", plan_gp["dependencies"]["gene_lookup"])
        self.assertIn(
            "results/gene_panels/gene_panels.manifest.json",
            plan_gp["steps"]["gene_lookup"]["inputs"],
        )

        # Explicit disable
        p_off = build_analysis_plan({**cfg, "steps": {"gene_lookup": False}}, ROOT)
        self.assertFalse(p_off["steps"]["gene_lookup"]["enabled"])
        self.assertEqual(p_off["skip_reasons"]["gene_lookup"]["code"],
                         "disabled_by_config")
        self.assertEqual(p_off["steps"]["gene_lookup"]["results_outputs"], [])
        self.assertNotIn("(gene_lookup)",
                         [x["label"] for x in p_off["expected_outputs"]["top_manifests"]])

        # Requires modern_de
        p_nomod = build_analysis_plan(
            {**cfg, "steps": {"modern_de": False}}, ROOT
        )
        self.assertFalse(p_nomod["steps"]["gene_lookup"]["enabled"])
        self.assertEqual(p_nomod["skip_reasons"]["gene_lookup"]["code"],
                         "missing_prerequisite")

        # Non-legacy organisms still get gene_lookup by default (requires only
        # modern_de, not legacy steps).
        p_arab = build_analysis_plan(
            {**cfg, "species": "arabidopsis", "organism": "arabidopsis"}, ROOT
        )
        self.assertTrue(p_arab["steps"]["gene_lookup"]["enabled"])

    def test_repo_plan_snapshot_includes_gene_lookup(self):
        snapshot = load_repo_plan_fixture()
        self.assertIn("gene_lookup", snapshot["steps"])
        self.assertTrue(snapshot["steps"]["gene_lookup"]["enabled"])
        self.assertIn(
            {"label": "(gene_lookup)", "step": "gene_lookup",
             "path": "gene_lookup/gene_lookup.manifest.json"},
            snapshot["expected_outputs"]["top_manifests"],
        )
        self.assertIn("gene_lookup", snapshot["enabled_steps"])

    def test_schema_config_validation_and_converter(self):
        schema = (ROOT / "workflow" / "schemas" / "config.schema.yaml").read_text(
            encoding="utf-8"
        )
        self.assertIn("gene_lookup: {type: boolean}", schema)
        cfg_text = (ROOT / "config" / "config.yaml").read_text(encoding="utf-8")
        self.assertIn("gene_lookup: true", cfg_text)
        converter = (ROOT / "bin" / "rtrans-params-to-yaml.py").read_text(
            encoding="utf-8"
        )
        # Step flags are registry-driven (issue #30/#48), not duplicated literals.
        self.assertIn("TOP_LEVEL_FLAG_SPECS", converter)
        self.assertIn("STEP_DEFAULTS", converter)
        from step_registry import STEP_DEFAULTS
        self.assertTrue(STEP_DEFAULTS["gene_lookup"])

        cfg = yaml.safe_load(cfg_text)
        validate_workflow_config(copy.deepcopy(cfg), ROOT)
        bad = copy.deepcopy(cfg)
        bad["steps"]["gene_lookup"] = False
        validate_workflow_config(bad, ROOT)
        bad["steps"]["gene_lookup"] = "yes"
        with self.assertRaises(ValueError) as ctx:
            validate_workflow_config(bad, ROOT)
        self.assertIn("steps.gene_lookup", str(ctx.exception))

        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            xlsx = make_workbook(
                tmp / "params.xlsx",
                ["Sample names", "Condition"],
                [["s1", "control"], ["s2", "treatment"]],
                basic_pairs=[("Species", "human"),
                             ("Models to Test", "Condition")],
            )
            out = tmp / "config"
            r = subprocess.run(
                [sys.executable, str(CONVERTER), str(xlsx), "--out-dir", str(out)],
                cwd=ROOT, capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            gen = yaml.safe_load((out / "config.yaml").read_text(encoding="utf-8"))
            self.assertTrue(gen["steps"]["gene_lookup"])
            plan = json.loads((out / "analysis_plan.json").read_text(encoding="utf-8"))
            self.assertTrue(plan["steps"]["gene_lookup"]["enabled"])
            self.assertIn("(gene_lookup)",
                          [x["label"] for x in plan["expected_outputs"]["top_manifests"]])

    def test_check_results_reports_and_docs_wiring(self):
        check = (ROOT / "bin" / "check_results.py").read_text(encoding="utf-8")
        self.assertIn('res / "gene_lookup"', check)
        self.assertIn('gene_lookup.html', check)
        self.assertIn('("(gene_lookup)", "gene_lookup"', check)

        reports = (ROOT / "workflow" / "rules" / "reports.smk").read_text(
            encoding="utf-8"
        )
        self.assertIn("gene_lookup_manifest", reports)
        qmd = (ROOT / "reports" / "summary_report.qmd").read_text(encoding="utf-8")
        self.assertIn("gene_lookup", qmd)
        self.assertIn("../gene_lookup/gene_lookup.html", qmd)
        self.assertIn("not found", qmd)

        readme = (ROOT / "README.md").read_text(encoding="utf-8")
        for needle in (
            "gene_lookup", "gene_lookup_all", "gene_lookup.html",
            "gene_lookup.manifest.json", "steps.gene_lookup",
            "gene_lookup/", "issue #19",
        ):
            self.assertIn(needle, readme, needle)
        arch = (ROOT / "docs" / "architecture.md").read_text(encoding="utf-8")
        for needle in (
            "issue #19", "gene_lookup", "gene_index.tsv",
            "gene_aliases.tsv", "gene_method_agreement.tsv",
            "gene_external_links.tsv", "not found", "aliases", "WGCNA",
        ):
            self.assertIn(needle, arch, needle)


if __name__ == "__main__":
    unittest.main()
