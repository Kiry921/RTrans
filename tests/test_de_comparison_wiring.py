import sys
import unittest

from helpers import ROOT


class DeComparisonWiringTests(unittest.TestCase):
    def test_snakefile_includes_rule_and_target(self):
        text = (ROOT / "Snakefile").read_text(encoding="utf-8")
        self.assertIn('workflow", "rules", "de_comparison.smk"', text)
        self.assertIn("rule de_comparison_all:", text)
        self.assertIn("de_comparison_targets()", text)
        smk = (ROOT / "workflow" / "rules" / "de_comparison.smk").read_text(encoding="utf-8")
        self.assertIn("step_de_comparison.R", smk)
        self.assertIn("de_comparison.manifest.json", smk)
        self.assertIn("--thresholds-b64", smk)
        self.assertIn("plan_step_state(\"de_comparison\")", smk)

    def test_common_helpers(self):
        text = (ROOT / "workflow" / "rules" / "common.smk").read_text(encoding="utf-8")
        self.assertIn("def de_comparison_targets():", text)
        self.assertIn("def de_comparison_config_b64():", text)
        self.assertIn('config.get("de_comparison", {})', text)
        self.assertIn('if key in ("modern", "enrichplot", "de_comparison", "de_excel"):', text)

    def test_plan_de_comparison_dependencies_and_skip_reasons(self):
        sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
        from analysis_plan import build_analysis_plan

        cfg = {
            "species": "human",
            "organism": "human",
            "results_dir": "results",
            "models": [{"name": "M1", "slug": "m1"}],
        }
        plan = build_analysis_plan(cfg, ROOT)
        self.assertTrue(plan["steps"]["de_comparison"]["enabled"])
        self.assertEqual(plan["dependencies"]["de_comparison"], ["modern_de"])
        self.assertIn("de_comparison", plan["expected_outputs"]["model_manifests"]["m1"])
        self.assertIn("de_comparison", plan["dependencies"]["reports"])
        self.assertIn("de_comparison", plan["enabled_steps"])

        cfg_off = dict(cfg)
        cfg_off["steps"] = {"de_comparison": False}
        plan_off = build_analysis_plan(cfg_off, ROOT)
        self.assertFalse(plan_off["steps"]["de_comparison"]["enabled"])
        self.assertEqual(plan_off["skip_reasons"]["de_comparison"]["code"],
                         "disabled_by_config")

        cfg_nomodern = dict(cfg)
        cfg_nomodern["steps"] = {"modern_de": False}
        plan_nm = build_analysis_plan(cfg_nomodern, ROOT)
        self.assertFalse(plan_nm["steps"]["de_comparison"]["enabled"])
        self.assertEqual(plan_nm["skip_reasons"]["de_comparison"]["code"],
                         "missing_prerequisite")
        self.assertNotIn("de_comparison",
                         plan_nm["expected_outputs"]["model_manifests"]["m1"])

    def test_schema_and_report_documentation(self):
        schema = (ROOT / "workflow" / "schemas" / "config.schema.yaml").read_text(
            encoding="utf-8")
        self.assertIn("de_comparison: {type: boolean}", schema)
        self.assertIn("padj_cutoff:", schema)
        self.assertIn("lfc_cutoff:", schema)
        self.assertIn("max_upset_intersections:", schema)
        self.assertIn("consensus:", schema)
        self.assertIn("min_methods:", schema)
        qmd = (ROOT / "reports" / "model_report.qmd").read_text(encoding="utf-8")
        self.assertIn('"de_comparison"', qmd)
        self.assertIn('qmd.m58', qmd)
        self.assertIn("de_method_pairs.tsv", qmd)
        catalog = (ROOT / "workflow" / "scripts" / "locales" / "en.json").read_text(
            encoding="utf-8")
        self.assertIn("not independent validation", catalog)
        readme = (ROOT / "README.md").read_text(encoding="utf-8")
        self.assertIn("de_comparison", readme)
        self.assertIn("не является независимой валидацией", readme)
        docs = (ROOT / "docs" / "architecture.md").read_text(encoding="utf-8")
        self.assertIn("issue #16", docs)
        self.assertIn("de_comparison", docs)

    def test_step_script_documents_contract_and_caveat(self):
        script = (ROOT / "workflow" / "scripts" / "step_de_comparison.R").read_text(
            encoding="utf-8")
        self.assertIn("--root argument is required", script)
        self.assertIn("modern_de.manifest.json", script)
        self.assertIn("de_comparison.manifest.json", script)
        self.assertIn("dc_build_comparison", script)
        self.assertIn("lfc_column_policy", script)
        self.assertIn("lfc_columns", script)
        helper = (ROOT / "workflow" / "scripts" / "de_comparison.R").read_text(
            encoding="utf-8")
        self.assertIn("not independent validation", helper)
        self.assertIn("MLE", helper)
        self.assertIn("is_shrunken", helper)
        self.assertIn("dc_resolve_methods", helper)
        self.assertIn("dc_direction_info", helper)
        self.assertIn("threshold_lfc_column", helper)
        self.assertIn("effect_lfc_column", helper)
        self.assertIn("log2FoldChange_MLE", helper)
        self.assertIn("DC_LFC_COLUMN_POLICY_NOTE", helper)
        self.assertIn("dc_compute_consensus", helper)
        self.assertIn("robust_consensus", helper)
        self.assertIn("direction_conflict", helper)
        self.assertIn("method_disagreement", helper)
        self.assertIn("insufficient_methods", helper)
        self.assertIn("de_consensus.tsv", script)
        self.assertIn("de_consensus_summary.tsv", script)


if __name__ == "__main__":
    unittest.main()
