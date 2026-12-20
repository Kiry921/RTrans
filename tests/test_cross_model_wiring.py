import base64
import json
import sys
import unittest
from pathlib import Path

from helpers import ROOT

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))


class CrossModelWiringTests(unittest.TestCase):
    def test_snakefile_includes_cross_model_rule_and_target(self):
        text = (ROOT / "Snakefile").read_text(encoding="utf-8")
        self.assertIn('workflow", "rules", "cross_model.smk"', text)
        self.assertIn("rule cross_model_all:", text)
        self.assertIn("cross_model_targets()", text)
        all_block = text[text.index("rule all:"):]
        self.assertIn("all_targets()", all_block)
        common = (ROOT / "workflow" / "rules" / "common.smk").read_text(
            encoding="utf-8")
        pipeline = common[common.index("def pipeline_output_targets():"):
                             common.index("def run_manifest_targets():")]
        self.assertIn("cross_model_targets()", pipeline)
        rule_text = (ROOT / "workflow" / "rules" / "cross_model.smk").read_text(
            encoding="utf-8")
        self.assertIn('os.path.join(RESULTS, "cross_model", "cross_model.manifest.json")',
                      rule_text)
        self.assertIn('os.path.join(RESULTS, "cross_model", "cross_model.html")',
                      rule_text)
        self.assertIn("step_cross_model.R", rule_text)
        for arg in ("--models-b64", "--cross-model-b64", "--organism-profile-b64",
                    "--results-dir"):
            self.assertIn(arg, rule_text)
        self.assertTrue((ROOT / "workflow" / "scripts" / "cross_model.R").exists())
        self.assertTrue((ROOT / "workflow" / "scripts" / "step_cross_model.R").exists())

    def test_common_smk_helpers_encode_models_and_thresholds(self):
        text = (ROOT / "workflow" / "rules" / "common.smk").read_text(encoding="utf-8")
        start = text.index("def cross_model_models_b64():")
        end = text.index("def wgcna_targets():")
        ns = {
            "base64": base64,
            "json": json,
            "os": __import__("os"),
            "ROOT": str(ROOT),
            "RESULTS": "results",
            "MODELS": [{"name": "M1", "slug": "m1"}],
            "config": {"cross_model": {"padj_threshold": 0.1}},
            "step_enabled": lambda key, default=True: default,
            "plan_step_state": lambda key: {"enabled": True},
            "script_list": lambda *names: list(names),
        }
        exec(text[start:end], ns)  # noqa: S102
        self.assertEqual(
            ns["cross_model_targets"](),
            [__import__("os").path.join("results", "cross_model", "cross_model.manifest.json")],
        )
        decoded_models = json.loads(base64.b64decode(ns["cross_model_models_b64"]()).decode("utf-8"))
        self.assertEqual(decoded_models, [{"name": "M1", "slug": "m1"}])
        decoded_cfg = json.loads(base64.b64decode(ns["cross_model_config_b64"]()).decode("utf-8"))
        self.assertEqual(decoded_cfg, {"padj_threshold": 0.1})
        inputs = ns["cross_model_inputs"]()
        self.assertIn("config/config.yaml", inputs["config"].replace("\\", "/"))
        self.assertTrue(any(k.startswith("modern_m1") for k in inputs))
        ns["plan_step_state"] = lambda key: {"enabled": False}
        self.assertEqual(ns["cross_model_targets"](), [])

    def test_plan_report_summary_includes_cross_model(self):
        from analysis_plan import build_analysis_plan, plan_report_summary
        cfg = {
            "species": "human",
            "organism": "human",
            "results_dir": "results",
            "models": [{"name": "M1", "slug": "m1"}],
        }
        plan = build_analysis_plan(cfg, ROOT)
        summary = plan_report_summary(plan)
        self.assertIn("cross_model", summary["enabled_steps"])
        self.assertEqual(plan["steps"]["cross_model"]["depends_on"], ["modern_de"])

    def test_cross_model_script_contract_static(self):
        step = (ROOT / "workflow" / "scripts" / "step_cross_model.R").read_text(
            encoding="utf-8")
        self.assertIn("--root argument is required", step)
        self.assertIn("two_sample_log2fc_only", step + (ROOT / "workflow" / "scripts" / "cross_model.R").read_text(encoding="utf-8"))
        self.assertIn("cross_model.manifest.json", step)
        self.assertIn("descriptive_separated = TRUE", step)
        helper = (ROOT / "workflow" / "scripts" / "cross_model.R").read_text(encoding="utf-8")
        for needle in ("model_class", "inferential", "descriptive", "log2FC",
                       "cm_pairwise_similarity", "cm_intersections", "cm_cluster_models",
                       "NA_real_"):
            self.assertIn(needle, helper + step)
        for needle in ("clean_output_dir", "write_manifest"):
            self.assertIn(needle, step)
        # issue #39: comparability fingerprint contract and warn-and-retain policy
        for needle in ("comparability_fingerprint", "fingerprint_status",
                       "sample_set_hash", "gene_universe_hash",
                       "cm_extract_comparability", "cm_pair_comparability_row",
                       "comparability_fingerprint_incomplete",
                       "incomparable_model_pair", "comparability_unknown_pairs",
                       "warn_and_retain"):
            self.assertIn(needle, helper + step)
        self.assertIn("fingerprint_schema", step)
        self.assertIn("rtrans_cross_model_comparability_v1", helper + step)
        self.assertIn("interpretation_limits", step)


if __name__ == "__main__":
    unittest.main()
