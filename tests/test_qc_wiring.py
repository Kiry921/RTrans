import os
import sys
import unittest

from helpers import ROOT


class QcWiringTests(unittest.TestCase):
    def test_snakefile_includes_qc_rule_and_target(self):
        text = (ROOT / "Snakefile").read_text(encoding="utf-8")
        self.assertIn('workflow", "rules", "qc.smk"', text)
        self.assertIn("rule qc_all:", text)
        self.assertIn("qc_targets()", text)
        qc_smk = (ROOT / "workflow" / "rules" / "qc.smk").read_text(encoding="utf-8")
        self.assertIn('os.path.join(RESULTS, "qc", "qc_report.html")', qc_smk)
        self.assertIn('os.path.join(RESULTS, "qc", "qc.manifest.json")', qc_smk)
        self.assertIn("step_qc.R", qc_smk)
        # shared count contract parameters are passed to the QC script
        for arg in ("--merge-separator", "--fractional-policy", "--counts-table",
                    "--samples", "--models-b64", "--qc-b64"):
            self.assertIn(arg, qc_smk)

    def test_qc_targets_helper_default_and_disabled(self):
        text = (ROOT / "workflow" / "rules" / "common.smk").read_text(encoding="utf-8")
        start = text.index("def qc_models_b64():")
        end = text.index("def wgcna_targets():")
        ns = {"base64": __import__("base64"), "json": __import__("json"),
              "os": os, "ROOT": str(ROOT), "RESULTS": "results",
              "MODELS": [{"name": "M1", "slug": "m1"}],
              "config": {"qc": {"max_genes": 100}},
              "step_enabled": lambda key, default=True: default}
        exec(text[start:end], ns)  # noqa: S102
        self.assertEqual(
            ns["qc_targets"](),
            [os.path.join("results", "qc", "qc.manifest.json")],
        )
        ns["step_enabled"] = lambda key, default=True: False
        self.assertEqual(ns["qc_targets"](), [])
        # helpers encode valid base64 JSON
        import base64
        import json
        decoded_models = json.loads(base64.b64decode(ns["qc_models_b64"]()).decode("utf-8"))
        self.assertEqual(decoded_models, [{"name": "M1", "slug": "m1"}])
        decoded_qc = json.loads(base64.b64decode(ns["qc_config_b64"]()).decode("utf-8"))
        self.assertEqual(decoded_qc, {"max_genes": 100})

    def test_qc_script_requires_root_and_documents_preserve_policy(self):
        script = (ROOT / "workflow" / "scripts" / "step_qc.R").read_text(encoding="utf-8")
        self.assertIn("--root argument is required", script)
        self.assertIn("preserved", script.lower())
        self.assertIn("warning_summary.tsv", script)
        self.assertIn("confounding", script.lower())
        self.assertIn("design_rank", script)
        self.assertIn("complete.cases(meta_preds)", script)
        # QC must not impute missing values or zero-fill counts
        self.assertNotIn("is.na(out)] <- 0", script)


if __name__ == "__main__":
    unittest.main()
