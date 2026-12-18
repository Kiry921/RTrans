import copy
import shutil
import sys
import tempfile
import unittest
from pathlib import Path

import yaml

from helpers import ROOT

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
from config_validation import (  # noqa: E402
    check_consistency,
    model_list_signature,
    validate_workflow_config,
)


class ConfigValidationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.base_cfg = yaml.safe_load((ROOT / "config" / "config.yaml").read_text(encoding="utf-8"))

    def test_repo_config_is_valid(self):
        validate_workflow_config(copy.deepcopy(self.base_cfg), ROOT)

    def test_unknown_top_level_key_rejected(self):
        cfg = copy.deepcopy(self.base_cfg)
        cfg["typo_option"] = True
        with self.assertRaises(ValueError) as ctx:
            validate_workflow_config(cfg, ROOT)
        self.assertIn("typo_option", str(ctx.exception))

    def test_duplicate_slug_rejected(self):
        cfg = copy.deepcopy(self.base_cfg)
        cfg["models"][1]["slug"] = cfg["models"][0]["slug"]
        with self.assertRaises(ValueError) as ctx:
            validate_workflow_config(cfg, ROOT)
        self.assertIn("duplicate slug", str(ctx.exception))

    def test_model_list_drift_rejected(self):
        cfg = copy.deepcopy(self.base_cfg)
        cfg["models"] = cfg["models"][:3]
        with self.assertRaises(ValueError) as ctx:
            validate_workflow_config(cfg, ROOT)
        self.assertIn("model list", str(ctx.exception))

    def test_coefficient_and_contrast_mutually_exclusive(self):
        cfg = copy.deepcopy(self.base_cfg)
        cfg["models"][0]["coefficient"] = "x"
        cfg["models"][0]["contrast"] = {
            "factor": "Condition", "numerator": "treatment", "denominator": "control"
        }
        with self.assertRaises(ValueError) as ctx:
            validate_workflow_config(cfg, ROOT)
        self.assertIn("not both", str(ctx.exception))

    def test_invalid_contrast_mapping_rejected(self):
        cfg = copy.deepcopy(self.base_cfg)
        cfg["models"][0]["contrast"] = {"factor": "Condition", "numerator": "treatment"}
        with self.assertRaises(ValueError):
            validate_workflow_config(cfg, ROOT)

    def test_tsv_drift_detected(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            cfg_dir = tmp / "config"
            shutil.copytree(ROOT / "config", cfg_dir)
            cfg = yaml.safe_load((cfg_dir / "config.yaml").read_text(encoding="utf-8"))
            samples_path = cfg_dir / "samples.tsv"
            cfg["samples"] = str(samples_path).replace("\\", "/")
            cfg["consistency"]["files"]["samples"]["path"] = cfg["samples"]
            validate_workflow_config(cfg, ROOT)  # unchanged copy is valid

            text = samples_path.read_text(encoding="utf-8")
            samples_path.write_text(text.replace("M1c vs M1b", "M1c vs M1b_CHANGED", 1), encoding="utf-8")
            problems = check_consistency(cfg, ROOT)
            self.assertTrue(any("consistency.files.samples" in p for p in problems), problems)

    def test_fractional_policy_and_separator_validation(self):
        cfg = copy.deepcopy(self.base_cfg)
        cfg["counts"]["fractional_policy"] = "round"
        validate_workflow_config(cfg, ROOT)
        cfg["counts"]["fractional_policy"] = "ceil"
        with self.assertRaises(ValueError) as ctx:
            validate_workflow_config(cfg, ROOT)
        self.assertIn("fractional_policy", str(ctx.exception))

        cfg = copy.deepcopy(self.base_cfg)
        cfg["merge_samples_separator"] = ""
        validate_workflow_config(cfg, ROOT)
        cfg["merge_samples_separator"] = None
        validate_workflow_config(cfg, ROOT)
        cfg["merge_samples_separator"] = 123
        with self.assertRaises(ValueError) as ctx:
            validate_workflow_config(cfg, ROOT)
        self.assertIn("merge_samples_separator", str(ctx.exception))

    def test_unknown_explicit_organism_profile_rejected(self):
        cfg = copy.deepcopy(self.base_cfg)
        cfg["organism"] = "definitely_not_a_profile"
        # Resolve via common.smk's python helper on a minimal schema-free path.
        sys.path.insert(0, str(ROOT / "workflow" / "rules"))
        # Extract and execute only resolve_organism_profile with stubs.
        text = (ROOT / "workflow" / "rules" / "common.smk").read_text(encoding="utf-8")
        start = text.index("def _deep_merge")
        end = text.index("ORGANISM = resolve_organism_profile")
        ns = {"os": __import__("os"), "yaml": yaml}
        exec(text[start:end], ns)  # noqa: S102
        with self.assertRaises(ValueError) as ctx:
            ns["resolve_organism_profile"](cfg, str(ROOT))
        self.assertIn("definitely_not_a_profile", str(ctx.exception))


if __name__ == "__main__":
    unittest.main()
