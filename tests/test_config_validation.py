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
    _validate_models_and_samples,
    check_consistency,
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
        with self.assertRaises(ValueError) as ctx:
            validate_workflow_config(cfg, ROOT)
        self.assertIn("is not valid", str(ctx.exception))

    def test_invalid_contrast_type_message_uses_literal_braces(self):
        cfg = copy.deepcopy(self.base_cfg)
        cfg["models"][0]["contrast"] = "invalid"
        errors = _validate_models_and_samples(cfg, ROOT)
        self.assertTrue(
            any("{factor, numerator, denominator}" in e for e in errors),
            errors,
        )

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

        for mode in ("auto", "on", "off"):
            cfg = copy.deepcopy(self.base_cfg)
            cfg["counts"]["cache"] = mode
            validate_workflow_config(cfg, ROOT)
        cfg = copy.deepcopy(self.base_cfg)
        cfg["counts"]["cache"] = "always"
        with self.assertRaises(ValueError) as ctx:
            validate_workflow_config(cfg, ROOT)
        self.assertIn("counts.cache", str(ctx.exception))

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

    def test_qc_config_validation(self):
        # Defaults and valid explicit overrides pass.
        cfg = copy.deepcopy(self.base_cfg)
        cfg["qc"] = {
            "max_genes": 100,
            "low_library_factor": 0.3,
            "high_library_factor": 3.0,
            "low_detected_factor": 0.2,
            "correlation_threshold": 0.6,
            "clustering_correlation_threshold": 0.5,
            "confounding_threshold": 0.85,
            "outlier_z": 3.0,
            "min_samples": 4,
            "pairing_columns": ["Patient"],
            "sex_check": {
                "enabled": True,
                "biological_sex_column": "Sex",
                "min_marker_log2_cpm": 1.5,
                "min_call_margin": 0.8,
            },
            "sample_identity": {
                "enabled": True,
                "high_similarity_threshold": 0.95,
                "duplicate_threshold": 0.999,
            },
        }
        validate_workflow_config(cfg, ROOT)
        cfg["steps"]["qc"] = False
        validate_workflow_config(cfg, ROOT)

        cfg = copy.deepcopy(self.base_cfg)
        cfg["steps"]["qc"] = "yes"
        with self.assertRaises(ValueError) as ctx:
            validate_workflow_config(cfg, ROOT)
        self.assertIn("steps.qc", str(ctx.exception))

        invalid_cases = [
            ("unknown_key", {"unknown": 1}, "unknown"),
            ("max_genes_float", {"max_genes": 2.5}, "qc.max_genes"),
            ("max_genes_low", {"max_genes": 1}, "qc.max_genes"),
            ("low_library_factor", {"low_library_factor": 0}, "qc.low_library_factor"),
            ("corr_high", {"correlation_threshold": 1.5}, "qc.correlation_threshold"),
            ("conf_low", {"confounding_threshold": -0.1}, "qc.confounding_threshold"),
            ("outlier_z", {"outlier_z": 0}, "qc.outlier_z"),
            ("min_samples", {"min_samples": 0}, "qc.min_samples"),
            ("pairing_columns_type", {"pairing_columns": "Patient"}, "qc.pairing_columns"),
            ("pairing_columns_empty", {"pairing_columns": [""]}, "qc.pairing_columns"),
            ("qc_not_mapping", "fast", "qc"),
            ("sex_check_not_mapping", {"sex_check": True}, "qc.sex_check"),
            ("sex_check_unknown_key", {"sex_check": {"enabled": True, "bogus": 1}},
             "qc.sex_check"),
            ("sex_check_enabled_type", {"sex_check": {"enabled": "yes"}},
             "qc.sex_check.enabled"),
            ("sex_check_column_empty", {"sex_check": {"biological_sex_column": ""}},
             "qc.sex_check.biological_sex_column"),
            ("sex_check_min_marker", {"sex_check": {"min_marker_log2_cpm": -1}},
             "qc.sex_check.min_marker_log2_cpm"),
            ("sex_check_margin", {"sex_check": {"min_call_margin": "one"}},
             "qc.sex_check.min_call_margin"),
            ("identity_not_mapping", {"sample_identity": "on"}, "qc.sample_identity"),
            ("identity_unknown_key", {"sample_identity": {"enabled": True, "bogus": 1}},
             "qc.sample_identity"),
            ("identity_enabled_type", {"sample_identity": {"enabled": 1}},
             "qc.sample_identity.enabled"),
            ("identity_high_range", {"sample_identity": {"high_similarity_threshold": 1.5}},
             "qc.sample_identity.high_similarity_threshold"),
            ("identity_dup_range", {"sample_identity": {"duplicate_threshold": -0.1}},
             "qc.sample_identity.duplicate_threshold"),
            ("identity_dup_below_high", {"sample_identity": {
                "high_similarity_threshold": 0.99, "duplicate_threshold": 0.95}},
             "duplicate_threshold"),
        ]
        for label, value, needle in invalid_cases:
            with self.subTest(case=label):
                cfg = copy.deepcopy(self.base_cfg)
                cfg["qc"] = value
                with self.assertRaises(ValueError) as ctx:
                    validate_workflow_config(cfg, ROOT)
                self.assertIn(needle, str(ctx.exception))

    def test_de_comparison_config_validation(self):
        cfg = copy.deepcopy(self.base_cfg)
        cfg["de_comparison"] = {
            "padj_cutoff": 0.1,
            "lfc_cutoff": 0.5,
            "max_upset_intersections": 25,
            "consensus": {
                "enabled": True,
                "min_methods": 3,
                "padj_cutoff": 0.01,
                "lfc_cutoff": 0.25,
            },
        }
        validate_workflow_config(cfg, ROOT)
        cfg["de_comparison"]["consensus"] = {"enabled": False}
        validate_workflow_config(cfg, ROOT)
        cfg["de_comparison"]["consensus"] = {}
        validate_workflow_config(cfg, ROOT)
        cfg["steps"]["de_comparison"] = False
        validate_workflow_config(cfg, ROOT)

        cfg = copy.deepcopy(self.base_cfg)
        cfg["steps"]["de_comparison"] = "yes"
        with self.assertRaises(ValueError) as ctx:
            validate_workflow_config(cfg, ROOT)
        self.assertIn("steps.de_comparison", str(ctx.exception))

        invalid_cases = [
            ("unknown_key", {"unknown": 1}, "unknown"),
            ("padj_type", {"padj_cutoff": "0.05"}, "de_comparison.padj_cutoff"),
            ("padj_zero", {"padj_cutoff": 0}, "de_comparison.padj_cutoff"),
            ("padj_high", {"padj_cutoff": 1.2}, "de_comparison.padj_cutoff"),
            ("lfc_zero", {"lfc_cutoff": 0}, "de_comparison.lfc_cutoff"),
            ("lfc_type", {"lfc_cutoff": "1"}, "de_comparison.lfc_cutoff"),
            ("max_upset_float", {"max_upset_intersections": 2.5},
             "de_comparison.max_upset_intersections"),
            ("max_upset_zero", {"max_upset_intersections": 0},
             "de_comparison.max_upset_intersections"),
            ("not_mapping", "fast", "de_comparison"),
            ("consensus_not_mapping", {"consensus": "yes"},
             "de_comparison.consensus"),
            ("consensus_null", {"consensus": None},
             "de_comparison.consensus"),
            ("consensus_unknown", {"consensus": {"unknown": 1}},
             "de_comparison.consensus"),
            ("consensus_enabled_type", {"consensus": {"enabled": "yes"}},
             "de_comparison.consensus.enabled"),
            ("consensus_min_zero", {"consensus": {"min_methods": 0}},
             "de_comparison.consensus.min_methods"),
            ("consensus_min_float", {"consensus": {"min_methods": 2.5}},
             "de_comparison.consensus.min_methods"),
            ("consensus_min_bool", {"consensus": {"min_methods": True}},
             "de_comparison.consensus.min_methods"),
            ("consensus_padj_zero", {"consensus": {"padj_cutoff": 0}},
             "de_comparison.consensus.padj_cutoff"),
            ("consensus_padj_high", {"consensus": {"padj_cutoff": 1.5}},
             "de_comparison.consensus.padj_cutoff"),
            ("consensus_padj_type", {"consensus": {"padj_cutoff": "0.05"}},
             "de_comparison.consensus.padj_cutoff"),
            ("consensus_lfc_zero", {"consensus": {"lfc_cutoff": 0}},
             "de_comparison.consensus.lfc_cutoff"),
            ("consensus_lfc_neg", {"consensus": {"lfc_cutoff": -1}},
             "de_comparison.consensus.lfc_cutoff"),
        ]
        for label, value, needle in invalid_cases:
            with self.subTest(case=label):
                cfg = copy.deepcopy(self.base_cfg)
                cfg["de_comparison"] = value
                with self.assertRaises(ValueError) as ctx:
                    validate_workflow_config(cfg, ROOT)
                self.assertIn(needle, str(ctx.exception))

    def test_run_manifest_config_validation(self):
        cfg = copy.deepcopy(self.base_cfg)
        cfg["run_manifest"] = {
            "collect_r_packages": False,
            "rscript_timeout_seconds": 15,
            "env_file": "workflow/envs/rtrans.yaml",
        }
        validate_workflow_config(cfg, ROOT)
        cfg["steps"]["run_manifest"] = False
        validate_workflow_config(cfg, ROOT)

        cfg = copy.deepcopy(self.base_cfg)
        cfg["steps"]["run_manifest"] = "yes"
        with self.assertRaises(ValueError) as ctx:
            validate_workflow_config(cfg, ROOT)
        self.assertIn("steps.run_manifest", str(ctx.exception))

        invalid_cases = [
            ("not_mapping", "on", "run_manifest"),
            ("unknown", {"unknown": 1}, "unknown"),
            ("collect_type", {"collect_r_packages": "no"}, "collect_r_packages"),
            ("timeout_zero", {"rscript_timeout_seconds": 0}, "rscript_timeout_seconds"),
            ("timeout_bool", {"rscript_timeout_seconds": True}, "rscript_timeout_seconds"),
            ("timeout_str", {"rscript_timeout_seconds": "60"}, "rscript_timeout_seconds"),
            ("env_file", {"env_file": ""}, "env_file"),
            ("env_file_type", {"env_file": 5}, "env_file"),
        ]
        for label, value, needle in invalid_cases:
            with self.subTest(case=label):
                cfg = copy.deepcopy(self.base_cfg)
                cfg["run_manifest"] = value
                with self.assertRaises(ValueError) as ctx:
                    validate_workflow_config(cfg, ROOT)
                self.assertIn(needle, str(ctx.exception))


    def test_cross_model_config_validation(self):
        cfg = copy.deepcopy(self.base_cfg)
        cfg["cross_model"] = {
            "padj_threshold": 0.1,
            "lfc_threshold": 0.5,
            "top_genes": 25,
            "max_intersections": 10,
            "min_common_genes": 5,
            "similarity_method": "pearson",
            "cluster_correlation_threshold": 0.3,
            "gene_cluster_k": 3,
        }
        cfg["steps"]["cross_model"] = False
        validate_workflow_config(cfg, ROOT)

        cfg["steps"]["cross_model"] = "yes"
        with self.assertRaises(ValueError) as ctx:
            validate_workflow_config(cfg, ROOT)
        self.assertIn("steps.cross_model", str(ctx.exception))

        invalid_cases = [
            ("unknown_key", {"unknown": 1}, "unknown"),
            ("padj_float_ok_but_high", {"padj_threshold": 1.5}, "cross_model.padj_threshold"),
            ("lfc_negative", {"lfc_threshold": -0.1}, "cross_model.lfc_threshold"),
            ("top_genes_float", {"top_genes": 2.5}, "cross_model.top_genes"),
            ("top_genes_low", {"top_genes": 0}, "cross_model.top_genes"),
            ("max_intersections_low", {"max_intersections": 0}, "cross_model.max_intersections"),
            ("min_common_genes_low", {"min_common_genes": 0}, "cross_model.min_common_genes"),
            ("method_bad", {"similarity_method": "kendall"}, "cross_model.similarity_method"),
            ("cluster_thr_high", {"cluster_correlation_threshold": 1.5},
             "cross_model.cluster_correlation_threshold"),
            ("gene_k_low", {"gene_cluster_k": 1}, "cross_model.gene_cluster_k"),
            ("not_mapping", "fast", "cross_model"),
        ]
        for label, value, needle in invalid_cases:
            with self.subTest(case=label):
                cfg = copy.deepcopy(self.base_cfg)
                cfg["cross_model"] = value
                with self.assertRaises(ValueError) as ctx:
                    validate_workflow_config(cfg, ROOT)
                self.assertIn(needle, str(ctx.exception))


if __name__ == "__main__":
    unittest.main()
