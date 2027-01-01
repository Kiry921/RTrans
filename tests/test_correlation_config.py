import copy
import hashlib
import sys
import tempfile
import unittest
from pathlib import Path

import yaml

from helpers import ROOT

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
sys.path.insert(0, str(ROOT / "bin"))

from analysis_plan import build_analysis_plan, resolve_models  # noqa: E402
from config_validation import validate_schema, validate_workflow_config  # noqa: E402
from correlation_config import (  # noqa: E402
    CORRELATION_METHODS,
    normalize_correlation_config,
    validate_correlation_config,
    validate_precomputed_correlation_table,
)
import check_results  # noqa: E402
import de_method_registry as reg  # noqa: E402
import gene_lookup  # noqa: E402
import overview  # noqa: E402


def _write_tsv(path, header, rows):
    lines = ["\t".join(header)]
    lines.extend("\t".join(str(v) for v in row) for row in rows)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


class CorrelationConfigTests(unittest.TestCase):
    def setUp(self):
        self.base_cfg = yaml.safe_load(
            (ROOT / "config" / "config.yaml").read_text(encoding="utf-8")
        )

    def test_schema_accepts_correlation_block_and_rejects_unknown_keys(self):
        cfg = copy.deepcopy(self.base_cfg)
        cfg["modern_de"]["correlation"] = {
            "enabled": True,
            "method": "spearman",
            "predictor": "days to recurrence",
            "missing_policy": "listwise",
            "min_n": 4,
            "padj_method": "BH",
            "log_pearson": {
                "pseudo_count": 1.0,
                "main_component_additive": 0.0,
                "main_component_ratio": 1.0,
            },
        }
        validate_schema(cfg, ROOT)
        cfg["modern_de"]["correlation"]["method"] = "kendall"
        with self.assertRaises(ValueError):
            validate_schema(cfg, ROOT)
        cfg = copy.deepcopy(self.base_cfg)
        cfg["models"][1]["correlation"] = {"enabled": True, "typo": 1}
        with self.assertRaises(ValueError):
            validate_schema(cfg, ROOT)

    def test_workflow_validation_accepts_numeric_predictor_and_rejects_bad_inputs(self):
        cfg = copy.deepcopy(self.base_cfg)
        cfg["modern_de"]["correlation"] = {
            "enabled": True,
            "method": "pearson",
            "predictor": "days to recurrence",
            "min_n": 3,
            "padj_method": "BH",
        }
        validate_workflow_config(cfg, ROOT)

        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            samples = _write_tsv(
                root / "samples.tsv",
                ["Sample names", "Condition", "score", "const", "text"],
                [
                    ["s1", "ctrl", "1", "5", "alpha"],
                    ["s2", "ctrl", "2", "5", "beta"],
                    ["s3", "treat", "3", "5", "gamma"],
                    ["s4", "treat", "", "5", "delta"],
                ],
            )
            cfg2 = {
                "samples": str(samples),
                "modern_de": {
                    "correlation": {
                        "enabled": True,
                        "method": "spearman",
                        "predictor": "score",
                        "min_n": 3,
                    }
                },
                "models": [{"name": "Condition", "slug": "condition"}],
            }
            errors, summaries = validate_correlation_config(cfg2, root)
            self.assertEqual(errors, [])
            self.assertEqual(summaries[0]["n_complete"], 3)

            # non-numeric predictor rejected
            cfg2["modern_de"]["correlation"]["predictor"] = "text"
            errors, _ = validate_correlation_config(cfg2, root)
            self.assertTrue(any("non-numeric" in e for e in errors), errors)

            # constant predictor rejected
            cfg2["modern_de"]["correlation"]["predictor"] = "const"
            errors, _ = validate_correlation_config(cfg2, root)
            self.assertTrue(any("constant" in e for e in errors), errors)

            # insufficient complete samples rejected
            cfg2["modern_de"]["correlation"]["predictor"] = "score"
            cfg2["modern_de"]["correlation"]["min_n"] = 4
            errors, _ = validate_correlation_config(cfg2, root)
            self.assertTrue(any("min_n=4" in e for e in errors), errors)

            # log_pearson negative/zero transformed predictor rejected
            cfg2["modern_de"]["correlation"].update({
                "method": "log_pearson",
                "predictor": "score",
                "min_n": 3,
                "log_pearson": {
                    "pseudo_count": 1.0,
                    "main_component_additive": 0.0,
                    "main_component_ratio": 1.0,
                },
            })
            errors, _ = validate_correlation_config(cfg2, root)
            # scores are positive so this is valid
            self.assertEqual(errors, [])
            cfg2["modern_de"]["correlation"]["log_pearson"]["main_component_additive"] = -10.0
            errors, _ = validate_correlation_config(cfg2, root)
            self.assertTrue(any("must be > 0" in e for e in errors), errors)

            # per-model override can disable a globally enabled model
            cfg3 = copy.deepcopy(cfg2)
            cfg3["modern_de"]["correlation"] = {
                "enabled": True,
                "method": "pearson",
                "predictor": "score",
            }
            cfg3["models"][0]["correlation"] = {"enabled": False}
            errors, summaries = validate_correlation_config(cfg3, root)
            self.assertEqual(errors, [])
            self.assertFalse(summaries[0]["enabled"])

    def test_normalize_correlation_config_defaults_and_log_pearson(self):
        norm = normalize_correlation_config({
            "enabled": True,
            "method": "log_pearson",
            "predictor": "score",
        })
        self.assertEqual(norm["method_key"], "correlation_log_pearson")
        self.assertEqual(norm["missing_policy"], "listwise")
        self.assertEqual(norm["min_n"], 3)
        self.assertEqual(norm["padj_method"], "BH")
        self.assertEqual(norm["log_pearson"]["pseudo_count"], 1.0)
        self.assertEqual(norm["log_pearson"]["main_component_additive"], 0.0)
        self.assertEqual(norm["log_pearson"]["main_component_ratio"], 1.0)
        self.assertEqual(norm["output_columns"][:6],
                         ["gene_id", "corr_r", "p_value", "padj", "n", "method"])
        with self.assertRaises(ValueError):
            normalize_correlation_config({
                "enabled": True, "method": "log_pearson", "predictor": "score",
                "log_pearson": {"pseudo_count": 0},
            })
        with self.assertRaises(ValueError):
            normalize_correlation_config({
                "enabled": True, "method": "pearson", "predictor": "score",
                "missing_policy": "zero_fill",
            })
        with self.assertRaises(ValueError):
            normalize_correlation_config({
                "enabled": True, "method": "pearson", "predictor": "score",
                "padj_method": "bonferroni",
            })

    def test_precomputed_table_schema_and_hash_validation(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            valid = _write_tsv(
                tmp / "corr.tsv",
                ["gene_id", "r", "p", "n", "method"],
                [
                    ["g1", "0.85", "0.001", "8", "pearson"],
                    ["g2", "-0.40", "0.05", "8", "pearson"],
                ],
            )
            sha = hashlib.sha256(valid.read_bytes()).hexdigest()
            info, errors = validate_precomputed_correlation_table(
                valid, method="pearson", sha256_pin=sha
            )
            self.assertEqual(errors, [])
            self.assertEqual(info["status"], "ok")
            self.assertEqual(info["n_genes"], 2)
            self.assertTrue(info["pin_verified"])

            # missing required p column
            bad1 = _write_tsv(tmp / "bad1.tsv", ["gene_id", "r"], [["g1", "0.5"]])
            _, errors = validate_precomputed_correlation_table(bad1)
            self.assertTrue(any("missing required column" in e for e in errors), errors)

            # unknown/guessed column rejected
            bad2 = _write_tsv(
                tmp / "bad2.tsv", ["gene_id", "r", "p", "logFC"],
                [["g1", "0.5", "0.1", "1.0"]],
            )
            _, errors = validate_precomputed_correlation_table(bad2)
            self.assertTrue(any("unknown column" in e for e in errors), errors)

            # duplicate gene_id rejected
            bad3 = _write_tsv(
                tmp / "bad3.tsv", ["gene_id", "r", "p"],
                [["g1", "0.5", "0.1"], ["g1", "0.2", "0.2"]],
            )
            _, errors = validate_precomputed_correlation_table(bad3)
            self.assertTrue(any("duplicate gene_id" in e for e in errors), errors)

            # method mismatch rejected
            bad4 = _write_tsv(
                tmp / "bad4.tsv", ["gene_id", "r", "p", "method"],
                [["g1", "0.5", "0.1", "spearman"]],
            )
            _, errors = validate_precomputed_correlation_table(bad4, method="pearson")
            self.assertTrue(any("does not match configured method" in e for e in errors), errors)

            # sha mismatch rejected
            _, errors = validate_precomputed_correlation_table(valid, sha256_pin="0" * 64)
            self.assertTrue(any("sha256 mismatch" in e for e in errors), errors)

            # out-of-range r rejected
            bad5 = _write_tsv(
                tmp / "bad5.tsv", ["gene_id", "r", "p"],
                [["g1", "1.5", "0.1"]],
            )
            _, errors = validate_precomputed_correlation_table(bad5)
            self.assertTrue(any("must be finite in [-1, 1]" in e for e in errors), errors)

    def test_config_validation_reports_precomputed_mismatch(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            samples = _write_tsv(
                root / "samples.tsv", ["Sample names", "Condition"],
                [["s1", "ctrl"], ["s2", "treat"], ["s3", "ctrl"]],
            )
            bad = _write_tsv(root / "pc.tsv", ["gene_id", "r"], [["g1", "0.5"]])
            cfg = {
                "samples": str(samples),
                "modern_de": {
                    "correlation": {
                        "enabled": True,
                        "method": "pearson",
                        "precomputed": {"path": str(bad)},
                    }
                },
                "models": [{"name": "Condition", "slug": "condition"}],
            }
            errors, _ = validate_correlation_config(cfg, root)
            self.assertTrue(any("missing required column" in e for e in errors), errors)

    def test_planner_and_models_include_effective_correlation_without_default_change(self):
        default_models = resolve_models(self.base_cfg)
        self.assertTrue(all("correlation" not in m for m in default_models))
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            pc = _write_tsv(root / "corr.tsv", ["gene_id", "r", "p"], [["g1", "0.5", "0.2"]])
            cfg = {
                "species": "human",
                "organism": "human",
                "results_dir": "results",
                "modern_de": {
                    "correlation": {
                        "enabled": True,
                        "method": "pearson",
                        "precomputed": {"path": str(pc)},
                    }
                },
                "models": [
                    {"name": "M1", "slug": "m1"},
                    {"name": "M2", "slug": "m2", "correlation": {"enabled": False}},
                ],
            }
            models = resolve_models(cfg)
            self.assertEqual(models[0]["correlation"]["method"], "pearson")
            self.assertFalse(models[1]["correlation"]["enabled"])
            plan = build_analysis_plan(cfg, ROOT)
            self.assertTrue(any(
                str(x).replace("\\", "/").endswith("corr.tsv")
                for x in plan["steps"]["modern_de_de"]["inputs"]
            ))
            self.assertTrue(any(
                str(x).replace("\\", "/").endswith("corr.tsv")
                for x in plan["steps"]["modern_de_design"]["inputs"]
            ))

    def test_registry_correlation_methods_are_separate_from_logfc_methods(self):
        corr = reg.correlation_method_specs()
        self.assertEqual(list(corr), [
            "correlation_spearman", "correlation_pearson", "correlation_log_pearson",
        ])
        for key, spec in corr.items():
            self.assertTrue(spec["correlation"])
            self.assertEqual(spec["effect_column"], "corr_r")
            self.assertEqual(spec["pvalue_column"], "p_value")
            self.assertEqual(spec["padj_column"], "padj")
            self.assertEqual(spec["n_column"], "n")
            self.assertEqual(spec["method_column"], "method")
            self.assertEqual(spec["effect_units"], "correlation_r")
            self.assertEqual(spec["output_file"], "de_correlation.tsv")
            self.assertNotIn(key, reg.method_specs())
            self.assertNotIn(key, reg.inferential_keys())
        self.assertEqual(
            {m: reg.correlation_key_for_variant(m) for m in CORRELATION_METHODS},
            {
                "spearman": "correlation_spearman",
                "pearson": "correlation_pearson",
                "log_pearson": "correlation_log_pearson",
            },
        )

    def test_gene_lookup_reads_correlation_table_without_log2fc(self):
        manifest = {
            "method": "correlation_pearson",
            "files": ["de_correlation.tsv"],
            "correlation": {"enabled": True, "method": "pearson"},
        }
        warnings = []
        method_name, specs = gene_lookup._method_specs(manifest, warnings, "m1")
        self.assertEqual(method_name, "correlation_pearson")
        self.assertEqual(warnings, [])
        self.assertEqual(len(specs), 1)
        spec = specs[0]
        self.assertEqual(spec["model_class"], "correlation")
        self.assertEqual(spec["method_key"], "correlation_pearson")
        self.assertEqual(spec["effect_column"], "corr_r")
        self.assertEqual(spec["pvalue_column"], "p_value")
        self.assertFalse(spec["ci_supported"])

        with tempfile.TemporaryDirectory() as td:
            path = _write_tsv(
                Path(td) / "de_correlation.tsv",
                ["gene_id", "corr_r", "p_value", "padj", "n", "method", "status", "symbol", "biotype"],
                [["g1", "0.8", "0.01", "0.02", "6", "pearson", "ok", "SYM1", "pc"],
                 ["g2", "NA", "NA", "NA", "2", "pearson", "insufficient_n", "SYM2", "pc"]],
            )
            records, status, reason, n_rows = gene_lookup._read_de_table(
                path, spec, "M1", "m1", [], "results"
            )
            self.assertEqual(status, "ok")
            self.assertIsNone(reason)
            self.assertEqual(n_rows, 2)
            rec = records["g1"]
            self.assertEqual(rec["model_class"], "correlation")
            self.assertIsNone(rec["log2fc"])
            self.assertEqual(rec["correlation_r"], 0.8)
            self.assertEqual(rec["correlation_p_value"], 0.01)
            self.assertEqual(rec["correlation_padj"], 0.02)
            self.assertEqual(rec["correlation_n"], 6)
            self.assertEqual(rec["correlation_method"], "pearson")
            self.assertIsNone(rec["direction"])
            self.assertEqual(records["g2"]["correlation_r"], None)

    def test_overview_marks_correlation_model_and_excludes_inferential(self):
        self.assertIn("model_class", overview._blank_model("m1", "M1"))
        self.assertIn("correlation_note", overview._blank_model("m1", "M1"))
        self.assertIn("n_correlation_genes", overview._blank_model("m1", "M1"))

    def test_check_results_validates_correlation_table_and_manifest(self):
        with tempfile.TemporaryDirectory() as td:
            base = Path(td)
            table = _write_tsv(
                base / "de_correlation.tsv",
                ["gene_id", "corr_r", "p_value", "padj", "n", "method", "status"],
                [["g1", "0.5", "0.1", "0.2", "5", "spearman", "ok"]],
            )
            manifest = {
                "step": "modern_de",
                "method": "correlation_spearman",
                "files": ["de_correlation.tsv"],
                "correlation": {
                    "enabled": True,
                    "method": "spearman",
                    "method_key": "correlation_spearman",
                    "missing_policy": "listwise",
                    "min_n": 3,
                    "padj_method": "BH",
                    "source_type": "computed",
                    "output_file": "de_correlation.tsv",
                    "padj_source": "BH across genes with finite p_value",
                },
            }
            problems = check_results.check_modern_correlation_manifest(base, manifest)
            self.assertEqual(problems, [])
            # non-log2fc contract: correlation manifest without output file fails
            bad_manifest = copy.deepcopy(manifest)
            bad_manifest["files"] = []
            problems = check_results.check_modern_correlation_manifest(base, bad_manifest)
            self.assertTrue(any("not declared" in p for p in problems), problems)
            # bogus r value fails
            table.write_text(
                "gene_id\tcorr_r\tp_value\tpadj\tn\tmethod\n"
                "g1\t9.9\t0.1\t0.2\t5\tspearman\n",
                encoding="utf-8",
            )
            problems = check_results.check_modern_correlation_manifest(base, manifest)
            self.assertTrue(any("out-of-range" in p for p in problems), problems)

    def test_precomputed_manifest_validation_requires_source_hash(self):
        with tempfile.TemporaryDirectory() as td:
            base = Path(td)
            _write_tsv(
                base / "de_correlation.tsv",
                ["gene_id", "corr_r", "p_value", "padj", "n", "method", "status"],
                [["g1", "0.5", "0.1", "0.2", "", "pearson", "ok"]],
            )
            manifest = {
                "step": "modern_de",
                "method": "correlation_pearson",
                "files": ["de_correlation.tsv"],
                "correlation": {
                    "enabled": True,
                    "method": "pearson",
                    "method_key": "correlation_pearson",
                    "missing_policy": "listwise",
                    "min_n": 3,
                    "padj_method": "BH",
                    "source_type": "precomputed",
                    "output_file": "de_correlation.tsv",
                    "precomputed": {"path_declared": "pc.tsv", "source_hash": "abc",
                                    "source_hash_algorithm": "sha256"},
                },
            }
            problems = check_results.check_modern_correlation_manifest(base, manifest)
            self.assertEqual(problems, [])
            del manifest["correlation"]["precomputed"]["source_hash"]
            problems = check_results.check_modern_correlation_manifest(base, manifest)
            self.assertTrue(any("source_hash is missing" in p for p in problems), problems)


if __name__ == "__main__":
    unittest.main()
