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
from analysis_plan import build_analysis_plan, plan_report_summary  # noqa: E402
from config_validation import validate_workflow_config  # noqa: E402
from unwanted_variation_metadata import (  # noqa: E402
    normalize_missing,
    resolve_unwanted_variation_config,
    validate_corrected_de_sample_columns,
    validate_unwanted_variation_rows,
)

CONVERTER = ROOT / "bin" / "rtrans-params-to-yaml.py"
CHECK_RESULTS = ROOT / "bin" / "check_results.py"


def uv_base(**overrides):
    cfg = {
        "factors_file": "config/uvf_factors.tsv",
        "factor_columns": ["TechFactor"],
        "weight_column": "weight",
        "log2_pre_transform": True,
        "pseudo_count": "individual",
        "association_metric": "spearman",
        "gene_weighting": "association",
        "sample_weighting": "file",
        "rounds": 1,
        "weight_decay": 0.5,
        "max_correction_ratio": 2.0,
        "revert_if_worse": True,
        "min_samples": 4,
        "min_abs_association": 0.3,
        "association_saturation": 0.6,
    }
    cfg.update(overrides)
    return cfg


def sample_rows(n=8):
    rows = []
    for i in range(1, n + 1):
        cond = "control" if i <= n // 2 else "treatment"
        rows.append([f"S{i:02d}", cond, 30 + i])
    return rows


def write_samples(path, rows, header=("Sample names", "Condition", "Age")):
    text = "\t".join(header) + "\n"
    text += "".join("\t".join(str(x) for x in row) + "\n" for row in rows)
    Path(path).write_text(text, encoding="utf-8", newline="\n")
    return Path(path)


def write_factors(path, rows, header=("sample_id", "TechFactor", "weight")):
    text = "\t".join(header) + "\n"
    text += "".join("\t".join(str(x) for x in row) + "\n" for row in rows)
    Path(path).write_text(text, encoding="utf-8", newline="\n")
    return Path(path)


def factor_rows(samples, include_weight=True, factor=1):
    rows = []
    for i, row in enumerate(samples, start=1):
        vals = [row[0], (i - (len(samples) + 1) / 2.0) * factor]
        if include_weight:
            vals.append(0.5 + i * 0.1)
        rows.append(vals)
    return rows


def minimal_cfg(samples, unwanted_variation=None, steps=None, models=None, **extra):
    counts_table = counts_table_for_samples(samples)
    cfg = {
        "species": "human",
        "organism": "human",
        "results_dir": "results",
        "samples": str(samples).replace("\\", "/"),
        "counts": {
            "dir": "counts_data",
            "suffix": ".txt",
            "table": str(counts_table).replace("\\", "/") if counts_table else None,
        },
        "models": models if models is not None else [{"name": "Condition", "slug": "condition"}],
    }
    if unwanted_variation is not None:
        cfg["unwanted_variation"] = copy.deepcopy(unwanted_variation)
    if steps is not None:
        cfg["steps"] = copy.deepcopy(steps)
    cfg.update(extra)
    return cfg


def base_plan_cfg(**extra):
    cfg = {
        "species": "human",
        "organism": "human",
        "results_dir": "results",
        "models": [{"name": "M1", "slug": "m1"}],
    }
    cfg.update(extra)
    return cfg


class UnwantedVariationMetadataTests(unittest.TestCase):
    def test_resolve_config_defaults_and_errors(self):
        cfg, errs = resolve_unwanted_variation_config(uv_base())
        self.assertEqual(errs, [])
        self.assertEqual(cfg["factors_file"], "config/uvf_factors.tsv")
        self.assertEqual(cfg["factor_columns"], ["TechFactor"])
        self.assertTrue(cfg["log2_pre_transform"])
        self.assertEqual(cfg["pseudo_count"], "individual")
        self.assertEqual(cfg["association_metric"], "spearman")
        self.assertEqual(cfg["gene_weighting"], "association")
        self.assertEqual(cfg["sample_weighting"], "file")
        self.assertEqual(cfg["rounds"], 1)
        self.assertAlmostEqual(cfg["weight_decay"], 0.5)
        self.assertAlmostEqual(cfg["max_correction_ratio"], 2.0)
        self.assertTrue(cfg["revert_if_worse"])
        self.assertEqual(cfg["min_samples"], 4)
        self.assertAlmostEqual(cfg["min_abs_association"], 0.3)
        self.assertAlmostEqual(cfg["association_saturation"], 0.6)
        self.assertFalse(cfg["corrected_de"]["enabled"])
        self.assertEqual(cfg["corrected_de"]["method"], "ols")

        cfg_pc, errs_pc = resolve_unwanted_variation_config(uv_base(pseudo_count=0.5))
        self.assertEqual(errs_pc, [])
        self.assertEqual(cfg_pc["pseudo_count"], 0.5)
        cfg_avg, errs_avg = resolve_unwanted_variation_config(uv_base(pseudo_count="average"))
        self.assertEqual(errs_avg, [])
        self.assertEqual(cfg_avg["pseudo_count"], "average")
        cfg_de, errs_de = resolve_unwanted_variation_config(
            uv_base(
                corrected_de={
                    "enabled": True,
                    "method": "limma",
                    "group_column": "Condition",
                    "numerator": "treatment",
                    "denominator": "control",
                    "covariates": ["Age"],
                }
            )
        )
        self.assertEqual(errs_de, [])
        self.assertTrue(cfg_de["corrected_de"]["enabled"])
        self.assertEqual(cfg_de["corrected_de"]["method"], "limma")

        cases = [
            ("not_mapping", "yes", "must be a mapping"),
            (
                "missing_factors_file",
                {k: v for k, v in uv_base().items() if k != "factors_file"},
                "factors_file",
            ),
            ("unknown_key", uv_base(unknown_key=1), "unknown"),
            ("invalid_metric", uv_base(association_metric="kendall"), "association_metric"),
            ("invalid_weighting", uv_base(gene_weighting="weird"), "gene_weighting"),
            ("invalid_sample_weighting", uv_base(sample_weighting="weird"), "sample_weighting"),
            ("invalid_pseudo", uv_base(pseudo_count="magic"), "pseudo_count"),
            ("negative_pseudo", uv_base(pseudo_count=-1), "pseudo_count"),
            ("bool_pseudo", uv_base(pseudo_count=True), "pseudo_count"),
            ("log2_false_uses_pseudo", uv_base(log2_pre_transform=False), "conflicting options"),
            ("weight_conflict", uv_base(sample_weighting="uniform"), "conflicts"),
            ("max_ratio_1", uv_base(max_correction_ratio=1), "max_correction_ratio"),
            ("rounds_0", uv_base(rounds=0), "rounds"),
            ("rounds_float", uv_base(rounds=1.5), "integer"),
            ("decay_0", uv_base(weight_decay=0), "weight_decay"),
            ("decay_gt1", uv_base(weight_decay=1.5), "weight_decay"),
            ("min_samples_low", uv_base(min_samples=2), "min_samples"),
            ("min_assoc_1", uv_base(min_abs_association=1), "min_abs_association"),
            (
                "saturation_le_threshold",
                uv_base(min_abs_association=0.6, association_saturation=0.5),
                "must be >",
            ),
            ("saturation_zero", uv_base(association_saturation=0), "association_saturation"),
            ("duplicate_factors", uv_base(factor_columns=["A", "A"]), "duplicate"),
            ("factor_in_weight", uv_base(factor_columns=["weight"]), "weight column"),
            ("factor_is_sample", uv_base(sample_column="TechFactor"), "sample ID column"),
            ("same_sample_weight_col", uv_base(sample_column="weight"), "must differ"),
            (
                "de_missing_group",
                uv_base(corrected_de={"enabled": True, "numerator": "a", "denominator": "b"}),
                "group_column",
            ),
            (
                "de_same_levels",
                uv_base(
                    corrected_de={
                        "enabled": True,
                        "group_column": "Condition",
                        "numerator": "a",
                        "denominator": "a",
                    }
                ),
                "must differ",
            ),
            (
                "de_group_in_covariates",
                uv_base(
                    corrected_de={
                        "enabled": True,
                        "group_column": "Condition",
                        "numerator": "a",
                        "denominator": "b",
                        "covariates": ["Condition"],
                    }
                ),
                "covariates",
            ),
            (
                "de_invalid_method",
                uv_base(
                    corrected_de={
                        "enabled": True,
                        "method": "magic",
                        "group_column": "Condition",
                        "numerator": "a",
                        "denominator": "b",
                    }
                ),
                "method",
            ),
            ("de_unknown_key", uv_base(corrected_de={"enabled": False, "wat": 1}), "unknown"),
        ]
        for label, raw, needle in cases:
            with self.subTest(case=label):
                _, errs = resolve_unwanted_variation_config(raw)
                self.assertTrue(errs, label)
                self.assertTrue(any(needle in e for e in errs), (label, errs))

    def test_normalize_missing_tokens(self):
        self.assertIsNone(normalize_missing(" NA "))
        self.assertIsNone(normalize_missing(""))
        self.assertIsNone(normalize_missing(None))
        self.assertEqual(normalize_missing(" treatment "), "treatment")

    def test_validate_rows_happy_path_and_sources(self):
        header = ["sample_id", "TechFactor", "weight"]
        rows = [[f"S{i:02d}", i * 1.0, 1.0 + 0.1 * i] for i in range(1, 9)]
        sample_names = [f"S{i:02d}" for i in range(1, 9)]
        cfg, errs = resolve_unwanted_variation_config(
            uv_base(
                factor_columns=[],
                weight_column=None,
                min_samples=4,
            )
        )
        self.assertEqual(errs, [])
        res = validate_unwanted_variation_rows(header, rows, cfg, sample_names=sample_names)
        self.assertEqual(res["errors"], [])
        self.assertEqual(res["sample_column"], "sample_id")
        self.assertEqual(res["summary"]["sample_column_source"], "sample_id_column")
        self.assertEqual(res["weight_column"], "weight")
        self.assertEqual(res["summary"]["weight_column_source"], "auto_weight_column")
        self.assertEqual(res["summary"]["usable_factors"], ["TechFactor"])
        self.assertTrue(res["summary"]["order_matches"])
        self.assertEqual(res["summary"]["weights"]["n"], 8)

        # First column fallback when no sample_id column is present.
        header_first = ["Sample", "TechFactor", "weight"]
        rows_first = [[f"S{i:02d}", i * 1.0, 1.0] for i in range(1, 9)]
        res_first = validate_unwanted_variation_rows(
            header_first, rows_first, cfg, sample_names=sample_names
        )
        self.assertEqual(res_first["errors"], [])
        self.assertEqual(res_first["summary"]["sample_column_source"], "first_column")

        # Explicit sample_column.
        header_exp = ["id", "TechFactor", "weight"]
        rows_exp = [[f"S{i:02d}", i * 1.0, 1.0] for i in range(1, 9)]
        cfg_exp, _ = resolve_unwanted_variation_config(
            uv_base(
                sample_column="id",
                factor_columns=[],
                weight_column=None,
            )
        )
        res_exp = validate_unwanted_variation_rows(
            header_exp, rows_exp, cfg_exp, sample_names=sample_names
        )
        self.assertEqual(res_exp["errors"], [])
        self.assertEqual(res_exp["summary"]["sample_column"], "id")

    def test_validate_rows_rejects_missing_duplicate_invalid_and_mismatches(self):
        sample_names = [f"S{i:02d}" for i in range(1, 9)]
        header = ["sample_id", "TechFactor", "weight"]
        good = [[f"S{i:02d}", i * 1.0, 1.0] for i in range(1, 9)]
        cfg, _ = resolve_unwanted_variation_config(uv_base(min_samples=4))

        def check(rows, needle, *, hdr=header, names=sample_names, config=cfg):
            res = validate_unwanted_variation_rows(hdr, rows, config, sample_names=names)
            self.assertTrue(res["errors"], needle)
            self.assertTrue(any(needle in e for e in res["errors"]), (needle, res["errors"]))

        # duplicate sample
        check(good + [good[0]], "duplicate sample")
        # missing sample id
        bad = copy.deepcopy(good)
        bad[1][0] = ""
        check(bad, "missing/empty sample identifier")
        # non-numeric factor
        bad = copy.deepcopy(good)
        bad[2][1] = "abc"
        check(bad, "non-numeric factor value")
        # missing factor value
        bad = copy.deepcopy(good)
        bad[3][1] = "NA"
        check(bad, "missing factor value")
        # negative weight
        bad = copy.deepcopy(good)
        bad[4][2] = -1
        check(bad, "invalid weight")
        # zero weight
        bad = copy.deepcopy(good)
        bad[4][2] = 0
        check(bad, "invalid weight")
        # non-numeric weight
        bad = copy.deepcopy(good)
        bad[4][2] = "heavy"
        check(bad, "non-numeric weight")
        # missing weight
        bad = copy.deepcopy(good)
        bad[4][2] = ""
        check(bad, "missing weight")
        # sample alignment: missing sample in factors
        check(good[:-1], "missing from factors TSV")
        # sample alignment: extra sample in factors
        extra = good + [["S99", 1.0, 1.0]]
        check(extra, "not present in samples table")
        # missing explicit weight column
        cfg_missing_w, _ = resolve_unwanted_variation_config(
            uv_base(
                weight_column="not_there",
                min_samples=4,
            )
        )
        res = validate_unwanted_variation_rows(
            header, good, cfg_missing_w, sample_names=sample_names
        )
        self.assertTrue(any("weight_column" in e for e in res["errors"]))
        # missing explicit sample column
        cfg_missing_s, _ = resolve_unwanted_variation_config(
            uv_base(
                sample_column="not_there",
                min_samples=4,
            )
        )
        res = validate_unwanted_variation_rows(
            header, good, cfg_missing_s, sample_names=sample_names
        )
        self.assertTrue(any("sample_column" in e for e in res["errors"]))
        # missing explicit factor column
        cfg_missing_f, _ = resolve_unwanted_variation_config(
            uv_base(
                factor_columns=["NoSuchFactor"],
                min_samples=4,
            )
        )
        res = validate_unwanted_variation_rows(
            header, good, cfg_missing_f, sample_names=sample_names
        )
        self.assertTrue(any("factor_columns" in e for e in res["errors"]))
        # too few samples
        cfg_few, _ = resolve_unwanted_variation_config(uv_base(min_samples=10))
        res = validate_unwanted_variation_rows(header, good, cfg_few, sample_names=sample_names)
        self.assertTrue(any("min_samples" in e for e in res["errors"]))

    def test_constant_factor_warning_and_all_constant_error(self):
        sample_names = [f"S{i:02d}" for i in range(1, 9)]
        header = ["sample_id", "TechFactor", "ConstFactor", "weight"]
        rows = [[f"S{i:02d}", i * 1.0, 1.0, 1.0] for i in range(1, 9)]
        cfg, _ = resolve_unwanted_variation_config(
            uv_base(
                factor_columns=["TechFactor", "ConstFactor"],
                weight_column=None,
            )
        )
        res = validate_unwanted_variation_rows(header, rows, cfg, sample_names=sample_names)
        self.assertEqual(res["errors"], [])
        self.assertEqual(res["summary"]["usable_factors"], ["TechFactor"])
        self.assertEqual(res["summary"]["excluded_factors"], ["ConstFactor"])
        self.assertTrue(any(w["code"] == "factor_constant" for w in res["warnings"]))
        cfg_const, _ = resolve_unwanted_variation_config(
            uv_base(
                factor_columns=["ConstFactor"],
                weight_column=None,
            )
        )
        res_const = validate_unwanted_variation_rows(
            header, rows, cfg_const, sample_names=sample_names
        )
        self.assertTrue(any("no usable non-constant" in e for e in res_const["errors"]))

    def test_corrected_de_sample_columns(self):
        header = ["Sample names", "Condition", "Age"]
        rows = [
            ["S1", "control", "30"],
            ["S2", "treatment", "31"],
            ["S3", "control", "32"],
            ["S4", "treatment", "33"],
        ]
        cfg, _ = resolve_unwanted_variation_config(
            uv_base(
                corrected_de={
                    "enabled": True,
                    "group_column": "Condition",
                    "numerator": "treatment",
                    "denominator": "control",
                    "covariates": ["Age"],
                }
            )
        )
        errs, _, summary = validate_corrected_de_sample_columns(header, rows, cfg)
        self.assertEqual(errs, [])
        self.assertEqual(summary["status"], "configured")
        cfg_bad, _ = resolve_unwanted_variation_config(
            uv_base(
                corrected_de={
                    "enabled": True,
                    "group_column": "Condition",
                    "numerator": "nope",
                    "denominator": "control",
                    "covariates": ["NoAge"],
                }
            )
        )
        errs_bad, _, _ = validate_corrected_de_sample_columns(header, rows, cfg_bad)
        self.assertTrue(any("numerator" in e for e in errs_bad))
        self.assertTrue(any("NoAge" in e for e in errs_bad))
        # disabled block yields skipped summary
        cfg_off, _ = resolve_unwanted_variation_config(uv_base())
        errs_off, _, summary_off = validate_corrected_de_sample_columns(header, rows, cfg_off)
        self.assertEqual(errs_off, [])
        self.assertEqual(summary_off["status"], "skipped")


class UnwantedVariationConfigValidationTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.tmpdir = Path(self.tmp.name)
        self.samples_rows = sample_rows()
        self.samples = write_samples(self.tmpdir / "samples.tsv", self.samples_rows)
        self.factors = write_factors(
            self.tmpdir / "factors.tsv",
            factor_rows(self.samples_rows),
        )
        self.uv = uv_base(factors_file=str(self.factors), factor_columns=["TechFactor"])

    def _report(self, **cfg_kwargs):
        cfg = minimal_cfg(
            self.samples,
            unwanted_variation=cfg_kwargs.pop("unwanted_variation", self.uv),
            steps=cfg_kwargs.pop("steps", None),
        )
        cfg.update(cfg_kwargs)
        return validate_workflow_config(cfg, ROOT)

    def test_valid_configuration_and_effective_design(self):
        report = self._report()
        checks = {c["name"]: c["status"] for c in report["checks"]}
        self.assertEqual(checks["unwanted_variation_config"], "passed")
        self.assertEqual(checks["unwanted_variation_metadata"], "passed")
        self.assertIn("unwanted_variation", report["effective_design"])
        self.assertEqual(report["warnings"], [])

        # corrected_de columns in samples table are validated
        uv_de = copy.deepcopy(self.uv)
        uv_de["corrected_de"] = {
            "enabled": True,
            "method": "ols",
            "group_column": "Condition",
            "numerator": "treatment",
            "denominator": "control",
            "covariates": ["Age"],
        }
        report_de = self._report(unwanted_variation=uv_de)
        checks_de = {c["name"]: c["status"] for c in report_de["checks"]}
        self.assertEqual(checks_de["unwanted_variation_config"], "passed")
        self.assertEqual(checks_de["unwanted_variation_metadata"], "passed")

    def test_repo_config_without_uv_remains_valid(self):
        base = yaml.safe_load((ROOT / "config" / "config.yaml").read_text(encoding="utf-8"))
        report = validate_workflow_config(copy.deepcopy(base), ROOT)
        checks = {c["name"]: c["status"] for c in report["checks"]}
        self.assertEqual(checks["unwanted_variation_config"], "passed")
        self.assertEqual(report["warnings"], [])

    def test_structural_and_data_errors_are_actionable(self):
        cases = [
            (
                "step_without_block",
                minimal_cfg(self.samples, steps={"unwanted_variation": True}),
                "no `unwanted_variation:` configuration block",
            ),
            (
                "step_not_bool",
                minimal_cfg(
                    self.samples, unwanted_variation=self.uv, steps={"unwanted_variation": "yes"}
                ),
                "steps.unwanted_variation",
            ),
            (
                "factors_missing_file",
                minimal_cfg(
                    self.samples,
                    unwanted_variation=uv_base(factors_file=str(self.tmpdir / "nope.tsv")),
                ),
                "not found",
            ),
            (
                "unknown_key",
                minimal_cfg(
                    self.samples,
                    unwanted_variation=uv_base(factors_file=str(self.factors), unknown_key=1),
                ),
                "unknown",
            ),
            (
                "conflicting_options",
                minimal_cfg(
                    self.samples,
                    unwanted_variation=uv_base(
                        factors_file=str(self.factors),
                        log2_pre_transform=False,
                        pseudo_count="individual",
                    ),
                ),
                "conflicting options",
            ),
        ]
        for label, cfg, needle in cases:
            with self.subTest(case=label):
                with self.assertRaises(ValueError) as ctx:
                    validate_workflow_config(cfg, ROOT)
                self.assertIn(needle, str(ctx.exception))

        # Data-level errors from malformed factor files.
        bad_factors_cases = [
            ("non_numeric", [["S01", "abc", "1.0"]], "non-numeric factor value"),
            ("negative_weight", [["S01", "1.0", "-1"]], "invalid weight"),
            ("duplicate", [["S01", "1.0", "1.0"], ["S01", "2.0", "1.0"]], "duplicate sample"),
        ]
        for label, replacement, needle in bad_factors_cases:
            with self.subTest(case=label):
                rows = factor_rows(self.samples_rows)
                rows[0] = replacement[0]
                if label == "duplicate":
                    rows.append(replacement[1])
                bad_file = write_factors(self.tmpdir / f"bad_{label}.tsv", rows)
                uv_bad = uv_base(factors_file=str(bad_file), factor_columns=["TechFactor"])
                with self.assertRaises(ValueError) as ctx:
                    validate_workflow_config(
                        minimal_cfg(self.samples, unwanted_variation=uv_bad), ROOT
                    )
                self.assertIn(needle, str(ctx.exception))

        # Sample alignment mismatch: drop a sample from factors TSV.
        short_rows = factor_rows(self.samples_rows)[:-1]
        short_file = write_factors(self.tmpdir / "short.tsv", short_rows)
        uv_short = uv_base(factors_file=str(short_file), factor_columns=["TechFactor"])
        with self.assertRaises(ValueError) as ctx:
            validate_workflow_config(minimal_cfg(self.samples, unwanted_variation=uv_short), ROOT)
        self.assertIn("sample alignment mismatch", str(ctx.exception))

        # Missing corrected DE group column.
        uv_de_bad = copy.deepcopy(self.uv)
        uv_de_bad["corrected_de"] = {
            "enabled": True,
            "method": "ols",
            "group_column": "NoGroup",
            "numerator": "treatment",
            "denominator": "control",
        }
        with self.assertRaises(ValueError) as ctx:
            validate_workflow_config(minimal_cfg(self.samples, unwanted_variation=uv_de_bad), ROOT)
        self.assertIn("NoGroup", str(ctx.exception))

    def test_constant_factor_warning_explicit(self):
        rows = factor_rows(self.samples_rows)
        header = ["sample_id", "TechFactor", "ConstFactor", "weight"]
        rows_const = [[r[0], r[1], 1.0, r[2]] for r in rows]
        const_file = write_factors(self.tmpdir / "const.tsv", rows_const, header=header)
        uv = uv_base(
            factors_file=str(const_file),
            factor_columns=["TechFactor", "ConstFactor"],
        )
        report = self._report(unwanted_variation=uv)
        codes = {w["code"] for w in report["warnings"]}
        self.assertIn("unwanted_variation_factor_constant", codes)
        checks = {c["name"]: c["status"] for c in report["checks"]}
        self.assertEqual(checks["unwanted_variation_metadata"], "warning")


class UnwantedVariationAnalysisPlanTests(unittest.TestCase):
    def test_plan_default_not_configured(self):
        plan = build_analysis_plan(base_plan_cfg(), ROOT)
        self.assertFalse(plan["steps"]["unwanted_variation"]["enabled"])
        self.assertEqual(plan["skip_reasons"]["unwanted_variation"]["code"], "not_configured")
        self.assertNotIn("unwanted_variation", plan["enabled_steps"])
        self.assertNotIn(
            "unwanted_variation/unwanted_variation.manifest.json",
            [x["path"] for x in plan["expected_outputs"]["top_manifests"]],
        )
        summary = plan_report_summary(plan)
        self.assertTrue(
            any(
                x["step"] == "unwanted_variation" and x["code"] == "not_configured"
                for x in summary["skipped_steps"]
            )
        )

    def test_plan_enabled_outputs_inputs_dependencies(self):
        uv = uv_base(factors_file="config/uvf_factors.tsv", factor_columns=["TechFactor"])
        plan = build_analysis_plan(base_plan_cfg(unwanted_variation=uv), ROOT)
        step = plan["steps"]["unwanted_variation"]
        self.assertTrue(step["enabled"])
        self.assertIn("unwanted_variation", plan["enabled_steps"])
        self.assertNotIn("unwanted_variation", plan["skip_reasons"])
        self.assertEqual(step["kind"], "analysis")
        self.assertEqual(step["scope"], "global")
        rels = step["results_outputs"]
        for rel in (
            "unwanted_variation/unwanted_variation.manifest.json",
            "unwanted_variation/unwanted_variation.html",
            "unwanted_variation/unwanted_variation_samples.tsv",
            "unwanted_variation/unwanted_variation_factors.tsv",
            "unwanted_variation/unwanted_variation_sample_associations.tsv",
            "unwanted_variation/unwanted_variation_associations.tsv",
            "unwanted_variation/unwanted_variation_gene_statistics.tsv",
            "unwanted_variation/unwanted_variation_corrected_log_cpm.tsv",
            "unwanted_variation/unwanted_variation_corrected_cpm.tsv",
            "unwanted_variation/unwanted_variation_pca.tsv",
            "unwanted_variation/unwanted_variation_pca_samples.tsv",
            "unwanted_variation/unwanted_variation_mds.tsv",
            "unwanted_variation/unwanted_variation_dimension_summary.tsv",
            "unwanted_variation/unwanted_variation_methods.tsv",
        ):
            self.assertIn(rel, rels)
        top = [x["path"] for x in plan["expected_outputs"]["top_manifests"]]
        self.assertIn("unwanted_variation/unwanted_variation.manifest.json", top)
        self.assertIn("unwanted_variation", plan["dependencies"]["reports"])
        self.assertIn("unwanted_variation", plan["dependencies"]["run_manifest"])
        report_inputs = plan["steps"]["reports"]["inputs"]
        self.assertIn("results/unwanted_variation/unwanted_variation.manifest.json", report_inputs)
        inputs = plan["steps"]["unwanted_variation"]["inputs"]
        self.assertIn("config/uvf_factors.tsv", inputs)
        self.assertEqual(plan["inputs"]["unwanted_variation"]["factor_columns"], ["TechFactor"])

    def test_plan_disabled_and_missing_block(self):
        uv = uv_base(factors_file="/tmp/uvf_factors.tsv", factor_columns=["TechFactor"])
        plan_off = build_analysis_plan(
            base_plan_cfg(unwanted_variation=uv, steps={"unwanted_variation": False}), ROOT
        )
        self.assertFalse(plan_off["steps"]["unwanted_variation"]["enabled"])
        self.assertEqual(
            plan_off["skip_reasons"]["unwanted_variation"]["code"], "disabled_by_config"
        )
        plan_missing = build_analysis_plan(base_plan_cfg(steps={"unwanted_variation": True}), ROOT)
        self.assertFalse(plan_missing["steps"]["unwanted_variation"]["enabled"])
        self.assertEqual(
            plan_missing["skip_reasons"]["unwanted_variation"]["code"], "not_configured"
        )
        self.assertIn(
            "requires an explicit `unwanted_variation:`",
            plan_missing["skip_reasons"]["unwanted_variation"]["detail"],
        )

    def test_disabled_step_leaves_canonical_dag_unchanged(self):
        baseline = build_analysis_plan(base_plan_cfg(), ROOT)
        uv = uv_base(factors_file="config/uvf_factors.tsv", factor_columns=["TechFactor"])
        off = build_analysis_plan(
            base_plan_cfg(unwanted_variation=uv, steps={"unwanted_variation": False}), ROOT
        )
        self.assertNotIn("unwanted_variation", off["enabled_steps"])
        self.assertNotIn("unwanted_variation", off["dependencies"]["reports"])
        self.assertNotIn("unwanted_variation", off["dependencies"]["run_manifest"])
        for sid in baseline["enabled_steps"]:
            self.assertIn(sid, off["enabled_steps"])
            self.assertEqual(baseline["steps"][sid]["outputs"], off["steps"][sid]["outputs"], sid)
            self.assertEqual(baseline["steps"][sid]["inputs"], off["steps"][sid]["inputs"], sid)
        self.assertEqual(
            baseline["expected_outputs"]["model_manifests"],
            off["expected_outputs"]["model_manifests"],
        )
        canon_base = [
            x
            for x in baseline["expected_outputs"]["top_manifests"]
            if x["step"] != "unwanted_variation"
        ]
        canon_off = [
            x for x in off["expected_outputs"]["top_manifests"] if x["step"] != "unwanted_variation"
        ]
        self.assertEqual(canon_base, canon_off)
        self.assertNotIn(
            "unwanted_variation/unwanted_variation.manifest.json",
            off["expected_outputs"]["all_results_outputs"],
        )
        for sid, sd in baseline["steps"].items():
            if sid == "unwanted_variation":
                continue
            self.assertNotIn("config/uvf_factors.tsv", sd["inputs"], sid)

    def test_converter_and_repo_snapshot_not_configured(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            xlsx = make_workbook(
                tmp / "params.xlsx",
                ["Sample names", "Condition"],
                [[f"S{i:02d}", "control" if i <= 4 else "treatment"] for i in range(1, 9)],
            )
            out = tmp / "converted"
            r = subprocess.run(
                [sys.executable, str(CONVERTER), str(xlsx), "--out-dir", str(out)],
                cwd=ROOT,
                capture_output=True,
                text=True,
            )
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            cfg = yaml.safe_load((out / "config.yaml").read_text(encoding="utf-8"))
            self.assertNotIn("unwanted_variation", cfg)
            plan = json.loads((out / "analysis_plan.json").read_text(encoding="utf-8"))
            self.assertFalse(plan["steps"]["unwanted_variation"]["enabled"])
            self.assertEqual(plan["skip_reasons"]["unwanted_variation"]["code"], "not_configured")
        snapshot = load_repo_plan_fixture()
        self.assertIn("unwanted_variation", snapshot["steps"])
        self.assertFalse(snapshot["steps"]["unwanted_variation"]["enabled"])
        self.assertEqual(snapshot["skip_reasons"]["unwanted_variation"]["code"], "not_configured")


class UnwantedVariationCheckResultsTests(unittest.TestCase):
    def _module(self):
        spec = importlib.util.spec_from_file_location(
            "check_results_unwanted_variation", CHECK_RESULTS
        )
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        return mod

    def test_expected_from_config_and_manifest_scan(self):
        mod = self._module()
        uv = uv_base(factors_file="/tmp/uvf_factors.tsv", factor_columns=["TechFactor"])
        cfg = {
            "species": "human",
            "organism": "human",
            "models": [{"name": "M1", "slug": "m1"}],
            "steps": {"modern_de": True, "unwanted_variation": True},
            "unwanted_variation": uv,
        }
        _, top, _ = mod.expected_from_config(cfg)
        self.assertIn(
            ("(unwanted_variation)", "unwanted_variation/unwanted_variation.manifest.json"),
            top,
        )
        cfg_off = copy.deepcopy(cfg)
        cfg_off["steps"]["unwanted_variation"] = False
        _, top_off, _ = mod.expected_from_config(cfg_off)
        self.assertNotIn("(unwanted_variation)", [lbl for lbl, _ in top_off])
        cfg_noblk = copy.deepcopy(cfg)
        cfg_noblk.pop("unwanted_variation")
        _, top_noblk, _ = mod.expected_from_config(cfg_noblk)
        self.assertNotIn("(unwanted_variation)", [lbl for lbl, _ in top_noblk])

        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            res = tmp / "results"
            (res / "models").mkdir(parents=True)
            uv_dir = res / "unwanted_variation"
            uv_dir.mkdir(parents=True)
            files = {
                "unwanted_variation.html": "<html><body>ok</body></html>",
                "unwanted_variation_gene_statistics.tsv": "gene_id\tstatus\n",
                "unwanted_variation_corrected_log_cpm.tsv": "gene_id\tS1\n",
            }
            sizes = {}
            for rel, content in files.items():
                p = uv_dir / rel
                p.write_text(content, encoding="utf-8")
                sizes[rel] = p.stat().st_size
            manifest = {
                "step": "unwanted_variation",
                "status": "ok",
                "files": list(files),
                "file_sizes": sizes,
            }
            (uv_dir / "unwanted_variation.manifest.json").write_text(
                json.dumps(manifest), encoding="utf-8"
            )
            r = subprocess.run(
                [sys.executable, str(CHECK_RESULTS), "--results", str(res)],
                capture_output=True,
                text=True,
            )
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            self.assertIn("(unwanted_variation)", r.stdout)
            # stale file detection
            (uv_dir / "stale.tsv").write_text("x\n", encoding="utf-8")
            r = subprocess.run(
                [sys.executable, str(CHECK_RESULTS), "--results", str(res)],
                capture_output=True,
                text=True,
            )
            self.assertEqual(r.returncode, 1)
            self.assertIn("not listed in manifest", r.stdout)
            (uv_dir / "stale.tsv").unlink()
            # manifest-driven config check
            cfg_scan = {
                "species": "human",
                "organism": "human",
                "models": [{"name": "M1", "slug": "m1"}],
                "steps": {
                    "prepare": False,
                    "de": False,
                    "heatmaps": False,
                    "indetails": False,
                    "kegg_viz": False,
                    "enrichment": {},
                    "expression_profiles": {},
                    "summaries": False,
                    "wgcna": False,
                    "modern_de": False,
                    "enrichplot_viz": False,
                    "de_comparison": False,
                    "run_manifest": False,
                    "cross_model": False,
                    "annotation_coverage": False,
                    "qc": False,
                    "reports": False,
                    "gene_lookup": False,
                    "gene_families": False,
                    "overview": False,
                    "dashboard": False,
                    "publication": False,
                    "de_excel": False,
                    "survival": False,
                    "time_course": False,
                    "batch_sensitivity": False,
                    "unwanted_variation": True,
                },
                "unwanted_variation": uv_base(
                    factors_file="/tmp/uvf_factors.tsv", factor_columns=["TechFactor"]
                ),
            }
            cfg_path = tmp / "config.yaml"
            cfg_path.write_text(yaml.safe_dump(cfg_scan), encoding="utf-8")
            r = subprocess.run(
                [
                    sys.executable,
                    str(CHECK_RESULTS),
                    "--results",
                    str(res),
                    "--config",
                    str(cfg_path),
                ],
                capture_output=True,
                text=True,
            )
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            self.assertIn("(unwanted_variation)", r.stdout)


class UnwantedVariationWiringTests(unittest.TestCase):
    def test_rule_common_snakefile_reports_and_run_manifest_wiring(self):
        snake = (ROOT / "Snakefile").read_text(encoding="utf-8")
        self.assertIn("unwanted_variation.smk", snake)
        self.assertIn("rule unwanted_variation_all:", snake)
        self.assertIn("unwanted_variation_targets()", snake)
        smk = (ROOT / "workflow" / "rules" / "unwanted_variation.smk").read_text(encoding="utf-8")
        for needle in (
            "rule unwanted_variation:",
            "step_unwanted_variation.R",
            "unwanted_variation_b64",
            "unwanted_variation.manifest.json",
            "unwanted_variation.html",
            "unwanted_variation_gene_statistics.tsv",
            "unwanted_variation_corrected_log_cpm.tsv",
            "unwanted_variation_methods.tsv",
            "benchmarks",
            "unwanted_variation_mem_mb",
        ):
            self.assertIn(needle, smk)
        common = (ROOT / "workflow" / "rules" / "common.smk").read_text(encoding="utf-8")
        for needle in (
            "def unwanted_variation_config_b64",
            "def unwanted_variation_factors_path",
            "def unwanted_variation_targets",
            "def unwanted_variation_inputs",
            "unwanted_variation_targets()",
            "factors_file",
        ):
            self.assertIn(needle, common)
        reports = (ROOT / "workflow" / "rules" / "reports.smk").read_text(encoding="utf-8")
        self.assertIn("unwanted_variation_manifest", reports)
        qmd = (ROOT / "reports" / "summary_report.qmd").read_text(encoding="utf-8")
        self.assertIn("../unwanted_variation/", qmd)
        self.assertIn("unwanted_variation/unwanted_variation.html", qmd)
        self.assertIn("unwanted_variation.manifest.json", qmd)
        self.assertIn("steps.unwanted_variation", qmd)
        run_manifest = (ROOT / "workflow" / "scripts" / "run_manifest.py").read_text(
            encoding="utf-8"
        )
        self.assertIn("unwanted_variation.manifest.json", run_manifest)
        self.assertIn('"unwanted_variation"', run_manifest)
        bench = yaml.safe_load(
            (ROOT / "benchmarks" / "resource_defaults.yaml").read_text(encoding="utf-8")
        )
        self.assertIn("unwanted_variation", bench["defaults"])
        spec = bench["defaults"]["unwanted_variation"]
        self.assertEqual(spec["rule_file"], "workflow/rules/unwanted_variation.smk")
        self.assertEqual(spec["mem_mb"]["default"], 8000)

    def test_schema_r_scripts_escaping_and_static_policy(self):
        schema = yaml.safe_load(
            (ROOT / "workflow" / "schemas" / "config.schema.yaml").read_text(encoding="utf-8")
        )
        self.assertIn("unwanted_variation", schema["properties"])
        uv_schema = schema["properties"]["unwanted_variation"]
        self.assertEqual(uv_schema["required"], ["factors_file"])
        self.assertIn("unwanted_variation", schema["properties"]["steps"]["properties"])
        for key in (
            "factors_file",
            "sample_column",
            "factor_columns",
            "weight_column",
            "log2_pre_transform",
            "pseudo_count",
            "association_metric",
            "gene_weighting",
            "sample_weighting",
            "rounds",
            "weight_decay",
            "max_correction_ratio",
            "revert_if_worse",
            "min_samples",
            "min_abs_association",
            "association_saturation",
            "confounding_threshold",
            "corrected_de",
        ):
            self.assertIn(key, uv_schema["properties"], key)
        r_script = (ROOT / "workflow" / "scripts" / "unwanted_variation.R").read_text(
            encoding="utf-8"
        )
        step_script = (ROOT / "workflow" / "scripts" / "step_unwanted_variation.R").read_text(
            encoding="utf-8"
        )
        self.assertIn("uv_html_escape <- function", r_script)
        for esc in ("&amp;", "&lt;", "&gt;", "&quot;", "&#39;"):
            self.assertIn(esc, r_script)
        for func in (
            "uv_resolve_config",
            "uv_read_factors",
            "uv_resolve_pseudo_count",
            "uv_correct_expression",
            "uv_eval_revert_guard",
            "uv_dimension_tables",
            "uv_fit_corrected_de",
            "uv_sample_associations",
            "uv_methods_table",
            "uv_render_html",
        ):
            self.assertIn(func, r_script)
        self.assertIn("counts_modified = FALSE", step_script)
        self.assertIn("canonical_de_modified = FALSE", step_script)
        self.assertIn('variant = "uvf"', r_script)
        self.assertIn("unwanted_variation.manifest.json", step_script)
        self.assertIn("unwanted_variation_corrected_log_cpm.tsv", step_script)
        for forbidden in ("<script", "src=", "@import", "https://", "cdn."):
            self.assertNotIn(forbidden, r_script)
        cleaned = r_script.replace("http://www.w3.org/2000/svg", "")
        self.assertNotIn("http://", cleaned)

    def test_run_manifest_ingests_uvf_warnings_and_flags(self):
        from run_manifest import collect_warnings_and_fallbacks

        with tempfile.TemporaryDirectory() as td:
            res = Path(td) / "results"
            uv_dir = res / "unwanted_variation"
            uv_dir.mkdir(parents=True)
            manifest = {
                "step": "unwanted_variation",
                "status": "empty",
                "status_detail": "no usable factors",
                "counts_modified": False,
                "canonical_de_modified": True,
                "revert_count": 2,
                "warnings": [
                    {"code": "factor_collinearity", "severity": "warning",
                     "message": "factor collinearity warning"},
                ],
                "corrected_de": {
                    "enabled": True,
                    "status": "unavailable_package",
                    "status_detail": "limma missing",
                },
            }
            (uv_dir / "unwanted_variation.manifest.json").write_text(
                json.dumps(manifest), encoding="utf-8"
            )
            out = collect_warnings_and_fallbacks(
                ROOT, {}, {"steps": {}, "skip_reasons": {}}, {}, res
            )
            codes = {w["code"] for w in out["warnings"]}
            self.assertIn("factor_collinearity", codes)
            self.assertIn("unwanted_variation_canonical_modified", codes)
            self.assertIn("unwanted_variation_status", codes)
            self.assertIn("unwanted_variation_corrected_de_not_applied", codes)
            self.assertIn("unwanted_variation_reverted_genes", codes)

    def test_ci_fixtures_and_docs_wired(self):
        ci_text = (ROOT / ".github" / "workflows" / "ci.yml").read_text(encoding="utf-8")
        self.assertIn("Rscript tests/test_unwanted_variation.R", ci_text)
        self.assertTrue((ROOT / "tests" / "test_unwanted_variation.R").exists())
        self.assertTrue((ROOT / "docs" / "unwanted_variation.md").exists())
        doc = (ROOT / "docs" / "unwanted_variation.md").read_text(encoding="utf-8")
        for needle in (
            "batch_sensitivity",
            "over-correction",
            "confounding",
            "pseudo_count",
            "max_correction_ratio",
            "revert_if_worse",
            "variant: uvf",
            "results/unwanted_variation",
        ):
            self.assertIn(needle, doc, needle)


if __name__ == "__main__":
    unittest.main()
