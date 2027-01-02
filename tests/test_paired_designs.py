"""Python tests for paired / repeated-measures study designs (issue #22).

Covers config schema/validator (`paired:` + per-model `paired`), sample-table
subject-ID validation, analysis-plan/report-params propagation, Excel
converter support and Snakemake/R wiring.  R numerical/design tests live in
tests/test_paired_designs.R.
"""
import base64
import copy
import json
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import yaml

from helpers import ROOT, counts_table_for_samples, make_workbook

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
from analysis_plan import (  # noqa: E402
    build_analysis_plan,
    plan_report_summary,
    validate_analysis_plan,
)
from config_validation import validate_workflow_config  # noqa: E402
from report_params import (  # noqa: E402
    load_report_params,
    validate_model_params,
    write_model_report_params,
)

CONVERTER = ROOT / "bin" / "rtrans-params-to-yaml.py"
SCHEMA = ROOT / "workflow" / "schemas" / "config.schema.yaml"
ORGANISMS = ROOT / "workflow" / "organisms.yaml"


def paired_samples_text():
    return (
        "Sample names\tSubject\tCondition\tGroup\n"
        "S1\tSubj1\tcontrol\tA\n"
        "S2\tSubj1\ttreatment\tA\n"
        "S3\tSubj2\tcontrol\tB\n"
        "S4\tSubj2\ttreatment\tB\n"
    )


def base_paired_config():
    return {
        "species": "human",
        "results_dir": "results",
        "samples": "samples.tsv",
        "counts": {"dir": "counts_data", "suffix": ".txt", "table": None},
        "paired": {
            "subject_column": "Subject",
            "condition_column": "Condition",
            "design": "paired",
            "subject_effect": "fixed",
        },
        "models": [
            {
                "name": "Condition",
                "slug": "condition",
                "formula": "~ Subject + Condition",
                "contrast": {
                    "factor": "Condition",
                    "numerator": "treatment",
                    "denominator": "control",
                },
                "reference_levels": {"Condition": "control"},
            }
        ],
    }


def make_project(tmp: Path, samples_text=None, cfg=None):
    (tmp / "workflow" / "schemas").mkdir(parents=True, exist_ok=True)
    shutil.copy(SCHEMA, tmp / "workflow" / "schemas" / "config.schema.yaml")
    shutil.copy(ORGANISMS, tmp / "workflow" / "organisms.yaml")
    samples_path = tmp / "samples.tsv"
    samples_path.write_text(
        paired_samples_text() if samples_text is None else samples_text,
        encoding="utf-8",
        newline="\n",
    )
    full = copy.deepcopy(base_paired_config() if cfg is None else cfg)
    if isinstance(full.get("counts"), dict) and not full["counts"].get("table"):
        table = counts_table_for_samples(samples_path)
        if table is not None:
            full["counts"]["table"] = str(table).replace("\\", "/")
    return full


class PairedConfigValidationTests(unittest.TestCase):
    def _validate(self, cfg, samples_text=None):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            full = make_project(tmp, samples_text=samples_text, cfg=cfg)
            return validate_workflow_config(full, tmp)

    def test_valid_paired_config_and_effective_design(self):
        report = self._validate(base_paired_config())
        self.assertTrue(report["valid"])
        self.assertEqual(report["effective_design"]["paired"]["subject_column"], "Subject")
        checks = {c["name"]: c["status"] for c in report["checks"]}
        self.assertEqual(checks["paired_config"], "passed")

    def test_valid_derived_paired_formula_and_opt_out(self):
        cfg = base_paired_config()
        cfg["models"] = [
            {"name": "Condition", "slug": "derived_paired", "paired": True},
        ]
        self._validate(cfg)

        cfg = base_paired_config()
        cfg["models"] = [
            {
                "name": "Condition",
                "slug": "unpaired_opt_out",
                "formula": "~ Condition",
                "paired": False,
            }
        ]
        self._validate(cfg)

    def test_paired_design_accepts_auto_and_repeated_measures(self):
        for design in ("auto", "paired", "repeated_measures"):
            cfg = base_paired_config()
            cfg["paired"]["design"] = design
            self._validate(cfg)

    def test_paired_config_absent_is_backward_compatible(self):
        cfg = base_paired_config()
        cfg.pop("paired")
        cfg["models"] = [{"name": "Condition", "slug": "condition"}]
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            (tmp / "workflow" / "schemas").mkdir(parents=True, exist_ok=True)
            shutil.copy(SCHEMA, tmp / "workflow" / "schemas" / "config.schema.yaml")
            shutil.copy(ORGANISMS, tmp / "workflow" / "organisms.yaml")
            samples_path = tmp / "samples.tsv"
            samples_path.write_text(
                "Sample names\tCondition\nS1\tcontrol\nS2\ttreatment\n",
                encoding="utf-8", newline="\n",
            )
            full = copy.deepcopy(cfg)
            table = counts_table_for_samples(samples_path)
            if table is not None:
                full["counts"]["table"] = str(table).replace("\\", "/")
            # No subject column needed when paired is not configured.
            validate_workflow_config(full, tmp)

    def test_invalid_paired_config_rejected(self):
        invalid_cases = [
            ("not_mapping", "Subject", "paired"),
            ("unknown_key", {"subject_column": "Subject", "foo": "bar"}, "foo"),
            ("missing_subject_column", {"condition_column": "Condition"}, "paired.subject_column"),
            ("empty_subject_column", {"subject_column": " "}, "paired.subject_column"),
            ("bad_condition_type", {"subject_column": "Subject", "condition_column": 5},
             "paired.condition_column"),
            ("bad_design", {"subject_column": "Subject", "design": "crossover"},
             "paired.design"),
            ("unsupported_effect", {"subject_column": "Subject", "subject_effect": "random"},
             "paired.subject_effect"),
        ]
        for label, value, needle in invalid_cases:
            with self.subTest(case=label):
                cfg = base_paired_config()
                cfg["paired"] = value
                with self.assertRaises(ValueError) as ctx:
                    self._validate(cfg)
                self.assertIn(needle, str(ctx.exception))

    def test_missing_or_invalid_subject_ids_rejected(self):
        cfg = base_paired_config()
        with self.assertRaises(ValueError) as ctx:
            self._validate(
                cfg,
                samples_text=(
                    "Sample names\tSubject\tCondition\tGroup\n"
                    "S1\tSubj1\tcontrol\tA\n"
                    "S2\t\tcontrol\tA\n"
                    "S3\tNA\ttreatment\tB\n"
                    "S4\tSubj2\ttreatment\tB\n"
                ),
            )
        msg = str(ctx.exception)
        self.assertIn("paired.subject_column", msg)
        self.assertIn("S2", msg)
        self.assertIn("S3", msg)

    def test_missing_paired_columns_rejected(self):
        cfg = base_paired_config()
        with self.assertRaises(ValueError) as ctx:
            self._validate(
                cfg,
                samples_text=(
                    "Sample names\tCondition\n"
                    "S1\tcontrol\nS2\ttreatment\n"
                ),
            )
        self.assertIn("paired.subject_column", str(ctx.exception))

        cfg = base_paired_config()
        cfg["paired"]["condition_column"] = "Visit"
        with self.assertRaises(ValueError) as ctx:
            self._validate(cfg)
        self.assertIn("paired.condition_column", str(ctx.exception))

    def test_model_paired_flag_validation(self):
        cfg = base_paired_config()
        cfg["models"][0]["paired"] = "yes"
        with self.assertRaises(ValueError) as ctx:
            self._validate(cfg)
        self.assertIn("paired", str(ctx.exception))

        cfg = base_paired_config()
        cfg["models"][0]["formula"] = "~ Condition"
        cfg["models"][0]["paired"] = True
        with self.assertRaises(ValueError) as ctx:
            self._validate(cfg)
        self.assertIn("subject_column", str(ctx.exception))

        cfg = base_paired_config()
        cfg["models"][0]["formula"] = "~ Condition"
        cfg["models"][0]["paired"] = False
        cfg["models"][0]["contrast"]["factor"] = "Condition"
        self._validate(cfg)

        cfg = base_paired_config()
        cfg["models"][0]["paired"] = True
        cfg["models"][0]["formula"] = "~ Condition"
        cfg["models"][0]["contrast"]["factor"] = "Subject"
        with self.assertRaises(ValueError) as ctx:
            self._validate(cfg)
        self.assertIn("contrast factor", str(ctx.exception))

    def test_paired_true_requires_paired_config(self):
        cfg = base_paired_config()
        cfg.pop("paired")
        cfg["models"][0]["paired"] = True
        with self.assertRaises(ValueError) as ctx:
            self._validate(cfg)
        self.assertIn("paired.subject_column", str(ctx.exception))

    def test_contrast_factor_cannot_be_subject_column(self):
        cfg = base_paired_config()
        cfg["models"][0]["contrast"] = {
            "factor": "Subject", "numerator": "Subj2", "denominator": "Subj1"
        }
        with self.assertRaises(ValueError) as ctx:
            self._validate(cfg)
        self.assertIn("contrast factor cannot be the paired subject_column", str(ctx.exception))


class PairedAnalysisPlanTests(unittest.TestCase):
    def _cfg(self):
        cfg = base_paired_config()
        cfg["models"] = [
            {
                "name": "Condition",
                "slug": "condition",
                "formula": "~ Subject + Condition",
                "contrast": {
                    "factor": "Condition",
                    "numerator": "treatment",
                    "denominator": "control",
                },
                "paired": True,
            }
        ]
        return cfg

    def test_plan_and_report_summary_carry_paired_design(self):
        plan = build_analysis_plan(self._cfg(), ROOT)
        validate_analysis_plan(plan)
        self.assertEqual(plan["inputs"]["paired"]["subject_column"], "Subject")
        self.assertEqual(plan["inputs"]["paired"]["condition_column"], "Condition")
        self.assertTrue(plan["models"][0]["paired"])

        summary = plan_report_summary(plan, slug="condition")
        self.assertEqual(summary["paired"]["subject_column"], "Subject")
        self.assertEqual(summary["paired"]["design"], "paired")
        self.assertEqual(summary["paired"]["subject_effect"], "fixed")

        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            mpath = tmp / "model_report_params.json"
            write_model_report_params(
                mpath,
                root=str(ROOT),
                results_dir="results",
                slug="condition",
                model="Condition",
                organism="Homo sapiens (hsa)",
                manifests={"modern": "results/models/condition/modern/modern_de.manifest.json"},
                analysis_plan=summary,
            )
            payload = load_report_params(mpath, kind="model")
            self.assertEqual(payload["analysis_plan"]["paired"]["subject_column"], "Subject")

            bad = copy.deepcopy(payload)
            bad["analysis_plan"]["paired"] = {"design": "paired"}
            with self.assertRaises(ValueError) as ctx:
                validate_model_params(bad)
            self.assertIn("subject_column", str(ctx.exception))

            bad2 = copy.deepcopy(payload)
            bad2["analysis_plan"]["paired"] = {"subject_column": "Subject", "design": 5}
            with self.assertRaises(ValueError):
                validate_model_params(bad2)

    def test_plan_without_paired_config_has_empty_paired_inputs(self):
        plan = build_analysis_plan(
            {
                "species": "human",
                "organism": "human",
                "results_dir": "results",
                "models": [{"name": "Condition", "slug": "condition"}],
            },
            ROOT,
        )
        self.assertEqual(plan["inputs"]["paired"], {})
        self.assertNotIn("paired", plan_report_summary(plan))


class PairedConverterTests(unittest.TestCase):
    def _workbook(self, tmp, basic_extra=None, design_rows=None):
        basic = [("Species", "human"), ("Models to Test", "Condition")]
        if basic_extra:
            basic.extend(basic_extra)
        rows = [
            ["S1", "Subj1", "control"],
            ["S2", "Subj1", "treatment"],
            ["S3", "Subj2", "control"],
            ["S4", "Subj2", "treatment"],
        ]
        if design_rows is None:
            design_rows = [
                ["# paired model design"],
                ["model", "formula", "contrast_factor", "contrast_numerator",
                 "contrast_denominator", "reference_levels", "paired"],
                ["Condition", "~ Subject + Condition", "Condition", "treatment",
                 "control", "Condition=control", "true"],
            ]
        return make_workbook(
            tmp / "params.xlsx",
            ["Sample names", "Subject", "Condition"],
            rows,
            basic_pairs=basic,
            design_rows=design_rows,
        )

    def _run(self, xlsx, out):
        return subprocess.run(
            [sys.executable, str(CONVERTER), str(xlsx), "--out-dir", str(out)],
            cwd=ROOT, capture_output=True, text=True,
        )

    def test_converter_writes_paired_config_and_model_flag(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            xlsx = self._workbook(
                tmp,
                basic_extra=[
                    ("paired subject column", "Subject"),
                    ("paired condition column", "Condition"),
                    ("paired design", "paired"),
                    ("paired subject effect", "fixed"),
                ],
            )
            out = tmp / "config"
            res = self._run(xlsx, out)
            self.assertEqual(res.returncode, 0, res.stderr)
            cfg = yaml.safe_load((out / "config.yaml").read_text(encoding="utf-8"))
            self.assertEqual(
                cfg["paired"],
                {
                    "subject_column": "Subject",
                    "condition_column": "Condition",
                    "design": "paired",
                    "subject_effect": "fixed",
                },
            )
            self.assertTrue(cfg["models"][0]["paired"])
            cfg_for_validation = copy.deepcopy(cfg)
            table = counts_table_for_samples(out / "samples.tsv")
            if table is not None:
                cfg_for_validation["counts"]["table"] = str(table).replace("\\", "/")
            validate_workflow_config(cfg_for_validation, ROOT)

    def test_converter_paired_errors(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            xlsx = self._workbook(
                tmp,
                basic_extra=[("paired subject column", "NoSuchColumn")],
            )
            res = self._run(xlsx, tmp / "config")
            self.assertNotEqual(res.returncode, 0)
            self.assertIn("paired subject column", res.stderr)

            (tmp / "b").mkdir(parents=True, exist_ok=True)
            xlsx2 = self._workbook(
                tmp / "b",
                basic_extra=[
                    ("paired subject column", "Subject"),
                    ("paired design", "crossover"),
                ],
            )
            res2 = self._run(xlsx2, tmp / "config2")
            self.assertNotEqual(res2.returncode, 0)
            self.assertIn("paired design", res2.stderr)

            (tmp / "c").mkdir(parents=True, exist_ok=True)
            xlsx3 = self._workbook(
                tmp / "c",
                design_rows=[
                    ["model", "formula", "paired"],
                    ["Condition", "~ Subject + Condition", "maybe"],
                ],
            )
            res3 = self._run(xlsx3, tmp / "config3")
            self.assertNotEqual(res3.returncode, 0)
            self.assertIn("paired", res3.stderr)


class PairedWiringTests(unittest.TestCase):
    def test_snakemake_and_r_wiring(self):
        common = (ROOT / "workflow" / "rules" / "common.smk").read_text(encoding="utf-8")
        qc_smk = (ROOT / "workflow" / "rules" / "qc.smk").read_text(encoding="utf-8")
        modern_smk = (ROOT / "workflow" / "rules" / "modern_de.smk").read_text(encoding="utf-8")
        self.assertIn("def paired_config_b64():", common)
        self.assertIn('"paired"', common[common.index("def model_spec_b64("):common.index("def norm_smk_path(")])
        self.assertIn("--paired-b64", qc_smk)
        self.assertIn("--paired-b64", modern_smk)
        self.assertIn("paired_b64 = paired_config_b64()", qc_smk)
        self.assertIn("paired_b64 = paired_config_b64()", modern_smk)

        qc_r = (ROOT / "workflow" / "scripts" / "step_qc.R").read_text(encoding="utf-8")
        design_r = (ROOT / "workflow" / "scripts" / "modern_de_design_impl.R").read_text(encoding="utf-8")
        shared_r = (ROOT / "workflow" / "scripts" / "modern_de_shared.R").read_text(encoding="utf-8")
        common_r = (ROOT / "workflow" / "scripts" / "common.R").read_text(encoding="utf-8")
        for needle in ("paired_design.tsv", "paired_subjects.tsv",
                       "paired_confounding.tsv", "paired_missing_pair",
                       "paired_duplicate_observation",
                       "paired_subject_condition_confounded",
                       "design_effect_estimable", "paired_config_normalize",
                       "design_large_paired_fixed_effects", "paired_design_scaling"):
            self.assertIn(needle, qc_r, needle)
        self.assertIn("paired-b64", shared_r)
        for needle in ("paired_info", "subject_fixed_effect",
                       "design_effect_estimable", "design_resolve_paired",
                       "paired_subject_omitted", "subject_column",
                       "paired_design_scaling", "large_fixed_effect_design"):
            self.assertIn(needle, design_r, needle)
        for needle in ("paired_config_normalize", "paired_diagnose_values",
                       "paired_effect_estimable", "design_effect_estimable",
                       "repeated_measures"):
            self.assertIn(needle, common_r, needle)
        design_spec_r = (ROOT / "workflow" / "scripts" / "design_spec.R").read_text(
            encoding="utf-8"
        )
        for needle in ("paired_design_scaling", "PAIRED_FIXED_EFFECT_WARN_SUBJECTS",
                       "PAIRED_FIXED_EFFECT_WARN_COLUMNS",
                       "large_design", "design_effect_estimable"):
            self.assertIn(needle, design_spec_r, needle)
        self.assertTrue(
            (ROOT / "benchmarks" / "paired_design_scaling.R").exists()
        )
        for rel in (
            "docs/validation/paired_design_scaling.md",
            "docs/validation/paired_design_scaling.json",
            "docs/validation/paired_design_scaling.tsv",
            "docs/validation/paired_random_effects_assessment.md",
        ):
            self.assertTrue((ROOT / rel).exists(), rel)

    def test_common_helper_returns_base64_json(self):
        text = (ROOT / "workflow" / "rules" / "common.smk").read_text(encoding="utf-8")
        start = text.index("def paired_config_b64():")
        end = text.index("def de_comparison_config_b64():")
        ns = {
            "base64": base64, "json": json,
            "config": {"paired": {"subject_column": "Subject", "design": "paired"}},
        }
        exec(text[start:end], ns)  # noqa: S102
        decoded = json.loads(base64.b64decode(ns["paired_config_b64"]()).decode("utf-8"))
        self.assertEqual(decoded["subject_column"], "Subject")
        ns["config"] = {}
        decoded_empty = json.loads(base64.b64decode(ns["paired_config_b64"]()).decode("utf-8"))
        self.assertEqual(decoded_empty, {})


if __name__ == "__main__":
    unittest.main()
