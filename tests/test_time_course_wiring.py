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
from time_course_metadata import (  # noqa: E402
    normalize_time_unit,
    parse_samples_tsv,
    resolve_time_course_config,
    validate_time_course_rows,
)

CONVERTER = ROOT / "bin" / "rtrans-params-to-yaml.py"
CHECK_RESULTS = ROOT / "bin" / "check_results.py"
FIXTURES = ROOT / "tests" / "fixtures" / "time_course"
REF_SAMPLES = FIXTURES / "reference_samples.tsv"
REF_COUNTS = FIXTURES / "reference_counts.tsv"
IRREGULAR_SAMPLES = FIXTURES / "irregular_samples.tsv"
SPARSE_SAMPLES = FIXTURES / "sparse_samples.tsv"
SPARSE_COUNTS = FIXTURES / "sparse_counts.tsv"
VAL_SAMPLES = FIXTURES / "validation_samples.tsv"


def time_course_base(**overrides):
    cfg = {
        "time_column": "time_days",
        "time_unit": "days",
        "subject_column": "subject_id",
        "group_column": "group",
        "timepoint_order": [0, 6, 12],
        "min_samples": 4,
        "min_samples_per_timepoint": 2,
        "min_replicates": 2,
        "min_timepoints": 2,
        "top_genes": 5,
    }
    cfg.update(overrides)
    return cfg


def minimal_cfg(samples=REF_SAMPLES, models=None, time_course=None, steps=None,
                paired=None, **extra):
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
        "models": models if models is not None else [{"name": "age", "slug": "age"}],
    }
    if time_course is not None:
        cfg["time_course"] = copy.deepcopy(time_course)
    if steps is not None:
        cfg["steps"] = copy.deepcopy(steps)
    if paired is not None:
        cfg["paired"] = copy.deepcopy(paired)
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


class TimeCourseMetadataTests(unittest.TestCase):
    def test_normalize_time_units_explicit(self):
        self.assertEqual(normalize_time_unit("hour"), "hours")
        self.assertEqual(normalize_time_unit("Days"), "days")
        self.assertEqual(normalize_time_unit("wks"), "weeks")
        self.assertEqual(normalize_time_unit("mo"), "months")
        self.assertEqual(normalize_time_unit("years"), "years")
        self.assertIsNone(normalize_time_unit("fortnights"))
        self.assertIsNone(normalize_time_unit(None))

    def test_resolve_config_defaults_and_paired_coordination(self):
        cfg, errs = resolve_time_course_config(
            {"time_column": "time_days", "time_unit": "days"},
            paired={"subject_column": "subject_id"},
        )
        self.assertEqual(errs, [])
        self.assertEqual(cfg["subject_column"], "subject_id")
        self.assertEqual(cfg["subject_column_source"], "paired.subject_column")
        self.assertEqual(cfg["subject_effect"], "fixed")
        self.assertEqual(cfg["trend_model"], "linear")
        self.assertEqual(cfg["padj_method"], "BH")
        self.assertEqual(cfg["padj_scope"], "per_hypothesis")
        self.assertEqual(cfg["hypotheses"], [
            "time_effect", "group_by_time",
            "within_subject_time_effect", "timepoint_contrasts",
        ])
        self.assertEqual(cfg["min_samples"], 4)

        # Explicit same column wins and records its source.
        cfg2, errs2 = resolve_time_course_config(
            {"time_column": "time_days", "time_unit": "days",
             "subject_column": "subject_id"},
            paired={"subject_column": "subject_id"},
        )
        self.assertEqual(errs2, [])
        self.assertEqual(cfg2["subject_column_source"], "time_course.subject_column")

        # Conflicting explicit vs paired subject columns are rejected.
        _, errs3 = resolve_time_course_config(
            {"time_column": "time_days", "time_unit": "days",
             "subject_column": "other_subject"},
            paired={"subject_column": "subject_id"},
        )
        self.assertTrue(any("conflicts with `paired.subject_column`" in e for e in errs3))

        # Explicit null opts out of paired coordination.
        cfg4, errs4 = resolve_time_course_config(
            {"time_column": "time_days", "time_unit": "days", "subject_column": None},
            paired={"subject_column": "subject_id"},
        )
        self.assertEqual(errs4, [])
        self.assertIsNone(cfg4["subject_column"])
        self.assertIsNone(cfg4["subject_column_source"])
        self.assertEqual(cfg4["paired_subject_column"], "subject_id")

        # Explicit global multiplicity scope is accepted and retained.
        cfg5, errs5 = resolve_time_course_config(time_course_base(padj_scope="global"))
        self.assertEqual(errs5, [])
        self.assertEqual(cfg5["padj_scope"], "global")

    def test_reference_fixture_clean_and_repeated_subjects(self):
        header, rows = parse_samples_tsv(REF_SAMPLES)
        cfg, errs = resolve_time_course_config(time_course_base())
        self.assertEqual(errs, [])
        res = validate_time_course_rows(header, rows, cfg)
        s = res["summary"]
        self.assertEqual(s["n_rows"], 12)
        self.assertEqual(s["n_base_valid"], 12)
        self.assertEqual(s["n_model_valid"], 12)
        self.assertEqual(s["n_issues"], 0)
        self.assertEqual(s["issues_by_code"], {})
        self.assertEqual(s["observed_timepoints"], [0.0, 6.0, 12.0])
        self.assertEqual(s["n_observed_timepoints"], 3)
        self.assertEqual(s["n_subjects"], 4)
        self.assertEqual(s["n_repeated_subjects"], 4)
        self.assertTrue(s["repeated_measures"])
        self.assertEqual(s["n_groups"], 2)
        self.assertEqual(s["groups"], ["A", "B"])
        self.assertEqual(s["time_range"], 12.0)

    def test_sparse_and_missing_timepoint_flags(self):
        header, rows = parse_samples_tsv(SPARSE_SAMPLES)
        cfg, errs = resolve_time_course_config(time_course_base(
            timepoint_order=[0, 6, 12, 24],
            min_samples_per_timepoint=4,
            min_replicates=2,
        ))
        self.assertEqual(errs, [])
        res = validate_time_course_rows(header, rows, cfg)
        s = res["summary"]
        self.assertEqual(s["n_rows"], 9)
        self.assertEqual(s["n_base_valid"], 9)
        self.assertEqual(s["n_issues"], 5)
        self.assertEqual(s["issues_by_code"], {
            "missing_timepoint": 1,
            "sparse_timepoint": 2,
            "sparse_timepoint_group": 1,
            "missing_timepoint_group": 1,
        })
        self.assertEqual(s["missing_timepoints"], [24.0])
        self.assertEqual(s["sparse_timepoints"], [6.0, 12.0])
        tps = {tp["timepoint"]: tp for tp in res["timepoints"]}
        self.assertFalse(tps["0"]["missing"])
        self.assertFalse(tps["0"]["sparse"])
        self.assertTrue(tps["6"]["sparse"])
        self.assertEqual(tps["6"]["n_samples"], 3)
        self.assertEqual(tps["6"]["group_cells_sparse"], 1)
        self.assertTrue(tps["12"]["sparse"])
        self.assertEqual(tps["12"]["group_cells_missing"], 1)
        self.assertTrue(tps["24"]["missing"])
        self.assertEqual(tps["24"]["n_samples"], 0)

    def test_conflicting_records_excluded_explicitly(self):
        header, rows = parse_samples_tsv(VAL_SAMPLES)
        raw = time_course_base(covariates=["age", "batch"],
                               reference_levels={"batch": "B1"})
        cfg, errs = resolve_time_course_config(raw)
        self.assertEqual(errs, [])
        res = validate_time_course_rows(header, rows, cfg)
        s = res["summary"]
        self.assertEqual(s["n_rows"], 17)
        self.assertEqual(s["n_base_valid"], 8)
        self.assertEqual(s["n_model_valid"], 6)
        self.assertEqual(s["n_error_issues"], 13)
        for code, count in {
            "missing_sample_name": 1, "non_numeric_time": 1,
            "missing_subject": 1, "missing_group": 1,
            "missing_covariate": 1, "non_numeric_covariate": 1,
            "timepoint_not_in_order": 1,
            "duplicate_subject_timepoint": 4, "duplicate_sample": 2,
        }.items():
            self.assertEqual(s["issues_by_code"][code], count, code)
        by_sample = {}
        for r in res["records"]:
            if r["sample"]:
                by_sample.setdefault(r["sample"], []).append(r)
        self.assertFalse(by_sample["V08"][0]["included_base"])
        self.assertIn("non_numeric_time", by_sample["V08"][0]["exclusion_codes"])
        self.assertFalse(by_sample["V13"][0]["included_base"])
        self.assertIn("timepoint_not_in_order", by_sample["V13"][0]["exclusion_codes"])
        # Missing covariate excludes only model use, not base validity.
        self.assertTrue(by_sample["V11"][0]["included_base"])
        self.assertFalse(by_sample["V11"][0]["included_model"])
        self.assertTrue(by_sample["V12"][0]["included_base"])
        self.assertFalse(by_sample["V12"][0]["included_model"])
        # Duplicate subject x timepoint rows are both excluded.
        self.assertFalse(by_sample["V14"][0]["included_base"])
        self.assertFalse(by_sample["V15"][0]["included_base"])
        self.assertTrue(all(
            not r["included_base"] for r in by_sample["V17"]
        ))

    def test_irregular_schedule_order_is_not_assumed(self):
        header, rows = parse_samples_tsv(IRREGULAR_SAMPLES)
        # No explicit order: observed 0, 2, 11 are accepted as finite numeric values.
        cfg, errs = resolve_time_course_config(time_course_base(timepoint_order=None))
        self.assertEqual(errs, [])
        res = validate_time_course_rows(header, rows, cfg)
        self.assertEqual(res["summary"]["n_issues"], 0)
        self.assertEqual(res["summary"]["observed_timepoints"], [0.0, 2.0, 11.0])
        self.assertEqual(res["summary"]["n_model_valid"], 12)
        # Explicit regular order [0,6,12] rejects out-of-order/irregular values.
        cfg_reg, _ = resolve_time_course_config(time_course_base())
        res_reg = validate_time_course_rows(header, rows, cfg_reg)
        self.assertEqual(res_reg["summary"]["issues_by_code"]["timepoint_not_in_order"], 8)
        self.assertEqual(res_reg["summary"]["n_base_valid"], 4)


class TimeCourseConfigValidationTests(unittest.TestCase):
    def test_configured_reference_config_is_valid(self):
        cfg = minimal_cfg(time_course=time_course_base())
        report = validate_workflow_config(cfg, ROOT)
        checks = {c["name"]: c["status"] for c in report["checks"]}
        self.assertEqual(checks["time_course_config"], "passed")
        self.assertEqual(checks["time_course_metadata"], "passed")
        self.assertEqual(report["warnings"], [])
        self.assertIn("time_course", report["effective_design"])

    def test_repo_config_without_time_course_remains_valid(self):
        base = yaml.safe_load((ROOT / "config" / "config.yaml").read_text(encoding="utf-8"))
        report = validate_workflow_config(copy.deepcopy(base), ROOT)
        checks = {c["name"]: c["status"] for c in report["checks"]}
        self.assertEqual(checks["time_course_config"], "passed")
        self.assertEqual(report["warnings"], [])

    def test_structural_errors(self):
        cases = [
            ("missing_time_course_with_flag",
             minimal_cfg(steps={"time_course": True}),
             "no `time_course:` configuration block"),
            ("missing_time_column",
             minimal_cfg(time_course={k: v for k, v in time_course_base().items()
                                      if k != "time_column"}),
             "time_column"),
            ("missing_time_unit",
             minimal_cfg(time_course={k: v for k, v in time_course_base().items()
                                      if k != "time_unit"}),
             "time_unit"),
            ("invalid_unit",
             minimal_cfg(time_course=time_course_base(time_unit="fortnights")),
             "time_course.time_unit"),
            ("unknown_key",
             minimal_cfg(time_course=time_course_base(unknown_key=1)),
             "unknown"),
            ("column_missing",
             minimal_cfg(time_course=time_course_base(time_column="not_a_column")),
             "not found in the samples table"),
            ("order_not_increasing",
             minimal_cfg(time_course=time_course_base(timepoint_order=[0, 12, 6])),
             "strictly increasing"),
            ("order_duplicate",
             minimal_cfg(time_course=time_course_base(timepoint_order=[0, 6, 6])),
             "non-unique"),
            ("order_non_numeric",
             minimal_cfg(time_course=time_course_base(timepoint_order=[0, "six"])),
             "timepoint_order"),
            ("role_collision",
             minimal_cfg(time_course=time_course_base(group_column="time_days")),
             "duplicates"),
            ("covariate_role",
             minimal_cfg(time_course=time_course_base(covariates=["time_days"])),
             "must not include design role column"),
            ("covariate_non_numeric",
             minimal_cfg(time_course=time_course_base(covariates=["batch"])),
             "non-numeric values"),
            ("reference_absent",
             minimal_cfg(time_course=time_course_base(covariates=["batch"],
                                                      reference_levels={"batch": "NOPE"})),
             "not present"),
            ("reference_unknown_column",
             minimal_cfg(time_course=time_course_base(covariates=["age"],
                                                      reference_levels={"batch": "B1"})),
             "not listed in"),
            ("padj_threshold_zero",
             minimal_cfg(time_course=time_course_base(padj_threshold=0)),
             "time_course.padj_threshold"),
            ("lfc_threshold_negative",
             minimal_cfg(time_course=time_course_base(lfc_threshold=-1)),
             "time_course.lfc_threshold"),
            ("ci_level_high",
             minimal_cfg(time_course=time_course_base(ci_level=1.5)),
             "time_course.ci_level"),
            ("min_samples_low",
             minimal_cfg(time_course=time_course_base(min_samples=1)),
             "time_course.min_samples"),
            ("min_timepoints_low",
             minimal_cfg(time_course=time_course_base(min_timepoints=1)),
             "time_course.min_timepoints"),
            ("min_spt_low",
             minimal_cfg(time_course=time_course_base(min_samples_per_timepoint=0)),
             "time_course.min_samples_per_timepoint"),
            ("min_replicates_low",
             minimal_cfg(time_course=time_course_base(min_replicates=0)),
             "time_course.min_replicates"),
            ("top_genes_low",
             minimal_cfg(time_course=time_course_base(top_genes=0)),
             "time_course.top_genes"),
            ("spline_df_low",
             minimal_cfg(time_course=time_course_base(spline_df=1)),
             "time_course.spline_df"),
            ("trend_model_bad",
             minimal_cfg(time_course=time_course_base(trend_model="quadratic")),
             "time_course.trend_model"),
            ("subject_effect_bad",
             minimal_cfg(time_course=time_course_base(subject_effect="random")),
             "time_course.subject_effect"),
            ("padj_method_bad",
             minimal_cfg(time_course=time_course_base(padj_method="bonferroni")),
             "time_course.padj_method"),
            ("padj_scope_bad",
             minimal_cfg(time_course=time_course_base(padj_scope="family")),
             "time_course.padj_scope"),
            ("hypotheses_invalid",
             minimal_cfg(time_course=time_course_base(hypotheses=["time_effect", "nope"])),
             "hypotheses"),
            ("group_hypothesis_without_group",
             minimal_cfg(time_course={k: v for k, v in time_course_base(
                 hypotheses=["group_by_time"]).items() if k != "group_column"}),
             "group_by_time"),
            ("within_subject_without_subject",
             minimal_cfg(time_course={k: v for k, v in time_course_base(
                 hypotheses=["within_subject_time_effect"]).items()
                 if k != "subject_column"}),
             "subject column"),
            ("subject_conflict_paired",
             minimal_cfg(time_course=time_course_base(subject_column="subject_id"),
                         paired={"subject_column": "other_subject"}),
             "conflicts with `paired.subject_column`"),
            ("step_flag_not_bool",
             minimal_cfg(time_course=time_course_base(), steps={"time_course": "yes"}),
             "steps.time_course"),
        ]
        for label, cfg, needle in cases:
            with self.subTest(case=label):
                with self.assertRaises(ValueError) as ctx:
                    validate_workflow_config(cfg, ROOT)
                self.assertIn(needle, str(ctx.exception))

        # Valid categorical covariate with explicit reference level.
        cfg = minimal_cfg(time_course=time_course_base(
            covariates=["batch"], reference_levels={"batch": "B1"}))
        report = validate_workflow_config(cfg, ROOT)
        checks = {c["name"]: c["status"] for c in report["checks"]}
        self.assertEqual(checks["time_course_config"], "passed")

    def test_fatal_data_thresholds_and_spline_timepoints(self):
        cases = [
            ("too_few_samples",
             minimal_cfg(time_course=time_course_base(min_samples=20)),
             "too few valid samples"),
            ("too_few_timepoints",
             minimal_cfg(time_course=time_course_base(min_timepoints=4)),
             "too few valid timepoints"),
            ("spline_insufficient",
             minimal_cfg(time_course=time_course_base(
                 trend_model="spline", spline_df=3)),
             "too few distinct valid timepoints"),
        ]
        for label, cfg, needle in cases:
            with self.subTest(case=label):
                with self.assertRaises(ValueError) as ctx:
                    validate_workflow_config(cfg, ROOT)
                self.assertIn(needle, str(ctx.exception))
        # spline with df=2 on 3 distinct timepoints is structurally valid.
        cfg_ok = minimal_cfg(time_course=time_course_base(
            trend_model="spline", spline_df=2))
        report = validate_workflow_config(cfg_ok, ROOT)
        checks = {c["name"]: c["status"] for c in report["checks"]}
        self.assertEqual(checks["time_course_config"], "passed")

    def test_schedule_warnings_and_record_exclusions_are_explicit(self):
        # Sparse/missing timepoints produce explicit warnings, not hard errors.
        cfg_sparse = minimal_cfg(
            samples=SPARSE_SAMPLES,
            time_course=time_course_base(
                timepoint_order=[0, 6, 12, 24],
                min_samples_per_timepoint=4, min_replicates=2,
                min_samples=4,
            ),
        )
        report = validate_workflow_config(cfg_sparse, ROOT)
        checks = {c["name"]: c["status"] for c in report["checks"]}
        self.assertEqual(checks["time_course_config"], "passed")
        self.assertEqual(checks["time_course_metadata"], "warning")
        codes = [w["code"] for w in report["warnings"]]
        for expected in (
            "time_course_missing_timepoint", "time_course_sparse_timepoint",
            "time_course_sparse_timepoint_group",
            "time_course_missing_timepoint_group",
        ):
            self.assertIn(expected, codes)

        # Record-level problems are explicit warnings, excluding records.
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            lines = VAL_SAMPLES.read_text(encoding="utf-8").splitlines()
            fixed = []
            for ln in lines:
                # rename one duplicated V17 row to avoid generic duplicate-sample
                # rejection so record-level warnings are exercised
                if ln.startswith("V17\t") and any(x.startswith("V17\t") for x in fixed):
                    ln = "V18" + ln[3:]
                fixed.append(ln)
            samples_path = tmp / "samples.tsv"
            samples_path.write_text("\n".join(fixed) + "\n", encoding="utf-8", newline="\n")
            cfg = minimal_cfg(
                samples=samples_path,
                time_course=time_course_base(min_samples=4),
            )
            report = validate_workflow_config(cfg, ROOT)
            checks = {c["name"]: c["status"] for c in report["checks"]}
            self.assertEqual(checks["time_course_metadata"], "warning")
            codes = {w["code"] for w in report["warnings"]}
            for expected in (
                "time_course_missing_sample_name", "time_course_non_numeric_time",
                "time_course_missing_subject", "time_course_missing_group",
                "time_course_timepoint_not_in_order",
                "time_course_duplicate_subject_timepoint",
                "time_course_missing_timepoint_group",
            ):
                self.assertIn(expected, codes)

            # Too few valid model samples after record exclusions is an error.
            cfg_few = minimal_cfg(
                samples=samples_path,
                time_course=time_course_base(min_samples=9),
            )
            with self.assertRaises(ValueError) as ctx:
                validate_workflow_config(cfg_few, ROOT)
            self.assertIn("too few valid samples", str(ctx.exception))

    def test_time_column_used_as_ordinary_model_predictor_warns(self):
        cfg = minimal_cfg(
            models=[{"name": "time_days", "slug": "time_days"}],
            time_course=time_course_base(),
        )
        report = validate_workflow_config(cfg, ROOT)
        codes = {w["code"] for w in report["warnings"]}
        self.assertIn("time_course_column_used_as_model_predictor", codes)
        base = yaml.safe_load((ROOT / "config" / "config.yaml").read_text(encoding="utf-8"))
        self.assertEqual(validate_workflow_config(copy.deepcopy(base), ROOT)["warnings"], [])


class TimeCourseAnalysisPlanTests(unittest.TestCase):
    def test_plan_default_not_configured(self):
        plan = build_analysis_plan(base_plan_cfg(), ROOT)
        self.assertFalse(plan["steps"]["time_course"]["enabled"])
        self.assertEqual(plan["skip_reasons"]["time_course"]["code"], "not_configured")
        self.assertNotIn("time_course", plan["enabled_steps"])
        self.assertNotIn(
            "time_course/time_course.manifest.json",
            [x["path"] for x in plan["expected_outputs"]["top_manifests"]],
        )
        summary = plan_report_summary(plan)
        self.assertTrue(any(x["step"] == "time_course" and x["code"] == "not_configured"
                            for x in summary["skipped_steps"]))

    def test_plan_enabled_outputs_dependencies_and_flags(self):
        cfg = base_plan_cfg(
            samples=str(REF_SAMPLES).replace("\\", "/"),
            time_course=time_course_base(),
        )
        plan = build_analysis_plan(cfg, ROOT)
        self.assertTrue(plan["steps"]["time_course"]["enabled"])
        self.assertIn("time_course", plan["enabled_steps"])
        self.assertNotIn("time_course", plan["skip_reasons"])
        self.assertEqual(plan["steps"]["time_course"]["kind"], "analysis")
        self.assertEqual(plan["steps"]["time_course"]["scope"], "global")
        rels = plan["steps"]["time_course"]["results_outputs"]
        for rel in (
            "time_course/time_course.manifest.json",
            "time_course/time_course.html",
            "time_course/time_course_trajectories.html",
            "time_course/time_course_trajectories.tsv",
            "time_course/time_course_genes.tsv",
            "time_course/time_course_timepoints.tsv",
            "time_course/time_course_design.tsv",
            "time_course/time_course_issues.tsv",
            "time_course/time_course_sensitivity.tsv",
            "time_course/time_course_methods.tsv",
        ):
            self.assertIn(rel, rels)
        top = [x["path"] for x in plan["expected_outputs"]["top_manifests"]]
        self.assertIn("time_course/time_course.manifest.json", top)
        self.assertLess(top.index("survival/survival.manifest.json") if
                        "survival/survival.manifest.json" in top else -1,
                        top.index("time_course/time_course.manifest.json"))
        self.assertIn("time_course", plan["dependencies"]["reports"])
        self.assertIn("results/time_course/time_course.manifest.json",
                      plan["steps"]["reports"]["inputs"])
        self.assertIn("time_course", plan["dependencies"]["run_manifest"])
        self.assertEqual(plan["inputs"]["time_course"]["time_column"], "time_days")
        self.assertEqual(plan["inputs"]["time_course"]["time_unit"], "days")

        # Explicit step disable wins over the time_course block.
        plan_off = build_analysis_plan(
            base_plan_cfg(time_course=time_course_base(),
                          steps={"time_course": False}),
            ROOT,
        )
        self.assertFalse(plan_off["steps"]["time_course"]["enabled"])
        self.assertEqual(plan_off["skip_reasons"]["time_course"]["code"],
                         "disabled_by_config")

        # steps.time_course=true without a block is not configured.
        plan_missing = build_analysis_plan(
            base_plan_cfg(steps={"time_course": True}), ROOT
        )
        self.assertFalse(plan_missing["steps"]["time_course"]["enabled"])
        self.assertEqual(plan_missing["skip_reasons"]["time_course"]["code"],
                         "not_configured")
        self.assertIn("requires an explicit `time_course:`",
                      plan_missing["skip_reasons"]["time_course"]["detail"])

        # Organism-independent (non-legacy profile also enables time_course).
        plan_arab = build_analysis_plan(
            base_plan_cfg(organism="arabidopsis", species="arabidopsis",
                          time_course=time_course_base()),
            ROOT,
        )
        self.assertTrue(plan_arab["steps"]["time_course"]["enabled"])
        self.assertIn("time_course", plan_arab["enabled_steps"])

    def test_converter_default_snapshot_has_time_course_not_configured(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            xlsx = make_workbook(
                tmp / "params.xlsx",
                ["Sample names", "Condition"],
                [["s1", "control"], ["s2", "treatment"], ["s3", "control"],
                 ["s4", "treatment"]],
                basic_pairs=[("Species", "human"), ("Models to Test", "Condition")],
            )
            out = tmp / "config"
            r = subprocess.run(
                [sys.executable, str(CONVERTER), str(xlsx), "--out-dir", str(out)],
                cwd=ROOT, capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            cfg = yaml.safe_load((out / "config.yaml").read_text(encoding="utf-8"))
            self.assertNotIn("time_course", cfg)
            plan = json.loads((out / "analysis_plan.json").read_text(encoding="utf-8"))
            self.assertFalse(plan["steps"]["time_course"]["enabled"])
            self.assertEqual(plan["skip_reasons"]["time_course"]["code"],
                             "not_configured")

    def test_repo_plan_snapshot_has_time_course_not_configured(self):
        snapshot = load_repo_plan_fixture()
        self.assertIn("time_course", snapshot["steps"])
        self.assertFalse(snapshot["steps"]["time_course"]["enabled"])
        self.assertEqual(snapshot["skip_reasons"]["time_course"]["code"],
                         "not_configured")
        self.assertNotIn(
            "(time_course)",
            [x["label"] for x in snapshot["expected_outputs"]["top_manifests"]],
        )


class TimeCourseCheckResultsTests(unittest.TestCase):
    def _module(self):
        spec = importlib.util.spec_from_file_location(
            "check_results_time_course", CHECK_RESULTS
        )
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        return mod

    def test_expected_from_config_and_manifest_scan(self):
        mod = self._module()
        cfg = {
            "species": "human",
            "organism": "human",
            "models": [{"name": "M1", "slug": "m1"}],
            "steps": {"modern_de": True, "time_course": True},
            "time_course": time_course_base(),
        }
        _, top, _ = mod.expected_from_config(cfg)
        self.assertIn(("(time_course)", "time_course/time_course.manifest.json"), top)
        cfg_off = copy.deepcopy(cfg)
        cfg_off["steps"]["time_course"] = False
        _, top_off, _ = mod.expected_from_config(cfg_off)
        self.assertNotIn("(time_course)", [lbl for lbl, _ in top_off])
        cfg_nobs = copy.deepcopy(cfg)
        cfg_nobs.pop("time_course")
        _, top_nobs, _ = mod.expected_from_config(cfg_nobs)
        self.assertNotIn("(time_course)", [lbl for lbl, _ in top_nobs])

        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            res = tmp / "results"
            (res / "models").mkdir(parents=True)
            tc_dir = res / "time_course"
            tc_dir.mkdir(parents=True)
            files = {
                "time_course.html": "<html><body>ok</body></html>",
                "time_course_trajectories.html": "<html><body>traj ok</body></html>",
                "time_course_genes.tsv": "gene_id\thypothesis\n",
                "time_course_trajectories.tsv": "gene_id\tgroup\n",
                "time_course_timepoints.tsv": "timepoint\tn_samples\n",
                "time_course_design.tsv": "hypothesis\tstatus\n",
                "time_course_issues.tsv": "scope\tcode\n",
                "time_course_methods.tsv": "key\tvalue\n",
            }
            sizes = {}
            for rel, content in files.items():
                p = tc_dir / rel
                p.write_text(content, encoding="utf-8")
                sizes[rel] = p.stat().st_size
            manifest = {
                "step": "time_course",
                "status": "ok",
                "files": list(files),
                "file_sizes": sizes,
            }
            (tc_dir / "time_course.manifest.json").write_text(
                json.dumps(manifest), encoding="utf-8"
            )
            r = subprocess.run(
                [sys.executable, str(CHECK_RESULTS), "--results", str(res)],
                capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            self.assertIn("(time_course)", r.stdout)

            # stale/foreign file in canonical time_course folder is detected
            (tc_dir / "stale.tsv").write_text("x\n", encoding="utf-8")
            r = subprocess.run(
                [sys.executable, str(CHECK_RESULTS), "--results", str(res)],
                capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 1)
            self.assertIn("not listed in manifest", r.stdout)
            (tc_dir / "stale.tsv").unlink()

            # changed trajectories HTML size is detected
            (tc_dir / "time_course_trajectories.html").write_text(
                "<html><body>changed and much longer content</body></html>",
                encoding="utf-8",
            )
            r = subprocess.run(
                [sys.executable, str(CHECK_RESULTS), "--results", str(res)],
                capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 1)
            self.assertIn("changed size", r.stdout)

            # restore and check config mode expected manifest
            for rel, content in files.items():
                (tc_dir / rel).write_text(content, encoding="utf-8")
                sizes[rel] = (tc_dir / rel).stat().st_size
            (tc_dir / "time_course.manifest.json").write_text(
                json.dumps({**manifest, "file_sizes": sizes}), encoding="utf-8"
            )
            cfg_scan = {
                "species": "human",
                "organism": "human",
                "models": [{"name": "M1", "slug": "m1"}],
                "steps": {
                    "prepare": False, "de": False, "heatmaps": False,
                    "indetails": False, "kegg_viz": False, "enrichment": {},
                    "expression_profiles": {}, "summaries": False,
                    "wgcna": False, "modern_de": False, "enrichplot_viz": False,
                    "de_comparison": False, "run_manifest": False,
                    "cross_model": False, "annotation_coverage": False,
                    "qc": False, "reports": False, "gene_lookup": False,
                    "gene_families": False, "overview": False,
                    "dashboard": False, "publication": False,
                    "de_excel": False, "survival": False,
                    "time_course": True,
                },
                "time_course": time_course_base(),
            }
            cfg_path = tmp / "config.yaml"
            cfg_path.write_text(yaml.safe_dump(cfg_scan), encoding="utf-8")
            r = subprocess.run(
                [sys.executable, str(CHECK_RESULTS), "--results", str(res),
                 "--config", str(cfg_path)],
                capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            self.assertIn("(time_course)", r.stdout)
            (tc_dir / "time_course.manifest.json").unlink()
            r = subprocess.run(
                [sys.executable, str(CHECK_RESULTS), "--results", str(res),
                 "--config", str(cfg_path)],
                capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 1)
            self.assertIn("expected manifest missing", r.stdout)


class TimeCourseEnvironmentWiringTests(unittest.TestCase):
    def test_ci_and_fixtures_include_time_course_tests(self):
        ci_text = (ROOT / ".github" / "workflows" / "ci.yml").read_text(encoding="utf-8")
        self.assertIn("Rscript tests/test_time_course.R", ci_text)
        self.assertTrue((ROOT / "tests" / "test_time_course.R").exists())
        for rel in (
            "reference_samples.tsv", "reference_counts.tsv",
            "irregular_samples.tsv", "sparse_samples.tsv", "sparse_counts.tsv",
            "validation_samples.tsv",
        ):
            self.assertTrue((FIXTURES / rel).exists(), rel)
        # Lightweight r-tests job stays free of Bioconductor additions.
        ci = yaml.safe_load(ci_text)
        r_tests_text = json.dumps(ci["jobs"]["r-tests"])
        for pkg in ("DESeq2", "apeglm", "limma", "WGCNA"):
            self.assertNotIn(f"any::{pkg}", r_tests_text)
        self.assertIn("Rscript tests/test_time_course.R", r_tests_text)

    def test_rule_common_snakefile_reports_and_run_manifest_wiring(self):
        snake = (ROOT / "Snakefile").read_text(encoding="utf-8")
        self.assertIn("time_course.smk", snake)
        self.assertIn("rule time_course_all:", snake)
        self.assertIn("time_course_targets()", snake)
        smk = (ROOT / "workflow" / "rules" / "time_course.smk").read_text(encoding="utf-8")
        for needle in (
            "rule time_course:", "step_time_course.R", "time_course_b64",
            "time_course.manifest.json", "time_course_trajectories.html",
            "benchmarks", "time_course_mem_mb",
        ):
            self.assertIn(needle, smk)
        common = (ROOT / "workflow" / "rules" / "common.smk").read_text(encoding="utf-8")
        for needle in (
            "def time_course_config_b64", "def time_course_targets",
            "def time_course_inputs", "time_course_targets()",
        ):
            self.assertIn(needle, common)
        reports = (ROOT / "workflow" / "rules" / "reports.smk").read_text(encoding="utf-8")
        self.assertIn("time_course_manifest", reports)
        qmd = (ROOT / "reports" / "summary_report.qmd").read_text(encoding="utf-8")
        self.assertIn("../time_course/", qmd)
        self.assertIn("time_course/time_course.html", qmd)
        self.assertIn("time_course_trajectories.html", qmd)
        self.assertIn("time_course:", qmd)
        self.assertIn("steps.time_course", qmd)
        run_manifest = (ROOT / "workflow" / "scripts" / "run_manifest.py").read_text(
            encoding="utf-8"
        )
        self.assertIn("time_course.manifest.json", run_manifest)
        self.assertIn('"time_course"', run_manifest)
        # Resource defaults entry matches rule fallback (also checked generically).
        bench = yaml.safe_load(
            (ROOT / "benchmarks" / "resource_defaults.yaml").read_text(encoding="utf-8")
        )
        self.assertIn("time_course", bench["defaults"])
        spec = bench["defaults"]["time_course"]
        self.assertEqual(spec["rule_file"], "workflow/rules/time_course.smk")
        self.assertEqual(spec["mem_mb"]["default"], 8000)

    def test_schema_and_r_scripts_offline_and_escaping_static(self):
        schema = yaml.safe_load(
            (ROOT / "workflow" / "schemas" / "config.schema.yaml").read_text(encoding="utf-8")
        )
        self.assertIn("time_course", schema["properties"])
        tc_schema = schema["properties"]["time_course"]
        self.assertEqual(set(tc_schema["required"]), {"time_column", "time_unit"})
        self.assertIn("time_course", schema["properties"]["steps"]["properties"])
        for key in (
            "timepoint_order", "subject_column", "group_column", "covariates",
            "reference_levels", "hypotheses", "trend_model", "spline_df",
            "padj_threshold", "lfc_threshold", "ci_level", "padj_method",
            "padj_scope",
            "min_samples", "min_samples_per_timepoint", "min_replicates",
            "min_timepoints", "top_genes", "subject_effect",
        ):
            self.assertIn(key, tc_schema["properties"], key)
        r_script = (ROOT / "workflow" / "scripts" / "time_course.R").read_text(
            encoding="utf-8"
        )
        step_script = (ROOT / "workflow" / "scripts" / "step_time_course.R").read_text(
            encoding="utf-8"
        )
        self.assertIn("tc_html_escape <- function", r_script)
        for esc in ("&amp;", "&lt;", "&gt;", "&quot;", "&#39;"):
            self.assertIn(esc, r_script)
        self.assertIn("tc_merge_config", r_script)
        self.assertIn("tc_validate_metadata", r_script)
        self.assertIn("tc_build_trajectories", r_script)
        self.assertIn("tc_fit_gene_models", r_script)
        self.assertIn("step_time_course.R", step_script)
        self.assertIn("time_course_trajectories.html", step_script)
        self.assertIn("time_course.manifest.json", step_script)
        # Offline standalone HTML: no scripts, external stylesheets, imports or network assets.
        for forbidden in ("<script", "src=", "@import", "https://", "cdn."):
            self.assertNotIn(forbidden, r_script)
        # The only http token allowed is the standard SVG XML namespace.
        cleaned = r_script.replace("http://www.w3.org/2000/svg", "")
        self.assertNotIn("http://", cleaned)
        self.assertIn("<svg xmlns=", r_script)

    def test_time_course_validation_report_and_benchmarks_wired(self):
        self.assertTrue((ROOT / "benchmarks" / "time_course_limma_concordance.R").exists())
        for rel in (
            "docs/time_course_validation.md",
            "docs/validation/README.md",
            "docs/validation/concordance_report.md",
            "docs/validation/concordance_metrics.tsv",
            "docs/validation/concordance_summary.json",
        ):
            self.assertTrue((ROOT / rel).exists(), rel)
        r_script = (ROOT / "workflow" / "scripts" / "time_course.R").read_text(
            encoding="utf-8"
        )
        self.assertIn("padj_scope", r_script)
        self.assertIn("tc_sensitivity_diagnostics", r_script)
        step_script = (ROOT / "workflow" / "scripts" / "step_time_course.R").read_text(
            encoding="utf-8"
        )
        self.assertIn("time_course_sensitivity.tsv", step_script)
        self.assertIn("multiplicity", step_script)
        self.assertIn("sensitivity", step_script)


if __name__ == "__main__":
    unittest.main()
