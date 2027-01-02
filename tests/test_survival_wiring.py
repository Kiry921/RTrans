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
from survival_metadata import (  # noqa: E402
    normalize_code,
    normalize_code_list,
    parse_samples_tsv,
    validate_survival_rows,
)

CONVERTER = ROOT / "bin" / "rtrans-params-to-yaml.py"
CHECK_RESULTS = ROOT / "bin" / "check_results.py"
FIXTURES = ROOT / "tests" / "fixtures" / "survival"
REF_SAMPLES = FIXTURES / "reference_samples.tsv"
VAL_SAMPLES = FIXTURES / "validation_samples.tsv"


def survival_base(**overrides):
    cfg = {
        "time_column": "time_days",
        "time_unit": "days",
        "event_column": "event_status",
        "event_codes": [1],
        "censor_codes": [0],
        "event_time_column": "event_time_days",
        "time_unit_column": "unit_label",
        "subject_column": "subject_id",
        "group_column": "group",
        "min_samples": 10,
        "min_events": 5,
    }
    cfg.update(overrides)
    return cfg


def minimal_cfg(samples=REF_SAMPLES, models=None, survival=None, steps=None, **extra):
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
    if survival is not None:
        cfg["survival"] = copy.deepcopy(survival)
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


class SurvivalMetadataTests(unittest.TestCase):
    def test_normalize_codes_explicit_only(self):
        self.assertEqual(normalize_code(1), "1")
        self.assertEqual(normalize_code("1.0"), "1")
        self.assertEqual(normalize_code(" 1 "), "1")
        self.assertEqual(normalize_code(True), "TRUE")
        self.assertEqual(normalize_code("true"), "TRUE")
        self.assertEqual(normalize_code("recurrence"), "recurrence")
        self.assertNotEqual(normalize_code("EVENT"), normalize_code("event"))
        codes, err = normalize_code_list([1, "recurrence"])
        self.assertIsNone(err)
        self.assertEqual(codes, ["1", "recurrence"])
        _, err = normalize_code_list([])
        self.assertIsNotNone(err)
        _, err = normalize_code_list(None)
        self.assertIsNotNone(err)
        _, err = normalize_code_list([""])
        self.assertIsNotNone(err)

    def test_record_validation_reports_conflicts_without_inference(self):
        header, rows = parse_samples_tsv(VAL_SAMPLES)
        cfg = survival_base(covariates=["age"])
        res = validate_survival_rows(header, rows, cfg)
        s = res["summary"]
        self.assertEqual(s["n_rows"], 21)
        self.assertEqual(s["n_base_valid"], 5)
        self.assertEqual(s["n_gene_included"], 3)
        self.assertEqual(s["n_group_included"], 4)
        self.assertEqual(s["n_events_gene"], 1)
        self.assertEqual(s["n_censored_gene"], 2)
        self.assertEqual(s["n_issues"], 19)
        expected = {
            "missing_time": 1, "non_numeric_time": 1, "negative_time": 1,
            "zero_time": 1, "unknown_event_code": 1, "missing_event": 1,
            "event_after_followup": 1, "event_time_for_censored": 1,
            "missing_event_time": 1, "duplicate_subject": 2,
            "incompatible_time_unit": 1, "invalid_time_unit": 1,
            "missing_group": 1, "missing_covariate": 1,
            "non_numeric_covariate": 1, "missing_subject": 1,
            "duplicate_sample": 2,
        }
        self.assertEqual(s["issues_by_code"], expected)
        by_sample = {r["sample"]: r for r in res["records"] if r["sample"] != "V20"}
        # Unknown event code: excluded, status is None - never inferred from time
        self.assertIsNone(by_sample["V07"]["status"])
        self.assertFalse(by_sample["V07"]["included_base"])
        self.assertIn("unknown_event_code", by_sample["V07"]["exclusion_codes"])
        # Event after follow-up / censored with event time are conflicts
        self.assertIn("event_after_followup", by_sample["V09"]["exclusion_codes"])
        self.assertFalse(by_sample["V09"]["included_gene"])
        self.assertIn("event_time_for_censored", by_sample["V10"]["exclusion_codes"])
        self.assertFalse(by_sample["V10"]["included_gene"])
        # Valid event/censored records
        self.assertEqual(by_sample["V01"]["status"], 1)
        self.assertEqual(by_sample["V01"]["time_used"], 10.0)
        self.assertEqual(by_sample["V02"]["status"], 0)
        self.assertEqual(by_sample["V02"]["time_used"], 20.0)
        # Scope separation: group-only vs gene-only exclusions
        self.assertTrue(by_sample["V16"]["included_gene"])
        self.assertFalse(by_sample["V16"]["included_group"])
        self.assertFalse(by_sample["V17"]["included_gene"])
        self.assertTrue(by_sample["V17"]["included_group"])

    def test_reference_fixture_clean_and_units_coding(self):
        header, rows = parse_samples_tsv(REF_SAMPLES)
        cfg = survival_base(covariates=["age"])
        res = validate_survival_rows(header, rows, cfg)
        self.assertEqual(res["summary"]["n_issues"], 0)
        self.assertEqual(res["summary"]["n_gene_included"], 12)
        self.assertEqual(res["summary"]["n_events_gene"], 8)
        self.assertEqual(res["summary"]["n_censored_gene"], 4)
        self.assertTrue(all(r["included_base"] for r in res["records"]))

        # Without event_time_column, time_column is the analysis time; event
        # coding still comes only from explicit event_codes.
        cfg_simple = {
            "time_column": "time_days", "time_unit": "days",
            "event_column": "event_status", "event_codes": [1],
            "censor_codes": [0],
        }
        res2 = validate_survival_rows(header, rows, cfg_simple)
        self.assertEqual(res2["summary"]["n_issues"], 0)
        v = {r["sample"]: r for r in res2["records"]}
        self.assertEqual(v["S01"]["time_used"], 5.0)
        self.assertEqual(v["S02"]["time_used"], 9.0)
        self.assertEqual(v["S02"]["status"], 0)

    def test_non_finite_numeric_and_code_string_forms(self):
        header = ["Sample names", "t", "e"]
        rows = [
            ["A", "10", "1.0"],   # explicit numeric code 1.0 -> "1"
            ["B", "inf", "0"],    # non-numeric/non-finite time
            ["C", "20", "event"],
            ["D", "30", "unknown"],
        ]
        cfg = {
            "time_column": "t", "time_unit": "days", "event_column": "e",
            "event_codes": [1, "event"], "censor_codes": [0],
        }
        res = validate_survival_rows(header, rows, cfg)
        recs = {r["sample"]: r for r in res["records"]}
        self.assertEqual(recs["A"]["status"], 1)
        self.assertEqual(recs["C"]["status"], 1)
        self.assertFalse(recs["B"]["included_base"])
        self.assertIn("non_numeric_time", recs["B"]["exclusion_codes"])
        self.assertFalse(recs["D"]["included_base"])
        self.assertIn("unknown_event_code", recs["D"]["exclusion_codes"])


class SurvivalConfigValidationTests(unittest.TestCase):
    def test_configured_reference_config_is_valid(self):
        cfg = minimal_cfg(survival=survival_base(padj_cutoff=0.1, ci_level=0.9,
                                                 ties="breslow", top_genes=5))
        report = validate_workflow_config(cfg, ROOT)
        checks = {c["name"]: c["status"] for c in report["checks"]}
        self.assertEqual(checks["survival_config"], "passed")
        self.assertEqual(checks["survival_metadata"], "passed")
        self.assertEqual(report["warnings"], [])
        self.assertIn("survival", report["effective_design"])

    def test_repo_config_without_survival_remains_valid(self):
        base = yaml.safe_load((ROOT / "config" / "config.yaml").read_text(encoding="utf-8"))
        report = validate_workflow_config(copy.deepcopy(base), ROOT)
        checks = {c["name"]: c["status"] for c in report["checks"]}
        self.assertEqual(checks["survival_config"], "passed")
        self.assertEqual(report["warnings"], [])

    def test_structural_errors(self):
        cases = [
            ("missing_survival_with_flag",
             minimal_cfg(steps={"survival": True}), "no `survival:` configuration block"),
            ("missing_time_column",
             minimal_cfg(survival={k: v for k, v in survival_base().items() if k != "time_column"}),
             "time_column"),
            ("missing_time_unit",
             minimal_cfg(survival={k: v for k, v in survival_base().items() if k != "time_unit"}),
             "time_unit"),
            ("missing_event_codes",
             minimal_cfg(survival={k: v for k, v in survival_base().items() if k != "event_codes"}),
             "event_codes"),
            ("missing_censor_codes",
             minimal_cfg(survival={k: v for k, v in survival_base().items() if k != "censor_codes"}),
             "censor_codes"),
            ("invalid_unit",
             minimal_cfg(survival=survival_base(time_unit="fortnights")),
             "survival.time_unit"),
            ("overlap_codes",
             minimal_cfg(survival=survival_base(censor_codes=[1])),
             "overlap"),
            ("empty_event_codes",
             minimal_cfg(survival=survival_base(event_codes=[], censor_codes=[0])),
             "event_codes"),
            ("unknown_key",
             minimal_cfg(survival=survival_base(unknown_key=1)),
             "unknown"),
            ("column_missing",
             minimal_cfg(survival=survival_base(time_column="not_a_column")),
             "not found in the samples table"),
            ("covariate_includes_time",
             minimal_cfg(survival=survival_base(covariates=["time_days"])),
             "must not include time/event"),
            ("categorical_without_reference",
             minimal_cfg(survival=survival_base(covariates=["group"])),
             "reference_levels"),
            ("reference_unknown_covariate",
             minimal_cfg(survival=survival_base(covariates=["age"],
                                                reference_levels={"group": "A"})),
             "not listed in"),
            ("reference_level_absent",
             minimal_cfg(survival=survival_base(covariates=["group"],
                                                reference_levels={"group": "Z"})),
             "not present"),
            ("padj_cutoff_zero",
             minimal_cfg(survival=survival_base(padj_cutoff=0)),
             "survival.padj_cutoff"),
            ("ci_level_high",
             minimal_cfg(survival=survival_base(ci_level=1.5)),
             "survival.ci_level"),
            ("min_samples_low",
             minimal_cfg(survival=survival_base(min_samples=1)),
             "survival.min_samples"),
            ("min_events_low",
             minimal_cfg(survival=survival_base(min_events=0)),
             "survival.min_events"),
            ("top_genes_low",
             minimal_cfg(survival=survival_base(top_genes=0)),
             "survival.top_genes"),
            ("ties_bad",
             minimal_cfg(survival=survival_base(ties="exact")),
             "survival.ties"),
            ("padj_method_bad",
             minimal_cfg(survival=survival_base(padj_method="bonferroni")),
             "survival.padj_method"),
            ("step_flag_not_bool",
             minimal_cfg(survival=survival_base(), steps={"survival": "yes"}),
             "steps.survival"),
        ]
        for label, cfg, needle in cases:
            with self.subTest(case=label):
                with self.assertRaises(ValueError) as ctx:
                    validate_workflow_config(cfg, ROOT)
                self.assertIn(needle, str(ctx.exception))

        # Categorical covariate with explicit reference level is valid.
        cfg = minimal_cfg(survival=survival_base(covariates=["group"],
                                                 reference_levels={"group": "B"}))
        report = validate_workflow_config(cfg, ROOT)
        self.assertIn("survival_config", {c["name"] for c in report["checks"]})

    def test_record_issues_are_explicit_warnings_and_fatal_thresholds(self):
        # Full fixture: duplicate sample names are a hard config error (generic
        # samples validation), reported explicitly.
        cfg_dup = minimal_cfg(
            samples=VAL_SAMPLES,
            survival=survival_base(covariates=[], min_samples=2, min_events=1),
        )
        with self.assertRaises(ValueError) as ctx:
            validate_workflow_config(cfg_dup, ROOT)
        self.assertIn("duplicate sample names", str(ctx.exception))

        # Rename the duplicated sample in a temp copy to exercise non-fatal
        # record-level warnings (all other record problems remain).
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            text = VAL_SAMPLES.read_text(encoding="utf-8")
            lines = text.splitlines()
            lines = [ln.replace("V20\t100\t", "V21\t100\t") if ln.startswith("V20\t100\t") else ln
                     for ln in lines]
            samples_warn = tmp / "samples_warnings.tsv"
            samples_warn.write_text("\n".join(lines) + "\n", encoding="utf-8")

            cfg = minimal_cfg(
                samples=samples_warn,
                survival=survival_base(covariates=[], min_samples=2, min_events=1),
            )
            report = validate_workflow_config(cfg, ROOT)
            checks = {c["name"]: c["status"] for c in report["checks"]}
            self.assertEqual(checks["survival_config"], "passed")
            self.assertEqual(checks["survival_metadata"], "warning")
            codes = {w["code"] for w in report["warnings"]}
            for expected in (
                "survival_missing_time", "survival_unknown_event_code",
                "survival_event_after_followup", "survival_event_time_for_censored",
                "survival_duplicate_subject",
                "survival_incompatible_time_unit", "survival_missing_group",
            ):
                self.assertIn(expected, codes)

            # Too few valid samples / events are explicit errors, not silent.
            cfg_few = minimal_cfg(
                samples=samples_warn,
                survival=survival_base(covariates=[], min_samples=10, min_events=1),
            )
            with self.assertRaises(ValueError) as ctx:
                validate_workflow_config(cfg_few, ROOT)
            self.assertIn("too few valid samples", str(ctx.exception))

            cfg_noevents = minimal_cfg(
                samples=samples_warn,
                survival=survival_base(covariates=[], min_samples=2, min_events=5),
            )
            with self.assertRaises(ValueError) as ctx:
                validate_workflow_config(cfg_noevents, ROOT)
            self.assertIn("too few events", str(ctx.exception))

        # Zero events (all censored) is an error; events never inferred from time.
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            header = ["Sample names", "t", "e", "age"]
            lines = ["\t".join(header)]
            for i in range(1, 13):
                lines.append("\t".join([f"S{i:02d}", str(i * 10), "0", str(40 + i)]))
            samples_path = tmp / "samples.tsv"
            samples_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
            cfg_zero = minimal_cfg(
                samples=samples_path,
                survival=survival_base(time_column="t", event_column="e",
                                       event_time_column=None,
                                       time_unit_column=None,
                                       subject_column=None, group_column=None,
                                       covariates=[], min_samples=10, min_events=5),
            )
            with self.assertRaises(ValueError) as ctx:
                validate_workflow_config(cfg_zero, ROOT)
            self.assertIn("too few events", str(ctx.exception))

    def test_time_event_column_used_in_ordinary_model_warns(self):
        cfg = minimal_cfg(
            models=[{"name": "time_days", "slug": "time_days"}],
            survival=survival_base(covariates=[]),
        )
        report = validate_workflow_config(cfg, ROOT)
        codes = {w["code"] for w in report["warnings"]}
        self.assertIn("survival_column_used_as_model_predictor", codes)
        # The existing repo config (no survival block) is not affected.
        base = yaml.safe_load((ROOT / "config" / "config.yaml").read_text(encoding="utf-8"))
        report_base = validate_workflow_config(copy.deepcopy(base), ROOT)
        self.assertEqual(report_base["warnings"], [])


class SurvivalAnalysisPlanTests(unittest.TestCase):
    def test_plan_default_not_configured(self):
        plan = build_analysis_plan(base_plan_cfg(), ROOT)
        self.assertFalse(plan["steps"]["survival"]["enabled"])
        self.assertEqual(plan["skip_reasons"]["survival"]["code"], "not_configured")
        self.assertNotIn("survival", plan["enabled_steps"])
        self.assertNotIn(
            "survival/survival.manifest.json",
            [x["path"] for x in plan["expected_outputs"]["top_manifests"]],
        )
        summary = plan_report_summary(plan)
        self.assertTrue(any(x["step"] == "survival" and x["code"] == "not_configured"
                            for x in summary["skipped_steps"]))

    def test_plan_enabled_outputs_dependencies_and_flags(self):
        cfg = base_plan_cfg(
            samples=str(REF_SAMPLES).replace("\\", "/"),
            survival=survival_base(covariates=["age"], reference_levels={}),
        )
        plan = build_analysis_plan(cfg, ROOT)
        self.assertTrue(plan["steps"]["survival"]["enabled"])
        self.assertIn("survival", plan["enabled_steps"])
        self.assertNotIn("survival", plan["skip_reasons"])
        rels = plan["steps"]["survival"]["results_outputs"]
        for rel in (
            "survival/survival.manifest.json",
            "survival/survival.html",
            "survival/survival_samples.tsv",
            "survival/survival_issues.tsv",
            "survival/survival_methods.tsv",
            "survival/survival_covariates.tsv",
            "survival/survival_gene_associations.tsv",
            "survival/survival_top_genes.tsv",
            "survival/survival_ph_diagnostics.tsv",
            "survival/survival_group_summary.tsv",
            "survival/survival_group_tests.tsv",
        ):
            self.assertIn(rel, rels)
        top = [x["path"] for x in plan["expected_outputs"]["top_manifests"]]
        self.assertIn("survival/survival.manifest.json", top)
        self.assertLess(top.index("qc/qc.manifest.json"),
                        top.index("survival/survival.manifest.json"))
        self.assertIn("survival", plan["dependencies"]["reports"])
        self.assertIn("results/survival/survival.manifest.json",
                      plan["steps"]["reports"]["inputs"])
        self.assertIn("survival", plan["dependencies"]["run_manifest"])
        self.assertEqual(plan["inputs"]["survival"]["time_column"], "time_days")
        self.assertEqual(plan["steps"]["survival"]["kind"], "analysis")

        # Explicit step disable wins over the survival block.
        plan_off = build_analysis_plan(
            base_plan_cfg(samples=str(REF_SAMPLES).replace("\\", "/"),
                          survival=survival_base(), steps={"survival": False}),
            ROOT,
        )
        self.assertFalse(plan_off["steps"]["survival"]["enabled"])
        self.assertEqual(plan_off["skip_reasons"]["survival"]["code"],
                         "disabled_by_config")

        # steps.survival=true without a survival block is not configured.
        plan_missing = build_analysis_plan(
            base_plan_cfg(steps={"survival": True}), ROOT
        )
        self.assertFalse(plan_missing["steps"]["survival"]["enabled"])
        self.assertEqual(plan_missing["skip_reasons"]["survival"]["code"],
                         "not_configured")
        self.assertIn("requires an explicit `survival:`",
                      plan_missing["skip_reasons"]["survival"]["detail"])

        # Organism-independent (non-legacy profile also enables survival).
        plan_arab = build_analysis_plan(
            base_plan_cfg(organism="arabidopsis", species="arabidopsis",
                          survival=survival_base()),
            ROOT,
        )
        self.assertTrue(plan_arab["steps"]["survival"]["enabled"])
        self.assertIn("survival", plan_arab["enabled_steps"])

    def test_converter_default_snapshot_has_survival_not_configured(self):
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
            self.assertNotIn("survival", cfg)
            plan = json.loads((out / "analysis_plan.json").read_text(encoding="utf-8"))
            self.assertFalse(plan["steps"]["survival"]["enabled"])
            self.assertEqual(plan["skip_reasons"]["survival"]["code"],
                             "not_configured")

    def test_repo_plan_snapshot_has_survival_not_configured(self):
        snapshot = load_repo_plan_fixture()
        self.assertIn("survival", snapshot["steps"])
        self.assertFalse(snapshot["steps"]["survival"]["enabled"])
        self.assertEqual(snapshot["skip_reasons"]["survival"]["code"],
                         "not_configured")


class SurvivalCheckResultsTests(unittest.TestCase):
    def _module(self):
        spec = importlib.util.spec_from_file_location(
            "check_results_survival", CHECK_RESULTS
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
            "steps": {"modern_de": True, "survival": True},
            "survival": survival_base(),
        }
        _, top, _ = mod.expected_from_config(cfg)
        self.assertIn(("(survival)", "survival/survival.manifest.json"), top)
        cfg_off = copy.deepcopy(cfg)
        cfg_off["steps"]["survival"] = False
        _, top_off, _ = mod.expected_from_config(cfg_off)
        self.assertNotIn("(survival)", [lbl for lbl, _ in top_off])
        cfg_nobs = copy.deepcopy(cfg)
        cfg_nobs.pop("survival")
        _, top_nobs, _ = mod.expected_from_config(cfg_nobs)
        self.assertNotIn("(survival)", [lbl for lbl, _ in top_nobs])

        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            res = tmp / "results"
            (res / "models").mkdir(parents=True)
            sv_dir = res / "survival"
            sv_dir.mkdir(parents=True)
            files = {
                "survival.html": "<html>ok</html>",
                "survival_samples.tsv": "sample\nS01\n",
                "survival_issues.tsv": "row\tsample\n",
            }
            sizes = {}
            for rel, content in files.items():
                p = sv_dir / rel
                p.write_text(content, encoding="utf-8")
                sizes[rel] = p.stat().st_size
            manifest = {
                "step": "survival",
                "status": "ok",
                "files": list(files),
                "file_sizes": sizes,
            }
            (sv_dir / "survival.manifest.json").write_text(
                json.dumps(manifest), encoding="utf-8"
            )
            # scan mode (no config)
            r = subprocess.run(
                [sys.executable, str(CHECK_RESULTS), "--results", str(res)],
                capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            self.assertIn("(survival)", r.stdout)

            # stale/foreign file in canonical survival folder is detected
            (sv_dir / "stale.tsv").write_text("x\n", encoding="utf-8")
            r = subprocess.run(
                [sys.executable, str(CHECK_RESULTS), "--results", str(res)],
                capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 1)
            self.assertIn("not listed in manifest", r.stdout)
            (sv_dir / "stale.tsv").unlink()

            # changed HTML size is detected
            (sv_dir / "survival.html").write_text(
                "<html>changed and longer content</html>", encoding="utf-8"
            )
            r = subprocess.run(
                [sys.executable, str(CHECK_RESULTS), "--results", str(res)],
                capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 1)
            self.assertIn("changed size", r.stdout)

            # config mode: expected survival manifest checked (missing detected)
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
                    "de_excel": False,
                    "survival": True,
                },
                "survival": survival_base(),
            }
            cfg_path = tmp / "config.yaml"
            cfg_path.write_text(yaml.safe_dump(cfg_scan), encoding="utf-8")
            # restore valid sizes for a passing config-mode run first
            for rel, content in files.items():
                (sv_dir / rel).write_text(content, encoding="utf-8")
                sizes[rel] = (sv_dir / rel).stat().st_size
            (sv_dir / "survival.manifest.json").write_text(
                json.dumps({**manifest, "file_sizes": sizes}), encoding="utf-8"
            )
            r = subprocess.run(
                [sys.executable, str(CHECK_RESULTS), "--results", str(res),
                 "--config", str(cfg_path)],
                capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            self.assertIn("(survival)", r.stdout)
            (sv_dir / "survival.manifest.json").unlink()
            r = subprocess.run(
                [sys.executable, str(CHECK_RESULTS), "--results", str(res),
                 "--config", str(cfg_path)],
                capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 1)
            self.assertIn("expected manifest missing", r.stdout)


class SurvivalEnvironmentWiringTests(unittest.TestCase):
    def test_env_and_ci_include_survival_package_and_tests(self):
        rtrans = yaml.safe_load(
            (ROOT / "workflow" / "envs" / "rtrans.yaml").read_text(encoding="utf-8")
        )
        names = {str(d).split("=")[0] for d in rtrans["dependencies"]}
        self.assertIn("r-survival", names)
        bioc = yaml.safe_load(
            (ROOT / "workflow" / "envs" / "rtrans-bioc-ci.yaml").read_text(encoding="utf-8")
        )
        bnames = {str(d).split("=")[0] for d in bioc["dependencies"]}
        self.assertIn("r-survival", bnames)
        ci_text = (ROOT / ".github" / "workflows" / "ci.yml").read_text(encoding="utf-8")
        self.assertIn("any::survival", ci_text)
        self.assertIn("Rscript tests/test_survival.R", ci_text)
        self.assertTrue((ROOT / "tests" / "test_survival.R").exists())
        self.assertTrue((ROOT / "tests" / "fixtures" / "survival" / "reference_samples.tsv").exists())
        self.assertTrue((ROOT / "tests" / "fixtures" / "survival" / "reference_counts.tsv").exists())
        self.assertTrue((ROOT / "tests" / "fixtures" / "survival" / "validation_samples.tsv").exists())

    def test_rule_and_snakefile_wiring(self):
        snake = (ROOT / "Snakefile").read_text(encoding="utf-8")
        self.assertIn("survival.smk", snake)
        self.assertIn("rule survival_all", snake)
        smk = (ROOT / "workflow" / "rules" / "survival.smk").read_text(encoding="utf-8")
        for needle in ("rule survival:", "step_survival.R", "survival_b64",
                       "survival.manifest.json", "survival.html"):
            self.assertIn(needle, smk)
        common = (ROOT / "workflow" / "rules" / "common.smk").read_text(encoding="utf-8")
        self.assertIn("def survival_targets", common)
        self.assertIn("def survival_inputs", common)
        self.assertIn("survival_targets()", common)


if __name__ == "__main__":
    unittest.main()
