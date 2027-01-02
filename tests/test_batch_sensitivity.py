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
from batch_sensitivity_metadata import (  # noqa: E402
    normalize_missing,
    resolve_batch_sensitivity_config,
    validate_batch_sensitivity_rows,
)
from config_validation import validate_workflow_config  # noqa: E402

CONVERTER = ROOT / "bin" / "rtrans-params-to-yaml.py"
CHECK_RESULTS = ROOT / "bin" / "check_results.py"


def bs_base(**overrides):
    cfg = {
        "effect": {
            "factor": "Condition",
            "numerator": "treatment",
            "denominator": "control",
        },
        "batch_columns": ["Batch"],
        "padj_threshold": 0.05,
        "lfc_threshold": 1.0,
        "min_samples": 6,
        "min_residual_df": 2,
        "max_missing_fraction": 0.2,
        "confounding_threshold": 0.8,
    }
    cfg.update(overrides)
    return cfg


def write_samples(path, rows):
    header = "Sample names\tCondition\tBatch\tAge\n"
    body = "".join(
        "\t".join(str(x) for x in row) + "\n" for row in rows
    )
    Path(path).write_text(header + body, encoding="utf-8", newline="\n")
    return Path(path)


def synthetic_unconfounded_rows():
    # Moderately imbalanced, crossed: B1 = 4 control / 2 treatment, B2 = 2 / 4.
    rows = []
    for i in range(1, 13):
        if i <= 6:
            condition = "control" if i <= 4 else "treatment"
            batch = "B1"
        else:
            condition = "control" if i <= 8 else "treatment"
            batch = "B2"
        rows.append([f"U{i:02d}", condition, batch, 30 + i])
    return rows


def synthetic_confounded_rows():
    rows = []
    for i in range(1, 9):
        condition = "control" if i <= 4 else "treatment"
        batch = "B1" if i <= 4 else "B2"
        rows.append([f"C{i:02d}", condition, batch, 30 + i])
    return rows


def minimal_cfg(samples, batch_sensitivity=None, steps=None, models=None, **extra):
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
    if batch_sensitivity is not None:
        cfg["batch_sensitivity"] = copy.deepcopy(batch_sensitivity)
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


class BatchSensitivityMetadataTests(unittest.TestCase):
    def test_resolve_config_defaults_and_guards(self):
        cfg, errs = resolve_batch_sensitivity_config(bs_base())
        self.assertEqual(errs, [])
        self.assertEqual(cfg["effect"]["factor"], "Condition")
        self.assertEqual(cfg["batch_columns"], ["Batch"])
        self.assertFalse(cfg["surrogates"]["enabled"])
        self.assertEqual(cfg["surrogates"]["method"], "residual_svd")
        self.assertIsNone(cfg["surrogates"]["n_surrogates"])
        self.assertEqual(cfg["surrogates"]["max_surrogates"], 2)
        self.assertEqual(cfg["min_samples"], 6)
        self.assertEqual(cfg["min_residual_df"], 2)
        self.assertEqual(cfg["max_missing_fraction"], 0.2)
        self.assertEqual(cfg["count_model"], "none")
        cfg_cm, errs_cm = resolve_batch_sensitivity_config(bs_base(count_model="edgeR_ql"))
        self.assertEqual(errs_cm, [])
        self.assertEqual(cfg_cm["count_model"], "edgeR_ql")

        # Surrogate-only configuration is a valid adjustment source.
        cfg_s, errs_s = resolve_batch_sensitivity_config(bs_base(
            batch_columns=[],
            surrogates={"enabled": True, "method": "residual_svd", "n_surrogates": 1},
        ))
        self.assertEqual(errs_s, [])
        self.assertEqual(cfg_s["surrogates"]["n_surrogates"], 1)

        cases = [
            ("missing_effect", {k: v for k, v in bs_base().items() if k != "effect"}, "effect"),
            ("not_mapping", "yes", "must be a mapping"),
            ("unknown_key", bs_base(unknown_key=1), "unknown"),
            ("no_adjustment", bs_base(batch_columns=[]), "adjustment source"),
            ("invalid_method", bs_base(surrogates={"enabled": True, "method": "magic"}), "method"),
            ("n_gt_max", bs_base(surrogates={"enabled": True, "n_surrogates": 3,
                                             "max_surrogates": 2}), "must be <="),
            ("batch_includes_factor", bs_base(batch_columns=["Condition"]), "tested effect factor"),
            ("duplicate_batch", bs_base(batch_columns=["Batch", "Batch"]), "duplicate"),
            ("unknown_ref", bs_base(reference_levels={"Other": "A"}), "reference_levels"),
            ("same_num_den", bs_base(effect={"factor": "Condition", "numerator": "control",
                                             "denominator": "control"}), "must differ"),
            ("padj_zero", bs_base(padj_threshold=0), "padj_threshold"),
            ("min_samples_low", bs_base(min_samples=2), "min_samples"),
            ("missing_frac_one", bs_base(max_missing_fraction=1), "max_missing_fraction"),
            ("variance_threshold_high", bs_base(surrogates={"enabled": True,
                                                            "variance_threshold": 1.5}),
             "variance_threshold"),
            ("invalid_count_model", bs_base(count_model="magic"), "count_model"),
            ("count_model_bool", bs_base(count_model=True), "count_model"),
        ]
        for label, raw, needle in cases:
            with self.subTest(case=label):
                _, errs = resolve_batch_sensitivity_config(raw)
                self.assertTrue(errs, label)
                self.assertTrue(any(needle in e for e in errs), (label, errs))

    def test_normalize_missing_tokens(self):
        self.assertIsNone(normalize_missing(" NA "))
        self.assertIsNone(normalize_missing(""))
        self.assertIsNone(normalize_missing(None))
        self.assertEqual(normalize_missing(" control "), "control")

    def test_validate_rows_confounded_vs_unconfounded(self):
        header = ["Sample names", "Condition", "Batch", "Age"]
        cfg, errs = resolve_batch_sensitivity_config(bs_base())
        self.assertEqual(errs, [])

        unconf = validate_batch_sensitivity_rows(
            header, synthetic_unconfounded_rows(), cfg
        )
        self.assertEqual(unconf["errors"], [])
        self.assertEqual(unconf["summary"]["n_complete"], 12)
        self.assertEqual(unconf["summary"]["n_excluded"], 0)
        self.assertEqual(unconf["summary"]["n_flagged_confounding"], 0)
        self.assertEqual(unconf["summary"]["n_complete_confounding"], 0)
        row = unconf["confounding"][0]
        self.assertEqual(row["batch_column"], "Batch")
        self.assertEqual(row["method"], "cramers_v")
        self.assertFalse(row["flagged"])
        self.assertFalse(row["complete_confounding"])
        self.assertLess(row["estimate"], 0.8)
        self.assertTrue(0.0 <= row["pvalue"] <= 1.0)

        conf = validate_batch_sensitivity_rows(
            header, synthetic_confounded_rows(), cfg
        )
        self.assertEqual(conf["errors"], [])
        self.assertEqual(conf["summary"]["n_complete"], 8)
        self.assertEqual(conf["summary"]["n_complete_confounding"], 1)
        self.assertEqual(conf["summary"]["n_flagged_confounding"], 1)
        row_c = conf["confounding"][0]
        self.assertTrue(row_c["complete_confounding"])
        self.assertTrue(row_c["flagged"])
        self.assertGreaterEqual(row_c["estimate"], 0.999)

    def test_missing_metadata_explicit_exclusion_and_guard(self):
        header = ["Sample names", "Condition", "Batch", "Age"]
        rows = synthetic_unconfounded_rows()
        rows[2][1] = "NA"    # missing effect
        rows[6][2] = ""      # missing batch
        cfg, _ = resolve_batch_sensitivity_config(bs_base())
        res = validate_batch_sensitivity_rows(header, rows, cfg)
        self.assertEqual(res["errors"], [])
        self.assertEqual(res["summary"]["n_complete"], 10)
        self.assertEqual(res["summary"]["n_excluded_missing_effect"], 1)
        self.assertEqual(res["summary"]["n_excluded_missing_batch"], 1)
        self.assertIn("U03", res["summary"]["excluded_samples"])
        self.assertIn("U07", res["summary"]["excluded_samples"])
        # records keep every original sample; excluded explicitly, never dropped
        self.assertEqual(len(res["records"]), 12)
        self.assertFalse(res["records"][2]["included"])
        self.assertIn("missing_effect", res["records"][2]["exclusion_codes"])
        self.assertFalse(res["records"][6]["included"])
        self.assertIn("missing_batch", res["records"][6]["exclusion_codes"])
        self.assertEqual(res["records"][0]["effect_value"], "control")
        self.assertEqual(res["records"][0]["batch_values"]["Batch"], "B1")

        cfg_strict, _ = resolve_batch_sensitivity_config(bs_base(max_missing_fraction=0.05))
        res_strict = validate_batch_sensitivity_rows(header, rows, cfg_strict)
        self.assertTrue(any("max_missing_fraction" in e for e in res_strict["errors"]))

        # Too few complete samples is a fatal data guard.
        cfg_few, _ = resolve_batch_sensitivity_config(bs_base(min_samples=11))
        res_few = validate_batch_sensitivity_rows(header, rows, cfg_few)
        self.assertTrue(any("too few complete samples" in e for e in res_few["errors"]))

    def test_missing_columns_and_levels(self):
        header = ["Sample names", "Condition"]
        cfg, _ = resolve_batch_sensitivity_config(bs_base())
        res = validate_batch_sensitivity_rows(header, [["s1", "control"]], cfg)
        self.assertEqual(res["summary"]["n_complete"], 0)
        self.assertIn("column(s) not found", res["errors"][0])
        rows = synthetic_unconfounded_rows()
        cfg_bad, _ = resolve_batch_sensitivity_config(bs_base(
            effect={"factor": "Condition", "numerator": "nope", "denominator": "control"}))
        res_bad = validate_batch_sensitivity_rows(
            ["Sample names", "Condition", "Batch", "Age"], rows, cfg_bad)
        self.assertTrue(any("numerator" in e for e in res_bad["errors"]))


class BatchSensitivityConfigValidationTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.samples = write_samples(
            Path(self.tmp.name) / "samples.tsv", synthetic_unconfounded_rows()
        )
        self.samples_conf = write_samples(
            Path(self.tmp.name) / "samples_conf.tsv", synthetic_confounded_rows()
        )

    def test_configured_reference_config_valid(self):
        cfg = minimal_cfg(self.samples, batch_sensitivity=bs_base())
        report = validate_workflow_config(cfg, ROOT)
        checks = {c["name"]: c["status"] for c in report["checks"]}
        self.assertEqual(checks["batch_sensitivity_config"], "passed")
        self.assertEqual(checks["batch_sensitivity_metadata"], "passed")
        self.assertEqual(report["warnings"], [])
        self.assertIn("batch_sensitivity", report["effective_design"])
        cfg_cm = minimal_cfg(self.samples, batch_sensitivity=bs_base(count_model="edgeR_ql"))
        report_cm = validate_workflow_config(cfg_cm, ROOT)
        checks_cm = {c["name"]: c["status"] for c in report_cm["checks"]}
        self.assertEqual(checks_cm["batch_sensitivity_config"], "passed")
        self.assertEqual(report_cm["warnings"], [])

    def test_repo_config_without_batch_remains_valid(self):
        base = yaml.safe_load((ROOT / "config" / "config.yaml").read_text(encoding="utf-8"))
        report = validate_workflow_config(copy.deepcopy(base), ROOT)
        checks = {c["name"]: c["status"] for c in report["checks"]}
        self.assertEqual(checks["batch_sensitivity_config"], "passed")
        self.assertEqual(report["warnings"], [])

    def test_structural_errors(self):
        cases = [
            ("step_without_block",
             minimal_cfg(self.samples, steps={"batch_sensitivity": True}),
             "no `batch_sensitivity:` configuration block"),
            ("missing_effect",
             minimal_cfg(self.samples, batch_sensitivity={
                 k: v for k, v in bs_base().items() if k != "effect"}),
             "effect"),
            ("invalid_method",
             minimal_cfg(self.samples, batch_sensitivity=bs_base(
                 surrogates={"enabled": True, "method": "magic"})),
             "surrogates.method"),
            ("no_adjustment",
             minimal_cfg(self.samples, batch_sensitivity=bs_base(batch_columns=[])),
             "adjustment source"),
            ("unknown_key",
             minimal_cfg(self.samples, batch_sensitivity=bs_base(unknown_key=1)),
             "unknown"),
            ("column_missing",
             minimal_cfg(self.samples, batch_sensitivity=bs_base(batch_columns=["NoSuchBatch"])),
             "not found in the samples table"),
            ("ref_level_missing",
             minimal_cfg(self.samples, batch_sensitivity=bs_base(
                 reference_levels={"Batch": "B9"})),
             "not present"),
            ("step_flag_not_bool",
             minimal_cfg(self.samples, batch_sensitivity=bs_base(),
                         steps={"batch_sensitivity": "yes"}),
             "steps.batch_sensitivity"),
            ("invalid_count_model",
             minimal_cfg(self.samples, batch_sensitivity=bs_base(count_model="magic")),
             "count_model"),
        ]
        for label, cfg, needle in cases:
            with self.subTest(case=label):
                with self.assertRaises(ValueError) as ctx:
                    validate_workflow_config(cfg, ROOT)
                self.assertIn(needle, str(ctx.exception))

    def test_confounding_and_missingness_warnings_are_explicit(self):
        cfg = minimal_cfg(self.samples_conf, batch_sensitivity=bs_base())
        report = validate_workflow_config(cfg, ROOT)
        codes = {w["code"] for w in report["warnings"]}
        self.assertIn("batch_sensitivity_confounding_complete", codes)
        checks = {c["name"]: c["status"] for c in report["checks"]}
        self.assertEqual(checks["batch_sensitivity_metadata"], "warning")

        rows = synthetic_unconfounded_rows()
        rows[0][2] = "NA"
        missing = write_samples(Path(self.tmp.name) / "samples_missing.tsv", rows)
        cfg_missing = minimal_cfg(missing, batch_sensitivity=bs_base())
        report_m = validate_workflow_config(cfg_missing, ROOT)
        codes_m = {w["code"] for w in report_m["warnings"]}
        self.assertIn("batch_sensitivity_missing_batch", codes_m)

        cfg_strict = minimal_cfg(missing, batch_sensitivity=bs_base(max_missing_fraction=0.01))
        with self.assertRaises(ValueError) as ctx:
            validate_workflow_config(cfg_strict, ROOT)
        self.assertIn("max_missing_fraction", str(ctx.exception))


class BatchSensitivityAnalysisPlanTests(unittest.TestCase):
    def test_plan_default_not_configured(self):
        plan = build_analysis_plan(base_plan_cfg(), ROOT)
        self.assertFalse(plan["steps"]["batch_sensitivity"]["enabled"])
        self.assertEqual(plan["skip_reasons"]["batch_sensitivity"]["code"], "not_configured")
        self.assertNotIn("batch_sensitivity", plan["enabled_steps"])
        self.assertNotIn(
            "batch_sensitivity/batch_sensitivity.manifest.json",
            [x["path"] for x in plan["expected_outputs"]["top_manifests"]],
        )
        summary = plan_report_summary(plan)
        self.assertTrue(any(x["step"] == "batch_sensitivity" and x["code"] == "not_configured"
                            for x in summary["skipped_steps"]))

    def test_plan_enabled_outputs_dependencies_and_flags(self):
        cfg = base_plan_cfg(batch_sensitivity=bs_base())
        plan = build_analysis_plan(cfg, ROOT)
        self.assertTrue(plan["steps"]["batch_sensitivity"]["enabled"])
        self.assertIn("batch_sensitivity", plan["enabled_steps"])
        self.assertNotIn("batch_sensitivity", plan["skip_reasons"])
        self.assertEqual(plan["steps"]["batch_sensitivity"]["kind"], "analysis")
        self.assertEqual(plan["steps"]["batch_sensitivity"]["scope"], "global")
        rels = plan["steps"]["batch_sensitivity"]["results_outputs"]
        for rel in (
            "batch_sensitivity/batch_sensitivity.manifest.json",
            "batch_sensitivity/batch_sensitivity.html",
            "batch_sensitivity/batch_sensitivity_samples.tsv",
            "batch_sensitivity/batch_sensitivity_issues.tsv",
            "batch_sensitivity/batch_sensitivity_diagnostics.tsv",
            "batch_sensitivity/batch_sensitivity_confounding.tsv",
            "batch_sensitivity/batch_sensitivity_design.tsv",
            "batch_sensitivity/batch_sensitivity_surrogate_components.tsv",
            "batch_sensitivity/batch_sensitivity_surrogates.tsv",
            "batch_sensitivity/batch_sensitivity_genes.tsv",
            "batch_sensitivity/batch_sensitivity_summary.tsv",
            "batch_sensitivity/batch_sensitivity_methods.tsv",
        ):
            self.assertIn(rel, rels)
        top = [x["path"] for x in plan["expected_outputs"]["top_manifests"]]
        self.assertIn("batch_sensitivity/batch_sensitivity.manifest.json", top)
        self.assertIn("batch_sensitivity", plan["dependencies"]["reports"])
        self.assertIn("results/batch_sensitivity/batch_sensitivity.manifest.json",
                      plan["steps"]["reports"]["inputs"])
        self.assertIn("batch_sensitivity", plan["dependencies"]["run_manifest"])
        self.assertEqual(plan["inputs"]["batch_sensitivity"]["effect"]["factor"], "Condition")

        plan_off = build_analysis_plan(
            base_plan_cfg(batch_sensitivity=bs_base(), steps={"batch_sensitivity": False}),
            ROOT,
        )
        self.assertFalse(plan_off["steps"]["batch_sensitivity"]["enabled"])
        self.assertEqual(plan_off["skip_reasons"]["batch_sensitivity"]["code"],
                         "disabled_by_config")

        plan_missing = build_analysis_plan(
            base_plan_cfg(steps={"batch_sensitivity": True}), ROOT
        )
        self.assertFalse(plan_missing["steps"]["batch_sensitivity"]["enabled"])
        self.assertEqual(plan_missing["skip_reasons"]["batch_sensitivity"]["code"],
                         "not_configured")
        self.assertIn("requires an explicit `batch_sensitivity:`",
                      plan_missing["skip_reasons"]["batch_sensitivity"]["detail"])

        plan_arab = build_analysis_plan(
            base_plan_cfg(organism="arabidopsis", species="arabidopsis",
                          batch_sensitivity=bs_base()),
            ROOT,
        )
        self.assertTrue(plan_arab["steps"]["batch_sensitivity"]["enabled"])

    def test_converter_default_snapshot_not_configured(self):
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
            self.assertNotIn("batch_sensitivity", cfg)
            plan = json.loads((out / "analysis_plan.json").read_text(encoding="utf-8"))
            self.assertFalse(plan["steps"]["batch_sensitivity"]["enabled"])
            self.assertEqual(plan["skip_reasons"]["batch_sensitivity"]["code"],
                             "not_configured")

    def test_repo_plan_snapshot_has_batch_not_configured(self):
        snapshot = load_repo_plan_fixture()
        self.assertIn("batch_sensitivity", snapshot["steps"])
        self.assertFalse(snapshot["steps"]["batch_sensitivity"]["enabled"])
        self.assertEqual(snapshot["skip_reasons"]["batch_sensitivity"]["code"],
                         "not_configured")


class BatchSensitivityCheckResultsTests(unittest.TestCase):
    def _module(self):
        spec = importlib.util.spec_from_file_location(
            "check_results_batch_sensitivity", CHECK_RESULTS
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
            "steps": {"modern_de": True, "batch_sensitivity": True},
            "batch_sensitivity": bs_base(),
        }
        _, top, _ = mod.expected_from_config(cfg)
        self.assertIn(
            ("(batch_sensitivity)", "batch_sensitivity/batch_sensitivity.manifest.json"),
            top,
        )
        cfg_off = copy.deepcopy(cfg)
        cfg_off["steps"]["batch_sensitivity"] = False
        _, top_off, _ = mod.expected_from_config(cfg_off)
        self.assertNotIn("(batch_sensitivity)", [lbl for lbl, _ in top_off])
        cfg_nobs = copy.deepcopy(cfg)
        cfg_nobs.pop("batch_sensitivity")
        _, top_nobs, _ = mod.expected_from_config(cfg_nobs)
        self.assertNotIn("(batch_sensitivity)", [lbl for lbl, _ in top_nobs])

        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            res = tmp / "results"
            (res / "models").mkdir(parents=True)
            bs_dir = res / "batch_sensitivity"
            bs_dir.mkdir(parents=True)
            files = {
                "batch_sensitivity.html": "<html><body>ok</body></html>",
                "batch_sensitivity_summary.tsv": "model\tstatus\n",
                "batch_sensitivity_genes.tsv": "model\tgene_id\n",
                "batch_sensitivity_design.tsv": "model\tstatus\n",
            }
            sizes = {}
            for rel, content in files.items():
                p = bs_dir / rel
                p.write_text(content, encoding="utf-8")
                sizes[rel] = p.stat().st_size
            manifest = {
                "step": "batch_sensitivity",
                "status": "ok",
                "files": list(files),
                "file_sizes": sizes,
            }
            (bs_dir / "batch_sensitivity.manifest.json").write_text(
                json.dumps(manifest), encoding="utf-8"
            )
            r = subprocess.run(
                [sys.executable, str(CHECK_RESULTS), "--results", str(res)],
                capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            self.assertIn("(batch_sensitivity)", r.stdout)

            (bs_dir / "stale.tsv").write_text("x\n", encoding="utf-8")
            r = subprocess.run(
                [sys.executable, str(CHECK_RESULTS), "--results", str(res)],
                capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 1)
            self.assertIn("not listed in manifest", r.stdout)
            (bs_dir / "stale.tsv").unlink()

            (bs_dir / "batch_sensitivity.html").write_text(
                "<html><body>changed and longer content</body></html>",
                encoding="utf-8",
            )
            r = subprocess.run(
                [sys.executable, str(CHECK_RESULTS), "--results", str(res)],
                capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 1)
            self.assertIn("changed size", r.stdout)

            for rel, content in files.items():
                (bs_dir / rel).write_text(content, encoding="utf-8")
                sizes[rel] = (bs_dir / rel).stat().st_size
            (bs_dir / "batch_sensitivity.manifest.json").write_text(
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
                    "time_course": False, "batch_sensitivity": True,
                },
                "batch_sensitivity": bs_base(),
            }
            cfg_path = tmp / "config.yaml"
            cfg_path.write_text(yaml.safe_dump(cfg_scan), encoding="utf-8")
            r = subprocess.run(
                [sys.executable, str(CHECK_RESULTS), "--results", str(res),
                 "--config", str(cfg_path)],
                capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            self.assertIn("(batch_sensitivity)", r.stdout)
            (bs_dir / "batch_sensitivity.manifest.json").unlink()
            r = subprocess.run(
                [sys.executable, str(CHECK_RESULTS), "--results", str(res),
                 "--config", str(cfg_path)],
                capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 1)
            self.assertIn("expected manifest missing", r.stdout)


class BatchSensitivityWiringTests(unittest.TestCase):
    def test_rule_common_snakefile_reports_and_run_manifest_wiring(self):
        snake = (ROOT / "Snakefile").read_text(encoding="utf-8")
        self.assertIn("batch_sensitivity.smk", snake)
        self.assertIn("rule batch_sensitivity_all:", snake)
        self.assertIn("batch_sensitivity_targets()", snake)
        smk = (ROOT / "workflow" / "rules" / "batch_sensitivity.smk").read_text(
            encoding="utf-8"
        )
        for needle in (
            "rule batch_sensitivity:", "step_batch_sensitivity.R",
            "batch_sensitivity_b64", "batch_sensitivity.manifest.json",
            "batch_sensitivity.html", "batch_sensitivity_genes.tsv",
            "batch_sensitivity_summary.tsv", "benchmarks",
            "batch_sensitivity_mem_mb",
        ):
            self.assertIn(needle, smk)
        common = (ROOT / "workflow" / "rules" / "common.smk").read_text(encoding="utf-8")
        for needle in (
            "def batch_sensitivity_config_b64", "def batch_sensitivity_targets",
            "def batch_sensitivity_inputs", "batch_sensitivity_targets()",
        ):
            self.assertIn(needle, common)
        reports = (ROOT / "workflow" / "rules" / "reports.smk").read_text(encoding="utf-8")
        self.assertIn("batch_sensitivity_manifest", reports)
        qmd = (ROOT / "reports" / "summary_report.qmd").read_text(encoding="utf-8")
        self.assertIn("../batch_sensitivity/", qmd)
        self.assertIn("batch_sensitivity/batch_sensitivity.html", qmd)
        self.assertIn("batch_sensitivity.manifest.json", qmd)
        self.assertIn("steps.batch_sensitivity", qmd)
        run_manifest = (ROOT / "workflow" / "scripts" / "run_manifest.py").read_text(
            encoding="utf-8"
        )
        self.assertIn("batch_sensitivity.manifest.json", run_manifest)
        self.assertIn('"batch_sensitivity"', run_manifest)
        bench = yaml.safe_load(
            (ROOT / "benchmarks" / "resource_defaults.yaml").read_text(encoding="utf-8")
        )
        self.assertIn("batch_sensitivity", bench["defaults"])
        spec = bench["defaults"]["batch_sensitivity"]
        self.assertEqual(spec["rule_file"], "workflow/rules/batch_sensitivity.smk")
        self.assertEqual(spec["mem_mb"]["default"], 8000)

    def test_schema_and_r_scripts_offline_and_escaping_static(self):
        schema = yaml.safe_load(
            (ROOT / "workflow" / "schemas" / "config.schema.yaml").read_text(encoding="utf-8")
        )
        self.assertIn("batch_sensitivity", schema["properties"])
        bs_schema = schema["properties"]["batch_sensitivity"]
        self.assertEqual(bs_schema["required"], ["effect"])
        self.assertIn("batch_sensitivity", schema["properties"]["steps"]["properties"])
        for key in (
            "effect", "batch_columns", "reference_levels", "surrogates",
            "padj_threshold", "lfc_threshold", "min_samples", "min_residual_df",
            "max_missing_fraction", "confounding_threshold",
        ):
            self.assertIn(key, bs_schema["properties"], key)
        for key in ("enabled", "method", "n_surrogates", "max_surrogates",
                    "variance_threshold", "seed"):
            self.assertIn(key, bs_schema["properties"]["surrogates"]["properties"], key)
        r_script = (ROOT / "workflow" / "scripts" / "batch_sensitivity.R").read_text(
            encoding="utf-8"
        )
        step_script = (ROOT / "workflow" / "scripts" / "step_batch_sensitivity.R").read_text(
            encoding="utf-8"
        )
        self.assertIn("bs_html_escape <- function", r_script)
        for esc in ("&amp;", "&lt;", "&gt;", "&quot;", "&#39;"):
            self.assertIn(esc, r_script)
        self.assertIn("bs_merge_config", r_script)
        self.assertIn("bs_validate_metadata", r_script)
        self.assertIn("bs_estimate_surrogates", r_script)
        self.assertIn("bs_fit_genes", r_script)
        self.assertIn("bs_sensitivity_summary", r_script)
        self.assertIn("counts_modified = FALSE", step_script)
        self.assertIn("batch_sensitivity_summary.tsv", step_script)
        self.assertIn("batch_sensitivity.manifest.json", step_script)
        for forbidden in ("<script", "src=", "@import", "https://", "cdn."):
            self.assertNotIn(forbidden, r_script)
        cleaned = r_script.replace("http://www.w3.org/2000/svg", "")
        self.assertNotIn("http://", cleaned)

    def test_ci_fixtures_and_docs_wired(self):
        ci_text = (ROOT / ".github" / "workflows" / "ci.yml").read_text(encoding="utf-8")
        self.assertIn("Rscript tests/test_batch_sensitivity.R", ci_text)
        self.assertTrue((ROOT / "tests" / "test_batch_sensitivity.R").exists())
        self.assertTrue((ROOT / "docs" / "batch_effects.md").exists())


if __name__ == "__main__":
    unittest.main()
