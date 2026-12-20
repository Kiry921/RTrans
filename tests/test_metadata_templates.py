"""Tests for documented metadata templates and onboarding validation (issue #43).

Templates under examples/metadata/ are synthetic, self-contained fixtures for
paired, irregular time-course and right-censored survival designs.  These tests
check that the TSV tables match their runnable fixture configs, validate
through the real config/metadata validators, are recognised by the shared
analysis plan, and that check_config.py reports missing/conflicting metadata
before any computation.
"""
import copy
import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import yaml

from helpers import ROOT

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
from analysis_plan import build_analysis_plan, validate_analysis_plan  # noqa: E402
from config_validation import validate_workflow_config  # noqa: E402
from survival_metadata import validate_survival_rows  # noqa: E402
from time_course_metadata import (  # noqa: E402
    resolve_time_course_config,
    validate_time_course_rows,
)

CHECK_CONFIG = ROOT / "bin" / "check_config.py"
TEMPLATES_DIR = ROOT / "examples" / "metadata"
TEMPLATES = ("paired", "time_course_irregular", "survival_right_censored")


def read_tsv(path):
    with open(path, "r", encoding="utf-8-sig", newline="") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    return [h.strip() for h in rows[0]], rows[1:]


def load_template_config(name):
    path = TEMPLATES_DIR / name / "config.yaml"
    return yaml.safe_load(path.read_text(encoding="utf-8"))


def run_check_config(*args):
    return subprocess.run(
        [sys.executable, str(CHECK_CONFIG), *map(str, args)],
        cwd=ROOT,
        capture_output=True,
        text=True,
        encoding="utf-8",
    )


def write_metadata_variant(tmp, name, samples_transform=None, config_transform=None):
    """Copy a template config in tmp with transformed samples/config."""
    template_dir = TEMPLATES_DIR / name
    cfg = load_template_config(name)
    lines = (template_dir / "samples.tsv").read_text(encoding="utf-8").splitlines()
    if samples_transform is not None:
        lines = samples_transform(lines)
    samples_path = tmp / f"{name}_samples.tsv"
    samples_path.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
    cfg["samples"] = samples_path.as_posix()
    if config_transform is not None:
        config_transform(cfg)
    cfg_path = tmp / f"{name}_config.yaml"
    cfg_path.write_text(yaml.safe_dump(cfg, sort_keys=False), encoding="utf-8")
    return cfg_path


class MetadataTemplateFilesTests(unittest.TestCase):
    def test_templates_and_docs_exist(self):
        self.assertTrue((TEMPLATES_DIR / "README.md").exists())
        readme = (ROOT / "README.md").read_text(encoding="utf-8")
        self.assertIn("examples/metadata/", readme)
        for name in TEMPLATES:
            tdir = TEMPLATES_DIR / name
            for rel in ("samples.tsv", "counts.tsv", "config.yaml"):
                self.assertTrue((tdir / rel).is_file(), f"{name}/{rel}")
            self.assertIn(f"examples/metadata/{name}/", readme)

    def test_samples_and_counts_are_self_consistent_and_synthetic(self):
        for name in TEMPLATES:
            with self.subTest(template=name):
                header, rows = read_tsv(TEMPLATES_DIR / name / "samples.tsv")
                self.assertEqual(header[0], "Sample names")
                samples = [r[0].strip() for r in rows if r and r[0].strip()]
                self.assertEqual(len(samples), len(set(samples)))
                self.assertTrue(all(s.startswith("SYN-") for s in samples))
                self.assertFalse(any("," in s for s in samples))

                cheader, crows = read_tsv(TEMPLATES_DIR / name / "counts.tsv")
                self.assertEqual(cheader[0], "gene_id")
                self.assertEqual(cheader[1:], samples)
                self.assertGreaterEqual(len(crows), 4)
                for row in crows:
                    self.assertTrue(row[0].startswith("SYN_GENE_"))
                    self.assertEqual(len(row), len(cheader))
                    for value in row[1:]:
                        self.assertRegex(value, r"^\d+$")

                cfg = load_template_config(name)
                self.assertEqual(cfg["samples"], f"examples/metadata/{name}/samples.tsv")
                self.assertEqual(cfg["counts"]["table"], f"examples/metadata/{name}/counts.tsv")
                self.assertTrue((ROOT / cfg["samples"]).is_file())
                self.assertTrue((ROOT / cfg["counts"]["table"]).is_file())


class MetadataTemplateValidationTests(unittest.TestCase):
    def test_template_configs_validate_without_warnings(self):
        for name in TEMPLATES:
            with self.subTest(template=name):
                cfg = copy.deepcopy(load_template_config(name))
                report = validate_workflow_config(cfg, ROOT)
                self.assertTrue(report["valid"])
                self.assertEqual(report["warnings"], [])
                statuses = {c["name"]: c["status"] for c in report["checks"]}
                self.assertEqual(statuses["paired_config"], "passed")
                self.assertEqual(statuses["models_and_samples"], "passed")
                if name == "paired":
                    self.assertEqual(report["effective_design"]["paired"]["subject_column"], "Subject")
                elif name == "time_course_irregular":
                    self.assertEqual(statuses["time_course_config"], "passed")
                    self.assertEqual(statuses["time_course_metadata"], "passed")
                    self.assertEqual(report["effective_design"]["time_course"]["time_column"], "time_days")
                    self.assertEqual(report["effective_design"]["time_course"]["time_unit"], "days")
                elif name == "survival_right_censored":
                    self.assertEqual(statuses["survival_config"], "passed")
                    self.assertEqual(statuses["survival_metadata"], "passed")
                    self.assertEqual(report["effective_design"]["survival"]["event_column"], "event_status")
                    self.assertEqual(report["effective_design"]["survival"]["event_codes"], [1])
                    self.assertEqual(report["effective_design"]["survival"]["censor_codes"], [0])

    def test_templates_correspond_to_runnable_fixture_configs(self):
        for name in TEMPLATES:
            with self.subTest(template=name):
                cfg = copy.deepcopy(load_template_config(name))
                plan = build_analysis_plan(cfg, ROOT)
                validate_analysis_plan(plan)
                if name == "paired":
                    self.assertEqual(plan["inputs"]["paired"]["subject_column"], "Subject")
                    self.assertEqual(plan["inputs"]["paired"]["condition_column"], "Condition")
                    self.assertTrue(plan["steps"]["modern_de"]["enabled"])
                    self.assertTrue(plan["steps"]["qc"]["enabled"])
                elif name == "time_course_irregular":
                    self.assertTrue(plan["steps"]["time_course"]["enabled"])
                    self.assertNotIn("time_course", plan["skip_reasons"])
                    self.assertEqual(plan["inputs"]["time_course"]["time_column"], "time_days")
                    self.assertEqual(plan["inputs"]["time_course"]["time_unit"], "days")
                elif name == "survival_right_censored":
                    self.assertTrue(plan["steps"]["survival"]["enabled"])
                    self.assertNotIn("survival", plan["skip_reasons"])
                    self.assertEqual(plan["inputs"]["survival"]["time_column"], "time_days")
                    self.assertEqual(plan["inputs"]["survival"]["event_codes"], [1])
                    self.assertEqual(plan["inputs"]["survival"]["censor_codes"], [0])

    def test_template_records_validate_with_real_metadata_validators(self):
        # Irregular time-course: numeric 0/2/11 schedule, repeated subjects,
        # balanced groups and no exclusions/warnings.
        tc_cfg = load_template_config("time_course_irregular")
        header, rows = read_tsv(TEMPLATES_DIR / "time_course_irregular" / "samples.tsv")
        resolved, errs = resolve_time_course_config(tc_cfg["time_course"])
        self.assertEqual(errs, [])
        res = validate_time_course_rows(header, rows, resolved)
        summary = res["summary"]
        self.assertEqual(summary["n_rows"], 12)
        self.assertEqual(summary["n_model_valid"], 12)
        self.assertEqual(summary["observed_timepoints"], [0.0, 2.0, 11.0])
        self.assertEqual(summary["n_repeated_subjects"], 4)
        self.assertEqual(summary["n_issues"], 0)

        # Right-censored survival: explicit 1/0 coding, 8 events / 4 censored.
        sv_cfg = load_template_config("survival_right_censored")
        header, rows = read_tsv(TEMPLATES_DIR / "survival_right_censored" / "samples.tsv")
        res_sv = validate_survival_rows(header, rows, sv_cfg["survival"])
        s = res_sv["summary"]
        self.assertEqual(s["n_rows"], 12)
        self.assertEqual(s["n_gene_included"], 12)
        self.assertEqual(s["n_events_gene"], 8)
        self.assertEqual(s["n_censored_gene"], 4)
        self.assertEqual(s["n_issues"], 0)

    def test_check_config_cli_validates_templates(self):
        expectations = {
            "paired": "paired_config: passed (configured: subject_column='Subject'",
            "time_course_irregular": "time_course_metadata: passed",
            "survival_right_censored": "survival_metadata: passed",
        }
        for name in TEMPLATES:
            with self.subTest(template=name):
                r = run_check_config(TEMPLATES_DIR / name / "config.yaml")
                self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
                self.assertIn("OK:", r.stdout)
                self.assertIn(expectations[name], r.stdout)
                # Templates also work as replacement overrides over config.yaml.
                r_merged = run_check_config(
                    ROOT / "config" / "config.yaml",
                    "--configfile", TEMPLATES_DIR / name / "config.yaml",
                )
                self.assertEqual(r_merged.returncode, 0, r_merged.stdout + r_merged.stderr)
                self.assertIn("override mode: replacement_experiment", r_merged.stdout)


class MetadataOnboardingErrorTests(unittest.TestCase):
    def test_paired_missing_or_conflicting_metadata_reported(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)

            def drop_subject_column(lines):
                out = []
                for line in lines:
                    cells = line.split("\t")
                    out.append("\t".join([cells[0]] + cells[2:]))
                return out

            cfg_path = write_metadata_variant(
                tmp, "paired", samples_transform=drop_subject_column
            )
            r = run_check_config(cfg_path)
            self.assertEqual(r.returncode, 1)
            self.assertIn("paired.subject_column", r.stderr)
            self.assertIn("not found in samples table", r.stderr)

            def blank_subject(lines):
                cells = lines[3].split("\t")
                cells[1] = "NA"
                lines = list(lines)
                lines[3] = "\t".join(cells)
                return lines

            cfg_path2 = write_metadata_variant(
                tmp, "paired", samples_transform=blank_subject
            )
            r2 = run_check_config(cfg_path2)
            self.assertEqual(r2.returncode, 1)
            self.assertIn("missing/invalid subject ID", r2.stderr)
            self.assertIn("SYN-P02-control", r2.stderr)

    def test_time_course_missing_conflicting_and_record_issues_reported(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)

            def drop_time_column(lines):
                out = []
                for line in lines:
                    cells = line.split("\t")
                    out.append("\t".join([cells[0]] + cells[2:]))
                return out

            cfg_path = write_metadata_variant(
                tmp, "time_course_irregular", samples_transform=drop_time_column
            )
            r = run_check_config(cfg_path)
            self.assertEqual(r.returncode, 1)
            self.assertIn("time_course", r.stderr)
            self.assertIn("not found in the samples table", r.stderr)

            # Explicit subject conflict between time_course and paired.
            def conflict_paired(cfg):
                cfg["paired"] = {"subject_column": "OtherSubject"}

            cfg_conflict = write_metadata_variant(
                tmp, "time_course_irregular", config_transform=conflict_paired
            )
            r_conflict = run_check_config(cfg_conflict)
            self.assertEqual(r_conflict.returncode, 1)
            self.assertIn("conflicts with `paired.subject_column`", r_conflict.stderr)

            # Record-level non-numeric time is an explicit warning (not inferred
            # or imputed) and the affected record is excluded.
            def non_numeric_time(lines):
                cells = lines[1].split("\t")
                cells[1] = "two"
                lines = list(lines)
                lines[1] = "\t".join(cells)
                return lines

            cfg_warn = write_metadata_variant(
                tmp, "time_course_irregular", samples_transform=non_numeric_time
            )
            r_warn = run_check_config(cfg_warn)
            self.assertEqual(r_warn.returncode, 0, r_warn.stdout + r_warn.stderr)
            self.assertIn("time_course_non_numeric_time", r_warn.stdout)

    def test_survival_missing_conflicting_codes_and_record_issue_reported(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)

            def drop_event_column(lines):
                out = []
                for line in lines:
                    cells = line.split("\t")
                    out.append("\t".join(cells[:2] + cells[3:]))
                return out

            cfg_path = write_metadata_variant(
                tmp, "survival_right_censored", samples_transform=drop_event_column
            )
            r = run_check_config(cfg_path)
            self.assertEqual(r.returncode, 1)
            self.assertIn("survival", r.stderr)
            self.assertIn("not found in the samples table", r.stderr)

            def overlap(cfg):
                cfg["survival"]["censor_codes"] = [1]

            cfg_overlap = write_metadata_variant(
                tmp, "survival_right_censored", config_transform=overlap
            )
            r_overlap = run_check_config(cfg_overlap)
            self.assertEqual(r_overlap.returncode, 1)
            self.assertIn("overlap", r_overlap.stderr)

            def missing_event_code(cfg):
                cfg["survival"].pop("event_codes", None)

            cfg_missing = write_metadata_variant(
                tmp, "survival_right_censored", config_transform=missing_event_code
            )
            r_missing = run_check_config(cfg_missing)
            self.assertEqual(r_missing.returncode, 1)
            self.assertIn("event_codes", r_missing.stderr)

            # Unknown event code excludes that record with an explicit warning;
            # the remaining 11 valid records / 7 events still pass thresholds.
            def unknown_code(lines):
                cells = lines[1].split("\t")
                cells[2] = "9"
                lines = list(lines)
                lines[1] = "\t".join(cells)
                return lines

            cfg_warn = write_metadata_variant(
                tmp, "survival_right_censored", samples_transform=unknown_code
            )
            r_warn = run_check_config(cfg_warn)
            self.assertEqual(r_warn.returncode, 0, r_warn.stdout + r_warn.stderr)
            self.assertIn("survival_unknown_event_code", r_warn.stdout)


if __name__ == "__main__":
    unittest.main()
