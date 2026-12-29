"""Tests for issue #58 realistic/external validation artifacts and fixtures."""

from __future__ import annotations

import csv
import importlib.util
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from helpers import ROOT

FIXTURES = ROOT / "tests" / "fixtures" / "validation"
VALIDATION_DOCS = ROOT / "docs" / "validation"
BENCHMARKS = ROOT / "benchmarks"


def _load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with open(path, "r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


class ValidationFixtureTests(unittest.TestCase):
    def test_generated_fixtures_match_deterministic_generator(self):
        generator = _load_module(
            "rtrans_validation_fixtures", BENCHMARKS / "validation_fixtures.py"
        )
        self.assertEqual(generator.verify(FIXTURES), [])
        for rel in (
            "time_course/realistic_samples.tsv",
            "time_course/realistic_counts.tsv",
            "time_course/README.md",
            "featurecounts/annotation.tsv",
            "featurecounts/annotation_unversioned.tsv",
            "featurecounts/featurecounts_matrix.txt",
            "featurecounts/featurecounts_matrix_fractional.txt",
            "featurecounts/samples_mapping.tsv",
            "featurecounts/samples_mapping_tables.tsv",
            "featurecounts/per_sample/per_sample_1.txt",
            "featurecounts/per_sample/per_sample_6.txt",
            "power/scenarios.json",
        ):
            self.assertTrue((FIXTURES / rel).is_file(), rel)
        # Synthetic fixtures must be clearly marked not biological data.
        for rel in ("time_course/README.md", "featurecounts/README.md"):
            text = (FIXTURES / rel).read_text(encoding="utf-8")
            self.assertIn("not", text.lower())
            self.assertIn("biological data", text.lower())

    def test_time_course_realistic_fixture_shape(self):
        samples = _read_tsv(FIXTURES / "time_course" / "realistic_samples.tsv")
        self.assertEqual(len(samples), 24)
        self.assertEqual(len({row["subject_id"] for row in samples}), 8)
        self.assertEqual({row["group"] for row in samples}, {"A", "B"})
        self.assertEqual({row["time_days"] for row in samples}, {"0", "3", "14"})
        with open(
            FIXTURES / "time_course" / "realistic_counts.tsv",
            "r",
            encoding="utf-8",
            newline="",
        ) as fh:
            rows = list(csv.reader(fh, delimiter="\t"))
        self.assertEqual(len(rows), 201)
        self.assertEqual(len(rows[0]), 25)
        values = [int(cell) for row in rows[1:] for cell in row[1:]]
        self.assertEqual(len(values), 200 * 24)
        self.assertTrue(all(value >= 0 for value in values))
        self.assertGreater(sum(1 for value in values if value == 0), 0)
        self.assertTrue(any(row[0].startswith("SYNTC") for row in rows[1:]))


class PowerValidationArtifactTests(unittest.TestCase):
    def test_scenarios_cover_realistic_dispersion_effect_sample_sizes(self):
        payload = json.loads((FIXTURES / "power" / "scenarios.json").read_text(encoding="utf-8"))
        self.assertEqual(payload["kind"], "rtrans_power_validation_scenarios")
        scenarios = payload["scenarios"]
        self.assertEqual(len(scenarios), 8)
        designs = {s["design"] for s in scenarios}
        self.assertEqual(designs, {"two_group", "paired", "multi_group"})
        dispersions = sorted(s["dispersion"] for s in scenarios)
        self.assertLessEqual(min(dispersions), 0.02)
        self.assertGreaterEqual(max(dispersions), 0.3)
        ns = sorted(s["n_per_group"] for s in scenarios)
        self.assertLessEqual(min(ns), 6)
        self.assertGreaterEqual(max(ns), 30)
        for scenario in scenarios:
            self.assertGreaterEqual(scenario["simulations"], 1000)
            self.assertGreaterEqual(scenario["seed"], 0)

    def test_committed_power_validation_artifacts(self):
        summary = json.loads(
            (VALIDATION_DOCS / "power_validation_summary.json").read_text(encoding="utf-8")
        )
        self.assertEqual(summary["kind"], "rtrans_power_reference_validation")
        self.assertEqual(summary["status"], "experimental_validation")
        self.assertEqual(summary["summary"]["n_scenarios"], 8)
        self.assertEqual(summary["summary"]["n_analytic_applicable"], 7)
        self.assertEqual(summary["summary"]["n_within_acceptance"], 6)
        self.assertEqual(summary["summary"]["n_outside_acceptance"], 1)
        self.assertIn(
            "two_group_lowcount_pseudocount_n12",
            summary["summary"]["non_applicable_scenarios"],
        )
        self.assertIn(
            "two_group_highdisp_modfc_n16",
            summary["summary"]["outside_acceptance_scenarios"],
        )
        self.assertGreater(summary["summary"]["max_abs_discrepancy_applicable"], 0.0)
        rows = _read_tsv(VALIDATION_DOCS / "power_validation_results.tsv")
        self.assertEqual(len(rows), 8)
        for row in rows:
            self.assertIn("discrepancy_sim_minus_analytic", row)
            self.assertIn("rtrans_power", row)
            self.assertIn("acceptance_tolerance", row)
            self.assertNotEqual(row["rtrans_power"], "")
        report = (VALIDATION_DOCS / "power_validation_report.md").read_text(encoding="utf-8")
        self.assertIn("experimental validation", report)
        self.assertIn("Limits", report)

    def test_committed_server_power_reference_artifacts(self):
        summary = json.loads(
            (VALIDATION_DOCS / "power_server_reference.json").read_text(encoding="utf-8")
        )
        self.assertEqual(summary["kind"], "rtrans_power_server_reference")
        self.assertEqual(summary["status"], "experimental_validation")
        self.assertEqual(summary["summary"]["n_scenarios"], 8)
        self.assertEqual(summary["summary"]["n_with_rtrans"], 8)
        self.assertEqual(summary["summary"]["n_with_edger"], 8)
        self.assertIsNotNone(summary["software"]["edgeR"])
        rows = _read_tsv(VALIDATION_DOCS / "power_server_reference.tsv")
        self.assertEqual(len(rows), 8)
        for row in rows:
            self.assertIn("r_mc_power", row)
            self.assertIn("edger_power", row)
            self.assertIn("discrepancy_rtrans_minus_r_mc", row)
            self.assertIn("discrepancy_rtrans_minus_edger", row)
        report = (VALIDATION_DOCS / "power_server_reference_report.md").read_text(encoding="utf-8")
        self.assertIn("edgeR", report)
        self.assertIn("eimb2", report)
        self.assertIn("experimental validation", report)

    def test_power_validation_script_smoke(self):
        with tempfile.TemporaryDirectory() as td:
            out = Path(td) / "out"
            proc = subprocess.run(
                [
                    sys.executable,
                    str(BENCHMARKS / "power_reference_validation.py"),
                    "--scenarios",
                    str(FIXTURES / "power" / "scenarios.json"),
                    "--out-dir",
                    str(out),
                    "--simulations",
                    "100",
                ],
                cwd=ROOT,
                capture_output=True,
                text=True,
            )
            self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
            self.assertTrue((out / "power_validation_report.md").is_file())
            self.assertTrue((out / "power_validation_summary.json").is_file())
            self.assertTrue((out / "power_validation_results.tsv").is_file())
            payload = json.loads(
                (out / "power_validation_summary.json").read_text(encoding="utf-8")
            )
            self.assertEqual(payload["summary"]["n_scenarios"], 8)
            self.assertEqual(payload["simulations_override"], 100)


class FeatureCountsValidationArtifactTests(unittest.TestCase):
    def test_committed_featurecounts_validation_artifacts(self):
        summary = json.loads(
            (VALIDATION_DOCS / "counts_import_validation.json").read_text(encoding="utf-8")
        )
        self.assertEqual(summary["kind"], "rtrans_counts_import_validation")
        self.assertEqual(summary["status"], "experimental_validation")
        self.assertTrue(summary["summary"]["all_passed"])
        self.assertEqual(summary["summary"]["n_cases"], 8)
        cases = {case["case_id"]: case for case in summary["cases"]}
        for case_id in (
            "realistic_matrix",
            "realistic_tables",
            "annotation_version_mismatch",
            "fractional_reject_default",
            "fractional_round_explicit",
            "mixed_comment_versions",
            "ambiguous_annotation_duplicate",
            "extra_count_files_explicit",
        ):
            self.assertIn(case_id, cases)
            self.assertTrue(cases[case_id]["passed"], case_id)
        self.assertIn(
            "Version-suffix diagnostic",
            cases["annotation_version_mismatch"]["details"]["error_message"],
        )
        self.assertEqual(
            sorted(
                cases["mixed_comment_versions"]["details"]["featurecounts"]["versions_observed"]
            ),
            ["2.0.6", "2.0.8"],
        )
        rows = _read_tsv(VALIDATION_DOCS / "counts_import_validation.tsv")
        self.assertEqual(len(rows), 8)
        report = (VALIDATION_DOCS / "counts_import_validation_report.md").read_text(
            encoding="utf-8"
        )
        self.assertIn("experimental validation", report)
        self.assertIn("Limits", report)

    def test_featurecounts_validation_script_reruns_all_cases(self):
        with tempfile.TemporaryDirectory() as td:
            out = Path(td) / "out"
            proc = subprocess.run(
                [
                    sys.executable,
                    str(BENCHMARKS / "featurecounts_validation.py"),
                    "--out-dir",
                    str(out),
                ],
                cwd=ROOT,
                capture_output=True,
                text=True,
            )
            self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
            payload = json.loads(
                (out / "counts_import_validation.json").read_text(encoding="utf-8")
            )
            self.assertTrue(payload["summary"]["all_passed"])
            self.assertEqual(payload["summary"]["n_cases"], 8)
            self.assertTrue((out / "counts_import_validation.tsv").is_file())
            self.assertTrue((out / "counts_import_validation_report.md").is_file())

    def test_realistic_matrix_and_tables_import_equivalently(self):
        sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
        import counts_import as ci  # noqa: E402

        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            matrix_out = tmp / "matrix"
            tables_out = tmp / "tables"
            fixture = FIXTURES / "featurecounts"
            m_manifest = ci.import_counts(
                ci.ImportOptions(
                    source_format="featurecounts-matrix",
                    counts_path=fixture / "featurecounts_matrix.txt",
                    samples_path=fixture / "samples_mapping.tsv",
                    annotation_path=fixture / "annotation.tsv",
                    out_dir=matrix_out,
                )
            )
            t_manifest = ci.import_counts(
                ci.ImportOptions(
                    source_format="featurecounts-tables",
                    counts_path=fixture / "per_sample",
                    samples_path=fixture / "samples_mapping_tables.tsv",
                    annotation_path=fixture / "annotation.tsv",
                    out_dir=tables_out,
                )
            )
            self.assertEqual(
                m_manifest["counts"]["total_counts"],
                t_manifest["counts"]["total_counts"],
            )
            self.assertEqual(
                m_manifest["counts"]["genes_sha256"],
                t_manifest["counts"]["genes_sha256"],
            )
            self.assertEqual(
                (matrix_out / "samples.tsv").read_text(encoding="utf-8"),
                (tables_out / "samples.tsv").read_text(encoding="utf-8"),
            )
            for sample in ("CTRL_1", "TREAT_3"):
                self.assertEqual(
                    (matrix_out / "counts" / f"{sample}.txt").read_text(encoding="utf-8"),
                    (tables_out / "counts" / f"{sample}.txt").read_text(encoding="utf-8"),
                )
            self.assertEqual(m_manifest["annotation"]["n_annotation_genes_without_counts"], 2)
            self.assertEqual(m_manifest["source"]["featurecounts"]["tool_version"], "2.0.6")


class ValidationDocumentationTests(unittest.TestCase):
    def test_validation_docs_and_artifacts_wired_with_experimental_status(self):
        for rel in (
            "docs/time_course_validation.md",
            "docs/power_validation.md",
            "docs/featurecounts_validation.md",
            "docs/validation/README.md",
            "docs/validation/time_course_realistic_report.md",
            "docs/validation/time_course_realistic_metrics.tsv",
            "docs/validation/time_course_realistic_summary.json",
            "docs/validation/time_course_realistic_diagnostics.tsv",
            "docs/validation/power_validation_report.md",
            "docs/validation/power_validation_results.tsv",
            "docs/validation/power_validation_summary.json",
            "docs/validation/power_server_reference_report.md",
            "docs/validation/power_server_reference.tsv",
            "docs/validation/power_server_reference.json",
            "docs/validation/counts_import_validation_report.md",
            "docs/validation/counts_import_validation.tsv",
            "docs/validation/counts_import_validation.json",
            "benchmarks/validation_fixtures.py",
            "benchmarks/time_course_realistic_validation.R",
            "benchmarks/power_reference_validation.py",
            "benchmarks/power_reference_benchmark.R",
            "benchmarks/featurecounts_validation.py",
        ):
            self.assertTrue((ROOT / rel).is_file(), rel)
        for rel in (
            "docs/time_course_validation.md",
            "docs/power_validation.md",
            "docs/featurecounts_validation.md",
            "docs/validation/README.md",
        ):
            text = (ROOT / rel).read_text(encoding="utf-8")
            self.assertIn("issue #58", text, rel)
            self.assertIn("experimental", text.lower(), rel)
        time_course_summary = json.loads(
            (VALIDATION_DOCS / "time_course_realistic_summary.json").read_text(encoding="utf-8")
        )
        self.assertEqual(
            time_course_summary["kind"],
            "rtrans_time_course_realistic_validation",
        )
        self.assertEqual(time_course_summary["status"], "experimental_validation")
        self.assertEqual(time_course_summary["dataset"]["n_genes"], 200)
        self.assertEqual(time_course_summary["dataset"]["n_samples"], 24)
        self.assertGreaterEqual(time_course_summary["dataset"]["sensitivity_warnings"], 0)
        self.assertEqual(
            time_course_summary["sparse_diagnostics_summary"]["inferential_support"],
            "exploratory_only",
        )


if __name__ == "__main__":
    unittest.main()
