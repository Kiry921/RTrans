"""Characterization tests for representative benchmark calibration (#34)."""
from __future__ import annotations

import copy
import csv
import json
import sys
import unittest
import yaml

from helpers import ROOT

sys.path.insert(0, str(ROOT / "benchmarks"))
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

import run_fixture as rf  # noqa: E402
from config_validation import validate_workflow_config  # noqa: E402


class ResourceCalibrationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.defaults_data, cls.defaults = rf.load_resource_defaults()
        cls.baseline_path = (
            ROOT / "benchmarks" / "baselines" / "representative_measured_2026-12-20.yaml"
        )
        cls.baseline = yaml.safe_load(cls.baseline_path.read_text(encoding="utf-8"))
        raw_dir = ROOT / "docs" / "validation" / "representative_workload"
        cls.raw_dir = raw_dir
        with open(raw_dir / "benchmark_by_rule.tsv", encoding="utf-8") as fh:
            cls.rows = list(csv.DictReader(fh, delimiter="\t"))

    def test_resource_defaults_calibration_block_and_baseline_are_consistent(self):
        self.assertEqual(self.defaults_data["status"], "measured_conservative")
        cal = self.defaults_data["calibration"]
        self.assertEqual(cal["profile"], "representative")
        self.assertEqual(cal["baseline"],
                         "benchmarks/baselines/representative_measured_2026-12-20.yaml")
        self.assertEqual(cal["report"],
                         "docs/validation/representative_workload_summary.md")
        self.assertTrue((ROOT / cal["report"]).is_file())
        self.assertEqual(cal["defaults_policy"], "retained_conservative_requests")
        self.assertEqual(cal["recommended_changes"], "none")

        self.assertEqual(self.baseline["status"], "measured")
        self.assertEqual(self.baseline["profile"], "representative")
        self.assertEqual(self.baseline["summary_status"], "ok")
        self.assertEqual(self.baseline["unattributable_job_count"], 0)
        self.assertEqual(self.baseline["excluded_job_count"], 0)
        peaks = [
            float(r["peak_rss_mb"])
            for r in self.rows
            if r["peak_rss_mb"] not in ("NA", "")
        ]
        self.assertEqual(len(peaks), len(self.rows) - 3)  # 3 short jobs have NA
        self.assertAlmostEqual(max(peaks), float(cal["measured_peak_rss_mb_max"]), places=2)
        self.assertEqual(cal["measured_peak_rule"], "modern_de_de")
        self.assertEqual(self.baseline["rules"]["modern_de_de"]["peak_rss_mb"], max(peaks))

        # Existing conservative defaults were retained (not lowered).
        self.assertEqual(self.defaults["modern_de_de"]["mem_mb"]["default"], 16000)
        self.assertEqual(self.defaults["enrichplot_viz"]["mem_mb"]["default"], 12000)
        self.assertEqual(self.defaults["report"]["mem_mb"]["default"], 8000)
        self.assertLessEqual(float(cal["measured_peak_rss_mb_max"]), 1000.0)

        manifest = json.loads(
            (self.raw_dir / "benchmark_summary.manifest.json").read_text(encoding="utf-8")
        )
        self.assertEqual(manifest["status"], "ok")
        self.assertEqual(manifest["unattributable_job_count"], 0)
        self.assertEqual(manifest["excluded_job_count"], 0)

    def test_representative_profile_is_larger_scale_and_valid(self):
        profile, path = rf.load_profile("representative")
        self.assertEqual(profile["name"], "representative")
        self.assertEqual(len(profile["samples"]), 24)
        self.assertEqual(len(profile["models"]), 3)
        self.assertEqual(profile["n_genes"], 2000)
        self.assertEqual(profile["features"],
                         ["deseq2", "limma_voom", "limma_trend", "plots"])
        counts = {}
        for row in profile["samples"]:
            for model in profile["models"]:
                counts.setdefault(model["name"], {})[row[model["name"]]] = (
                    counts.setdefault(model["name"], {}).get(row[model["name"]], 0) + 1
                )
        for model in profile["models"]:
            levels = counts[model["name"]]
            self.assertEqual(len(levels), 2, model["name"])
            self.assertEqual(set(levels.values()), {12}, model["name"])
        self.assertTrue(path.is_file())

    def test_resources_mem_mb_is_deprecated_backward_compatible(self):
        schema = yaml.safe_load(
            (ROOT / "workflow" / "schemas" / "config.schema.yaml").read_text(encoding="utf-8")
        )
        mem = schema["properties"]["resources"]["properties"]["mem_mb"]
        self.assertTrue(mem["deprecated"])
        self.assertIn("per-step", mem["description"])
        cfg = yaml.safe_load((ROOT / "config" / "config.yaml").read_text(encoding="utf-8"))
        self.assertNotIn("mem_mb", cfg.get("resources", {}))
        report = validate_workflow_config(copy.deepcopy(cfg), ROOT)
        codes = {w.get("code") for w in report["warnings"] if isinstance(w, dict)}
        self.assertNotIn("resources_mem_mb_deprecated", codes)

        legacy = copy.deepcopy(cfg)
        legacy.setdefault("resources", {})["mem_mb"] = 8000
        legacy_report = validate_workflow_config(legacy, ROOT)
        legacy_codes = {
            w.get("code") for w in legacy_report["warnings"] if isinstance(w, dict)
        }
        self.assertIn("resources_mem_mb_deprecated", legacy_codes)
        self.assertTrue(legacy_report["valid"])
        converter = (ROOT / "bin" / "rtrans-params-to-yaml.py").read_text(encoding="utf-8")
        self.assertNotIn('"mem_mb": 8000', converter)


if __name__ == "__main__":
    unittest.main()
