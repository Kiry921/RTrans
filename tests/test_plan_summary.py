from __future__ import annotations

import json
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import yaml

from helpers import ROOT

RTRANS_PY = ROOT / "bin" / "rtrans.py"

BASE_STEPS = {
    "prepare": False,
    "de": False,
    "heatmaps": False,
    "indetails": False,
    "kegg_viz": False,
    "summaries": False,
    "wgcna": False,
    "modern_de": True,
    "de_comparison": False,
    "de_excel": False,
    "enrichplot_viz": False,
    "cross_model": False,
    "gene_families": False,
    "gene_lookup": False,
    "annotation_coverage": False,
    "qc": False,
    "run_manifest": True,
    "reports": False,
    "publication": False,
    "dashboard": False,
    "overview": False,
}


def _run_cli(args, *, cwd=None):
    return subprocess.run(
        [sys.executable, str(RTRANS_PY), *map(str, args)],
        capture_output=True,
        text=True,
        cwd=cwd,
    )


def _make_project(
    base: Path,
    *,
    steps=None,
    models=None,
    extra_cfg=None,
    results_dir="results",
    name="project",
):
    root = base / name
    (root / "config").mkdir(parents=True, exist_ok=True)
    (root / "workflow").mkdir(parents=True, exist_ok=True)
    shutil.copy(ROOT / "workflow" / "organisms.yaml", root / "workflow" / "organisms.yaml")
    (root / "counts").mkdir(parents=True, exist_ok=True)
    (root / "counts" / "s1.txt").write_text("gene_id\tcount\ng1\t1\n", encoding="utf-8")
    (root / "counts" / "s2.txt").write_text("gene_id\tcount\ng1\t2\n", encoding="utf-8")
    (root / "samples.tsv").write_text(
        "Sample names\tCondition\ns1\tcontrol\ns2\ttreat\n", encoding="utf-8"
    )
    (root / "samples_mirna.tsv").write_text(
        "Sample names\tCondition\ns1\tcontrol\ns2\ttreat\n", encoding="utf-8"
    )
    merged_steps = dict(BASE_STEPS)
    if steps:
        merged_steps.update(steps)
    cfg = {
        "species": "human",
        "organism": "human",
        "results_dir": results_dir,
        "samples": "samples.tsv",
        "counts": {
            "dir": "counts",
            "suffix": ".txt",
            "table": None,
            "fractional_policy": "reject",
            "cache": "auto",
        },
        "models": models or [{"name": "M1", "slug": "m1"}],
        "steps": merged_steps,
    }
    if extra_cfg:
        cfg.update(extra_cfg)
    cfg_path = root / "config" / "config.yaml"
    cfg_path.write_text(yaml.safe_dump(cfg, sort_keys=False), encoding="utf-8")
    return root, cfg_path, cfg


class PlanSummaryContentTests(unittest.TestCase):
    def test_minimal_config_summary_sections_and_skip_reasons(self):
        with tempfile.TemporaryDirectory() as td:
            root, cfg_path, _cfg = _make_project(Path(td))
            proc = _run_cli(["plan", "--root", root, "--config", cfg_path, "--summary"])
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            text = proc.stdout
            self.assertTrue(text.endswith("\n"))
            self.assertFalse((root / "results" / "analysis_plan.json").exists())
            self.assertFalse((root / "results").exists())
            for fragment in (
                "# RTrans analysis plan summary",
                "- Schema version: 1",
                "Organism: human (profile=human, code=hsa,",
                "- Input mode: mrna (source=auto)",
                "## Models (1)",
                "- m1: name=M1",
                "## Inputs",
                "- Samples table: samples.tsv",
                "## Dataset",
                "- Samples: 2",
                "## Modern DE",
                "Features: deseq2, limma_voom",
                "Gene sets: H",
                "## Large dataset policy",
                "- Reason code: not_configured",
                "## Model overrides",
                "- Configured: false",
                "## Warnings",
                "- none",
                "## Steps (",
                "| modern_de | enabled |",
                "| reports | disabled |",
                "| peaks_de | opt-in (not configured) |",
                "| survival | opt-in (not configured) |",
                "## Expected outputs",
                "Reports: none (reports: disabled_by_config",
                "Run manifest: run_manifest.json",
                "## Suggested next commands",
                "rtrans validate",
                "rtrans run --dry-run --cores 1",
                "rtrans run --cores <N>",
                "rtrans plan",
            ):
                self.assertIn(fragment, text, fragment)
            # Disabled steps are listed with explicit reason codes/details.
            self.assertIn("disabled_by_config", text)

    def test_opt_in_config_blocks_reported_with_outputs(self):
        extra = {
            "peaks_de": {"peak_table": "peaks.tsv", "gtf": "genes.gtf"},
            "unwanted_variation": {"factors_file": "uv.tsv"},
            "advanced_clustering": {"enabled": True},
            "survival": {"time_column": "time", "event_column": "event"},
            "time_course": {"time_column": "time"},
            "batch_sensitivity": {"effect": "batch"},
            "merged_models": [{"id": "m", "members": []}],
        }
        with tempfile.TemporaryDirectory() as td:
            root, cfg_path, _cfg = _make_project(Path(td), extra_cfg=extra)
            proc = _run_cli(["plan", "--root", root, "--config", cfg_path, "--summary"])
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            text = proc.stdout
            for step in (
                "peaks_de",
                "unwanted_variation",
                "advanced_clustering",
                "survival",
                "time_course",
                "batch_sensitivity",
                "merged_models",
            ):
                self.assertIn(f"| {step} | enabled |", text, step)
            self.assertIn("peaks_de/peaks_de.manifest.json", text)
            self.assertIn("unwanted_variation/unwanted_variation.manifest.json", text)
            self.assertIn("advanced_clustering/advanced_clustering.manifest.json", text)

    def test_model_overrides_input_mode_large_dataset_and_warnings(self):
        extra = {
            "input_type": "mirna",
            "models": [
                {"name": "M1", "slug": "m1"},
                {"name": "M2", "slug": "m2"},
            ],
            "modern_de": {
                "features": ["deseq2", "limma_voom", "plots"],
                "gene_sets": ["H"],
            },
            "model_overrides": {
                "m1": {},
                "m2": {"modern_de": {"features": ["deseq2", "plots"], "gene_sets": "H,go_bp"}},
            },
            "large_dataset": {"mode": "auto", "thresholds": {"min_samples": 1}},
        }
        with tempfile.TemporaryDirectory() as td:
            root, cfg_path, _cfg = _make_project(Path(td), extra_cfg=extra)
            proc = _run_cli(["plan", "--root", root, "--config", cfg_path, "--summary"])
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            text = proc.stdout
            self.assertIn("- Input mode: mirna (source=explicit)", text)
            self.assertIn("## Input mode", text)
            self.assertIn("- Mode: mirna", text)
            self.assertIn("Skipped features", text)
            self.assertIn("- Configured: true", text)
            self.assertIn("m2: changed_keys=modern_de.features, modern_de.gene_sets", text)
            self.assertIn("override_sha256=", text)
            self.assertIn("provenance_sha256=", text)
            self.assertIn("m1: changed_keys=(none)", text)
            # large_dataset auto activation is reflected in policy and warnings.
            self.assertIn("- Mode: auto", text)
            self.assertIn("- Active: true", text)
            self.assertIn("- Reason code: auto_threshold_reached", text)
            self.assertIn("- Triggered thresholds: n_samples", text)
            self.assertIn("large_dataset: bounded reporting is active", text)
            self.assertIn("model_overrides: ", text)
            self.assertIn("model_overrides.m1 is an empty mapping", text)
            self.assertIn("empty_model_override", text)

    def test_enabled_reports_and_workbooks_and_disabled_steps(self):
        with tempfile.TemporaryDirectory() as td:
            root, cfg_path, _cfg = _make_project(
                Path(td),
                steps={"reports": True, "de_excel": True},
            )
            proc = _run_cli(["plan", "--root", root, "--config", cfg_path, "--summary"])
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            text = proc.stdout
            self.assertIn("Reports (2):", text)
            self.assertIn(
                "m1: models/m1/report/model_report.html",
                text,
            )
            self.assertIn("(summary): reports/summary_report.html", text)
            self.assertIn("Workbooks (2):", text)
            self.assertIn("models/m1/de_excel/de_excel.xlsx", text)
            self.assertIn("de_excel/de_excel.xlsx", text)
            self.assertIn("models/m1/modern/modern_de.manifest.json", text)
            self.assertNotIn("| reports | disabled |", text)


class PlanSummaryContractTests(unittest.TestCase):
    def test_deterministic_readonly_and_out_file(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            root, cfg_path, _cfg = _make_project(tmp)
            results = root / "results"
            results.mkdir()
            sentinel_plan = results / "analysis_plan.json"
            sentinel_plan.write_text('{"sentinel": true}\n', encoding="utf-8")
            before = sorted(p.relative_to(root).as_posix() for p in root.rglob("*"))

            first = _run_cli(["plan", "--root", root, "--config", cfg_path, "--summary"])
            second = _run_cli(["plan", "--root", root, "--config", cfg_path, "--summary"])
            self.assertEqual(first.returncode, 0, first.stderr)
            self.assertEqual(second.returncode, 0, second.stderr)
            self.assertEqual(first.stdout, second.stdout)
            self.assertEqual(sentinel_plan.read_text(encoding="utf-8"), '{"sentinel": true}\n')
            after = sorted(p.relative_to(root).as_posix() for p in root.rglob("*"))
            self.assertEqual(before, after)

            out = tmp / "review" / "plan_summary.md"
            saved = _run_cli(
                ["plan", "--root", root, "--config", cfg_path, "--summary", "--out", out]
            )
            self.assertEqual(saved.returncode, 0, saved.stderr)
            self.assertEqual(saved.stdout, first.stdout)
            self.assertTrue(out.is_file())
            self.assertEqual(out.read_text(encoding="utf-8"), first.stdout)
            self.assertEqual(sentinel_plan.read_text(encoding="utf-8"), '{"sentinel": true}\n')

            stdout_only = _run_cli(
                ["plan", "--root", root, "--config", cfg_path, "--summary", "--stdout"]
            )
            self.assertEqual(stdout_only.returncode, 0, stdout_only.stderr)
            self.assertEqual(stdout_only.stdout, first.stdout)

            dash = _run_cli(
                ["plan", "--root", root, "--config", cfg_path, "--summary", "--out", "-"]
            )
            self.assertEqual(dash.returncode, 0, dash.stderr)
            self.assertEqual(dash.stdout, first.stdout)

            conflict = _run_cli(
                ["plan", "--root", root, "--config", cfg_path, "--summary", "--json"]
            )
            self.assertEqual(conflict.returncode, 1)
            self.assertIn("--json", json.loads(conflict.stdout)["error"])

            conflict2 = _run_cli(
                [
                    "plan",
                    "--root",
                    root,
                    "--config",
                    cfg_path,
                    "--summary",
                    "--out",
                    tmp / "x.md",
                    "--stdout",
                ]
            )
            self.assertEqual(conflict2.returncode, 1)
            self.assertIn("--stdout", conflict2.stderr)

            conflict3 = _run_cli(
                ["plan", "--root", root, "--config", cfg_path, "--summary", "--format", "yaml"]
            )
            self.assertEqual(conflict3.returncode, 1)
            self.assertIn("--format", conflict3.stderr)

    def test_format_json_yaml_and_help_and_bad_format(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            root, cfg_path, _cfg = _make_project(tmp)

            ref = _run_cli(["plan", "--root", root, "--config", cfg_path, "--stdout"])
            self.assertEqual(ref.returncode, 0, ref.stderr)
            plan = json.loads(ref.stdout)
            self.assertEqual(plan["schema_version"], 1)
            self.assertIn("steps", plan)
            self.assertIn("skip_reasons", plan)

            fmt_json = _run_cli(
                ["plan", "--root", root, "--config", cfg_path, "--format", "json", "--stdout"]
            )
            self.assertEqual(fmt_json.returncode, 0, fmt_json.stderr)
            self.assertEqual(json.loads(fmt_json.stdout), plan)

            summary = _run_cli(
                ["plan", "--root", root, "--config", cfg_path, "--format", "summary"]
            )
            explicit_summary = _run_cli(["plan", "--root", root, "--config", cfg_path, "--summary"])
            self.assertEqual(summary.returncode, 0, summary.stderr)
            self.assertEqual(summary.stdout, explicit_summary.stdout)

            as_yaml = _run_cli(["plan", "--root", root, "--config", cfg_path, "--format", "yaml"])
            self.assertEqual(as_yaml.returncode, 0, as_yaml.stderr)
            self.assertEqual(yaml.safe_load(as_yaml.stdout), plan)
            self.assertFalse((root / "results" / "analysis_plan.json").exists())

            yaml_out = tmp / "plan.yaml"
            yaml_saved = _run_cli(
                [
                    "plan",
                    "--root",
                    root,
                    "--config",
                    cfg_path,
                    "--format",
                    "yaml",
                    "--out",
                    yaml_out,
                ]
            )
            self.assertEqual(yaml_saved.returncode, 0, yaml_saved.stderr)
            self.assertEqual(yaml.safe_load(yaml_saved.stdout), plan)
            self.assertEqual(yaml.safe_load(yaml_out.read_text(encoding="utf-8")), plan)

            # Default JSON file contract is unchanged.
            default_proc = _run_cli(["plan", "--root", root, "--config", cfg_path])
            self.assertEqual(default_proc.returncode, 0, default_proc.stderr)
            self.assertIn("Wrote", default_proc.stdout)
            plan_file = root / "results" / "analysis_plan.json"
            self.assertTrue(plan_file.is_file())
            self.assertEqual(json.loads(plan_file.read_text(encoding="utf-8")), plan)

            # --json contract unchanged: plan JSON to stdout without "Wrote".
            json_flag = _run_cli(["plan", "--root", root, "--config", cfg_path, "--json"])
            self.assertEqual(json_flag.returncode, 0, json_flag.stderr)
            self.assertEqual(json.loads(json_flag.stdout), plan)
            self.assertNotIn("Wrote", json_flag.stdout)

            help_proc = _run_cli(["plan", "--help"])
            self.assertEqual(help_proc.returncode, 0, help_proc.stderr)
            for fragment in (
                "--summary",
                "--format",
                "summary",
                "json",
                "yaml",
                "Pre-run checklist:",
                "rtrans run --dry-run",
            ):
                self.assertIn(fragment, help_proc.stdout, fragment)

            bad = _run_cli(["plan", "--format", "xml"])
            self.assertEqual(bad.returncode, 1)
            self.assertIn("invalid choice", bad.stderr)
            missing_value = _run_cli(["plan", "--format"])
            self.assertEqual(missing_value.returncode, 1)
            self.assertTrue(missing_value.stderr)

            json_yaml = _run_cli(["plan", "--format", "yaml", "--json"])
            self.assertEqual(json_yaml.returncode, 1)
            self.assertFalse(json.loads(json_yaml.stdout)["ok"])


if __name__ == "__main__":
    unittest.main()
