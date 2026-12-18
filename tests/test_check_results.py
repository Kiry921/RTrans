import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import yaml

from helpers import ROOT

CHECK = ROOT / "bin" / "check_results.py"


def run_check(*args):
    return subprocess.run([sys.executable, str(CHECK), *map(str, args)],
                          capture_output=True, text=True)


def write_manifest(base_dir: Path, step: str, model: str, files: dict):
    base_dir.mkdir(parents=True, exist_ok=True)
    listed, sizes = [], {}
    for rel, content in files.items():
        p = base_dir / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        with open(p, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(content)
        listed.append(rel)
        sizes[rel] = p.stat().st_size
    manifest = {
        "step": step, "model": model, "files": listed,
        "file_sizes": sizes, "status": "ok",
    }
    (base_dir / f"{step}.manifest.json").write_text(json.dumps(manifest), encoding="utf-8")


class CheckResultsTests(unittest.TestCase):
    def test_expected_enrichplot_requires_enabled_modern_de(self):
        import importlib.util
        spec = importlib.util.spec_from_file_location(
            "check_results_module", ROOT / "bin" / "check_results.py")
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        cfg = {
            "models": [{"name": "M1", "slug": "m1"}],
            "steps": {
                "prepare": False, "de": False, "heatmaps": False, "indetails": False,
                "kegg_viz": False, "enrichment": {}, "expression_profiles": {},
                "summaries": False, "wgcna": False, "modern_de": False,
                "enrichplot_viz": True, "reports": False,
            },
        }
        model_steps, _, _ = mod.expected_from_config(cfg)
        self.assertNotIn("modern", model_steps["m1"])
        self.assertNotIn("enrichplot", model_steps["m1"],
                         "enrichplot must not be expected when modern_de is disabled")

        cfg["steps"]["modern_de"] = True
        model_steps, _, _ = mod.expected_from_config(cfg)
        self.assertIn("modern", model_steps["m1"])
        self.assertIn("enrichplot", model_steps["m1"])

        cfg["steps"]["enrichplot_viz"] = False
        model_steps, _, _ = mod.expected_from_config(cfg)
        self.assertIn("modern", model_steps["m1"])
        self.assertNotIn("enrichplot", model_steps["m1"])

    def test_qc_manifest_expected_by_default_and_when_enabled(self):
        import importlib.util
        spec = importlib.util.spec_from_file_location(
            "check_results_module_qc", ROOT / "bin" / "check_results.py")
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        cfg = {
            "models": [{"name": "M1", "slug": "m1"}],
            "steps": {
                "prepare": False, "de": False, "heatmaps": False, "indetails": False,
                "kegg_viz": False, "enrichment": {}, "expression_profiles": {},
                "summaries": False, "wgcna": False, "modern_de": False,
                "enrichplot_viz": False, "reports": False,
            },
        }
        _, top_manifests, _ = mod.expected_from_config(cfg)
        self.assertIn(("(qc)", "qc/qc.manifest.json"), top_manifests,
                      "steps.qc defaults to true")
        cfg["steps"]["qc"] = True
        _, top_manifests, _ = mod.expected_from_config(cfg)
        self.assertIn(("(qc)", "qc/qc.manifest.json"), top_manifests)
        cfg["steps"]["qc"] = False
        _, top_manifests, _ = mod.expected_from_config(cfg)
        self.assertNotIn(("(qc)", "qc/qc.manifest.json"), top_manifests,
                         "steps.qc: false disables the QC expectation")

    def test_scan_mode_integrity_checks(self):
        with tempfile.TemporaryDirectory() as td:
            res = Path(td) / "results"
            step_dir = res / "models" / "m1" / "modern"
            write_manifest(step_dir, "modern_de", "m1", {"a.tsv": "gene\tx\nA\t1\n"})
            r = run_check("--results", res)
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)

            stale = step_dir / "stale.tsv"
            stale.write_text("old\n", encoding="utf-8")
            r = run_check("--results", res)
            self.assertEqual(r.returncode, 1)
            self.assertIn("stale", r.stdout)
            stale.unlink()

            (step_dir / "a.tsv").write_text("changed content longer\n", encoding="utf-8")
            r = run_check("--results", res)
            self.assertEqual(r.returncode, 1)
            self.assertIn("changed size", r.stdout)

    def test_config_mode_expected_manifests_reports_and_wgcna(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            res = tmp / "results"
            model_dir = res / "models" / "m1"
            write_manifest(model_dir / "modern", "modern_de", "m1", {"de.tsv": "gene\tx\nA\t1\n"})
            reports_dir = model_dir / "report"
            reports_dir.mkdir(parents=True)
            (reports_dir / "model_report.html").write_text("<html>ok</html>", encoding="utf-8")
            (res / "reports").mkdir(parents=True)
            (res / "reports" / "summary_report.html").write_text("<html>ok</html>", encoding="utf-8")

            cfg = {
                "species": "human",
                "organism": "human",
                "results_dir": str(res),
                "log_dir": str(tmp / "logs"),
                "counts": {"dir": "counts", "suffix": ".txt", "table": None},
                "samples": "samples.tsv",
                "models": [{"name": "M1", "slug": "m1"}],
                "steps": {
                    "prepare": False, "de": False, "heatmaps": False, "indetails": False,
                    "kegg_viz": False, "enrichment": {}, "expression_profiles": {},
                    "summaries": False, "wgcna": False, "modern_de": True,
                    "enrichplot_viz": False, "qc": False, "reports": True,
                },
            }
            cfg_path = tmp / "config.yaml"
            cfg_path.write_text(yaml.safe_dump(cfg), encoding="utf-8")
            r = run_check("--results", res, "--config", cfg_path)
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)

            # missing summary report html
            (res / "reports" / "summary_report.html").unlink()
            r = run_check("--results", res, "--config", cfg_path)
            self.assertEqual(r.returncode, 1)
            self.assertIn("missing report HTML", r.stdout)
            (res / "reports" / "summary_report.html").write_text("<html>ok</html>", encoding="utf-8")

            # WGCNA expected manifest missing, then present
            cfg["steps"]["wgcna"] = True
            cfg["wgcna_groups"] = "wgcna_groups.tsv"
            cfg_path.write_text(yaml.safe_dump(cfg), encoding="utf-8")
            r = run_check("--results", res, "--config", cfg_path)
            self.assertEqual(r.returncode, 1)
            self.assertIn("wgcna/wgcna.manifest.json", r.stdout)

            write_manifest(res / "wgcna", "wgcna", None, {"wgcna.tsv": "x\n"})
            r = run_check("--results", res, "--config", cfg_path)
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)


if __name__ == "__main__":
    unittest.main()
