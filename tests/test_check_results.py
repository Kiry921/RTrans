import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import yaml

from helpers import ROOT, write_minimal_run_manifest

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
            write_manifest(model_dir / "de_comparison", "de_comparison", "m1",
                           {"de_method_pairs.tsv": "pair_id\n"})
            write_manifest(model_dir / "de_excel", "de_excel", "m1",
                           {"de_excel.xlsx": "xlsx-bytes\n"})
            write_manifest(res / "de_excel", "de_excel", None,
                           {"de_excel.xlsx": "joint-xlsx-bytes\n"})
            reports_dir = model_dir / "report"
            reports_dir.mkdir(parents=True)
            (reports_dir / "model_report.html").write_text("<html>ok</html>", encoding="utf-8")
            (res / "reports").mkdir(parents=True)
            (res / "reports" / "summary_report.html").write_text("<html>ok</html>", encoding="utf-8")
            write_minimal_run_manifest(res)
            write_manifest(res / "cross_model", "cross_model", None,
                           {"cross_model.html": "<html>ok</html>",
                            "model_summary.tsv": "model\tslug\n"})
            write_manifest(res / "gene_lookup", "gene_lookup", None,
                           {"gene_lookup.html": "<html>ok</html>",
                            "gene_index.tsv": "gene_id\n"})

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
                    "enrichplot_viz": False, "annotation_coverage": False,
                    "qc": False, "reports": True, "publication": False, "dashboard": False,
                    "gene_families": False, "overview": False,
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
            write_minimal_run_manifest(res)
            r = run_check("--results", res, "--config", cfg_path)
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)

    def test_config_mode_expected_annotation_coverage_manifest_and_html(self):
        import importlib.util
        spec = importlib.util.spec_from_file_location(
            "check_results_module_cov", ROOT / "bin" / "check_results.py")
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        # Default enabled when the flag is omitted, and disabled explicitly.
        _, top, _ = mod.expected_from_config({"models": [], "steps": {}})
        labels = dict(top)
        self.assertIn("annotation_coverage/annotation_coverage.manifest.json",
                      labels.get("(annotation_coverage)", ""))
        _, top_off, _ = mod.expected_from_config(
            {"models": [], "steps": {"annotation_coverage": False}})
        self.assertNotIn("(annotation_coverage)", [lbl for lbl, _ in top_off])

        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            res = tmp / "results"
            cov_dir = res / "annotation_coverage"
            cov_dir.mkdir(parents=True)
            (cov_dir / "annotation_coverage.tsv").write_text(
                "source\tcollection\tstatus\nGO\tgo_bp\tok\n", encoding="utf-8")
            (cov_dir / "annotation_coverage.html").write_text(
                "<html><body>ok</body></html>", encoding="utf-8")
            files = {
                "annotation_coverage.tsv": (cov_dir / "annotation_coverage.tsv").stat().st_size,
                "annotation_coverage.html": (cov_dir / "annotation_coverage.html").stat().st_size,
            }
            manifest = {
                "step": "annotation_coverage",
                "files": list(files),
                "file_sizes": files,
                "status": "ok",
            }
            (cov_dir / "annotation_coverage.manifest.json").write_text(
                json.dumps(manifest), encoding="utf-8")
            cfg = {
                "species": "human", "results_dir": str(res),
                "models": [],
                "steps": {
                    "prepare": False, "summaries": False, "wgcna": False,
                    "modern_de": False, "qc": False, "reports": False,
                    "annotation_coverage": True, "publication": False, "dashboard": False,
                    "gene_families": False, "overview": False,
                },
            }
            cfg_path = tmp / "config.yaml"
            cfg["results_dir"] = str(res)
            cfg_path.write_text(yaml.safe_dump(cfg), encoding="utf-8")
            write_minimal_run_manifest(res)
            r = run_check("--results", res, "--config", cfg_path)
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)

            # stale file in annotation_coverage directory detected
            (cov_dir / "stale.tsv").write_text("x\n", encoding="utf-8")
            r = run_check("--results", res, "--config", cfg_path)
            self.assertEqual(r.returncode, 1)
            self.assertIn("not listed in manifest", r.stdout)
            (cov_dir / "stale.tsv").unlink()

            # manifest-declared HTML missing detected
            (cov_dir / "annotation_coverage.html").unlink()
            r = run_check("--results", res, "--config", cfg_path)
            self.assertEqual(r.returncode, 1)
            self.assertIn("annotation_coverage.html", r.stdout)

    def test_cross_model_expected_manifest_scan_and_disabled(self):
        import importlib.util
        spec = importlib.util.spec_from_file_location(
            "check_results_module_cross", ROOT / "bin" / "check_results.py")
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        cfg = {
            "models": [{"name": "M1", "slug": "m1"}],
            "steps": {"modern_de": True},
        }
        _, top, _ = mod.expected_from_config(cfg)
        self.assertIn(("(cross_model)", "cross_model/cross_model.manifest.json"), top)
        cfg["steps"]["cross_model"] = False
        _, top_off, _ = mod.expected_from_config(cfg)
        self.assertNotIn("(cross_model)", [lbl for lbl, _ in top_off])
        cfg["steps"].pop("cross_model")
        cfg["steps"]["modern_de"] = False
        _, top_nomod, _ = mod.expected_from_config(cfg)
        self.assertNotIn("(cross_model)", [lbl for lbl, _ in top_nomod])

        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            res = tmp / "results"
            (res / "models").mkdir(parents=True)
            cm_dir = res / "cross_model"
            cm_dir.mkdir(parents=True)
            write_manifest(res / "models" / "m1" / "modern", "modern_de", "m1", {
                "de.tsv": "gene\tx\nA\t1\n",
            })
            write_manifest(cm_dir, "cross_model", None, {
                "cross_model.html": "<html>ok</html>",
                "model_summary.tsv": "model\tslug\n",
            })
            write_manifest(res / "gene_lookup", "gene_lookup", None, {
                "gene_lookup.html": "<html>ok</html>",
                "gene_index.tsv": "gene_id\n",
            })
            cfg_scan = {
                "species": "human",
                "organism": "human",
                "models": [{"name": "M1", "slug": "m1"}],
                "steps": {
                    "prepare": False, "de": False, "heatmaps": False,
                    "indetails": False, "kegg_viz": False, "enrichment": {},
                    "expression_profiles": {}, "summaries": False,
                    "wgcna": False, "modern_de": True, "enrichplot_viz": False,
                    "de_comparison": False, "de_excel": False, "run_manifest": False,
                    "cross_model": True, "annotation_coverage": False,
                    "qc": False, "reports": False, "publication": False, "dashboard": False,
                    "gene_families": False, "overview": False,
                },
            }
            cfg_path = tmp / "config.yaml"
            cfg_path.write_text(yaml.safe_dump(cfg_scan), encoding="utf-8")
            r = run_check("--results", res, "--config", cfg_path)
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)

            # stale file in cross_model directory detected in scan and config modes
            (cm_dir / "stale.tsv").write_text("x\n", encoding="utf-8")
            r = run_check("--results", res)
            self.assertEqual(r.returncode, 1)
            self.assertIn("not listed in manifest", r.stdout)
            r_cfg = run_check("--results", res, "--config", cfg_path)
            self.assertEqual(r_cfg.returncode, 1)
            self.assertIn("not listed in manifest", r_cfg.stdout)
            (cm_dir / "stale.tsv").unlink()

            # changed HTML size detected
            (cm_dir / "cross_model.html").write_text(
                "<html>changed and longer</html>", encoding="utf-8")
            r = run_check("--results", res)
            self.assertEqual(r.returncode, 1)
            self.assertIn("changed size", r.stdout)

    def test_scan_mode_checks_annotation_coverage_directory(self):
        with tempfile.TemporaryDirectory() as td:
            res = Path(td) / "results"
            (res / "models").mkdir(parents=True)
            cov_dir = res / "annotation_coverage"
            cov_dir.mkdir(parents=True)
            (cov_dir / "annotation_coverage.tsv").write_text("x\n", encoding="utf-8")
            (cov_dir / "annotation_coverage.html").write_text("<html>ok</html>", encoding="utf-8")
            sizes = {
                "annotation_coverage.tsv": (cov_dir / "annotation_coverage.tsv").stat().st_size,
                "annotation_coverage.html": (cov_dir / "annotation_coverage.html").stat().st_size,
            }
            (cov_dir / "annotation_coverage.manifest.json").write_text(
                json.dumps({"step": "annotation_coverage", "files": list(sizes),
                            "file_sizes": sizes}), encoding="utf-8")
            r = run_check("--results", res)
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            (cov_dir / "annotation_coverage.html").write_text("<html>changed longer</html>",
                                                              encoding="utf-8")
            r = run_check("--results", res)
            self.assertEqual(r.returncode, 1)
            self.assertIn("changed size", r.stdout)


    def test_de_comparison_expected_and_checked(self):
        import importlib.util
        spec = importlib.util.spec_from_file_location(
            "check_results_module_dc", ROOT / "bin" / "check_results.py")
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        cfg = {
            "models": [{"name": "M1", "slug": "m1"}],
            "steps": {
                "prepare": False, "de": False, "heatmaps": False, "indetails": False,
                "kegg_viz": False, "enrichment": {}, "expression_profiles": {},
                "summaries": False, "wgcna": False, "modern_de": True,
                "enrichplot_viz": False, "reports": False,
                "annotation_coverage": False, "qc": False,
            },
        }
        model_steps, _, _ = mod.expected_from_config(cfg)
        self.assertEqual(model_steps["m1"].get("de_comparison"),
                         "models/m1/de_comparison/de_comparison.manifest.json")
        cfg["steps"]["de_comparison"] = False
        model_steps, _, _ = mod.expected_from_config(cfg)
        self.assertNotIn("de_comparison", model_steps["m1"])
        cfg["steps"]["de_comparison"] = True
        cfg["steps"]["modern_de"] = False
        model_steps, _, _ = mod.expected_from_config(cfg)
        self.assertNotIn("de_comparison", model_steps["m1"],
                         "de_comparison requires modern_de")

        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            res = tmp / "results"
            model_dir = res / "models" / "m1"
            write_manifest(model_dir / "modern", "modern_de", "m1",
                           {"de_deseq2_apeglm.tsv": "gene_id\tlog2FoldChange\tpadj\nG1\t1\t0.01\n"})
            write_manifest(res / "gene_lookup", "gene_lookup", None,
                           {"gene_lookup.html": "<html>ok</html>",
                            "gene_index.tsv": "gene_id\n"})
            dc_dir = model_dir / "de_comparison"
            write_manifest(
                dc_dir, "de_comparison", "m1",
                {
                    "de_comparison.html": "<html>comparison</html>",
                    "de_method_overview.tsv": "method_key\tstatus\n",
                    "de_method_pairs.tsv": "pair_id\n",
                    "de_consensus.tsv": "gene_id\tconsensus_status\n",
                    "de_consensus_summary.tsv": "model_slug\tstatus\n",
                },
            )
            cfg_ok = {
                "species": "human", "organism": "human",
                "results_dir": str(res), "log_dir": str(tmp / "logs"),
                "counts": {"dir": "counts", "suffix": ".txt", "table": None},
                "samples": "samples.tsv",
                "models": [{"name": "M1", "slug": "m1"}],
                "steps": {
                    "prepare": False, "de": False, "heatmaps": False,
                    "indetails": False, "kegg_viz": False, "enrichment": {},
                    "expression_profiles": {}, "summaries": False, "wgcna": False,
                    "modern_de": True, "de_comparison": True,
                    "de_excel": False,
                    "enrichplot_viz": False, "annotation_coverage": False,
                    "qc": False, "reports": False, "run_manifest": False,
                    "cross_model": False, "publication": False, "dashboard": False,
                    "gene_families": False, "overview": False,
                },
            }
            cfg_path = tmp / "config.yaml"
            cfg_path.write_text(yaml.safe_dump(cfg_ok), encoding="utf-8")
            r = run_check("--results", res, "--config", cfg_path)
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)

            stale = dc_dir / "stale.tsv"
            stale.write_text("old\n", encoding="utf-8")
            r = run_check("--results", res, "--config", cfg_path)
            self.assertEqual(r.returncode, 1)
            self.assertIn("stale", r.stdout)
            stale.unlink()

            (dc_dir / "de_comparison.html").unlink()
            r = run_check("--results", res, "--config", cfg_path)
            self.assertEqual(r.returncode, 1)
            self.assertIn("de_comparison.html", r.stdout)


if __name__ == "__main__":
    unittest.main()
