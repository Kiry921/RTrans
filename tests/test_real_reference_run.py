import importlib.util
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import yaml

from helpers import ROOT

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
from env_lock import DEFAULT_LOCK_REL, sha256_file  # noqa: E402

REF_DIR = ROOT / "tests" / "reference" / "real_atlant_2026"
BASELINE = REF_DIR / "baseline.json"
CONFIG = REF_DIR / "config.yaml"


class RealReferenceRunTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.baseline = json.loads(BASELINE.read_text(encoding="utf-8"))
        cls.config = yaml.safe_load(CONFIG.read_text(encoding="utf-8"))

    def test_reference_files_exist_and_contain_no_raw_data(self):
        self.assertTrue(BASELINE.is_file())
        self.assertTrue(CONFIG.is_file())
        self.assertTrue((REF_DIR / "README.md").is_file())
        committed = sorted(
            p.relative_to(REF_DIR).as_posix() for p in REF_DIR.rglob("*") if p.is_file()
        )
        self.assertEqual(committed, ["README.md", "baseline.json", "config.yaml"])
        self.assertFalse(
            any(p.endswith((".counts", ".tsv", ".fasta", ".gtf", ".rds")) for p in committed)
        )

    def test_dataset_and_provenance_contract(self):
        b = self.baseline
        self.assertEqual(b["schema_version"], 1)
        self.assertEqual(b["kind"], "rtrans_real_reference_run")
        ds = b["dataset"]
        self.assertEqual(ds["organism_code"], "atlant")
        self.assertEqual(ds["n_samples"], 184)
        self.assertEqual(ds["n_models"], 13)
        self.assertFalse(ds["raw_data_committed"])
        self.assertGreaterEqual(len(ds["paired_design"]["paired_models"]), 4)
        prov = b["provenance"]
        self.assertRegex(prov["code_commit"], r"^[0-9a-f]{7,40}$")
        self.assertEqual(prov["config_sha256"], sha256_file(CONFIG))
        self.assertEqual(prov["config_path"], "tests/reference/real_atlant_2026/config.yaml")
        self.assertIn("Snakemake all", prov["workflow_runner"])

    def test_environment_and_checks(self):
        b = self.baseline
        env = b["environment"]
        lock = ROOT / DEFAULT_LOCK_REL
        self.assertTrue(lock.is_file())
        self.assertEqual(env["lockfile_path"], DEFAULT_LOCK_REL)
        self.assertEqual(env["lockfile_sha256"], sha256_file(lock))
        self.assertEqual(env["lockfile_sha256_in_run_manifest"], env["lockfile_sha256"])
        self.assertGreaterEqual(env["lockfile_package_count"], 500)
        self.assertTrue(str(env["python"]).startswith("3.12"))
        self.assertTrue(str(env["r"]).startswith("4.5"))
        rm = b["run_manifest"]
        self.assertEqual(rm["status"], "completed")
        self.assertEqual(len(rm["experiment_fingerprint"]), 64)
        self.assertGreater(rm["artifact_count"], 500)
        checks = b["checks"]
        self.assertEqual(checks["check_config_rc"], 0)
        self.assertEqual(checks["check_results_rc"], 0)
        self.assertEqual(checks["check_run_rc"], 0)
        self.assertTrue(checks["check_results_ok"])
        self.assertTrue(checks["check_run_ok"])

    def test_models_have_design_counts_and_inferential_summaries(self):
        b = self.baseline
        models = b["models"]
        self.assertEqual(len(models), 13)
        slugs = [m["slug"] for m in models]
        self.assertEqual(len(slugs), len(set(slugs)))
        self.assertIn("drought_all_adj", slugs)
        paired = [m for m in models if m.get("paired")]
        self.assertGreaterEqual(len(paired), 4)
        for m in models:
            self.assertTrue(m["name"] and m["slug"])
            self.assertGreater(m["n_samples_used"], 1)
            self.assertGreater(m["n_genes_tested"], 1000)
            self.assertRegex(m["manifest_sha256"], r"^[0-9a-f]{64}$")
            self.assertGreaterEqual(m["n_declared_files"], 10)
            counts = m["de_counts"]
            for key in ("deseq2_apeglm", "limma_voom", "limma_trend"):
                self.assertIn(key, counts, (m["slug"], key))
                self.assertEqual(counts[key]["status"], "ok")
                self.assertGreater(counts[key]["tested"], 1000)
                self.assertGreaterEqual(counts[key]["significant"], 0)
                self.assertLessEqual(counts[key]["significant"], counts[key]["tested"])

    def test_step_summaries_and_optional_modules(self):
        s = self.baseline["summaries"]
        self.assertEqual(s["qc"]["n_samples_total"], 184)
        self.assertGreaterEqual(s["qc"]["n_genes"], 30000)
        self.assertEqual(s["cross_model"]["status"], "ok")
        self.assertEqual(s["cross_model"]["n_models_configured"], 13)
        self.assertEqual(s["cross_model"]["n_models_unavailable"], 0)
        self.assertIn(s["cross_model"]["comparability_policy"], ("warn_and_retain", None))
        self.assertEqual(s["de_excel"]["status"], "ok")
        self.assertEqual(len(s["de_excel"]["models_included"]), 13)
        self.assertEqual(len(s["de_excel"]["models_configured"]), 13)
        self.assertEqual(s["dashboard"]["status"], "ok")
        self.assertEqual(s["dashboard"]["n_models"], 13)
        self.assertEqual(s["gene_lookup"]["status"], "ok")
        self.assertEqual(s["gene_lookup"]["n_models"], 13)
        self.assertEqual(s["publication"]["status"], "ok")
        self.assertEqual(s["summary_report"]["n_models"], 13)
        opt = self.baseline["steps"]["optional_steps"]
        self.assertFalse(opt["survival"]["enabled"])
        self.assertFalse(opt["time_course"]["enabled"])
        self.assertTrue(opt["survival"]["reason"])
        self.assertTrue(opt["time_course"]["reason"])
        self.assertTrue(
            any("survival and time_course" in x for x in self.baseline["known_limitations"])
        )

    def test_manifest_checksums_are_complete_and_valid(self):
        checksums = self.baseline["manifest_checksums"]
        self.assertGreaterEqual(len(checksums), 30)
        paths = {e["path"] for e in checksums}
        for required in (
            "analysis_plan.json",
            "run_manifest.json",
            "qc/qc.manifest.json",
            "cross_model/cross_model.manifest.json",
            "de_excel/de_excel.manifest.json",
            "dashboard/dashboard.manifest.json",
            "gene_lookup/gene_lookup.manifest.json",
            "publication/publication.manifest.json",
            "reports/summary_report_params.json",
        ):
            self.assertIn(required, paths)
        for entry in checksums:
            self.assertRegex(entry["sha256"], r"^[0-9a-f]{64}$")
            self.assertGreater(entry["size"], 0)
        model_manifests = [
            p
            for p in paths
            if p.startswith("models/") and p.endswith("/modern/modern_de.manifest.json")
        ]
        self.assertEqual(len(model_manifests), 13)

    def test_committed_config_matches_reference_design(self):
        cfg = self.config
        self.assertEqual(cfg["organism"]["code"], "atlant")
        self.assertFalse(cfg["organism"]["legacy"])
        self.assertEqual(len(cfg["models"]), 13)
        self.assertEqual(cfg["paired"]["subject_column"], "PairBlock")
        self.assertEqual(cfg["paired"]["subject_effect"], "fixed")
        self.assertFalse(cfg["steps"]["survival"])
        self.assertFalse(cfg["steps"]["time_course"])
        self.assertTrue(cfg["steps"]["cross_model"])
        self.assertTrue(cfg["steps"]["dashboard"])
        self.assertTrue(cfg["steps"]["publication"])
        self.assertEqual(
            cfg["modern_de"]["gene_sets"],
            ["interpro", "lus_go_bp", "lus_go_cc", "lus_go_mf", "lus_kegg"],
        )

    def test_baseline_refresh_policy_and_pre_release_freshness(self):
        b = self.baseline
        policy = b.get("baseline_policy") or {}
        self.assertTrue(policy.get("refresh_policy"))
        self.assertIn("release_tag", policy.get("refresh_on") or [])
        self.assertGreater(int(policy.get("max_age_days") or 0), 0)
        self.assertIn("workflow/", policy.get("workflow_paths") or [])

        readiness = ROOT / "bin" / "check_release_readiness.py"
        refresher = ROOT / "tests" / "reference" / "refresh_real_atlant_baseline.py"
        self.assertTrue(readiness.is_file())
        self.assertTrue(refresher.is_file())

        # Synthetic stale baseline (unknown commit) must be visible and fail
        # the pre-release --require-fresh check.
        stale = json.loads(json.dumps(b))
        stale["provenance"]["code_commit"] = "0" * 40
        with tempfile.TemporaryDirectory() as td:
            stale_path = Path(td) / "baseline.json"
            stale_path.write_text(json.dumps(stale), encoding="utf-8")
            proc = subprocess.run(
                [
                    sys.executable,
                    str(readiness),
                    "--repo",
                    str(ROOT),
                    "--baseline",
                    str(stale_path),
                    "--json",
                    "--require-fresh",
                ],
                capture_output=True,
                text=True,
            )
            self.assertEqual(proc.returncode, 1, proc.stderr)
            payload = json.loads(proc.stdout)
            self.assertEqual(payload["status"], "stale")
            self.assertTrue(payload["reasons"])

        # The committed baseline must be fresh under the recorded policy.
        proc = subprocess.run(
            [
                sys.executable,
                str(readiness),
                "--repo",
                str(ROOT),
                "--baseline",
                str(BASELINE),
                "--json",
                "--require-fresh",
            ],
            capture_output=True,
            text=True,
        )
        self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
        current = json.loads(proc.stdout)
        self.assertEqual(current["status"], "fresh", current["reasons"])
        self.assertLessEqual(
            float(current["age_days"]), float(policy["max_age_days"])
        )

    def test_baseline_refresh_and_comparison_helpers(self):
        refresher = ROOT / "tests" / "reference" / "refresh_real_atlant_baseline.py"
        spec = importlib.util.spec_from_file_location("refresh_real_atlant_baseline", refresher)
        self.assertIsNotNone(spec)
        module = importlib.util.module_from_spec(spec)
        assert spec and spec.loader
        spec.loader.exec_module(module)
        self.assertTrue(hasattr(module, "build_baseline"))
        old = {
            "provenance": {"code_commit": "a" * 40},
            "dataset": {"n_samples": 184, "n_models": 13, "n_genes_qc": 100},
            "checks": {"check_results_ok": True},
            "environment": {"lockfile_sha256": "old"},
            "summaries": {"qc": {"n_genes": 100, "n_samples_total": 184}},
            "models": [{"slug": "m1", "n_samples_used": 8, "n_genes_tested": 100,
                        "de_counts": {"deseq2_apeglm": {"status": "ok", "significant": 2}}}],
            "steps": {"enabled": ["qc"]},
            "manifest_checksums": [{"path": "qc/qc.manifest.json"}],
        }
        new = json.loads(json.dumps(old))
        new["provenance"]["code_commit"] = "b" * 40
        new["summaries"]["qc"]["n_genes"] = 120
        new["models"][0]["de_counts"]["deseq2_apeglm"]["significant"] = 3
        new["steps"]["enabled"] = ["qc", "overview"]
        new["manifest_checksums"].append({"path": "overview/overview.manifest.json"})
        report = module.compare_baselines(old, new)
        self.assertEqual(report["dataset"]["n_samples"], {"old": 184, "new": 184})
        self.assertIn("qc", report["summaries"])
        self.assertEqual(report["summaries"]["qc"]["n_genes"],
                         {"old": 100, "new": 120})
        self.assertEqual(report["models"]["m1"]["de_counts"]["deseq2_apeglm"]
                         ["significant"], {"old": 2, "new": 3})
        self.assertEqual(report["steps"]["added_enabled"], ["overview"])
        self.assertIn("overview/overview.manifest.json",
                      report["manifest_checksums"]["added_paths"])

    def test_recipe_and_reference_index_document_the_run(self):
        readme = (REF_DIR / "README.md").read_text(encoding="utf-8")
        for needle in (
            "workflow/envs/rtrans.lock.linux-64.txt",
            "BIOCONDUCTOR_MIRROR=https://bioconductor.posit.co",
            "postinstall-quarto-fix.sh",
            "snakemake --configfile",
            "--cores 16",
            "bin/check_config.py",
            "bin/check_results.py",
            "bin/check_run.py",
            "survival",
            "time_course",
        ):
            self.assertIn(needle, readme, needle)
        idx = (ROOT / "tests" / "reference" / "README.md").read_text(encoding="utf-8")
        self.assertIn("real_atlant_2026", idx)


if __name__ == "__main__":
    unittest.main()
