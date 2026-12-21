import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import yaml

from helpers import ROOT

sys.path.insert(0, str(ROOT / "benchmarks"))
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

import run_fixture as rf  # noqa: E402
from analysis_plan import build_analysis_plan  # noqa: E402
from config_validation import validate_workflow_config  # noqa: E402


class E2eCiWorkflowWiringTests(unittest.TestCase):
    def test_ci_has_separate_offline_e2e_fixture_job(self):
        ci_path = ROOT / ".github" / "workflows" / "ci.yml"
        ci = yaml.safe_load(ci_path.read_text(encoding="utf-8"))
        jobs = ci["jobs"]
        for name in ("python-tests", "snakemake-dry-run", "r-tests", "bioc-integration"):
            self.assertIn(name, jobs)
        self.assertIn("e2e-fixture", jobs)
        job = jobs["e2e-fixture"]
        self.assertEqual(job["runs-on"], "ubuntu-24.04")
        self.assertIn("timeout-minutes", job)
        steps = job["steps"]

        micromamba_steps = [
            s for s in steps if str(s.get("uses", "")).startswith("mamba-org/setup-micromamba@")
        ]
        self.assertEqual(len(micromamba_steps), 1)
        with_mm = micromamba_steps[0]["with"]
        self.assertEqual(with_mm.get("environment-file"), "workflow/envs/rtrans-e2e-ci.yaml")
        self.assertTrue(str(with_mm.get("micromamba-version", "")).strip())
        self.assertTrue(with_mm.get("cache-environment"))
        self.assertTrue(with_mm.get("cache-downloads"))

        runs = "\n".join(str(s.get("run", "")) for s in steps)
        self.assertIn("bin/postinstall-quarto-fix.sh", runs)
        self.assertIn("benchmarks/run_fixture.py generate", runs)
        self.assertIn("--profile ci_smoke", runs)
        self.assertIn("snakemake all --cores 2", runs)
        self.assertIn("bin/check_results.py", runs)
        self.assertIn("--config", runs)
        self.assertIn("bin/check_run.py", runs)
        self.assertIn("bin/check_e2e_fixture.py", runs)
        self.assertIn("--profile ci_smoke", runs)
        # The job must not depend on the giant production environment.
        self.assertNotIn("workflow/envs/rtrans.yaml", str(with_mm))

        upload_steps = [
            s for s in steps if str(s.get("uses", "")).startswith("actions/upload-artifact@")
        ]
        self.assertEqual(len(upload_steps), 1)
        upload = upload_steps[0]
        self.assertEqual(upload.get("if"), "always()")
        upload_path = str(upload["with"]["path"])
        self.assertIn("e2e-fixture-work/logs/", upload_path)
        self.assertIn("e2e-fixture-work/results/", upload_path)
        self.assertIn("e2e-fixture-work/snakemake.log", upload_path)
        self.assertIn("e2e-fixture", upload["with"]["name"])

    def test_ci_e2e_environment_is_minimal_and_pinned(self):
        env_path = ROOT / "workflow" / "envs" / "rtrans-e2e-ci.yaml"
        env = yaml.safe_load(env_path.read_text(encoding="utf-8"))
        self.assertEqual(env["name"], "rtrans-e2e-ci")
        deps = env["dependencies"]
        joined = "\n".join(map(str, deps))
        names = {str(d).split("=")[0] for d in deps}
        required = {
            "python",
            "snakemake-minimal",
            "pandas",
            "pyyaml",
            "jsonschema",
            "openpyxl",
            "xlsxwriter",
            "quarto",
            "dart-sass",
            "deno",
            "pandoc",
            "esbuild",
            "r-base",
            "r-data.table",
            "r-ggplot2",
            "r-ggrepel",
            "r-jsonlite",
            "r-yaml",
            "r-base64enc",
            "r-digest",
            "r-knitr",
            "r-rmarkdown",
        }
        self.assertTrue(required <= names, sorted(required - names))
        for pin in (
            "snakemake-minimal=9.27.2",
            "r-base=4.5.3",
            "quarto=1.11.9",
            "dart-sass=1.101.0",
            "deno=2.9.8",
            "pandoc=3.10",
            "esbuild=0.28.1",
            "r-knitr=1.52",
            "r-rmarkdown=2.32",
        ):
            self.assertIn(pin, joined)
        # Bioconductor inference packages stay in the separate bioc CI env.
        for pkg in (
            "bioconductor-deseq2",
            "bioconductor-apeglm",
            "bioconductor-limma",
            "bioconductor-edger",
            "r-wgcna",
        ):
            self.assertNotIn(pkg, names)

    def test_documented_local_e2e_command(self):
        readme = (ROOT / "README.md").read_text(encoding="utf-8")
        for needle in (
            "e2e-fixture",
            "workflow/envs/rtrans-e2e-ci.yaml",
            "benchmarks/run_fixture.py generate",
            "--profile ci_smoke",
            "snakemake all --cores 2",
            "bin/check_e2e_fixture.py",
        ):
            self.assertIn(needle, readme, needle)
        arch = (ROOT / "docs" / "architecture.md").read_text(encoding="utf-8")
        for needle in (
            "Issue #32",
            "e2e-fixture",
            "ci_smoke",
            "workflow/envs/rtrans-e2e-ci.yaml",
            "bin/check_e2e_fixture.py",
        ):
            self.assertIn(needle, arch, needle)
        bench = (ROOT / "benchmarks" / "README.md").read_text(encoding="utf-8")
        for needle in ("ci_smoke", "--profile ci_smoke", "bin/check_e2e_fixture.py"):
            self.assertIn(needle, bench, needle)


class E2eFixtureProfileTests(unittest.TestCase):
    def test_ci_smoke_profile_generates_legacy_disabled_project(self):
        profile, _ = rf.load_profile("ci_smoke")
        self.assertEqual(profile["name"], "ci_smoke")
        self.assertEqual(len(profile["samples"]), 2)
        self.assertEqual(len(profile["models"]), 2)
        self.assertEqual(profile["features"], ["plots"])
        self.assertLessEqual(profile["n_genes"], 120)
        for model in profile["models"]:
            vals = [s[model["name"]] for s in profile["samples"]]
            self.assertEqual(len(set(vals)), 2)

        with tempfile.TemporaryDirectory() as td:
            out = rf.generate_project("ci_smoke", Path(td) / "ci_smoke", link_mode="copy")
            cfg = yaml.safe_load((out / "config" / "config.yaml").read_text(encoding="utf-8"))
            self.assertEqual(cfg["organism"]["profile"], "custom")
            self.assertEqual(cfg["organism"]["code"], "bench")
            self.assertFalse(cfg["organism"]["legacy"])
            self.assertEqual(cfg["modern_de"]["features"], ["plots"])
            self.assertEqual(cfg["modern_de"]["gene_sets"], ["bench_sets"])
            self.assertFalse(cfg["steps"]["prepare"])
            self.assertFalse(cfg["steps"]["de"])
            self.assertFalse(cfg["steps"]["summaries"])
            validate_workflow_config(cfg, out)
            plan = build_analysis_plan(cfg, out)
            for step in (
                "prepare",
                "de",
                "heatmaps",
                "indetails",
                "kegg_viz",
                "summaries",
                "enrichment_go_classic",
            ):
                self.assertFalse(plan["steps"][step]["enabled"], step)
                reason = plan["skip_reasons"][step]
                self.assertEqual(reason["code"], "not_applicable_for_organism", step)
            for step in (
                "modern_de",
                "de_comparison",
                "enrichplot_viz",
                "cross_model",
                "gene_families",
                "gene_lookup",
                "qc",
                "reports",
                "dashboard",
                "overview",
                "publication",
                "de_excel",
                "run_manifest",
            ):
                self.assertTrue(plan["steps"][step]["enabled"], step)
            cache = out / "resources" / "annotation_cache" / "bench"
            self.assertTrue((cache / "annotation.tsv").is_file())
            self.assertTrue((cache / "annotation.manifest.json").is_file())
            self.assertTrue((cache / "sets" / "bench_sets.tsv.gz").is_file())
            self.assertTrue((out / "benchmark_fixture.json").is_file())

    def test_verifier_has_external_python_rules_and_checker_cli_fail_fast(self):
        snakefile = (ROOT / "Snakefile").read_text(encoding="utf-8")
        self.assertIn("rule analysis_plan:", snakefile)
        self.assertIn("rule_analysis_plan.py", snakefile)
        # Issue #33 moved benchmarked Python rules from in-process `run:` blocks
        # to external wrapper scripts so Snakemake can attribute CPU/memory.
        for rel, rule_block_needle, wrapper in (
            ("Snakefile", "rule analysis_plan:", "rule_analysis_plan.py"),
            ("workflow/rules/reports.smk", "rule report_params:", "rule_report_params.py"),
            (
                "workflow/rules/reports.smk",
                "rule summary_report_params:",
                "rule_summary_report_params.py",
            ),
            ("workflow/rules/dashboard.smk", "rule dashboard:", "rule_dashboard.py"),
            ("workflow/rules/gene_families.smk", "rule gene_families:", "rule_gene_families.py"),
            ("workflow/rules/overview.smk", "rule overview:", "rule_overview.py"),
            ("workflow/rules/run_manifest.smk", "rule run_manifest:", "rule_run_manifest.py"),
            ("workflow/rules/de_excel.smk", "rule de_excel:", "rule_de_excel.py"),
        ):
            text = (ROOT / rel).read_text(encoding="utf-8")
            start = text.find(rule_block_needle)
            self.assertGreaterEqual(start, 0, f"{rule_block_needle} not found in {rel}")
            next_rule = text.find("\nrule ", start + 1)
            block = text[start:] if next_rule < 0 else text[start:next_rule]
            self.assertIn("\n    script:\n", block, f"{rule_block_needle} has no script: wrapper")
            self.assertIn(wrapper, block, f"{rule_block_needle} does not reference {wrapper}")
            self.assertTrue((ROOT / "workflow" / "scripts" / wrapper).is_file(), wrapper)

        with tempfile.TemporaryDirectory() as td:
            proc = subprocess.run(
                [
                    sys.executable,
                    str(ROOT / "bin" / "check_e2e_fixture.py"),
                    "--project",
                    str(Path(td) / "missing"),
                ],
                capture_output=True,
                text=True,
            )
            self.assertEqual(proc.returncode, 1)
            self.assertIn("project directory not found", proc.stderr)


if __name__ == "__main__":
    unittest.main()
