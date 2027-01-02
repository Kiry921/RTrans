import json
import math
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import yaml

from helpers import ROOT

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
from report_params import load_report_params  # noqa: E402


class BiocCiWiringTests(unittest.TestCase):
    def test_ci_has_separate_pinned_bioc_integration_job(self):
        ci_path = ROOT / ".github" / "workflows" / "ci.yml"
        text = ci_path.read_text(encoding="utf-8")
        self.assertIn("if: always()", text)
        ci = yaml.safe_load(text)
        jobs = ci["jobs"]
        for name in ("python-tests", "snakemake-dry-run", "r-tests", "bioc-integration"):
            self.assertIn(name, jobs)
        job = jobs["bioc-integration"]
        self.assertEqual(job["runs-on"], "ubuntu-24.04")
        self.assertIn("timeout-minutes", job)
        steps = job["steps"]

        micromamba_steps = [
            s for s in steps
            if str(s.get("uses", "")).startswith("mamba-org/setup-micromamba@")
        ]
        self.assertEqual(len(micromamba_steps), 1)
        with_mm = micromamba_steps[0]["with"]
        self.assertTrue(str(with_mm.get("micromamba-version", "")).strip())
        self.assertEqual(with_mm.get("environment-file"),
                         "workflow/envs/rtrans-bioc-ci.yaml")
        self.assertTrue(with_mm.get("cache-environment"))
        self.assertTrue(with_mm.get("cache-downloads"))

        runs = "\n".join(str(s.get("run", "")) for s in steps)
        self.assertIn("bin/postinstall-quarto-fix.sh", runs)
        self.assertIn("test_bioc_ci.py", runs)
        self.assertIn("Rscript tests/test_deseq2_shrinkage.R", runs)
        self.assertIn("tests/test_bioc_integration.R", runs)
        self.assertIn("bioc-integration-artifacts", runs)
        self.assertIn("quarto --version", runs)

        upload_steps = [
            s for s in steps
            if str(s.get("uses", "")).startswith("actions/upload-artifact@")
        ]
        self.assertEqual(len(upload_steps), 1)
        upload = upload_steps[0]
        self.assertEqual(upload.get("if"), "always()")
        self.assertIn("bioc-integration-artifacts", upload["with"]["path"])
        self.assertIn("diagnostics", upload["with"]["name"])

        # Lightweight R suite stays separate and does not install Bioconductor.
        r_tests_text = json.dumps(jobs["r-tests"])
        for pkg in ("DESeq2", "apeglm", "limma", "WGCNA"):
            self.assertNotIn(f"any::{pkg}", r_tests_text)
        self.assertIn("Rscript tests/test_modern_de.R", r_tests_text)
        self.assertIn("any::survival", r_tests_text)
        self.assertIn("Rscript tests/test_survival.R", r_tests_text)

    def test_modern_de_stage_split_scripts_and_ci_are_covered(self):
        for rel in (
            "workflow/scripts/modern_de_shared.R",
            "workflow/scripts/modern_de_design_impl.R",
            "workflow/scripts/modern_de_de_impl.R",
            "workflow/scripts/modern_de_genesets_impl.R",
            "workflow/scripts/modern_de_plots_impl.R",
            "workflow/scripts/modern_de_manifest_impl.R",
            "workflow/scripts/step_modern_de_design.R",
            "workflow/scripts/step_modern_de_de.R",
            "workflow/scripts/step_modern_de_genesets.R",
            "workflow/scripts/step_modern_de_plots.R",
            "workflow/scripts/step_modern_de_manifest.R",
            "tests/test_modern_de_stages.R",
        ):
            self.assertTrue((ROOT / rel).exists(), rel)
        ci = (ROOT / ".github" / "workflows" / "ci.yml").read_text(encoding="utf-8")
        self.assertIn("Rscript tests/test_modern_de.R", ci)
        self.assertIn("Rscript tests/test_modern_de_stages.R", ci)
        # The monolithic CLI test entrypoint stays unchanged.
        r_test = (ROOT / "tests" / "test_modern_de.R").read_text(encoding="utf-8")
        self.assertIn("step_modern_de.R", r_test)

    def test_all_r_test_scripts_are_wired_into_ci(self):
        ci = yaml.safe_load(
            (ROOT / ".github" / "workflows" / "ci.yml").read_text(encoding="utf-8")
        )
        all_runs = "\n".join(
            str(step.get("run", ""))
            for job in ci["jobs"].values()
            for step in job.get("steps", [])
        )
        r_tests = sorted(p.name for p in (ROOT / "tests").glob("test_*.R"))
        self.assertTrue(r_tests)
        for name in r_tests:
            self.assertIn(f"tests/{name}", all_runs, name)

        r_tests_runs = "\n".join(
            str(step.get("run", "")) for step in ci["jobs"]["r-tests"]["steps"]
        )
        self.assertIn("Rscript tests/test_modern_de_correlation.R", r_tests_runs)

        bioc_runs = "\n".join(
            str(step.get("run", ""))
            for step in ci["jobs"]["bioc-integration"]["steps"]
        )
        # r-tests intentionally has no Bioconductor packages; the successful
        # limma/edgeR/DESeq2 peaks_de branch must run in the Bioc job.
        self.assertIn("Rscript tests/test_peaks_de.R", bioc_runs)

    def test_pinned_bioc_environment_file(self):
        env_path = ROOT / "workflow" / "envs" / "rtrans-bioc-ci.yaml"
        env = yaml.safe_load(env_path.read_text(encoding="utf-8"))
        self.assertEqual(env["name"], "rtrans-bioc-ci")
        self.assertEqual(env["channels"], ["conda-forge", "bioconda", "nodefaults"])
        deps = env["dependencies"]
        names = {str(d).split("=")[0] for d in deps}
        required = {
            "python", "pyyaml", "openpyxl", "pandas", "jsonschema", "quarto",
            "r-base", "r-data.table", "r-ggplot2", "r-ggrepel", "r-jsonlite",
            "r-yaml", "r-base64enc", "r-r.utils", "r-survival", "r-knitr", "r-rmarkdown",
            "bioconductor-deseq2", "bioconductor-apeglm",
            "bioconductor-limma", "bioconductor-edger", "r-wgcna",
        }
        self.assertTrue(required <= names, sorted(required - names))
        joined = "\n".join(map(str, deps))
        for pin in (
            "r-base=4.5.3",
            "bioconductor-deseq2=1.50.2",
            "bioconductor-apeglm=1.32.0",
            "bioconductor-limma=3.68.5",
            "bioconductor-edger=4.10.7",
            "r-wgcna=1.74",
            "quarto=1.11.9",
            "dart-sass=1.101.0",
            "r-knitr=1.52",
            "r-rmarkdown=2.32",
        ):
            self.assertIn(pin, joined)

    def test_production_env_and_lockfile_share_edgeR_limma_pair(self):
        """Issue #74: production spec, lockfile and Bioc CI pin the same pair."""
        prod = yaml.safe_load(
            (ROOT / "workflow" / "envs" / "rtrans.yaml").read_text(encoding="utf-8")
        )
        prod_joined = "\n".join(map(str, prod["dependencies"]))
        self.assertIn("bioconductor-edger=4.10.7", prod_joined)
        self.assertIn("bioconductor-limma=3.68.5", prod_joined)
        lock_text = (
            ROOT / "workflow" / "envs" / "rtrans.lock.linux-64.txt"
        ).read_text(encoding="utf-8")
        self.assertIn("bioconductor-edger-4.10.7-", lock_text)
        self.assertIn("bioconductor-limma-3.68.5-", lock_text)
        # Compatibility wrapper documents/uses normLibSizes with an explicit
        # guarded fallback for older edgeR builds.
        shared = (ROOT / "workflow" / "scripts" / "modern_de_shared.R").read_text(
            encoding="utf-8"
        )
        self.assertIn("modern_de_norm_lib_sizes", shared)
        self.assertIn("normLibSizes", shared)
        self.assertIn("calcNormFactors", shared)


class BiocFixtureAndBaselineTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.fixture = ROOT / "tests" / "fixtures" / "bioc"
        cls.baseline_path = ROOT / "tests" / "reference" / "bioc" / "baseline.json"
        cls.baseline = json.loads(cls.baseline_path.read_text(encoding="utf-8"))

    def _read_tsv(self, path):
        lines = path.read_text(encoding="utf-8").splitlines()
        return [line.split("\t") for line in lines if line]

    def test_fixture_files_integrity(self):
        samples = self._read_tsv(self.fixture / "samples.tsv")
        self.assertEqual(samples[0], ["Sample names", "Condition"])
        self.assertEqual(len(samples) - 1, 8)
        sample_names = [r[0] for r in samples[1:]]
        self.assertEqual(len(set(sample_names)), 8)
        self.assertEqual(sum(1 for r in samples[1:] if r[1] == "control"), 4)
        self.assertEqual(sum(1 for r in samples[1:] if r[1] == "treatment"), 4)

        counts = self._read_tsv(self.fixture / "counts.tsv")
        self.assertEqual(counts[0], ["gene_id"] + sample_names)
        self.assertEqual(len(counts) - 1, 80)
        genes = [r[0] for r in counts[1:]]
        self.assertEqual(len(set(genes)), 80)
        for row in counts[1:]:
            self.assertEqual(len(row), 9)
            for value in row[1:]:
                num = float(value)
                self.assertTrue(math.isfinite(num) and num >= 0)
                self.assertEqual(num, int(num), f"non-integer count in fixture: {value}")

        groups = self._read_tsv(self.fixture / "wgcna_groups.tsv")
        self.assertEqual(groups[0], ["Sample names", "Condition", "Batch"])
        self.assertEqual([r[0] for r in groups[1:]], sample_names)
        self.assertTrue(all(r[2] in ("0", "1") for r in groups[1:]))

        cpm_lines = self._read_tsv(self.fixture / "legacy" / "CPMs.tsv")
        self.assertEqual(cpm_lines[0], sample_names)
        self.assertEqual(len(cpm_lines) - 1, 80)
        self.assertEqual([r[0] for r in cpm_lines[1:]], genes)
        for row in cpm_lines[1:]:
            self.assertEqual(len(row), 9)
            for value in row[1:]:
                num = float(value)
                self.assertTrue(math.isfinite(num) and num >= 0)

        design = self.baseline["fixture_design"]
        self.assertEqual(design["up_genes"], [f"G{i:03d}" for i in range(1, 11)])
        self.assertEqual(design["down_genes"], [f"G{i:03d}" for i in range(11, 21)])
        self.assertTrue(set(design["up_genes"]) <= set(genes))
        self.assertTrue(set(design["down_genes"]) <= set(genes))

    def test_fixture_generator_matches_committed_files(self):
        generator = self.fixture / "generate_fixture.py"
        with tempfile.TemporaryDirectory() as td:
            proc = subprocess.run(
                [sys.executable, str(generator), "--out-dir", td],
                capture_output=True, text=True,
            )
            self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
            for rel in (
                "samples.tsv",
                "counts.tsv",
                "wgcna_groups.tsv",
                Path("legacy") / "CPMs.tsv",
            ):
                # Git autocrlf may check fixtures out with CRLF on Windows;
                # the generator always writes LF, so compare after newline
                # normalization (committed blobs are LF in git).
                generated = (Path(td) / rel).read_bytes().replace(b"\r\n", b"\n")
                committed = (self.fixture / rel).read_bytes().replace(b"\r\n", b"\n")
                self.assertEqual(generated, committed, f"fixture drifted: {rel}")

    def test_baseline_schema_tolerances_and_labels(self):
        baseline = self.baseline
        self.assertEqual(baseline["schema_version"], 1)
        self.assertEqual(baseline["fixture"], "tests/fixtures/bioc")
        self.assertTrue(baseline["reviewed"]["date"])
        self.assertIn("update_baselines.R", baseline["reviewed"]["note"])
        tols = baseline["tolerances"]
        for key in ("log2fc_abs", "cross_method_abs", "legacy_parity_abs", "repeated_run_abs"):
            self.assertGreater(float(tols[key]), 0.0)
        self.assertLessEqual(float(tols["legacy_parity_abs"]), 1e-4)
        self.assertLessEqual(float(tols["repeated_run_abs"]), 1e-4)
        expected = baseline["expected"]
        for key, value in expected.items():
            self.assertIsInstance(value, (int, float), key)
            self.assertTrue(math.isfinite(float(value)), key)
        self.assertGreater(expected["deseq2_forward_median_up_log2fc"], 0)
        self.assertLess(expected["deseq2_forward_median_down_log2fc"], 0)
        self.assertLess(expected["deseq2_reverse_median_up_log2fc"], 0)
        self.assertGreater(expected["deseq2_reverse_median_down_log2fc"], 0)
        self.assertGreater(expected["limma_voom_median_up_logfc"], 0)
        self.assertLess(expected["limma_voom_median_down_logfc"], 0)
        self.assertGreater(expected["limma_trend_median_up_logfc"], 0)
        self.assertLess(expected["limma_trend_median_down_logfc"], 0)
        self.assertGreater(expected["edger_ql_median_up_logfc"], 0)
        self.assertLess(expected["edger_ql_median_down_logfc"], 0)
        self.assertLess(expected["edger_ql_reverse_median_up_logfc"], 0)
        self.assertGreater(expected["edger_ql_reverse_median_down_logfc"], 0)
        thresholds = baseline["thresholds"]
        self.assertGreater(thresholds["min_direction_fraction"], 0.5)
        self.assertLessEqual(thresholds["min_direction_fraction"], 1.0)
        self.assertGreater(thresholds["deseq2_min_sig_up"], 0)
        self.assertGreater(thresholds["edger_ql_min_sig_up"], 0)
        self.assertGreaterEqual(thresholds["edger_ql_null_max_sig"], 0)
        self.assertGreater(thresholds["edger_ql_null_max_abs_median_logfc"], 0)
        self.assertGreater(thresholds["wgcna_min_modules"], 0)
        labels = baseline["labels"]
        self.assertEqual(labels["deseq2_method_label"], "DESeq2 + apeglm")
        self.assertEqual(labels["limma_voom_effect"], "Condition:treatment_vs_control")
        self.assertEqual(labels["reverse_limma_effect"], "Condition:control_vs_treatment")
        self.assertEqual(labels["edger_ql_method_label"], "edgeR QL F-test")
        self.assertEqual(labels["edger_ql_effect"], "Condition:treatment_vs_control")
        self.assertEqual(labels["reverse_edger_ql_effect"], "Condition:control_vs_treatment")

    def test_report_params_helper_roundtrip(self):
        with tempfile.TemporaryDirectory() as td:
            results = Path(td) / "results"
            modern = results / "models" / "bioc_model" / "modern"
            modern.mkdir(parents=True)
            manifest = modern / "modern_de.manifest.json"
            manifest.write_text('{"step":"modern_de"}', encoding="utf-8", newline="\n")
            model_out = Path(td) / "model_report_params.json"
            summary_out = Path(td) / "summary_report_params.json"
            proc = subprocess.run(
                [
                    sys.executable, str(ROOT / "tests" / "bioc" / "write_report_params.py"),
                    "--root", str(ROOT), "--results-dir", str(results),
                    "--slug", "bioc_model", "--model", "Condition",
                    "--model-out", str(model_out), "--summary-out", str(summary_out),
                ],
                capture_output=True, text=True,
            )
            self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
            model_params = load_report_params(model_out, kind="model")
            summary_params = load_report_params(summary_out, kind="summary")
            self.assertEqual(model_params["schema_version"], 1)
            self.assertTrue(model_params["manifests"]["modern"].endswith(".manifest.json"))
            self.assertEqual(summary_params["models"][0]["slug"], "bioc_model")
            skipped = {x["step"] for x in model_params["analysis_plan"]["skipped_steps"]}
            self.assertIn("enrichplot_viz", skipped)
            self.assertIn("legacy_de", skipped)
            self.assertEqual(summary_params["analysis_plan"]["skipped_steps"][0]["code"],
                             "disabled_by_config")

    def test_r_integration_and_update_scripts_cover_contract(self):
        r_test = (ROOT / "tests" / "test_bioc_integration.R").read_text(encoding="utf-8")
        required = [
            "DESeq2", "apeglm", "limma", "WGCNA", "quarto", "knitr", "rmarkdown",
            "step_modern_de.R", "step_wgcna.R", "model_report.qmd", "summary_report.qmd",
            "check_results.py", "write_report_params.py",
            "deseq2,limma_voom,limma_trend,edger_ql,plots",
            "deseq2_shrinkage", "method_label", "coefficient_sign",
            "edger_ql", "glmQLFit", "glmQLFTest", "normLibSizes",
            "Conditiontreatment:Batch1", "null_counts",
            "legacy_cpm_alignment", "legacy_parity_abs", "repeated_run_abs",
            "cross_method_abs", "baseline.json", "--update-baselines",
            "failure_diagnostics.txt", "observed_metrics.json", "session_info.txt",
            "WGCNA groups file not found", "missing", "--artifacts-dir",
            "Quarto render failed",
        ]
        for needle in required:
            self.assertIn(needle, r_test, needle)
        self.assertNotIn("%||%", r_test)

        update_script = (ROOT / "tests" / "bioc" / "update_baselines.R").read_text(encoding="utf-8")
        self.assertIn("tests\", \"test_bioc_integration.R\"", update_script.replace("'", '"'))
        self.assertIn("--update-baselines", update_script)
        self.assertIn("review", update_script.lower())

        helper = (ROOT / "tests" / "bioc" / "write_report_params.py").read_text(encoding="utf-8")
        self.assertIn("write_model_report_params", helper)
        self.assertIn("write_summary_report_params", helper)
        self.assertIn("skipped_steps", helper)

    def test_documentation_covers_baseline_updates_and_diagnostics(self):
        readme = (ROOT / "tests" / "bioc" / "README.md").read_text(encoding="utf-8")
        for needle in (
            "Updating baselines", "update_baselines.R", "failure_diagnostics.txt",
            "observed_metrics.json", "upload-artifact", "Legacy parity",
            "Missing artifacts", "repeated runs", "DESeq2 + apeglm",
        ):
            self.assertIn(needle, readme, needle)

        top_readme = (ROOT / "README.md").read_text(encoding="utf-8")
        for needle in (
            "bioc-integration", "tests/test_bioc_integration.R",
            "tests/bioc/update_baselines.R", "tests/fixtures/bioc",
            "tests/reference/bioc/baseline.json", "workflow/envs/rtrans-bioc-ci.yaml",
            "tests/bioc/README.md",
        ):
            self.assertIn(needle, top_readme, needle)

        arch = (ROOT / "docs" / "architecture.md").read_text(encoding="utf-8")
        for needle in (
            "issue #8", "bioc-integration", "tests/test_bioc_integration.R",
            "update_baselines.R", "failure_diagnostics.txt",
            "tests/reference/bioc/baseline.json", "legacy",
        ):
            self.assertIn(needle, arch, needle)


if __name__ == "__main__":
    unittest.main()
