import importlib.util
import json
import subprocess
import sys
import tomllib
import unittest

import yaml

from helpers import ROOT

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
import compare_runs  # noqa: E402


def _load_check_static():
    path = ROOT / "bin" / "check_static.py"
    spec = importlib.util.spec_from_file_location("rtrans_check_static", path)
    mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(mod)
    return mod


class StaticCheckToolTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.mod = _load_check_static()

    def test_repository_yaml_and_schema_are_valid(self):
        result = self.mod.check_static()
        self.assertTrue(result["ok"], result.get("errors"))
        self.assertTrue(result["schema_checked"])
        self.assertGreaterEqual(result["yaml_file_count"], 10)
        self.assertIn("config/config.yaml", result["yaml_files"])
        self.assertIn("workflow/schemas/config.schema.yaml", result["yaml_files"])
        self.assertIn(".github/workflows/ci.yml", result["yaml_files"])
        self.assertEqual(result["errors"], [])

    def test_duplicate_yaml_keys_are_rejected(self):
        with self.assertRaises(yaml.constructor.ConstructorError):
            yaml.load(
                "steps:\n  qc: true\n  qc: false\n",
                Loader=self.mod._UniqueKeyLoader,
            )

    def test_cli_json_summary(self):
        proc = subprocess.run(
            [sys.executable, str(ROOT / "bin" / "check_static.py"), "--json"],
            capture_output=True,
            text=True,
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        payload = json.loads(proc.stdout)
        self.assertTrue(payload["ok"])
        self.assertEqual(payload["yaml_file_count"], len(payload["yaml_files"]))

    def test_r_syntax_checker_script_is_wired(self):
        script = (ROOT / "bin" / "check_r_syntax.R").read_text(encoding="utf-8")
        self.assertIn("parse(file = f", script)
        self.assertIn("workflow/scripts", script)
        self.assertIn("tests", script)
        ci = yaml.safe_load((ROOT / ".github" / "workflows" / "ci.yml").read_text(encoding="utf-8"))
        r_runs = "\n".join(str(step.get("run", "")) for step in ci["jobs"]["r-tests"]["steps"])
        self.assertIn("bin/check_r_syntax.R", r_runs)
        self.assertIn("bin/check_r_coverage.R", r_runs)
        self.assertIn("any::covr", str(ci["jobs"]["r-tests"]["steps"][2]))


class StaticToolingPolicyTests(unittest.TestCase):
    def test_pyproject_configures_ruff_mypy_and_coverage(self):
        with open(ROOT / "pyproject.toml", "rb") as fh:
            cfg = tomllib.load(fh)
        ruff = cfg["tool"]["ruff"]["lint"]
        self.assertEqual(ruff["select"], ["E4", "E7", "E9", "F"])
        self.assertIn("F821", ruff["per-file-ignores"]["workflow/scripts/rule_*.py"])
        mypy_files = cfg["tool"]["mypy"]["files"]
        self.assertIn("workflow/scripts/env_lock.py", mypy_files)
        self.assertIn("bin/check_env_lock.py", mypy_files)
        self.assertIn("workflow/scripts/rtrans_core/cache_adapter.py", mypy_files)
        self.assertIn("bin/rtrans.py", mypy_files)
        self.assertIn("workflow/scripts/rtrans_cli/cache.py", mypy_files)
        self.assertIn("workflow/scripts/rtrans_cli/excel_project.py", mypy_files)
        self.assertIn("workflow/scripts/compare_runs.py", mypy_files)
        self.assertIn("workflow/scripts/publication_lib/facts.py", mypy_files)
        self.assertIn("workflow/scripts/de_excel_lib/workbook.py", mypy_files)
        self.assertIn("workflow/scripts/power_analysis_lib/stats.py", mypy_files)
        self.assertTrue(cfg["tool"]["mypy"]["ignore_missing_imports"])
        self.assertTrue(cfg["tool"]["mypy"]["warn_unused_ignores"])
        self.assertIn("branch", cfg["tool"]["coverage"]["run"])
        self.assertTrue(cfg["tool"]["coverage"]["report"]["show_missing"])

    def test_ci_has_static_analysis_job_lint_typecheck_and_coverage(self):
        ci = yaml.safe_load((ROOT / ".github" / "workflows" / "ci.yml").read_text(encoding="utf-8"))
        jobs = ci["jobs"]
        self.assertIn("static-analysis", jobs)
        static_runs = "\n".join(
            str(step.get("run", "")) for step in jobs["static-analysis"]["steps"]
        )
        self.assertIn("ruff check .", static_runs)
        self.assertIn("ruff format --check", static_runs)
        self.assertIn("mypy", static_runs)
        self.assertIn("bin/check_static.py", static_runs)

        python_runs = "\n".join(str(step.get("run", "")) for step in jobs["python-tests"]["steps"])
        self.assertIn("coverage run", python_runs)
        self.assertIn("coverage report", python_runs)
        self.assertIn("--fail-under=", python_runs)
        for module_glob in (
            "rtrans_core/*.py",
            "rtrans_cli/*.py",
            "compare_runs_lib/*.py",
            "publication_lib/*.py",
            "de_excel_lib/*.py",
            "power_analysis_lib/*.py",
            "bin/rtrans.py",
        ):
            self.assertIn(module_glob, python_runs)

    def test_ruff_lint_passes_when_ruff_is_available(self):
        if importlib.util.find_spec("ruff") is None:
            self.skipTest("ruff is not installed in this environment")
        proc = subprocess.run(
            [sys.executable, "-m", "ruff", "check", "."],
            cwd=ROOT,
            capture_output=True,
            text=True,
        )
        self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)

    def test_guarded_modules_are_ruff_formatted_when_available(self):
        if importlib.util.find_spec("ruff") is None:
            self.skipTest("ruff is not installed in this environment")
        guarded = [
            "workflow/scripts/env_lock.py",
            "workflow/scripts/minimal_contract.py",
            "workflow/scripts/step_registry.py",
            "workflow/scripts/rtrans_core/cache.py",
            "workflow/scripts/rtrans_core/__init__.py",
            "workflow/scripts/rtrans_core/env_lock.py",
            "workflow/scripts/rtrans_core/hashing.py",
            "workflow/scripts/rtrans_core/io.py",
            "workflow/scripts/rtrans_core/lock_parse.py",
            "workflow/scripts/rtrans_core/metadata.py",
            "workflow/scripts/rtrans_core/numbers.py",
            "workflow/scripts/rtrans_core/paths.py",
            "workflow/scripts/rtrans_core/tables.py",
            "workflow/scripts/rtrans_core/text.py",
            "workflow/scripts/rtrans_core/time.py",
            "workflow/scripts/rule_analysis_plan.py",
            "workflow/scripts/rule_dashboard.py",
            "workflow/scripts/rule_de_excel.py",
            "workflow/scripts/rule_report_params.py",
            "workflow/scripts/rule_run_manifest.py",
            "workflow/scripts/rule_summary_report_params.py",
            "bin/check_env_lock.py",
            "bin/check_static.py",
            "bin/rtrans-cache.py",
            "tests/test_cache_admin.py",
            "tests/test_core_refactor.py",
            "tests/test_env_lock.py",
            "tests/test_static_analysis.py",
            "bin/rtrans.py",
            "tests/test_cache_parity.py",
            "tests/test_rtrans_excel_import.py",
            "workflow/scripts/compare_runs_lib/__init__.py",
            "workflow/scripts/compare_runs_lib/cli.py",
            "workflow/scripts/compare_runs_lib/constants.py",
            "workflow/scripts/compare_runs_lib/diff.py",
            "workflow/scripts/compare_runs_lib/errors.py",
            "workflow/scripts/compare_runs_lib/exports.py",
            "workflow/scripts/compare_runs_lib/html.py",
            "workflow/scripts/compare_runs_lib/serialization.py",
            "workflow/scripts/compare_runs_lib/stats.py",
            "workflow/scripts/de_excel.py",
            "workflow/scripts/de_excel_lib/__init__.py",
            "workflow/scripts/de_excel_lib/analysis.py",
            "workflow/scripts/de_excel_lib/cli.py",
            "workflow/scripts/de_excel_lib/configuration.py",
            "workflow/scripts/de_excel_lib/constants.py",
            "workflow/scripts/de_excel_lib/groups.py",
            "workflow/scripts/de_excel_lib/helpers.py",
            "workflow/scripts/de_excel_lib/selection.py",
            "workflow/scripts/de_excel_lib/tables.py",
            "workflow/scripts/de_excel_lib/workbook.py",
            "workflow/scripts/power_analysis.py",
            "workflow/scripts/power_analysis_lib/__init__.py",
            "workflow/scripts/power_analysis_lib/cli.py",
            "workflow/scripts/power_analysis_lib/constants.py",
            "workflow/scripts/power_analysis_lib/models.py",
            "workflow/scripts/power_analysis_lib/params.py",
            "workflow/scripts/power_analysis_lib/report.py",
            "workflow/scripts/power_analysis_lib/stats.py",
            "workflow/scripts/publication.py",
            "workflow/scripts/publication_lib/__init__.py",
            "workflow/scripts/publication_lib/citations.py",
            "workflow/scripts/publication_lib/cli.py",
            "workflow/scripts/publication_lib/constants.py",
            "workflow/scripts/publication_lib/facts.py",
            "workflow/scripts/publication_lib/helpers.py",
            "workflow/scripts/publication_lib/software.py",
            "workflow/scripts/publication_lib/tables.py",
            "workflow/scripts/rtrans_cli/__init__.py",
            "workflow/scripts/rtrans_cli/cache.py",
            "workflow/scripts/rtrans_cli/common.py",
            "workflow/scripts/rtrans_cli/dispatch.py",
            "workflow/scripts/rtrans_cli/excel_project.py",
            "workflow/scripts/rtrans_cli/init.py",
            "workflow/scripts/rtrans_cli/doctor.py",
            "workflow/scripts/rtrans_cli/plan.py",
            "workflow/scripts/rtrans_cli/plan_summary.py",
            "workflow/scripts/rtrans_cli/report.py",
            "workflow/scripts/rtrans_cli/run.py",
            "workflow/scripts/rtrans_cli/status.py",
            "workflow/scripts/rtrans_cli/validate.py",
            "workflow/scripts/rtrans_core/cache_adapter.py",
        ]
        proc = subprocess.run(
            [sys.executable, "-m", "ruff", "format", "--check", *guarded],
            cwd=ROOT,
            capture_output=True,
            text=True,
        )
        self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)

    def test_mypy_incremental_allowlist_passes_when_available(self):
        if importlib.util.find_spec("mypy") is None:
            self.skipTest("mypy is not installed in this environment")
        proc = subprocess.run(
            [sys.executable, "-m", "mypy"],
            cwd=ROOT,
            capture_output=True,
            text=True,
            timeout=180,
        )
        self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)


class StaticBugfixRegressionTests(unittest.TestCase):
    def test_compare_input_diff_preserves_changed_list_and_boolean_flag(self):
        a = [
            {
                "role": "samples",
                "path": "samples.tsv",
                "exists": True,
                "size": 10,
                "sha256": "a" * 64,
            }
        ]
        b = [
            {
                "role": "samples",
                "path": "samples.tsv",
                "exists": True,
                "size": 11,
                "sha256": "b" * 64,
            }
        ]
        diff = compare_runs._diff_input_entries(a, b)
        self.assertIsInstance(diff["changed"], list)
        self.assertEqual(len(diff["changed"]), 1)
        self.assertEqual(diff["changed"][0]["role"], "samples")
        self.assertTrue(diff["has_changes"])
        same = compare_runs._diff_input_entries(a, a)
        self.assertEqual(same["changed"], [])
        self.assertFalse(same["has_changes"])


if __name__ == "__main__":
    unittest.main()
