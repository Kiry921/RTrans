"""Tests for issue #96: actionable validation diagnostics and ``rtrans doctor``.

The doctor tests use temporary fixtures and fake PATH executables (or injected
checkers) so they never require R/Snakemake or network access.  File snapshots
(mtimes/hashes/list of files) assert the doctor is strictly read-only.
"""

from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import yaml

from helpers import ROOT, make_workbook

RTRANS_PY = ROOT / "bin" / "rtrans.py"
CONVERTER = ROOT / "bin" / "rtrans-params-to-yaml.py"

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
from rtrans_cli import doctor as doctor_mod  # noqa: E402


def _run_cli(args, *, env=None, cwd=None):
    return subprocess.run(
        [sys.executable, str(RTRANS_PY), *map(str, args)],
        capture_output=True,
        text=True,
        encoding="utf-8",
        env=env,
        cwd=cwd,
    )


def _make_fake_tools(base: Path):
    """Create fake snakemake/Rscript executables for PATH-based CLI tests."""
    tool_dir = base / "fakebin"
    tool_dir.mkdir(parents=True, exist_ok=True)
    for tool, output in (("snakemake", "FAKE_SNAKEMAKE"), ("Rscript", "RTRANS_DOCTOR_OK")):
        if os.name == "nt":
            exe = tool_dir / f"{tool}.cmd"
            exe.write_text(
                f"@echo off\r\necho {output}\r\nexit /b 0\r\n",
                encoding="utf-8",
            )
        else:
            exe = tool_dir / tool
            exe.write_text(f'#!/bin/sh\necho "{output}"\nexit 0\n', encoding="utf-8", newline="\n")
            exe.chmod(exe.stat().st_mode | 0o111)
    return tool_dir


def _doctor_env(tool_dir: Path):
    env = dict(os.environ)
    env["PATH"] = str(tool_dir)
    env.pop("RTRANS_SNAKEMAKE", None)
    return env


def _make_project(
    base: Path,
    *,
    samples_text="Sample names\tCondition\ns1\tcontrol\ns2\ttreat\n",
    models=None,
    counts_dir="counts",
    counts_files=("s1.txt", "s2.txt"),
    counts_table=None,
    results_exists=True,
    extra_config=None,
):
    root = base / "project"
    (root / "config").mkdir(parents=True, exist_ok=True)
    (root / "workflow" / "schemas").mkdir(parents=True, exist_ok=True)
    (root / "workflow" / "organisms.yaml").write_text(
        (ROOT / "workflow" / "organisms.yaml").read_text(encoding="utf-8"),
        encoding="utf-8",
    )
    (root / "workflow" / "schemas" / "config.schema.yaml").write_text(
        (ROOT / "workflow" / "schemas" / "config.schema.yaml").read_text(encoding="utf-8"),
        encoding="utf-8",
    )
    (root / "config" / "samples.tsv").write_text(samples_text, encoding="utf-8")
    counts_path = root / counts_dir
    if counts_table is None and counts_files:
        counts_path.mkdir(parents=True, exist_ok=True)
        for name in counts_files:
            (counts_path / name).write_text("g1\t1\ng2\t2\n", encoding="utf-8")
    cfg = {
        "species": "human",
        "organism": "human",
        "results_dir": "results",
        "samples": "config/samples.tsv",
        "counts": {
            "dir": counts_dir,
            "suffix": ".txt",
            "table": counts_table,
            "fractional_policy": "reject",
            "cache": "auto",
        },
        "models": models if models is not None else [{"name": "Condition", "slug": "condition"}],
    }
    if extra_config:
        cfg.update(extra_config)
    cfg_path = root / "config" / "config.yaml"
    cfg_path.write_text(yaml.safe_dump(cfg, sort_keys=False), encoding="utf-8")
    if results_exists:
        (root / "results").mkdir(parents=True, exist_ok=True)
    return root, cfg_path, cfg


def _snapshot(root: Path):
    snapshot = {}
    for path in sorted(p for p in root.rglob("*") if p.is_file()):
        rel = path.relative_to(root).as_posix()
        stat = path.stat()
        snapshot[rel] = (
            stat.st_size,
            stat.st_mtime_ns,
            hashlib.sha256(path.read_bytes()).hexdigest(),
        )
    return snapshot


class DoctorTests(unittest.TestCase):
    def _fake_dir(self, tmp: Path):
        return _make_fake_tools(tmp)

    def test_doctor_healthy_json_contract_and_read_only(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            root, cfg_path, _cfg = _make_project(tmp)
            tool_dir = self._fake_dir(tmp)
            before = _snapshot(root)
            proc = _run_cli(
                ["doctor", cfg_path, "--json"],
                env=_doctor_env(tool_dir),
                cwd=root,
            )
            self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
            payload = json.loads(proc.stdout)
            self.assertTrue(payload["ok"])
            self.assertEqual(payload["command"], "doctor")
            self.assertFalse(payload["strict"])
            self.assertTrue(payload["read_only"])
            self.assertEqual(payload["errors"], [])
            self.assertEqual(payload["warnings"], [])
            self.assertEqual(payload["error_count"], 0)
            self.assertEqual(payload["warning_count"], 0)
            self.assertIn("summary", payload)
            categories = {c["category"] for c in payload["checks"]}
            self.assertTrue(
                {"environment", "config", "samples", "counts", "results"}.issubset(categories)
            )
            names = {c["name"] for c in payload["checks"]}
            for expected in (
                "environment.python",
                "environment.python_packages",
                "environment.snakemake",
                "environment.r",
                "config.validation",
                "counts.inputs",
                "samples.ids",
                "predictors.values",
                "results.writable",
            ):
                self.assertIn(expected, names)
            after = _snapshot(root)
            self.assertEqual(before, after)

            human = _run_cli(["doctor", cfg_path], env=_doctor_env(tool_dir), cwd=root)
            self.assertEqual(human.returncode, 0, human.stdout + human.stderr)
            self.assertIn("Environment:", human.stdout)
            self.assertIn("Project / inputs:", human.stdout)
            self.assertIn("Result: OK", human.stdout)
            self.assertIn("validate -> doctor -> plan -> run --dry-run", human.stdout)
            self.assertEqual(before, _snapshot(root))

    def test_doctor_blocking_failures_and_hints(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            tool_dir = self._fake_dir(tmp)
            env = _doctor_env(tool_dir)

            # Missing counts directory.
            root, cfg_path, _cfg = _make_project(
                tmp / "case1", counts_dir="missing_counts", counts_files=()
            )
            proc = _run_cli(["doctor", cfg_path, "--json"], env=env, cwd=root)
            self.assertEqual(proc.returncode, 1)
            payload = json.loads(proc.stdout)
            self.assertFalse(payload["ok"])
            text = json.dumps(payload)
            self.assertIn("counts directory not found", text)
            self.assertIn("missing_counts", text)
            self.assertIn("hint", text)

            # Missing counts file (sample mismatch).
            root, cfg_path, _cfg = _make_project(
                tmp / "case2",
                samples_text="Sample names\tCondition\ns1\tcontrol\ns2\ttreat\ns3\tctrl\n",
            )
            proc = _run_cli(["doctor", cfg_path, "--json"], env=env, cwd=root)
            self.assertEqual(proc.returncode, 1)
            payload = json.loads(proc.stdout)
            text = json.dumps(payload)
            self.assertIn("counts file not found", text)
            self.assertIn("s3", text)
            self.assertIn("counts/s3.txt".replace("/", os.sep), text.replace("\\\\", "\\"))

            # Counts table sample mismatch.
            root = tmp / "case3" / "project"
            (root / "config").mkdir(parents=True)
            (root / "workflow" / "schemas").mkdir(parents=True)
            (root / "workflow" / "organisms.yaml").write_text(
                (ROOT / "workflow" / "organisms.yaml").read_text(encoding="utf-8"),
                encoding="utf-8",
            )
            (root / "workflow" / "schemas" / "config.schema.yaml").write_text(
                (ROOT / "workflow" / "schemas" / "config.schema.yaml").read_text(encoding="utf-8"),
                encoding="utf-8",
            )
            (root / "config" / "samples.tsv").write_text(
                "Sample names\tCondition\ns1\tcontrol\ns2\ttreat\n", encoding="utf-8"
            )
            (root / "config" / "counts.tsv").write_text("gene_id\ts1\ng1\t1\n", encoding="utf-8")
            (root / "results").mkdir()
            cfg = {
                "species": "human",
                "organism": "human",
                "results_dir": "results",
                "samples": "config/samples.tsv",
                "counts": {"dir": "config", "suffix": ".tsv", "table": "config/counts.tsv"},
                "models": [{"name": "Condition", "slug": "condition"}],
            }
            cfg_path = root / "config" / "config.yaml"
            cfg_path.write_text(yaml.safe_dump(cfg, sort_keys=False), encoding="utf-8")
            proc = _run_cli(["doctor", cfg_path, "--json"], env=env, cwd=root)
            self.assertEqual(proc.returncode, 1)
            payload = json.loads(proc.stdout)
            text = json.dumps(payload)
            self.assertIn("sample mismatch", text)
            self.assertIn("s2", text)

            # Missing predictor column.
            root, cfg_path, _cfg = _make_project(
                tmp / "case4",
                samples_text="Sample names\tCondition\ns1\tcontrol\ns2\ttreat\n",
                models=[{"name": "Treatment", "slug": "treatment"}],
            )
            proc = _run_cli(["doctor", cfg_path, "--json"], env=env, cwd=root)
            self.assertEqual(proc.returncode, 1)
            payload = json.loads(proc.stdout)
            text = json.dumps(payload)
            self.assertIn("predictor column(s) not found", text)
            self.assertIn("Treatment", text)
            self.assertIn("samples.tsv", text)

            # Duplicate sample IDs.
            root, cfg_path, _cfg = _make_project(
                tmp / "case5",
                samples_text="Sample names\tCondition\ns1\tcontrol\ns1\ttreat\n",
                models=[{"name": "Condition", "slug": "condition"}],
                counts_files=("s1.txt",),
            )
            proc = _run_cli(["doctor", cfg_path, "--json"], env=env, cwd=root)
            self.assertEqual(proc.returncode, 1)
            payload = json.loads(proc.stdout)
            text = json.dumps(payload)
            self.assertIn("duplicate sample", text.lower())
            self.assertIn("rows", text.lower())

            # Constant predictor (design not estimable).
            root, cfg_path, _cfg = _make_project(
                tmp / "case6",
                samples_text="Sample names\tCondition\ns1\tcontrol\ns2\tcontrol\n",
            )
            proc = _run_cli(["doctor", cfg_path, "--json"], env=env, cwd=root)
            self.assertEqual(proc.returncode, 1)
            payload = json.loads(proc.stdout)
            text = json.dumps(payload)
            self.assertIn("constant predictor", text)
            self.assertIn("design not estimable", text)

            # Invalid YAML config.
            root, cfg_path, _cfg = _make_project(tmp / "case7")
            cfg_path.write_text("species: human\nsamples: [unclosed\n", encoding="utf-8")
            proc = _run_cli(["doctor", cfg_path, "--json"], env=env, cwd=root)
            self.assertEqual(proc.returncode, 1)
            payload = json.loads(proc.stdout)
            self.assertFalse(payload["ok"])
            text = payload["errors"][0] + " " + json.dumps(payload.get("diagnostics"))
            self.assertIn("invalid YAML", text)
            self.assertIn("line=", text)
            self.assertIn("column=", text)
            self.assertIn("hint", text)

            # Unsupported config value (schema enum).
            root, cfg_path, _cfg = _make_project(tmp / "case8")
            cfg = yaml.safe_load(cfg_path.read_text(encoding="utf-8"))
            cfg["counts"]["fractional_policy"] = "ceil"
            cfg_path.write_text(yaml.safe_dump(cfg, sort_keys=False), encoding="utf-8")
            proc = _run_cli(["doctor", cfg_path, "--json"], env=env, cwd=root)
            self.assertEqual(proc.returncode, 1)
            payload = json.loads(proc.stdout)
            text = json.dumps(payload)
            self.assertIn("counts.fractional_policy", text)
            self.assertIn("ceil", text)
            self.assertIn("reject", text)
            self.assertIn("hint", text)

            # Missing annotation file.
            root, cfg_path, _cfg = _make_project(
                tmp / "case9", extra_config={"annotations": "config/missing_annotations.tsv"}
            )
            proc = _run_cli(["doctor", cfg_path, "--json"], env=env, cwd=root)
            self.assertEqual(proc.returncode, 1)
            payload = json.loads(proc.stdout)
            text = json.dumps(payload)
            self.assertIn("annotations", text)
            self.assertIn("not found", text)

            # Missing configured opt-in input file.
            root, cfg_path, _cfg = _make_project(
                tmp / "case10",
                extra_config={"de_excel": {"gene_order_file": "config/missing_order.tsv"}},
            )
            proc = _run_cli(["doctor", cfg_path, "--json"], env=env, cwd=root)
            self.assertEqual(proc.returncode, 1)
            payload = json.loads(proc.stdout)
            text = json.dumps(payload)
            self.assertIn("gene_order_file", text)
            self.assertIn("not found", text)

    def test_doctor_warnings_only_and_strict(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            tool_dir = self._fake_dir(tmp)
            env = _doctor_env(tool_dir)
            root, cfg_path, _cfg = _make_project(tmp, results_exists=False)
            before = _snapshot(root)
            proc = _run_cli(["doctor", cfg_path, "--json"], env=env, cwd=root)
            self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
            payload = json.loads(proc.stdout)
            self.assertTrue(payload["ok"])
            self.assertFalse(payload["strict"])
            self.assertEqual(payload["errors"], [])
            self.assertGreaterEqual(payload["warning_count"], 1)
            warning_checks = [c for c in payload["checks"] if c["status"] == "warning"]
            self.assertTrue(warning_checks)
            self.assertIn("results.writable", {c["name"] for c in warning_checks})
            self.assertFalse((root / "results").exists())
            self.assertEqual(before, _snapshot(root))

            strict = _run_cli(["doctor", cfg_path, "--json", "--strict"], env=env, cwd=root)
            self.assertEqual(strict.returncode, 1)
            strict_payload = json.loads(strict.stdout)
            self.assertFalse(strict_payload["ok"])
            self.assertTrue(strict_payload["strict"])
            self.assertTrue(strict_payload["strict_failed"])
            self.assertEqual(strict_payload["errors"], [])
            self.assertGreaterEqual(strict_payload["warning_count"], 1)
            self.assertEqual(before, _snapshot(root))

    def test_doctor_missing_executables_via_path_and_packages_mocked(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            root, cfg_path, _cfg = _make_project(tmp)
            empty_path = tmp / "empty_path"
            empty_path.mkdir()
            env = dict(os.environ)
            env["PATH"] = str(empty_path)
            env.pop("RTRANS_SNAKEMAKE", None)
            proc = _run_cli(["doctor", cfg_path, "--json"], env=env, cwd=root)
            self.assertEqual(proc.returncode, 1)
            payload = json.loads(proc.stdout)
            self.assertFalse(payload["ok"])
            checks = {c["name"]: c for c in payload["checks"]}
            self.assertEqual(checks["environment.snakemake"]["status"], "failed")
            self.assertEqual(checks["environment.r"]["status"], "failed")
            self.assertIn("snakemake", json.dumps(payload["errors"]).lower())
            self.assertIn("rscript", json.dumps(payload["errors"]).lower())

            # Missing Python package + missing R package via injected checkers.
            report = doctor_mod.run_doctor(
                cfg_path,
                strict=False,
                env={"PATH": str(empty_path)},
                which=lambda name: f"/fake/{name}",
                package_checker=lambda mod: mod != "pandas",
                r_probe=lambda exe, required, env: {
                    "status": "failed",
                    "missing": ["WGCNA"],
                    "detail": "missing required R package(s): WGCNA",
                },
            )
            self.assertFalse(report["ok"])
            errors_text = "\n".join(report["errors"])
            self.assertIn("pandas", errors_text)
            self.assertIn("WGCNA", errors_text)
            checks = {c["name"]: c for c in report["checks"]}
            self.assertEqual(checks["environment.python_packages"]["status"], "failed")
            self.assertEqual(checks["environment.r_packages"]["status"], "failed")

    def test_doctor_overrides_help_and_no_launch(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            tool_dir = self._fake_dir(tmp)
            env = _doctor_env(tool_dir)
            root, cfg_path, _cfg = _make_project(tmp)
            override = tmp / "override.yaml"
            override_results = root / "alt_results"
            override_results.mkdir()
            override.write_text(yaml.safe_dump({"results_dir": "alt_results"}), encoding="utf-8")
            before = _snapshot(root)
            proc = _run_cli(
                ["doctor", cfg_path, "--configfile", override, "--organism", "mouse", "--json"],
                env=env,
                cwd=root,
            )
            self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
            payload = json.loads(proc.stdout)
            self.assertTrue(payload["ok"])
            self.assertIn(str(override), payload["config_files"])
            self.assertEqual(payload["overrides"]["organism"], "mouse")
            self.assertEqual(before, _snapshot(root))

            help_proc = _run_cli(["doctor", "--help"])
            self.assertEqual(help_proc.returncode, 0, help_proc.stderr)
            self.assertIn("usage: rtrans doctor", help_proc.stdout)
            self.assertIn("--strict", help_proc.stdout)
            self.assertIn("--json", help_proc.stdout)
            self.assertIn("validate -> doctor -> plan -> run --dry-run", help_proc.stdout)


class ValidationActionableMessageTests(unittest.TestCase):
    def _make_validation_project(self, tmp: Path, **kwargs):
        return _make_project(tmp, **kwargs)

    def _run_validate(self, cfg_path, cwd):
        proc = _run_cli(["validate", cfg_path, "--json"], cwd=cwd)
        payload = json.loads(proc.stdout) if proc.stdout.strip().startswith("{") else None
        return proc, payload

    def test_missing_counts_dir_and_file_messages(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            root, cfg_path, _cfg = self._make_validation_project(
                tmp / "a", counts_dir="missing_counts", counts_files=()
            )
            proc, payload = self._run_validate(cfg_path, root)
            self.assertEqual(proc.returncode, 1)
            self.assertIsNotNone(payload)
            self.assertFalse(payload["valid"])
            self.assertFalse(payload["ok"])
            message = "\n".join(payload.get("errors") or []) + "\n" + str(payload.get("error", ""))
            self.assertIn("counts directory not found", message)
            self.assertIn("missing_counts", message)
            self.assertIn("expected", message)
            self.assertIn("hint:", message)
            self.assertIn("counts.dir", message)

            root, cfg_path, _cfg = self._make_validation_project(
                tmp / "b",
                samples_text="Sample names\tCondition\ns1\tcontrol\ns2\ttreat\n",
                counts_files=("s1.txt",),
            )
            proc, payload = self._run_validate(cfg_path, root)
            self.assertEqual(proc.returncode, 1)
            message = "\n".join(payload.get("errors") or [])
            self.assertIn("counts file not found", message)
            self.assertIn("s2", message)
            self.assertIn("counts/s2.txt".replace("/", os.sep), message)
            self.assertIn("hint:", message)

    def test_sample_mismatch_and_missing_predictor_and_duplicate(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            root, cfg_path, _cfg = self._make_validation_project(
                tmp / "a",
                samples_text="Sample names\tCondition\ns1\tcontrol\ns2\ttreat\n",
                models=[{"name": "Treatment", "slug": "treatment"}],
                counts_files=("s1.txt", "s2.txt"),
            )
            proc, payload = self._run_validate(cfg_path, root)
            self.assertEqual(proc.returncode, 1)
            message = "\n".join(payload.get("errors") or [])
            self.assertIn("predictor column(s) not found", message)
            self.assertIn("samples.tsv", message)
            self.assertIn("Treatment", message)
            self.assertIn("expected", message)
            self.assertIn("hint:", message)
            self.assertTrue(any(d.get("hint") for d in payload.get("diagnostics", [])))

            root, cfg_path, _cfg = self._make_validation_project(
                tmp / "b",
                samples_text="Sample names\tCondition\ns1\tcontrol\ns1\ttreat\n",
                counts_files=("s1.txt",),
            )
            proc, payload = self._run_validate(cfg_path, root)
            self.assertEqual(proc.returncode, 1)
            message = "\n".join(payload.get("errors") or [])
            self.assertIn("duplicate sample names", message)
            self.assertIn("samples.tsv", message)
            self.assertIn("Sample names", message)
            self.assertIn("rows", message)
            self.assertIn("hint:", message)

        # Counts table sample mismatch via shared validation.
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            root = tmp / "project"
            (root / "config").mkdir(parents=True)
            (root / "workflow" / "schemas").mkdir(parents=True)
            (root / "workflow" / "organisms.yaml").write_text(
                (ROOT / "workflow" / "organisms.yaml").read_text(encoding="utf-8"),
                encoding="utf-8",
            )
            (root / "workflow" / "schemas" / "config.schema.yaml").write_text(
                (ROOT / "workflow" / "schemas" / "config.schema.yaml").read_text(encoding="utf-8"),
                encoding="utf-8",
            )
            (root / "config" / "samples.tsv").write_text(
                "Sample names\tCondition\ns1\tcontrol\ns2\ttreat\n", encoding="utf-8"
            )
            (root / "config" / "counts.tsv").write_text("gene_id\ts1\ng1\t1\n", encoding="utf-8")
            cfg = {
                "species": "human",
                "organism": "human",
                "results_dir": "results",
                "samples": "config/samples.tsv",
                "counts": {"dir": "config", "suffix": ".tsv", "table": "config/counts.tsv"},
                "models": [{"name": "Condition", "slug": "condition"}],
            }
            cfg_path = root / "config" / "config.yaml"
            cfg_path.write_text(yaml.safe_dump(cfg, sort_keys=False), encoding="utf-8")
            proc, payload = self._run_validate(cfg_path, root)
            self.assertEqual(proc.returncode, 1)
            message = "\n".join(payload.get("errors") or [])
            self.assertIn("sample mismatch", message)
            self.assertIn("s2", message)
            self.assertIn("counts.tsv", message)
            self.assertIn("expected", message)

    def test_invalid_yaml_and_unsupported_value_messages(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            root, cfg_path, _cfg = self._make_validation_project(tmp / "a")
            cfg_path.write_text("species: human\nmodels: [unclosed\n", encoding="utf-8")
            proc, payload = self._run_validate(cfg_path, root)
            self.assertEqual(proc.returncode, 1)
            self.assertFalse(payload["valid"])
            self.assertIn("invalid YAML", payload["error"])
            self.assertIn("line=", payload["error"])
            self.assertIn("column=", payload["error"])
            self.assertIn("hint:", payload["error"])
            diagnostic = payload["diagnostics"][0]
            self.assertEqual(diagnostic["file"], str(cfg_path.resolve()))
            self.assertIn("line", diagnostic)
            self.assertIn("column", diagnostic)
            self.assertIn("expected", diagnostic)
            self.assertIn("hint", diagnostic)

            root, cfg_path, _cfg = self._make_validation_project(tmp / "b")
            cfg = yaml.safe_load(cfg_path.read_text(encoding="utf-8"))
            cfg["counts"]["fractional_policy"] = "ceil"
            cfg_path.write_text(yaml.safe_dump(cfg, sort_keys=False), encoding="utf-8")
            proc, payload = self._run_validate(cfg_path, root)
            self.assertEqual(proc.returncode, 1)
            message = "\n".join(payload.get("errors") or []) + "\n" + str(payload.get("error", ""))
            self.assertIn("counts.fractional_policy", message)
            self.assertIn("ceil", message)
            self.assertIn("reject", message)
            self.assertIn("round", message)
            self.assertIn("expected", message)
            self.assertIn("hint:", message)

    def test_converter_invalid_cell_and_organism_yaml_messages(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            rows = [["S1", "Subj1", "control"], ["S2", "Subj1", "treatment"]]
            xlsx = make_workbook(
                tmp / "bad_bool.xlsx",
                ["Sample names", "Subject", "Condition"],
                rows,
                basic_pairs=[
                    ("Species", "human"),
                    ("Models to Test", "Condition"),
                    ("paired subject column", "Subject"),
                ],
                design_rows=[
                    ["model", "formula", "paired"],
                    ["Condition", "~ Subject + Condition", "maybe"],
                ],
            )
            proc = subprocess.run(
                [sys.executable, str(CONVERTER), str(xlsx), "--out-dir", str(tmp / "out1")],
                cwd=ROOT,
                capture_output=True,
                text=True,
            )
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("sheet='Model design'", proc.stderr)
            self.assertIn("row=2", proc.stderr)
            self.assertIn("column='paired'", proc.stderr)
            self.assertIn("cell=C2", proc.stderr)
            self.assertIn("expected one of", proc.stderr)
            self.assertIn("hint:", proc.stderr)

            xlsx2 = make_workbook(
                tmp / "bad_yaml_cell.xlsx",
                ["Sample names", "Condition"],
                [["S1", "control"], ["S2", "treatment"]],
                basic_pairs=[("Species", "human"), ("Models to Test", "Condition")],
                organism_rows=[
                    ["profile", "custom"],
                    ["code", "myplant"],
                    ["gene_sets", "[go_bp, unclosed"],
                ],
            )
            proc2 = subprocess.run(
                [sys.executable, str(CONVERTER), str(xlsx2), "--out-dir", str(tmp / "out2")],
                cwd=ROOT,
                capture_output=True,
                text=True,
            )
            self.assertNotEqual(proc2.returncode, 0)
            self.assertIn("sheet='Organism'", proc2.stderr)
            self.assertIn("row=3", proc2.stderr)
            self.assertIn("cell=B3", proc2.stderr)
            self.assertIn("hint:", proc2.stderr)


if __name__ == "__main__":
    unittest.main()
