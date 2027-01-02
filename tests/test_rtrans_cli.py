from __future__ import annotations

import hashlib
import importlib.util
import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import yaml

from helpers import ROOT, write_minimal_run_manifest

RTRANS_PY = ROOT / "bin" / "rtrans.py"
RTRANS_LAUNCHER = ROOT / "bin" / "rtrans"
CHECK_CONFIG = ROOT / "bin" / "check_config.py"
CHECK_RESULTS = ROOT / "bin" / "check_results.py"
PAIRED_TEMPLATE = ROOT / "examples" / "metadata" / "paired" / "config.yaml"


def _load_rtrans_module():
    spec = importlib.util.spec_from_file_location("rtrans_cli_under_test", RTRANS_PY)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def _run_cli(args, *, cwd=None, env=None):
    return subprocess.run(
        [sys.executable, str(RTRANS_PY), *map(str, args)],
        capture_output=True,
        text=True,
        cwd=cwd,
        env=env,
    )


def _write_step_manifest(step_dir: Path, step: str, files: dict, model=None) -> None:
    step_dir.mkdir(parents=True, exist_ok=True)
    listed = []
    sizes = {}
    for rel, content in files.items():
        path = step_dir / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(content, encoding="utf-8")
        listed.append(rel)
        sizes[rel] = path.stat().st_size
    manifest = {
        "step": step,
        "files": listed,
        "file_sizes": sizes,
        "status": "ok",
    }
    if model is not None:
        manifest["model"] = model
    (step_dir / f"{step}.manifest.json").write_text(
        json.dumps(manifest), encoding="utf-8"
    )


def _make_project(base: Path, *, results_dir="results", extra_steps=None):
    root = base / "project"
    (root / "config").mkdir(parents=True, exist_ok=True)
    (root / "workflow").mkdir(parents=True, exist_ok=True)
    shutil.copy(ROOT / "workflow" / "organisms.yaml", root / "workflow" / "organisms.yaml")
    (root / "counts").mkdir(parents=True, exist_ok=True)
    (root / "counts" / "s1.txt").write_text("gene_id\tcount\ng1\t1\n", encoding="utf-8")
    (root / "counts" / "s2.txt").write_text("gene_id\tcount\ng1\t2\n", encoding="utf-8")
    (root / "samples.tsv").write_text(
        "Sample names\tCondition\ns1\tcontrol\ns2\ttreat\n", encoding="utf-8"
    )
    steps = {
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
        "survival": False,
        "time_course": False,
        "run_manifest": True,
        "reports": False,
        "publication": False,
        "dashboard": False,
    }
    if extra_steps:
        steps.update(extra_steps)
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
        "models": [{"name": "M1", "slug": "m1"}],
        "steps": steps,
    }
    cfg_path = root / "config" / "config.yaml"
    cfg_path.write_text(yaml.safe_dump(cfg, sort_keys=False), encoding="utf-8")
    return root, cfg_path, cfg


def _write_cache_entry(cache_dir: Path, key: str, *, matrix=b"matrix-bytes",
                       manifest_updates=None, checksum_override=None,
                       write_manifest=True, write_matrix=True):
    entry = cache_dir / key
    entry.mkdir(parents=True, exist_ok=True)
    if write_matrix:
        (entry / "matrix.rds").write_bytes(matrix)
    manifest = {
        "schema_version": 1,
        "kind": "rtrans_counts_cache",
        "created": "2026-01-01T00:00:00Z",
        "cache_key": key,
        "hash_algorithm": "sha256",
        "reader_version": "1",
        "matrix_file": "matrix.rds",
        "matrix_sha256": (
            checksum_override if checksum_override is not None
            else hashlib.sha256(matrix).hexdigest()
        ),
        "samples": ["s1", "s2"],
        "n_samples": 2,
        "n_genes": 1,
        "fractional_policy": "reject",
        "input_files": 2,
        "input_bytes": 20,
        "fingerprint": {
            "counts_config": {"dir": "counts", "suffix": ".txt", "table": None}
        },
    }
    if manifest_updates:
        manifest.update(manifest_updates)
    if write_manifest:
        (entry / "manifest.json").write_text(json.dumps(manifest), encoding="utf-8")
    return entry


def _make_fake_snakemake(base: Path, *, name="snakemake"):
    fake_dir = base / "fakebin"
    fake_dir.mkdir(parents=True, exist_ok=True)
    impl = fake_dir / "fake_snakemake_impl.py"
    impl.write_text(
        "import json, os, sys\n"
        "from pathlib import Path\n"
        "args = sys.argv[1:]\n"
        "configfiles = {}\n"
        "i = 0\n"
        "while i < len(args):\n"
        "    if args[i] == '--configfile' and i + 1 < len(args):\n"
        "        p = Path(args[i + 1])\n"
        "        if p.is_file():\n"
        "            configfiles[str(p)] = p.read_text(encoding='utf-8')\n"
        "        i += 2\n"
        "        continue\n"
        "    i += 1\n"
        "out = os.environ.get('FAKE_SNAKEMAKE_ARGS_FILE')\n"
        "if out:\n"
        "    Path(out).write_text(json.dumps({'argv': args, 'configfiles': configfiles}),\n"
        "                          encoding='utf-8')\n"
        "print('FAKE_SNAKEMAKE_OK')\n"
        "sys.exit(int(os.environ.get('FAKE_SNAKEMAKE_EXIT', '0')))\n",
        encoding="utf-8",
    )
    if os.name == "nt":
        executable = fake_dir / f"{name}.cmd"
        executable.write_text(
            f'@echo off\r\n"{sys.executable}" "{impl}" %*\r\nexit /b %ERRORLEVEL%\r\n',
            encoding="utf-8",
        )
    else:
        executable = fake_dir / name
        executable.write_text(
            f'#!/bin/sh\nexec "{sys.executable}" "{impl}" "$@"\n',
            encoding="utf-8",
            newline="\n",
        )
        executable.chmod(executable.stat().st_mode | 0o111)
    return executable, fake_dir


class RtransCliUnitTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.mod = _load_rtrans_module()

    def test_snakemake_argv_order_and_passthrough(self):
        argv = self.mod._snakemake_argv(
            "snakemake",
            config="base.yaml",
            configfiles=["ov1.yaml", "ov2.yaml"],
            organism_file="organism.yaml",
            profile="prof",
            cores=4,
            dry_run=True,
            snakemake_args=["--keep-going"],
            targets=["all"],
            passthrough=["--forceall", "--directory", "proj"],
        )
        self.assertEqual(
            argv,
            [
                "snakemake",
                "--configfile", "base.yaml",
                "--configfile", "ov1.yaml",
                "--configfile", "ov2.yaml",
                "--configfile", "organism.yaml",
                "--profile", "prof",
                "--cores", "4",
                "--dry-run",
                "--keep-going",
                "all",
                "--forceall",
                "--directory", "proj",
            ],
        )

    def test_split_and_normalize_snakemake_args(self):
        before, passthrough = self.mod._split_passthrough(
            ["--cores", "2", "all", "--", "--dry-run", "--forceall"]
        )
        self.assertEqual(before, ["--cores", "2", "all"])
        self.assertEqual(passthrough, ["--dry-run", "--forceall"])
        self.assertEqual(
            self.mod._normalize_snakemake_arg_tokens(
                ["--snakemake-arg", "--keep-going", "--snakemake-arg=--cores", "--snakemake-arg", "2"]
            ),
            ["--snakemake-arg=--keep-going", "--snakemake-arg=--cores", "--snakemake-arg=2"],
        )

    def test_resolve_snakemake_executable(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            missing = tmp / "missing_snakemake"
            with self.assertRaises(FileNotFoundError):
                self.mod._resolve_snakemake_executable(str(missing))
            empty = tmp / "empty_path"
            empty.mkdir()
            with mock.patch.dict(
                os.environ, {"PATH": str(empty), "RTRANS_SNAKEMAKE": ""}, clear=False
            ):
                with self.assertRaises(FileNotFoundError):
                    self.mod._resolve_snakemake_executable(None)
            fake, _fake_dir = _make_fake_snakemake(tmp)
            self.assertEqual(
                self.mod._resolve_snakemake_executable(str(fake)), str(fake)
            )

    def test_cache_entry_scan_read_only_and_checksum(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            root = tmp / "project"
            cache_dir = root / "resources" / "cache" / "counts"
            entry = _write_cache_entry(cache_dir, "good")
            _write_cache_entry(cache_dir, "badsum", checksum_override="0" * 64)
            (cache_dir / "incomplete").mkdir(parents=True)
            (cache_dir / ".tmp-hidden").mkdir(parents=True)
            bad_json = cache_dir / "badjson"
            bad_json.mkdir(parents=True)
            (bad_json / "manifest.json").write_text("{not json", encoding="utf-8")
            (cache_dir / "stray.txt").write_text("junk", encoding="utf-8")

            before = sorted(
                (p.relative_to(cache_dir).as_posix(), p.stat().st_size)
                for p in cache_dir.rglob("*")
                if p.is_file()
            )
            scan = self.mod._scan_cache(cache_dir, root, verify_checksum=False)
            self.assertTrue(scan["read_only"])
            self.assertEqual(scan["totals"]["entries"], 6)
            self.assertEqual(scan["totals"]["hidden_entries"], 1)
            self.assertEqual(scan["totals"]["invalid_entries"], 3)
            statuses = {e["cache_key"]: e["status"] for e in scan["entries"]}
            self.assertEqual(statuses["good"], "ok")
            self.assertEqual(statuses["incomplete"], "incomplete")
            self.assertEqual(statuses["badjson"], "invalid")
            self.assertEqual(statuses[".tmp-hidden"], "hidden")
            self.assertEqual(statuses["stray.txt"], "unexpected_file")
            good = self.mod._cache_entry_info(entry, root, verify_checksum=True)
            self.assertEqual(good["status"], "ok")
            self.assertTrue(good["matrix"]["checksum_matches_manifest"])
            bad = self.mod._cache_entry_info(
                cache_dir / "badsum", root, verify_checksum=True
            )
            self.assertEqual(bad["status"], "invalid")
            self.assertFalse(bad["matrix"]["checksum_matches_manifest"])
            after = sorted(
                (p.relative_to(cache_dir).as_posix(), p.stat().st_size)
                for p in cache_dir.rglob("*")
                if p.is_file()
            )
            self.assertEqual(before, after)


class RtransCliHelpTests(unittest.TestCase):
    def test_top_level_help_version_and_unknown_command(self):
        help_proc = _run_cli(["--help"])
        self.assertEqual(help_proc.returncode, 0, help_proc.stderr)
        for command in ("validate", "doctor", "plan", "run", "status", "report", "cache", "compare"):
            self.assertIn(command, help_proc.stdout)
        self.assertIn("Direct scripts", help_proc.stdout)
        self.assertIn("validate -> doctor -> plan -> run --dry-run", help_proc.stdout)

        no_args = _run_cli([])
        self.assertEqual(no_args.returncode, 1)
        self.assertIn("usage: rtrans", no_args.stderr)
        self.assertIn("validate", no_args.stderr)

        version = _run_cli(["--version"])
        self.assertEqual(version.returncode, 0)
        self.assertIn("rtrans CLI", version.stdout)
        self.assertIn("issue #51", version.stdout)

        unknown = _run_cli(["nonesuch"])
        self.assertEqual(unknown.returncode, 1)
        self.assertIn("unknown command", unknown.stderr)

    def test_subcommand_help_and_launcher(self):
        expected_fragments = {
            "validate": "--configfile",
            "doctor": "--strict",
            "plan": "--stdout",
            "run": "--snakemake-arg",
            "status": "--results",
            "report": "--configfile",
            "cache": "list",
            "compare": "RUN_A",
        }
        for command, fragment in expected_fragments.items():
            proc = _run_cli([command, "--help"])
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertIn(f"usage: rtrans {command}", proc.stdout)
            self.assertIn(fragment, proc.stdout)

        launcher = subprocess.run(
            [sys.executable, str(RTRANS_LAUNCHER), "--help"],
            capture_output=True, text=True,
        )
        self.assertEqual(launcher.returncode, 0, launcher.stderr)
        self.assertIn("validate", launcher.stdout)
        launcher_validate = subprocess.run(
            [sys.executable, str(RTRANS_LAUNCHER), "validate", "--json", "config/config.yaml"],
            capture_output=True, text=True,
        )
        self.assertEqual(launcher_validate.returncode, 0, launcher_validate.stderr)
        self.assertTrue(json.loads(launcher_validate.stdout)["valid"])

    def test_compare_backward_compatible_smoke(self):
        proc = _run_cli(["compare", "--help"])
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertIn("Compare two RTrans runs", proc.stdout)
        missing = _run_cli(
            ["compare", str(ROOT / "missing_run_a"), str(ROOT / "missing_run_b"), "--json"]
        )
        self.assertEqual(missing.returncode, 1)
        payload = json.loads(missing.stdout)
        self.assertFalse(payload["ok"])
        self.assertIn("not found", payload["error"])
        bad = _run_cli(["compare", "--bad-option"])
        self.assertEqual(bad.returncode, 1)
        launcher_bad = subprocess.run(
            [sys.executable, str(RTRANS_LAUNCHER), "compare", "--bad-option"],
            capture_output=True, text=True,
        )
        self.assertEqual(launcher_bad.returncode, 1)


class RtransValidateTests(unittest.TestCase):
    def test_validate_valid_config_aliases_and_json(self):
        proc = _run_cli(["validate", "config/config.yaml"])
        self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
        self.assertIn("OK:", proc.stdout)
        self.assertIn("Config validation report:", proc.stdout)

        via_alias = _run_cli(["validate", "--config", "config/config.yaml", "--json"])
        self.assertEqual(via_alias.returncode, 0, via_alias.stderr)
        report = json.loads(via_alias.stdout)
        self.assertTrue(report["valid"])
        self.assertEqual(report["effective_design"]["species"], "human")
        self.assertIn("checks", report)

    def test_validate_configfile_organism_and_errors(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            override = tmp / "override.yaml"
            override.write_text(
                yaml.safe_dump({"resources": {"de_threads": 2}}), encoding="utf-8"
            )
            proc = _run_cli(
                ["validate", "config/config.yaml", "--configfile", override, "--json"]
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            report = json.loads(proc.stdout)
            self.assertEqual(report["override"]["mode"], "resource_only_overrides")
            self.assertEqual(report["override"]["changed_experiment_keys"], [])

            org_proc = _run_cli(
                ["validate", "config/config.yaml", "--organism", "mouse", "--json"]
            )
            self.assertEqual(org_proc.returncode, 0, org_proc.stderr)
            org_report = json.loads(org_proc.stdout)
            self.assertTrue(org_report["valid"])
            self.assertIn("organism", org_report["override"]["changed_experiment_keys"])

            missing = _run_cli(["validate", str(tmp / "missing.yaml")])
            self.assertEqual(missing.returncode, 1)
            self.assertIn("config not found", missing.stderr)

            conflict = _run_cli(
                ["validate", "config/config.yaml", "--config", "config/config.yaml", "--json"]
            )
            self.assertEqual(conflict.returncode, 1)
            payload = json.loads(conflict.stdout)
            self.assertFalse(payload["ok"])
            self.assertIn("not both", payload["error"])

            invalid = tmp / "invalid.yaml"
            invalid.write_text("species: human\n", encoding="utf-8")
            bad = _run_cli(["validate", str(invalid)])
            self.assertEqual(bad.returncode, 1)
            self.assertTrue(bad.stderr or bad.stdout)


class RtransPlanTests(unittest.TestCase):
    def test_plan_out_json_stdout_and_conflicts(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            out = tmp / "plan.json"
            proc = _run_cli(
                ["plan", "--root", ROOT, "--config", PAIRED_TEMPLATE, "--out", out]
            )
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            self.assertIn("Wrote", proc.stdout)
            plan = json.loads(out.read_text(encoding="utf-8"))
            self.assertEqual(plan["schema_version"], 1)
            self.assertEqual(plan["organism"]["profile_key"], "human")
            self.assertIn("modern_de", plan["enabled_steps"])

            out2 = tmp / "plan2.json"
            json_proc = _run_cli(
                ["plan", "--root", ROOT, "--config", PAIRED_TEMPLATE,
                 "--out", out2, "--json"]
            )
            self.assertEqual(json_proc.returncode, 0, json_proc.stderr)
            stdout_plan = json.loads(json_proc.stdout)
            self.assertEqual(stdout_plan, json.loads(out2.read_text(encoding="utf-8")))
            self.assertNotIn("Wrote", json_proc.stdout)

            project, cfg_path, _cfg = _make_project(tmp)
            stdout_proc = _run_cli(
                ["plan", "--root", project, "--config", cfg_path, "--stdout"]
            )
            self.assertEqual(stdout_proc.returncode, 0, stdout_proc.stderr)
            stdout_plan2 = json.loads(stdout_proc.stdout)
            self.assertEqual(stdout_plan2["organism"]["profile_key"], "human")
            self.assertFalse((project / "results" / "analysis_plan.json").exists())

            dash_proc = _run_cli(
                ["plan", "--root", project, "--config", cfg_path, "--out", "-"]
            )
            self.assertEqual(dash_proc.returncode, 0, dash_proc.stderr)
            self.assertFalse((project / "results" / "analysis_plan.json").exists())
            self.assertEqual(json.loads(dash_proc.stdout)["schema_version"], 1)

            conflict = _run_cli(
                ["plan", "--root", project, "--config", cfg_path,
                 "--stdout", "--out", tmp / "x.json", "--json"]
            )
            self.assertEqual(conflict.returncode, 1)
            self.assertIn("--stdout", json.loads(conflict.stdout)["error"])

    def test_plan_configfile_override_and_organism(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            project, cfg_path, _cfg = _make_project(tmp, results_dir="base_results")
            override_results = tmp / "override_results"
            override = tmp / "override.yaml"
            override.write_text(
                yaml.safe_dump({"results_dir": str(override_results)}), encoding="utf-8"
            )
            proc = _run_cli(
                ["plan", "--root", project, "--config", cfg_path,
                 "--configfile", override, "--json"]
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            payload = json.loads(proc.stdout)
            self.assertEqual(payload["results_dir"], str(override_results))
            plan_file = override_results / "analysis_plan.json"
            self.assertTrue(plan_file.is_file())
            self.assertEqual(json.loads(plan_file.read_text(encoding="utf-8")), payload)
            self.assertFalse((project / "base_results" / "analysis_plan.json").exists())

            org_proc = _run_cli(
                ["plan", "--root", ROOT, "--config", "config/config.yaml",
                 "--organism", "arabidopsis", "--stdout"]
            )
            self.assertEqual(org_proc.returncode, 0, org_proc.stderr)
            org_plan = json.loads(org_proc.stdout)
            self.assertEqual(org_plan["organism"]["profile_key"], "arabidopsis")
            self.assertFalse(org_plan["organism"]["legacy"])
            self.assertNotIn("prepare", org_plan["enabled_steps"])
            self.assertEqual(
                org_plan["skip_reasons"]["prepare"]["code"],
                "not_applicable_for_organism",
            )

            missing = _run_cli(
                ["plan", "--config", str(tmp / "missing.yaml"), "--json"]
            )
            self.assertEqual(missing.returncode, 1)
            err = json.loads(missing.stdout)
            self.assertFalse(err["ok"])
            self.assertIn("config not found", err["error"])


class RtransRunTests(unittest.TestCase):
    def test_run_passthrough_config_overrides_and_organism(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            fake, _fake_dir = _make_fake_snakemake(tmp)
            args_file = tmp / "fake_args.json"
            cfg_a = tmp / "a.yaml"
            cfg_a.write_text(yaml.safe_dump({"resources": {"de_threads": 1}}), encoding="utf-8")
            cfg_b = tmp / "b.yaml"
            cfg_b.write_text(yaml.safe_dump({"resources": {"mem_mb": 4000}}), encoding="utf-8")
            env = dict(os.environ)
            env["FAKE_SNAKEMAKE_ARGS_FILE"] = str(args_file)
            proc = _run_cli(
                [
                    "run",
                    "--snakemake-executable", fake,
                    "--cores", "4",
                    "--dry-run",
                    "--config", cfg_a,
                    "--configfile", cfg_b,
                    "--profile", "my_profile",
                    "--organism", "arabidopsis",
                    "--snakemake-arg", "--keep-going",
                    "all",
                    "--",
                    "--forceall",
                    "--directory", "proj",
                ],
                env=env,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            self.assertIn("FAKE_SNAKEMAKE_OK", proc.stdout)
            captured = json.loads(args_file.read_text(encoding="utf-8"))
            argv = captured["argv"]
            self.assertEqual(argv[0:2], ["--configfile", str(cfg_a)])
            self.assertEqual(argv[2:4], ["--configfile", str(cfg_b)])
            self.assertEqual(argv[4], "--configfile")
            org_path = argv[5]
            self.assertIn("organism_override.yaml", org_path)
            self.assertFalse(Path(org_path).exists())
            self.assertEqual(
                argv[6:],
                [
                    "--profile", "my_profile",
                    "--cores", "4",
                    "--dry-run",
                    "--keep-going",
                    "all",
                    "--forceall",
                    "--directory", "proj",
                ],
            )
            self.assertEqual(
                yaml.safe_load(captured["configfiles"][org_path]),
                {"organism": "arabidopsis"},
            )
            self.assertEqual(
                yaml.safe_load(captured["configfiles"][str(cfg_a)])["resources"]["de_threads"], 1
            )
            self.assertEqual(len(captured["configfiles"]), 3)

    def test_run_missing_snakemake_config_and_exit_code(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            missing = tmp / "missing_snakemake.exe"
            proc = _run_cli(
                ["run", "--snakemake-executable", missing, "--dry-run"]
            )
            self.assertEqual(proc.returncode, 127)
            self.assertIn("snakemake executable not found", proc.stderr)

            empty_path = tmp / "empty_path"
            empty_path.mkdir()
            env = dict(os.environ)
            env["PATH"] = str(empty_path)
            env.pop("RTRANS_SNAKEMAKE", None)
            no_path = _run_cli(["run", "--dry-run", "--cores", "1"], env=env)
            self.assertEqual(no_path.returncode, 127)
            self.assertIn("snakemake executable not found", no_path.stderr)

            fake, _fake_dir = _make_fake_snakemake(tmp)
            bad_cfg = _run_cli(
                ["run", "--snakemake-executable", fake,
                 "--configfile", tmp / "nope.yaml", "--dry-run"]
            )
            self.assertEqual(bad_cfg.returncode, 1)
            self.assertIn("configfile not found", bad_cfg.stderr)

            env_exit = dict(os.environ)
            env_exit["FAKE_SNAKEMAKE_EXIT"] = "3"
            exit_proc = _run_cli(
                ["run", "--snakemake-executable", fake, "--dry-run", "--cores", "1"],
                env=env_exit,
            )
            self.assertEqual(exit_proc.returncode, 3)

    def test_run_path_lookup_and_no_shell_passthrough_of_spaces(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            fake, fake_dir = _make_fake_snakemake(tmp)
            args_file = tmp / "args_path.json"
            env = dict(os.environ)
            env["PATH"] = str(fake_dir) + os.pathsep + env.get("PATH", "")
            env["FAKE_SNAKEMAKE_ARGS_FILE"] = str(args_file)
            spaced = tmp / "dir with spaces"
            proc = _run_cli(
                ["run", "--cores", "1", "--dry-run", "all", "--", "--directory", str(spaced)],
                env=env,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            captured = json.loads(args_file.read_text(encoding="utf-8"))
            self.assertEqual(
                captured["argv"],
                ["--cores", "1", "--dry-run", "all", "--directory", str(spaced)],
            )
            self.assertTrue(fake.name.lower().startswith("snakemake"))


class RtransStatusReportCacheTests(unittest.TestCase):
    def _build_status_project(self, tmp: Path):
        root, cfg_path, cfg = _make_project(tmp)
        results = root / "results"
        plan_proc = _run_cli(
            ["plan", "--root", root, "--config", cfg_path, "--json"]
        )
        self.assertEqual(plan_proc.returncode, 0, plan_proc.stderr)
        plan = json.loads(plan_proc.stdout)
        write_minimal_run_manifest(results, run_id="run-test")
        runs_dir = results / "runs"
        runs_dir.mkdir(parents=True)
        record = {
            "run_id": "run-a",
            "status": "in_progress",
            "mode": "new",
            "parent_run_id": None,
            "created_at": "2026-01-01T00:00:00Z",
            "artifact_count": 0,
            "warning_count": 0,
            "fallback_count": 0,
        }
        (runs_dir / "index.json").write_text(
            json.dumps({"schema_version": 1, "runs": [record]}), encoding="utf-8"
        )
        (runs_dir / "active_run.json").write_text(json.dumps(record), encoding="utf-8")
        cache_dir = root / "resources" / "cache" / "counts"
        _write_cache_entry(cache_dir, "good-cache-key")
        (cache_dir / ".tmp-hidden").mkdir(parents=True)
        model_rel = plan["expected_outputs"]["model_manifests"]["m1"]["modern"]
        manifest_path = results / model_rel
        manifest_path.parent.mkdir(parents=True, exist_ok=True)
        manifest_path.write_text("{}", encoding="utf-8")
        return root, cfg_path, cfg, results, plan

    def test_status_json_text_and_config_override(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            root, cfg_path, cfg, results, plan = self._build_status_project(tmp)
            proc = _run_cli(
                ["status", "--results", results, "--config", cfg_path, "--json"]
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            payload = json.loads(proc.stdout)
            self.assertTrue(payload["ok"])
            self.assertTrue(payload["results_exists"])
            self.assertEqual(payload["plan"]["schema_version"], 1)
            self.assertEqual(payload["plan"]["organism"]["profile_key"], "human")
            self.assertEqual(payload["plan"]["model_slugs"], ["m1"])
            self.assertEqual(payload["counts"]["input_files_found"], 2)
            self.assertEqual(payload["counts"]["config"]["dir"], "counts")
            self.assertEqual(payload["counts"]["cache"]["entries"], 2)
            self.assertEqual(payload["counts"]["cache"]["valid_entries"], 1)
            self.assertEqual(payload["counts"]["cache"]["hidden_entries"], 1)
            self.assertGreater(payload["outputs"]["model_manifests"]["expected"], 0)
            self.assertEqual(payload["outputs"]["model_manifests"]["present"], 1)
            self.assertEqual(payload["run"]["canonical_manifest"]["run_id"], "run-test")
            self.assertEqual(payload["run"]["canonical_manifest"]["status"], "completed")
            self.assertEqual(payload["run"]["canonical_manifest"]["artifact_count"], 0)
            self.assertEqual(payload["run"]["active_run"]["run_id"], "run-a")
            self.assertFalse(payload["run"]["active_run"]["archived_manifest_present"])
            self.assertEqual(payload["run"]["archived_runs"]["count"], 1)
            self.assertEqual(payload["run"]["archived_runs"]["recent"][0]["run_id"], "run-a")
            self.assertEqual(payload["warnings"], [])

            text = _run_cli(
                ["status", "--results", results, "--config", cfg_path]
            )
            self.assertEqual(text.returncode, 0, text.stderr)
            for fragment in (
                "Analysis plan:", "Counts:", "Counts cache:",
                "Run manifest: run-test", "Active run: run-a", "Archived runs: 1",
            ):
                self.assertIn(fragment, text.stdout)

            # configfile override changes results_dir when --results is omitted
            override_results = tmp / "override_results"
            shutil.copytree(results, override_results)
            override = tmp / "status_override.yaml"
            override.write_text(
                yaml.safe_dump({"results_dir": str(override_results)}), encoding="utf-8"
            )
            overridden = _run_cli(
                ["status", "--config", cfg_path, "--configfile", override, "--json"]
            )
            self.assertEqual(overridden.returncode, 0, overridden.stderr)
            over_payload = json.loads(overridden.stdout)
            self.assertEqual(over_payload["results_dir"], str(override_results))
            self.assertTrue(over_payload["plan"]["present"])
            self.assertEqual(over_payload["config"]["path"], str(cfg_path))

    def test_status_missing_and_corrupt_results(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            missing_results = tmp / "no_results"
            proc = _run_cli(
                ["status", "--results", missing_results, "--config",
                 PAIRED_TEMPLATE, "--json"]
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            payload = json.loads(proc.stdout)
            self.assertTrue(payload["ok"])
            self.assertFalse(payload["results_exists"])
            self.assertFalse(payload["plan"]["present"])
            self.assertTrue(any("results directory not found" in w for w in payload["warnings"]))

            root, cfg_path, _cfg = _make_project(tmp)
            results = root / "results"
            results.mkdir()
            (results / "analysis_plan.json").write_text("{broken", encoding="utf-8")
            corrupt = _run_cli(
                ["status", "--results", results, "--config", cfg_path, "--json"]
            )
            self.assertEqual(corrupt.returncode, 1)
            corrupt_payload = json.loads(corrupt.stdout)
            self.assertFalse(corrupt_payload["ok"])
            self.assertTrue(corrupt_payload["errors"])
            self.assertIn("analysis_plan.json", corrupt_payload["errors"][0])

            (results / "analysis_plan.json").unlink()
            (results / "run_manifest.json").write_text(
                json.dumps({"schema_version": 1, "kind": "wrong"}), encoding="utf-8"
            )
            bad_manifest = _run_cli(
                ["status", "--results", results, "--config", cfg_path]
            )
            self.assertEqual(bad_manifest.returncode, 1)
            self.assertIn("Run manifest: ERROR", bad_manifest.stdout)
            self.assertIn("error:", bad_manifest.stderr)

    def test_report_results_run_all_json_and_skips(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            results = tmp / "results"
            _write_step_manifest(
                results / "models" / "m1" / "modern",
                "modern_de",
                {"de.tsv": "gene\tx\nA\t1\n"},
                model="M1",
            )
            ok_proc = _run_cli(["report", "results", "--results", results, "--json"])
            self.assertEqual(ok_proc.returncode, 0, ok_proc.stderr)
            payload = json.loads(ok_proc.stdout)
            self.assertTrue(payload["ok"])
            self.assertEqual(payload["checks"]["results"]["status"], "passed")
            self.assertEqual(payload["checks"]["results"]["returncode"], 0)
            self.assertIn("OK:", payload["checks"]["results"]["stdout"])
            self.assertNotIn("run", payload["checks"])

            text_proc = _run_cli(["report", "results", "--results", results])
            self.assertEqual(text_proc.returncode, 0, text_proc.stderr)
            self.assertIn("OK:", text_proc.stdout)

            data_file = results / "models" / "m1" / "modern" / "de.tsv"
            original = data_file.read_text(encoding="utf-8")
            data_file.write_text(original + "B\t2\n", encoding="utf-8")
            failed_proc = _run_cli(["report", "results", "--results", results, "--json"])
            self.assertEqual(failed_proc.returncode, 1)
            failed_payload = json.loads(failed_proc.stdout)
            self.assertFalse(failed_payload["ok"])
            self.assertEqual(failed_payload["checks"]["results"]["status"], "failed")
            self.assertEqual(failed_payload["checks"]["results"]["returncode"], 1)
            self.assertIn("changed size", failed_payload["checks"]["results"]["stdout"])
            self.assertTrue(failed_payload["errors"])
            data_file.write_text(original, encoding="utf-8")

            write_minimal_run_manifest(results, run_id="run-test")
            run_proc = _run_cli(["report", "run", "--results", results, "--json"])
            self.assertEqual(run_proc.returncode, 0, run_proc.stderr)
            run_payload = json.loads(run_proc.stdout)
            self.assertEqual(run_payload["checks"]["run"]["status"], "passed")
            self.assertEqual(run_payload["checks"]["run"]["json"]["run_id"], "run-test")
            self.assertTrue(run_payload["checks"]["run"]["json"]["ok"])

            all_proc = _run_cli(["report", "all", "--results", results, "--json"])
            self.assertEqual(all_proc.returncode, 0, all_proc.stderr)
            all_payload = json.loads(all_proc.stdout)
            self.assertEqual(all_payload["checks"]["results"]["status"], "passed")
            self.assertEqual(all_payload["checks"]["run"]["status"], "passed")

            (results / "run_manifest.json").unlink()
            skip_proc = _run_cli(["report", "all", "--results", results, "--json"])
            self.assertEqual(skip_proc.returncode, 0, skip_proc.stderr)
            skip_payload = json.loads(skip_proc.stdout)
            self.assertEqual(skip_payload["checks"]["results"]["status"], "passed")
            self.assertEqual(skip_payload["checks"]["run"]["status"], "skipped")
            self.assertIn("skipped", skip_payload["checks"]["run"]["reason"])

            run_missing = _run_cli(["report", "run", "--results", results, "--json"])
            self.assertEqual(run_missing.returncode, 1)
            missing_payload = json.loads(run_missing.stdout)
            self.assertFalse(missing_payload["ok"])
            self.assertEqual(missing_payload["checks"]["run"]["status"], "failed")
            self.assertFalse(missing_payload["checks"]["run"]["json"]["ok"])
            self.assertIn("run manifest not found", missing_payload["errors"][0])

    def test_report_configfile_override_and_direct_script(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            results = tmp / "results"
            override = tmp / "override.yaml"
            override.write_text(
                yaml.safe_dump({"results_dir": str(results)}), encoding="utf-8"
            )
            base_cfg = yaml.safe_load(PAIRED_TEMPLATE.read_text(encoding="utf-8"))
            cfg = dict(base_cfg)
            cfg["results_dir"] = str(results)
            sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
            from analysis_plan import build_analysis_plan

            plan = build_analysis_plan(cfg, ROOT)
            for _slug, steps in plan["expected_outputs"]["model_manifests"].items():
                for step, rel in steps.items():
                    step_name = "modern_de" if step == "modern" else step
                    _write_step_manifest(
                        (results / rel).parent, step_name, {"data.tsv": "gene\tx\nA\t1\n"}
                    )
            for item in plan["expected_outputs"]["top_manifests"]:
                rel = item["path"]
                if rel == "run_manifest.json":
                    write_minimal_run_manifest(results)
                else:
                    step_name = item.get("step") or (results / rel).parent.name
                    _write_step_manifest(
                        (results / rel).parent, step_name, {"data.tsv": "x\n"}
                    )
            for item in plan["expected_outputs"]["reports"]:
                report_path = results / item["path"]
                report_path.parent.mkdir(parents=True, exist_ok=True)
                report_path.write_text("<html>ok</html>", encoding="utf-8")
            if any(
                item.get("step") == "overview"
                for item in plan["expected_outputs"]["top_manifests"]
            ):
                (results / "index.html").write_text(
                    "<html>overview</html>", encoding="utf-8"
                )

            direct = subprocess.run(
                [
                    sys.executable, str(CHECK_RESULTS),
                    "--config", str(PAIRED_TEMPLATE),
                    "--configfile", str(override),
                    "--results", str(results),
                ],
                capture_output=True, text=True,
            )
            self.assertEqual(direct.returncode, 0, direct.stderr + direct.stdout)
            self.assertIn("OK:", direct.stdout)

            proc = _run_cli(
                ["report", "results", "--config", PAIRED_TEMPLATE,
                 "--configfile", override, "--json"]
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            payload = json.loads(proc.stdout)
            self.assertTrue(payload["ok"])
            self.assertEqual(payload["results_dir"], str(results))
            self.assertEqual(payload["checks"]["results"]["status"], "passed")
            self.assertIn("condition", payload["checks"]["results"]["stdout"])

    def test_cache_cli_list_info_readonly_and_errors(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            root = tmp / "project"
            cache_dir = root / "resources" / "cache" / "counts"
            _write_cache_entry(cache_dir, "good")
            badsum = _write_cache_entry(cache_dir, "badsum", checksum_override="0" * 64)
            (cache_dir / "incomplete").mkdir(parents=True)
            (cache_dir / ".tmp-working").mkdir(parents=True)
            badjson = cache_dir / "badjson"
            badjson.mkdir(parents=True)
            (badjson / "manifest.json").write_text("{not json", encoding="utf-8")
            (cache_dir / "stray.txt").write_text("junk", encoding="utf-8")
            good = cache_dir / "good"

            before = sorted(
                (p.relative_to(cache_dir).as_posix(), hashlib.sha256(p.read_bytes()).hexdigest())
                for p in cache_dir.rglob("*")
                if p.is_file()
            )
            list_proc = _run_cli(["cache", "list", "--root", root, "--json"])
            self.assertEqual(list_proc.returncode, 0, list_proc.stderr)
            payload = json.loads(list_proc.stdout)
            self.assertTrue(payload["ok"])
            self.assertTrue(payload["read_only"])
            self.assertTrue(payload["exists"])
            self.assertEqual(payload["totals"]["entries"], 6)
            self.assertEqual(payload["totals"]["valid_entries"], 2)
            self.assertEqual(payload["totals"]["invalid_entries"], 3)
            self.assertEqual(payload["totals"]["hidden_entries"], 1)
            statuses = {e["cache_key"]: e["status"] for e in payload["entries"]}
            self.assertEqual(statuses["good"], "ok")
            self.assertEqual(statuses["incomplete"], "incomplete")
            self.assertEqual(statuses["badjson"], "invalid")
            self.assertEqual(statuses[".tmp-working"], "hidden")
            self.assertEqual(statuses["stray.txt"], "unexpected_file")

            info_proc = _run_cli(["cache", "info", "good", "--root", root, "--json"])
            self.assertEqual(info_proc.returncode, 0, info_proc.stderr)
            info = json.loads(info_proc.stdout)
            entry = info["entry"]
            self.assertEqual(entry["status"], "ok")
            self.assertTrue(entry["checksum_checked"])
            self.assertTrue(entry["matrix"]["checksum_matches_manifest"])
            self.assertEqual(entry["manifest"]["n_samples"], 2)
            self.assertEqual(entry["manifest"]["samples"], ["s1", "s2"])
            self.assertEqual(entry["manifest"]["counts_config"]["dir"], "counts")
            self.assertEqual(entry["path"], "resources/cache/counts/good")

            bad_info = _run_cli(["cache", "info", "badsum", "--root", root, "--json"])
            self.assertEqual(bad_info.returncode, 0, bad_info.stderr)
            bad_entry = json.loads(bad_info.stdout)["entry"]
            self.assertEqual(bad_entry["status"], "invalid")
            self.assertFalse(bad_entry["matrix"]["checksum_matches_manifest"])
            self.assertIn("checksum", bad_entry["error"])

            text_list = _run_cli(["cache", "list", "--root", root])
            self.assertEqual(text_list.returncode, 0, text_list.stderr)
            self.assertIn("Counts cache:", text_list.stdout)
            self.assertIn("good", text_list.stdout)
            self.assertIn("Read-only", text_list.stdout)
            text_info = _run_cli(["cache", "info", "good", "--root", root])
            self.assertEqual(text_info.returncode, 0, text_info.stderr)
            self.assertIn("Cache key: good", text_info.stdout)
            self.assertIn("Checksum", text_info.stdout)

            missing_key = _run_cli(["cache", "info", "nope", "--root", root, "--json"])
            self.assertEqual(missing_key.returncode, 1)
            self.assertFalse(json.loads(missing_key.stdout)["ok"])
            traversal = _run_cli(["cache", "info", "../escape", "--root", root, "--json"])
            self.assertEqual(traversal.returncode, 1)
            self.assertIn("invalid cache key", json.loads(traversal.stdout)["error"])

            missing_dir = _run_cli(
                ["cache", "list", "--root", root, "--cache-dir", tmp / "none", "--json"]
            )
            self.assertEqual(missing_dir.returncode, 0)
            missing_payload = json.loads(missing_dir.stdout)
            self.assertFalse(missing_payload["exists"])
            self.assertEqual(missing_payload["entries"], [])

            other_root = tmp / "other_project"
            other_root.mkdir()
            env = dict(os.environ)
            env["RTRANS_COUNTS_CACHE_DIR"] = str(cache_dir)
            env_list = _run_cli(["cache", "list", "--root", other_root, "--json"], env=env)
            self.assertEqual(env_list.returncode, 0, env_list.stderr)
            env_payload = json.loads(env_list.stdout)
            self.assertTrue(env_payload["exists"])
            self.assertEqual(env_payload["totals"]["entries"], 6)

            after = sorted(
                (p.relative_to(cache_dir).as_posix(), hashlib.sha256(p.read_bytes()).hexdigest())
                for p in cache_dir.rglob("*")
                if p.is_file()
            )
            self.assertEqual(before, after)
            self.assertTrue(good.is_dir())
            self.assertTrue(badsum.is_dir())


if __name__ == "__main__":
    unittest.main()
