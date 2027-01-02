"""Tests for issue #98: ``rtrans run`` as primary entrypoint.

Covers default target selection, project/config resolution and validation,
pre-run context (target, organism/input mode, outputs, dry-run message),
failure diagnostics, exit code pass-through and shell-injection safety.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import yaml

from helpers import ROOT

RTRANS_PY = ROOT / "bin" / "rtrans.py"


def _run_cli(args, *, cwd=None, env=None, stdin_text=None):
    return subprocess.run(
        [sys.executable, str(RTRANS_PY), *map(str, args)],
        capture_output=True,
        text=True,
        cwd=cwd,
        env=env,
        input=stdin_text,
    )


def _make_fake_snakemake(base: Path):
    fake_dir = base / "fakebin"
    fake_dir.mkdir(parents=True, exist_ok=True)
    impl = fake_dir / "fake_snakemake_impl.py"
    impl.write_text(
        "import json, os, sys\n"
        "from pathlib import Path\n"
        "args = sys.argv[1:]\n"
        "configfiles = []\n"
        "configfile_contents = {}\n"
        "i = 0\n"
        "while i < len(args):\n"
        "    if args[i] == '--configfile' and i + 1 < len(args):\n"
        "        p = Path(args[i + 1])\n"
        "        configfiles.append(args[i + 1])\n"
        "        if p.is_file():\n"
        "            configfile_contents[args[i + 1]] = p.read_text(encoding='utf-8')\n"
        "        i += 2\n"
        "        continue\n"
        "    i += 1\n"
        "out = os.environ.get('FAKE_SNAKEMAKE_ARGS_FILE')\n"
        "if out:\n"
        "    Path(out).write_text(\n"
        "        json.dumps({\n"
        "            'argv': args,\n"
        "            'configfiles': configfiles,\n"
        "            'configfile_contents': configfile_contents,\n"
        "            'cwd': os.getcwd(),\n"
        "        }),\n"
        "        encoding='utf-8',\n"
        "    )\n"
        "print('FAKE_SNAKEMAKE_OK')\n"
        "sys.exit(int(os.environ.get('FAKE_SNAKEMAKE_EXIT', '0')))\n",
        encoding="utf-8",
    )
    if os.name == "nt":
        executable = fake_dir / "snakemake.cmd"
        executable.write_text(
            f'@echo off\r\n"{sys.executable}" "{impl}" %*\r\nexit /b %ERRORLEVEL%\r\n',
            encoding="utf-8",
        )
    else:
        executable = fake_dir / "snakemake"
        executable.write_text(
            f'#!/bin/sh\nexec "{sys.executable}" "{impl}" "$@"\n',
            encoding="utf-8",
            newline="\n",
        )
        executable.chmod(executable.stat().st_mode | 0o111)
    return executable


def _make_init_project(tmp: Path, name: str = "study") -> Path:
    project = tmp / name
    proc = _run_cli(["init", project, "--non-interactive", "--json"])
    if proc.returncode != 0:
        raise AssertionError(proc.stderr + proc.stdout)
    return project


def _run_with_fake(tmp: Path, cli_args, *, env_extra=None, cwd=None, stdin_text=None):
    fake = _make_fake_snakemake(tmp)
    args_file = tmp / "fake_args.json"
    env = dict(os.environ)
    env["FAKE_SNAKEMAKE_ARGS_FILE"] = str(args_file)
    if env_extra:
        env.update(env_extra)
    proc = _run_cli(
        ["run", "--snakemake-executable", fake, *cli_args],
        env=env,
        cwd=cwd,
        stdin_text=stdin_text,
    )
    captured = None
    if args_file.is_file():
        captured = json.loads(args_file.read_text(encoding="utf-8"))
    return proc, captured


class RtransRunEntrypointTests(unittest.TestCase):
    def test_default_target_all_and_dry_run_context(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            proc, captured = _run_with_fake(tmp, ["--dry-run", "--cores", "1"])
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            self.assertIsNotNone(captured)
            self.assertEqual(captured["argv"], ["--cores", "1", "--dry-run", "all"])
            self.assertEqual(Path(captured["cwd"]).resolve(), ROOT.resolve())
            for fragment in (
                "rtrans run: resolved context",
                "Organism: human",
                "Input mode: mrna",
                "Selected target: all (default)",
                "Cores: 1",
                "Dry run: yes - dry-run DAG validation only; no jobs executed",
                "Output locations:",
                "Results dir:",
                "Log dir:",
                "Run manifest:",
            ):
                self.assertIn(fragment, proc.stdout, fragment)
            self.assertIn("FAKE_SNAKEMAKE_OK", proc.stdout)

    def test_explicit_target_and_full_option_ordering(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            project = _make_init_project(tmp)
            cfg_b = tmp / "override.yaml"
            cfg_b.write_text(yaml.safe_dump({"resources": {"de_threads": 1}}), encoding="utf-8")
            proc, captured = _run_with_fake(
                tmp,
                [
                    "--project",
                    project,
                    "--configfile",
                    cfg_b,
                    "--organism",
                    "arabidopsis",
                    "--profile",
                    "my_profile",
                    "--cores",
                    "4",
                    "--dry-run",
                    "--snakemake-arg",
                    "--keep-going",
                    "modern_de_all",
                    "--",
                    "--forceall",
                ],
            )
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            argv = captured["argv"]
            project_config = str(project / "config.yaml")
            self.assertEqual(
                argv[:4],
                ["--configfile", project_config, "--configfile", str(cfg_b)],
            )
            self.assertEqual(argv[4], "--configfile")
            org_config = Path(argv[5])
            self.assertIn("organism_override.yaml", org_config.name)
            self.assertEqual(
                yaml.safe_load(captured["configfile_contents"][argv[5]]),
                {"organism": "arabidopsis"},
            )
            self.assertFalse(org_config.exists())
            self.assertEqual(
                argv[6:],
                [
                    "--profile",
                    "my_profile",
                    "--cores",
                    "4",
                    "--dry-run",
                    "--keep-going",
                    "modern_de_all",
                    "--forceall",
                ],
            )
            self.assertNotIn("all", argv)
            for fragment in (
                f"Project: {project.resolve()}",
                "Project config:",
                "Selected target: modern_de_all",
                "Organism override: arabidopsis",
                "Organism: arabidopsis",
                "Snakemake profile: my_profile",
            ):
                self.assertIn(fragment, proc.stdout, fragment)

    def test_project_layout_config_config_yaml_and_relative_project(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            source = _make_init_project(tmp, "source")
            project = tmp / "copy_project"
            (project / "config").mkdir(parents=True)
            (project / "config" / "config.yaml").write_text(
                (source / "config.yaml").read_text(encoding="utf-8"), encoding="utf-8"
            )
            proc, captured = _run_with_fake(
                tmp,
                ["--dry-run", "--cores", "1", "--project", "copy_project"],
                cwd=tmp,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            self.assertEqual(
                captured["configfiles"][0],
                str((project / "config" / "config.yaml").resolve()),
            )
            # no explicit target -> default all is still selected
            self.assertEqual(captured["argv"][-1], "all")
            self.assertIn("copy_project", proc.stdout)

    def test_missing_config_project_configfile_profile_and_organism_errors(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            fake = _make_fake_snakemake(tmp)

            missing_project = _run_cli(
                ["run", "--snakemake-executable", fake, "--project", tmp / "nope"]
            )
            self.assertEqual(missing_project.returncode, 1)
            self.assertIn("project directory not found", missing_project.stderr)

            empty_project = tmp / "empty_project"
            empty_project.mkdir()
            no_config = _run_cli(
                ["run", "--snakemake-executable", fake, "--project", empty_project]
            )
            self.assertEqual(no_config.returncode, 1)
            self.assertIn("project config not found", no_config.stderr)
            self.assertIn("config.yaml", no_config.stderr)

            conflict = _run_cli(
                [
                    "run",
                    "--snakemake-executable",
                    fake,
                    "--project",
                    empty_project,
                    "--config",
                    tmp / "x.yaml",
                ]
            )
            self.assertEqual(conflict.returncode, 1)
            self.assertIn("not both", conflict.stderr)

            missing_config = _run_cli(
                ["run", "--snakemake-executable", fake, "--config", tmp / "missing.yaml"]
            )
            self.assertEqual(missing_config.returncode, 1)
            self.assertIn("config not found", missing_config.stderr)

            missing_configfile = _run_cli(
                [
                    "run",
                    "--snakemake-executable",
                    fake,
                    "--configfile",
                    tmp / "missing_override.yaml",
                ]
            )
            self.assertEqual(missing_configfile.returncode, 1)
            self.assertIn("configfile not found", missing_configfile.stderr)

            missing_profile = _run_cli(
                [
                    "run",
                    "--snakemake-executable",
                    fake,
                    "--profile",
                    tmp / "missing_profile_dir",
                ]
            )
            self.assertEqual(missing_profile.returncode, 1)
            self.assertIn("profile directory not found", missing_profile.stderr)

            bad_organism = _run_cli(
                ["run", "--snakemake-executable", fake, "--organism", "not_a_profile"]
            )
            self.assertEqual(bad_organism.returncode, 1)
            self.assertIn("unknown organism profile", bad_organism.stderr)
            self.assertIn("human", bad_organism.stderr)

    def test_failing_snakemake_exit_code_and_failure_hints(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            project = _make_init_project(tmp)
            proc, captured = _run_with_fake(
                tmp,
                ["--dry-run", "--cores", "1", "--project", project],
                env_extra={"FAKE_SNAKEMAKE_EXIT": "3"},
            )
            self.assertEqual(proc.returncode, 3)
            self.assertIsNotNone(captured)
            results_dir = project / "results"
            for fragment in (
                "Snakemake failed with exit code 3",
                "Logs:",
                str(results_dir),
                "analysis_plan.json",
                "run_manifest.json",
                f"rtrans status --results {results_dir}",
                f"rtrans report all --results {results_dir}",
            ):
                self.assertIn(fragment, proc.stderr, fragment)

            missing_exe = _run_cli(
                ["run", "--snakemake-executable", tmp / "no_such_snakemake", "--dry-run"]
            )
            self.assertEqual(missing_exe.returncode, 127)
            self.assertIn("snakemake executable not found", missing_exe.stderr)

    def test_no_prompt_yes_flags_and_help(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            for flag in ("--yes", "--no-confirm"):
                proc, captured = _run_with_fake(
                    tmp, ["--dry-run", "--cores", "1", flag], stdin_text=""
                )
                self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
                self.assertIsNotNone(captured)
                self.assertEqual(captured["argv"][-1], "all")
            help_proc = _run_cli(["run", "--help"])
            self.assertEqual(help_proc.returncode, 0, help_proc.stderr)
            for fragment in (
                "--project",
                "--dry-run",
                "--snakemake-arg",
                "--yes",
                "--no-confirm",
                "default target 'all'",
                "never prompts",
                "rtrans init my_study",
                "rtrans run --dry-run --project my_study",
            ):
                self.assertIn(fragment, help_proc.stdout, fragment)

    def test_no_shell_injection_in_targets_and_passthrough(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            marker = tmp / "injected_marker.txt"
            nasty = f"all; echo pwn > {marker}"
            proc, captured = _run_with_fake(
                tmp,
                ["--dry-run", "--cores", "1", nasty, "--", "--directory", f"{tmp / 'a b'}"],
            )
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            self.assertFalse(marker.exists())
            self.assertEqual(
                captured["argv"],
                [
                    "--cores",
                    "1",
                    "--dry-run",
                    nasty,
                    "--directory",
                    str(tmp / "a b"),
                ],
            )


if __name__ == "__main__":
    unittest.main()
