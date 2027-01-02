"""Tests for ``rtrans init`` project scaffolding (issue #94)."""

from __future__ import annotations

import io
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
SCRIPTS_DIR = ROOT / "workflow" / "scripts"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

from rtrans_cli import init as init_mod  # noqa: E402


def _run_cli(args, *, cwd=None, env=None, stdin_text=None):
    return subprocess.run(
        [sys.executable, str(RTRANS_PY), *map(str, args)],
        capture_output=True,
        text=True,
        cwd=cwd,
        env=env,
        input=stdin_text,
    )


def _snapshot(project: Path) -> dict[str, bytes]:
    return {
        path.relative_to(project).as_posix(): path.read_bytes()
        for path in sorted(project.rglob("*"))
        if path.is_file()
    }


def _make_fake_snakemake(base: Path):
    fake_dir = base / "fakebin"
    fake_dir.mkdir(parents=True, exist_ok=True)
    impl = fake_dir / "fake_snakemake_impl.py"
    impl.write_text(
        "import json, os, sys\n"
        "from pathlib import Path\n"
        "args = sys.argv[1:]\n"
        "configfiles = []\n"
        "i = 0\n"
        "while i < len(args):\n"
        "    if args[i] == '--configfile' and i + 1 < len(args):\n"
        "        configfiles.append(args[i + 1])\n"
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


class RtransInitGenerationTests(unittest.TestCase):
    def test_help_documents_interactive_and_noninteractive_usage(self):
        top = _run_cli(["--help"])
        self.assertEqual(top.returncode, 0, top.stderr)
        self.assertIn("init", top.stdout)
        version = _run_cli(["--version"])
        self.assertEqual(version.returncode, 0)
        self.assertIn("init", version.stdout)

        proc = _run_cli(["init", "--help"])
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertIn("usage: rtrans init", proc.stdout)
        for fragment in (
            "--non-interactive",
            "--yes",
            "--interactive",
            "--organism",
            "--species",
            "--counts-dir",
            "--counts-table",
            "--samples",
            "--sample-template",
            "--template",
            "--model-name",
            "--model-slug",
            "--formula",
            "--coefficient",
            "--contrast",
            "--force",
            "--from-excel",
            "--json",
            "Interactive mode",
            "non-interactive",
        ):
            self.assertIn(fragment, proc.stdout)

    def test_noninteractive_generation_is_minimal_and_deterministic(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            project = tmp / "study"
            proc = _run_cli(["init", project, "--non-interactive", "--json"])
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            payload = json.loads(proc.stdout)
            self.assertTrue(payload["ok"])
            self.assertEqual(payload["command"], "init")
            self.assertEqual(payload["organism"], "human")
            self.assertEqual(payload["species"], "human")
            self.assertTrue(payload["counts"]["placeholder"])
            self.assertEqual(payload["counts"]["suffix"], ".txt")
            self.assertEqual(payload["files_overwritten"], [])
            self.assertIn("config.yaml", payload["config"])
            self.assertIn("samples.tsv", payload["samples"])
            self.assertEqual(len(payload["files_created"]), 8)
            commands = payload["next_commands"]
            self.assertTrue(commands[0].startswith("rtrans validate "))
            self.assertTrue(commands[1].startswith("rtrans plan --config "))
            self.assertTrue(commands[2].startswith("rtrans run --dry-run "))
            self.assertTrue(commands[3].startswith("rtrans run "))
            for command in commands:
                self.assertIn("config.yaml", command)

            config_path = project / "config.yaml"
            samples_path = project / "samples.tsv"
            counts_dir = project / "counts"
            readme_path = project / "README.md"
            for path in (config_path, samples_path, counts_dir, readme_path):
                self.assertTrue(path.exists(), path)

            self.assertEqual(payload["interactive"], False)
            self.assertEqual(payload["mode"], "non-interactive")
            config = yaml.safe_load(config_path.read_text(encoding="utf-8"))
            self.assertEqual(config["species"], "human")
            self.assertEqual(config["organism"], "human")
            self.assertEqual(config["results_dir"], (project / "results").as_posix())
            self.assertEqual(config["samples"], samples_path.as_posix())
            self.assertEqual(config["counts"]["dir"], counts_dir.as_posix())
            self.assertEqual(config["counts"]["suffix"], ".txt")
            self.assertIsNone(config["counts"]["table"])
            self.assertEqual(config["counts"]["fractional_policy"], "reject")
            self.assertEqual(config["preset"], "minimal")
            self.assertTrue(config["steps"]["modern_de"])
            for step, value in config["steps"].items():
                if step == "modern_de":
                    continue
                self.assertFalse(value, step)
            # Optional/legacy config blocks must not be emitted.
            for key in (
                "parameters_file",
                "annotations",
                "wgcna_groups",
                "analyses_groups",
                "wgcna",
                "survival",
                "time_course",
                "batch_sensitivity",
                "advanced_clustering",
                "enrichment",
            ):
                self.assertNotIn(key, config)
            self.assertEqual(
                config["modern_de"], {"features": ["deseq2", "limma_voom"], "gene_sets": []}
            )
            model = config["models"][0]
            self.assertEqual(model["name"], "Condition")
            self.assertEqual(model["slug"], "condition")
            self.assertEqual(model["formula"], "~ Condition")
            self.assertEqual(
                model["contrast"],
                {"factor": "Condition", "numerator": "treatment", "denominator": "control"},
            )
            self.assertEqual(model["reference_levels"], {"Condition": "control"})

            samples_lines = samples_path.read_text(encoding="utf-8").splitlines()
            self.assertEqual(samples_lines[0].split("\t"), ["Sample names", "Condition"])
            self.assertEqual(len(samples_lines), 5)
            self.assertIn("control_1\tcontrol", samples_lines[1:])

            # Placeholder per-sample counts are headerless two-column TSV.
            for name in ("control_1", "control_2", "treatment_1", "treatment_2"):
                count_file = counts_dir / f"{name}.txt"
                self.assertTrue(count_file.is_file(), count_file)
                rows = [
                    line.split("\t") for line in count_file.read_text(encoding="utf-8").splitlines()
                ]
                self.assertGreaterEqual(len(rows), 4)
                self.assertTrue(all(len(row) == 2 for row in rows))
                self.assertTrue(all(row[0].startswith("PLACEHOLDER_GENE_") for row in rows))
                self.assertTrue(all(row[1].isdigit() for row in rows))
            self.assertIn(
                "not biological data",
                (counts_dir / "README.md").read_text(encoding="utf-8").lower(),
            )

            readme = readme_path.read_text(encoding="utf-8")
            for command in commands:
                self.assertIn(command, readme)
            self.assertIn("Snakemake", readme)
            self.assertIn("advanced/custom", readme)

            first_snapshot = _snapshot(project)
            again = _run_cli(["init", project, "--non-interactive", "--force", "--json"])
            self.assertEqual(again.returncode, 0, again.stderr + again.stdout)
            again_payload = json.loads(again.stdout)
            self.assertEqual(again_payload["files_created"], [])
            self.assertTrue(again_payload["files_overwritten"])
            self.assertEqual(_snapshot(project), first_snapshot)

    def test_generated_project_validates_plans_and_dry_run_wiring(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            project = tmp / "study"
            init_proc = _run_cli(["init", project, "--non-interactive"])
            self.assertEqual(init_proc.returncode, 0, init_proc.stderr + init_proc.stdout)
            config_path = project / "config.yaml"
            self.assertIn("created files:", init_proc.stdout)
            self.assertIn("rtrans validate", init_proc.stdout)
            self.assertIn("rtrans plan", init_proc.stdout)
            self.assertIn("rtrans run --dry-run", init_proc.stdout)
            self.assertIn("rtrans run ", init_proc.stdout)
            self.assertIn("Snakemake", init_proc.stdout)

            validate_proc = _run_cli(["validate", config_path])
            self.assertEqual(
                validate_proc.returncode, 0, validate_proc.stderr + validate_proc.stdout
            )
            self.assertIn("OK:", validate_proc.stdout)
            json_proc = _run_cli(["validate", config_path, "--json"])
            self.assertEqual(json_proc.returncode, 0, json_proc.stderr)
            report = json.loads(json_proc.stdout)
            self.assertTrue(report["valid"])
            self.assertEqual(report["effective_design"]["organism"], "human")
            self.assertEqual(report["effective_design"]["model_count"], 1)
            self.assertEqual(report["preset"], "minimal")

            plan_path = tmp / "analysis_plan.json"
            plan_proc = _run_cli(["plan", "--config", config_path, "--out", plan_path])
            self.assertEqual(plan_proc.returncode, 0, plan_proc.stderr + plan_proc.stdout)
            plan = json.loads(plan_path.read_text(encoding="utf-8"))
            self.assertEqual(plan["schema_version"], 1)
            self.assertEqual(plan["organism"]["profile_key"], "human")
            self.assertIn("modern_de", plan["enabled_steps"])
            self.assertNotIn("wgcna", plan["enabled_steps"])
            self.assertNotIn("survival", plan["enabled_steps"])
            self.assertNotIn("reports", plan["enabled_steps"])

            fake = _make_fake_snakemake(tmp)
            args_file = tmp / "fake_args.json"
            env = dict(os.environ)
            env["FAKE_SNAKEMAKE_ARGS_FILE"] = str(args_file)
            dry_proc = _run_cli(
                [
                    "run",
                    "--snakemake-executable",
                    fake,
                    "--dry-run",
                    "--cores",
                    "1",
                    "--configfile",
                    config_path,
                ],
                env=env,
            )
            self.assertEqual(dry_proc.returncode, 0, dry_proc.stderr + dry_proc.stdout)
            captured = json.loads(args_file.read_text(encoding="utf-8"))
            self.assertIn(str(config_path), captured["configfiles"])
            self.assertIn("--dry-run", captured["argv"])
            self.assertEqual(captured["argv"][captured["argv"].index("--cores") + 1], "1")

    def test_paired_template_generates_valid_paired_project(self):
        with tempfile.TemporaryDirectory() as td:
            project = Path(td) / "paired_study"
            proc = _run_cli(
                ["init", project, "--non-interactive", "--sample-template", "paired", "--json"]
            )
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            payload = json.loads(proc.stdout)
            self.assertEqual(payload["files_created"][1].rsplit("/", 1)[-1], "samples.tsv")
            config = yaml.safe_load((project / "config.yaml").read_text(encoding="utf-8"))
            self.assertEqual(
                config["paired"],
                {
                    "subject_column": "Subject",
                    "condition_column": "Condition",
                    "design": "paired",
                    "subject_effect": "fixed",
                },
            )
            self.assertTrue(config["models"][0]["paired"])
            self.assertEqual(config["models"][0]["formula"], "~ Subject + Condition")
            samples_lines = (project / "samples.tsv").read_text(encoding="utf-8").splitlines()
            self.assertEqual(samples_lines[0].split("\t"), ["Sample names", "Subject", "Condition"])
            self.assertEqual(len(samples_lines), 9)
            validate = _run_cli(["validate", project / "config.yaml"])
            self.assertEqual(validate.returncode, 0, validate.stderr + validate.stdout)


class RtransInitOverwriteAndErrorTests(unittest.TestCase):
    def test_existing_directory_unrelated_files_and_overwrite_protection(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            project = tmp / "existing"
            project.mkdir()
            (project / "notes.txt").write_text("keep me\n", encoding="utf-8")
            first = _run_cli(["init", project, "--non-interactive", "--json"])
            self.assertEqual(first.returncode, 0, first.stderr + first.stdout)
            self.assertTrue((project / "notes.txt").is_file())
            self.assertEqual((project / "notes.txt").read_text(encoding="utf-8"), "keep me\n")

            config_path = project / "config.yaml"
            config_path.write_text("sentinel: keep\n", encoding="utf-8")
            blocked = _run_cli(["init", project, "--non-interactive"])
            self.assertEqual(blocked.returncode, 1)
            self.assertIn("refusing to overwrite", blocked.stderr)
            self.assertIn("--force", blocked.stderr)
            self.assertIn("config.yaml", blocked.stderr)
            self.assertEqual(config_path.read_text(encoding="utf-8"), "sentinel: keep\n")

            forced = _run_cli(["init", project, "--non-interactive", "--force", "--json"])
            self.assertEqual(forced.returncode, 0, forced.stderr + forced.stdout)
            forced_payload = json.loads(forced.stdout)
            self.assertIn(config_path.as_posix(), forced_payload["files_overwritten"])
            self.assertEqual(forced_payload["files_created"], [])
            self.assertIn("models:", config_path.read_text(encoding="utf-8"))
            self.assertEqual((project / "notes.txt").read_text(encoding="utf-8"), "keep me\n")

    def test_empty_existing_file_is_replaced_without_force(self):
        with tempfile.TemporaryDirectory() as td:
            project = Path(td) / "empty_file_study"
            project.mkdir()
            (project / "config.yaml").write_text("", encoding="utf-8")
            proc = _run_cli(["init", project, "--non-interactive", "--json"])
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            self.assertTrue(yaml.safe_load((project / "config.yaml").read_text(encoding="utf-8")))

    def test_project_path_is_file_is_rejected(self):
        with tempfile.TemporaryDirectory() as td:
            target = Path(td) / "not_a_dir"
            target.write_text("x", encoding="utf-8")
            proc = _run_cli(["init", target, "--non-interactive"])
            self.assertEqual(proc.returncode, 1)
            self.assertIn("not a directory", proc.stderr)
            self.assertEqual(target.read_text(encoding="utf-8"), "x")

    def test_invalid_organism_species_and_json_errors(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            bad = tmp / "bad"
            proc = _run_cli(["init", bad, "--non-interactive", "--organism", "nosuch"])
            self.assertEqual(proc.returncode, 1)
            self.assertIn("unknown organism profile", proc.stderr)
            self.assertIn("known profiles:", proc.stderr)
            self.assertFalse(bad.exists())

            bad_species = _run_cli(
                ["init", tmp / "bad_species", "--non-interactive", "--species", "nosuch"]
            )
            self.assertEqual(bad_species.returncode, 1)
            self.assertIn("unknown species", bad_species.stderr)
            self.assertFalse((tmp / "bad_species").exists())

            conflict = _run_cli(
                [
                    "init",
                    tmp / "conflict",
                    "--non-interactive",
                    "--organism",
                    "human",
                    "--species",
                    "mouse",
                ]
            )
            self.assertEqual(conflict.returncode, 1)
            self.assertIn("conflicts with --organism", conflict.stderr)
            self.assertFalse((tmp / "conflict").exists())

            as_json = _run_cli(
                ["init", tmp / "json_bad", "--non-interactive", "--organism", "nosuch", "--json"]
            )
            self.assertEqual(as_json.returncode, 1)
            payload = json.loads(as_json.stdout)
            self.assertFalse(payload["ok"])
            self.assertEqual(payload["command"], "init")
            self.assertIn("unknown organism profile", payload["error"])
            self.assertEqual(as_json.stderr, "")

    def test_bad_counts_and_samples_paths_are_actionable(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            project = tmp / "study"

            missing_samples = _run_cli(
                ["init", project, "--non-interactive", "--samples", tmp / "missing.tsv"]
            )
            self.assertEqual(missing_samples.returncode, 1)
            self.assertIn("samples file not found", missing_samples.stderr)
            self.assertFalse(project.exists())

            samples_dir = tmp / "samples_dir"
            samples_dir.mkdir()
            dir_samples = _run_cli(["init", project, "--non-interactive", "--samples", samples_dir])
            self.assertEqual(dir_samples.returncode, 1)
            self.assertIn("directory", dir_samples.stderr)
            self.assertFalse(project.exists())

            missing_counts_dir = _run_cli(
                ["init", project, "--non-interactive", "--counts-dir", tmp / "nope"]
            )
            self.assertEqual(missing_counts_dir.returncode, 1)
            self.assertIn("counts directory not found", missing_counts_dir.stderr)
            self.assertFalse(project.exists())

            not_dir = tmp / "counts_file.txt"
            not_dir.write_text("x\n", encoding="utf-8")
            file_as_dir = _run_cli(["init", project, "--non-interactive", "--counts-dir", not_dir])
            self.assertEqual(file_as_dir.returncode, 1)
            self.assertIn("not a directory", file_as_dir.stderr)

            missing_table = _run_cli(
                ["init", project, "--non-interactive", "--counts-table", tmp / "nope.tsv"]
            )
            self.assertEqual(missing_table.returncode, 1)
            self.assertIn("counts table not found", missing_table.stderr)

            empty_counts = tmp / "empty_counts"
            empty_counts.mkdir()
            empty = _run_cli(["init", project, "--non-interactive", "--counts-dir", empty_counts])
            self.assertEqual(empty.returncode, 1)
            self.assertIn("no counts files matching suffix", empty.stderr)

            both = _run_cli(
                [
                    "init",
                    project,
                    "--non-interactive",
                    "--counts-dir",
                    empty_counts,
                    "--counts-table",
                    not_dir,
                ]
            )
            self.assertEqual(both.returncode, 1)
            self.assertIn("not both", both.stderr)

            template_and_samples = _run_cli(
                [
                    "init",
                    project,
                    "--non-interactive",
                    "--samples",
                    not_dir,
                    "--sample-template",
                    "two_group",
                ]
            )
            self.assertEqual(template_and_samples.returncode, 1)
            self.assertIn("not both", template_and_samples.stderr)

            unknown_template = _run_cli(
                ["init", project, "--non-interactive", "--sample-template", "unknown"]
            )
            self.assertEqual(unknown_template.returncode, 1)
            self.assertIn("unknown sample template", unknown_template.stderr)

    def test_custom_samples_and_counts_inputs(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            samples = tmp / "samples.tsv"
            samples.write_text(
                "Sample names\tCondition\ns1\tcontrol\ns2\ttreatment\n", encoding="utf-8"
            )
            counts_dir = tmp / "counts"
            counts_dir.mkdir()
            (counts_dir / "s1.txt").write_text("G1\t10\nG2\t20\n", encoding="utf-8")
            (counts_dir / "s2.txt").write_text("G1\t12\nG2\t18\n", encoding="utf-8")

            project = tmp / "counts_dir_study"
            proc = _run_cli(
                [
                    "init",
                    project,
                    "--non-interactive",
                    "--organism",
                    "arabidopsis",
                    "--species",
                    "arabidopsis",
                    "--samples",
                    samples,
                    "--counts-dir",
                    counts_dir,
                    "--model-name",
                    "Treatment effect",
                    "--formula",
                    "~ Condition",
                    "--contrast",
                    "Condition:treatment:control",
                    "--json",
                ]
            )
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            payload = json.loads(proc.stdout)
            self.assertEqual(payload["organism"], "arabidopsis")
            self.assertEqual(payload["model"]["slug"], "treatment_effect")
            self.assertFalse(payload["counts"]["placeholder"])
            config = yaml.safe_load((project / "config.yaml").read_text(encoding="utf-8"))
            self.assertEqual(config["species"], "arabidopsis")
            self.assertEqual(config["organism"], "arabidopsis")
            self.assertEqual(config["samples"], samples.as_posix())
            self.assertEqual(config["counts"]["dir"], counts_dir.as_posix())
            self.assertIsNone(config["counts"]["table"])
            self.assertFalse((project / "samples.tsv").exists())
            self.assertFalse((project / "counts").exists())
            validate = _run_cli(["validate", project / "config.yaml"])
            self.assertEqual(validate.returncode, 0, validate.stderr + validate.stdout)
            plan = _run_cli(
                ["plan", "--config", project / "config.yaml", "--out", tmp / "plan.json"]
            )
            self.assertEqual(plan.returncode, 0, plan.stderr + plan.stdout)

            # Single counts table.
            table = tmp / "counts_matrix.tsv"
            table.write_text("gene_id\ts1\ts2\nG1\t10\t12\nG2\t20\t18\n", encoding="utf-8")
            table_project = tmp / "table_study"
            table_proc = _run_cli(
                [
                    "init",
                    table_project,
                    "--non-interactive",
                    "--samples",
                    samples,
                    "--counts-table",
                    table,
                    "--contrast",
                    "Condition:treatment:control",
                    "--json",
                ]
            )
            self.assertEqual(table_proc.returncode, 0, table_proc.stderr + table_proc.stdout)
            table_payload = json.loads(table_proc.stdout)
            self.assertFalse(table_payload["counts"]["placeholder"])
            self.assertEqual(table_payload["counts"]["table"], table.as_posix())
            table_config = yaml.safe_load(
                (table_project / "config.yaml").read_text(encoding="utf-8")
            )
            self.assertEqual(table_config["counts"]["table"], table.as_posix())
            self.assertEqual(table_config["counts"]["dir"], table.parent.as_posix())
            validate_table = _run_cli(["validate", table_project / "config.yaml"])
            self.assertEqual(
                validate_table.returncode, 0, validate_table.stderr + validate_table.stdout
            )

            # Mismatched samples/counts files fail explicitly.
            samples_other = tmp / "samples_other.tsv"
            samples_other.write_text(
                "Sample names\tCondition\nother1\tcontrol\nother2\ttreatment\n",
                encoding="utf-8",
            )
            mismatch = _run_cli(
                [
                    "init",
                    tmp / "mismatch",
                    "--non-interactive",
                    "--samples",
                    samples_other,
                    "--counts-dir",
                    counts_dir,
                    "--contrast",
                    "Condition:treatment:control",
                ]
            )
            self.assertEqual(mismatch.returncode, 1)
            self.assertIn("missing per-sample file", mismatch.stderr)
            self.assertFalse((tmp / "mismatch").exists())

            table_mismatch = _run_cli(
                [
                    "init",
                    tmp / "table_mismatch",
                    "--non-interactive",
                    "--samples",
                    samples_other,
                    "--counts-table",
                    table,
                    "--contrast",
                    "Condition:treatment:control",
                ]
            )
            self.assertEqual(table_mismatch.returncode, 1)
            self.assertIn("missing sample column", table_mismatch.stderr)

            bad_level = _run_cli(
                [
                    "init",
                    tmp / "bad_level",
                    "--non-interactive",
                    "--samples",
                    samples,
                    "--counts-dir",
                    counts_dir,
                    "--contrast",
                    "Condition:mutant:control",
                ]
            )
            self.assertEqual(bad_level.returncode, 1)
            self.assertIn("contrast level", bad_level.stderr)

    def test_model_flags_contrast_forms_and_validation_errors(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            coeff_project = tmp / "coeff"
            proc = _run_cli(
                [
                    "init",
                    coeff_project,
                    "--non-interactive",
                    "--model-name",
                    "Condition effect",
                    "--model-slug",
                    "condition_effect",
                    "--formula",
                    "~ Condition",
                    "--coefficient",
                    "Conditiontreatment",
                    "--json",
                ]
            )
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            model = json.loads(proc.stdout)["model"]
            self.assertEqual(model["coefficient"], "Conditiontreatment")
            self.assertNotIn("contrast", model)

            triplet_project = tmp / "triplet"
            triplet = _run_cli(
                [
                    "init",
                    triplet_project,
                    "--non-interactive",
                    "--contrast-factor",
                    "Condition",
                    "--contrast-numerator",
                    "treatment",
                    "--contrast-denominator",
                    "control",
                    "--json",
                ]
            )
            self.assertEqual(triplet.returncode, 0, triplet.stderr + triplet.stdout)
            self.assertEqual(
                json.loads(triplet.stdout)["model"]["contrast"],
                {"factor": "Condition", "numerator": "treatment", "denominator": "control"},
            )

            for args, fragment in (
                (["--contrast", "bad"], "FACTOR:NUMERATOR:DENOMINATOR"),
                (
                    [
                        "--coefficient",
                        "x",
                        "--contrast",
                        "Condition:treatment:control",
                    ],
                    "not both",
                ),
                (["--model-slug", "Bad-Slug"], "^[a-z0-9_]+$"),
                (
                    ["--contrast-factor", "Condition"],
                    "must all be provided together",
                ),
                (["--from-excel", str(tmp / "params.xlsx")], "Excel workbook not found"),
                (["--non-interactive", "--interactive"], "cannot be combined"),
            ):
                with self.subTest(args=args):
                    project = tmp / ("err_" + str(abs(hash(tuple(args)))))
                    result = _run_cli(["init", project, "--non-interactive", *args])
                    self.assertEqual(result.returncode, 1, result.stdout + result.stderr)
                    self.assertIn(fragment, result.stderr)
                    self.assertFalse(project.exists())


class RtransInitInteractiveTests(unittest.TestCase):
    def test_interactive_prompts_via_piped_input_without_tty(self):
        with tempfile.TemporaryDirectory() as td:
            project = Path(td) / "interactive_study"
            answers = [
                "mouse",
                "",
                "dir",
                "",
                ".txt",
                "template",
                "paired",
                "Treated vs control",
                "",
                "",
                "",
                "Condition",
                "treatment",
                "control",
            ]
            proc = _run_cli(
                ["init", project, "--interactive", "--json"],
                stdin_text="\n".join(answers) + "\n",
            )
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            payload = json.loads(proc.stdout)
            self.assertTrue(payload["ok"])
            self.assertEqual(payload["organism"], "mouse")
            self.assertEqual(payload["species"], "mouse")
            self.assertEqual(payload["model"]["name"], "Treated vs control")
            self.assertEqual(payload["model"]["slug"], "treated_vs_control")
            self.assertEqual(payload["model"]["formula"], "~ Subject + Condition")
            self.assertIn("Organism profile", proc.stderr)
            self.assertIn("Contrast factor column", proc.stderr)
            config = yaml.safe_load((project / "config.yaml").read_text(encoding="utf-8"))
            self.assertEqual(config["organism"], "mouse")
            self.assertTrue(config["models"][0]["paired"])
            self.assertIn("paired", config)
            validate = _run_cli(["validate", project / "config.yaml"])
            self.assertEqual(validate.returncode, 0, validate.stderr + validate.stdout)

    def test_injected_input_and_streams_without_tty(self):
        with tempfile.TemporaryDirectory() as td:
            project = Path(td) / "injected"
            answers = iter([""] * 14)
            stdout = io.StringIO()
            stderr = io.StringIO()
            rc = init_mod._run_init(
                [str(project), "--interactive"],
                input_fn=lambda _prompt="": next(answers),
                stdout=stdout,
                stderr=stderr,
            )
            self.assertEqual(rc, 0, stderr.getvalue())
            out = stdout.getvalue()
            self.assertIn("Organism profile [human]", out)
            self.assertIn("created files:", out)
            self.assertIn("mode: interactive", out)
            self.assertIn("rtrans validate", out)
            self.assertTrue((project / "config.yaml").is_file())

    def test_noninteractive_and_yes_ignore_piped_answers(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            for flag, name in (("--non-interactive", "noninteractive"), ("--yes", "yes")):
                project = tmp / name
                proc = _run_cli(
                    ["init", project, flag, "--json"],
                    stdin_text="mouse\n" * 20,
                )
                self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
                payload = json.loads(proc.stdout)
                self.assertEqual(payload["organism"], "human")
                self.assertFalse(payload["interactive"])
                self.assertEqual(payload["mode"], "non-interactive")

    def test_interactive_overwrite_confirmation_declined_and_accepted(self):
        with tempfile.TemporaryDirectory() as td:
            project = Path(td) / "confirm"
            base_answers = [""] * 14

            stdout = io.StringIO()
            stderr = io.StringIO()
            answers = iter(base_answers)
            first = init_mod._run_init(
                [str(project), "--interactive"],
                input_fn=lambda _prompt="": next(answers),
                stdout=stdout,
                stderr=stderr,
            )
            self.assertEqual(first, 0, stderr.getvalue())
            original = (project / "config.yaml").read_text(encoding="utf-8")
            (project / "config.yaml").write_text("sentinel: keep\n", encoding="utf-8")

            stdout = io.StringIO()
            stderr = io.StringIO()
            answers = iter(base_answers + ["n"])
            declined = init_mod._run_init(
                [str(project), "--interactive"],
                input_fn=lambda _prompt="": next(answers),
                stdout=stdout,
                stderr=stderr,
            )
            self.assertEqual(declined, 1)
            self.assertIn("Overwrite", stdout.getvalue())
            self.assertIn("aborted", stderr.getvalue())
            self.assertEqual(
                (project / "config.yaml").read_text(encoding="utf-8"), "sentinel: keep\n"
            )

            stdout = io.StringIO()
            stderr = io.StringIO()
            answers = iter(base_answers + ["y"])
            accepted = init_mod._run_init(
                [str(project), "--interactive"],
                input_fn=lambda _prompt="": next(answers),
                stdout=stdout,
                stderr=stderr,
            )
            self.assertEqual(accepted, 0, stderr.getvalue())
            self.assertIn("overwritten files:", stdout.getvalue())
            accepted_text = (project / "config.yaml").read_text(encoding="utf-8")
            self.assertIn("models:", accepted_text)
            self.assertNotIn("sentinel", accepted_text)
            self.assertEqual(accepted_text, original)

    def test_json_error_contract(self):
        with tempfile.TemporaryDirectory() as td:
            proc = _run_cli(
                [
                    "init",
                    Path(td) / "bad",
                    "--non-interactive",
                    "--formula",
                    "   ",
                    "--json",
                ]
            )
            self.assertEqual(proc.returncode, 1)
            payload = json.loads(proc.stdout)
            self.assertFalse(payload["ok"])
            self.assertEqual(payload["command"], "init")
            self.assertIn("formula", payload["error"])
            self.assertEqual(proc.stderr, "")


if __name__ == "__main__":
    unittest.main()
