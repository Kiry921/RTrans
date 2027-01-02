"""Tests for the optional Excel project template and importer (issue #95)."""

from __future__ import annotations

import io
import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
import zipfile
from pathlib import Path
from unittest import mock

import yaml

from helpers import ROOT

RTRANS_PY = ROOT / "bin" / "rtrans.py"
TEMPLATE_PATH = ROOT / "examples" / "templates" / "rtrans_project_template.xlsx"
SCRIPTS_DIR = ROOT / "workflow" / "scripts"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

from rtrans_cli import excel_project  # noqa: E402
from rtrans_cli import init as init_mod  # noqa: E402

import openpyxl  # noqa: E402


def _run_cli(args, *, cwd=None, env=None, stdin_text=None):
    return subprocess.run(
        [sys.executable, str(RTRANS_PY), *map(str, args)],
        capture_output=True,
        text=True,
        cwd=cwd,
        env=env,
        input=stdin_text,
        encoding="utf-8",
    )


def _make_fake_snakemake(base: Path) -> Path:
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
        "print('FAKE_SNAKEMAKE_OK')\n",
        encoding="utf-8",
    )
    if sys.platform == "win32":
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


def _set_cell(workbook, sheet: str, cell: str, value):
    workbook[sheet][cell] = value


def _mutate_workbook(tmp: Path, name: str, mutate):
    wb = openpyxl.load_workbook(TEMPLATE_PATH)
    mutate(wb)
    out = tmp / name
    wb.save(out)
    return out


def _diag_messages(payload):
    return [d["message"] for d in payload.get("diagnostics", [])]


class ExcelTemplateTests(unittest.TestCase):
    def test_committed_template_exists_and_has_no_macros_external_links_or_formulas(self):
        self.assertTrue(TEMPLATE_PATH.is_file(), TEMPLATE_PATH)
        with zipfile.ZipFile(TEMPLATE_PATH) as zf:
            names = set(zf.namelist())
        self.assertFalse(any("vbaproject" in name.lower() for name in names))
        self.assertFalse(any(name.startswith("xl/externalLinks/") for name in names))
        wb = openpyxl.load_workbook(TEMPLATE_PATH, data_only=False)
        self.assertNotIn("XLSM", str(TEMPLATE_PATH).upper())
        self.assertEqual(list(getattr(wb, "_external_links", [])), [])
        for sheet in wb.sheetnames:
            ws = wb[sheet]
            self.assertEqual(list(ws.merged_cells.ranges), [], sheet)
            for row in ws.iter_rows():
                for cell in row:
                    if isinstance(cell.value, str):
                        self.assertFalse(cell.value.startswith("="), f"{sheet}!{cell.coordinate}")
        self.assertEqual(
            wb.sheetnames,
            ["README", "Experiment", "Samples", "Models", "Options"],
        )
        self.assertEqual(
            [c.value for c in wb["Experiment"][1]],
            ["Field", "Value", "Description"],
        )
        self.assertEqual(
            [c.value for c in wb["Samples"][1]],
            ["Sample names", "Condition"],
        )
        self.assertEqual(
            [c.value for c in wb["Models"][1]],
            list(excel_project.MODEL_COLUMNS),
        )
        self.assertEqual(
            [c.value for c in wb["Options"][1]],
            ["Column", "Allowed labels", "Notes"],
        )
        headers = [wb["Experiment"].cell(row=r, column=1).value for r in range(2, 15)]
        for field in (
            "organism",
            "species",
            "results_dir",
            "counts_dir",
            "counts_table",
            "counts_suffix",
            "formula",
            "contrast",
            "options",
        ):
            self.assertIn(field, headers)
        # openpyxl DataValidation dropdowns are present.
        exp_validations = list(wb["Experiment"].data_validations.dataValidation)
        self.assertTrue(any("B2" in str(dv.sqref) for dv in exp_validations))
        self.assertTrue(any(dv.type == "list" for dv in exp_validations))
        sample_validations = list(wb["Samples"].data_validations.dataValidation)
        self.assertTrue(
            any(dv.type == "list" and "B2:B1000" in str(dv.sqref) for dv in sample_validations)
        )
        model_validations = list(wb["Models"].data_validations.dataValidation)
        self.assertTrue(any(dv.type == "list" for dv in model_validations))

    def test_cli_generates_template_with_overwrite_protection_and_json(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            out = tmp / "nested" / "template.xlsx"
            proc = _run_cli(["init", "--excel-template", out, "--json"])
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            payload = json.loads(proc.stdout)
            self.assertTrue(payload["ok"])
            self.assertEqual(payload["mode"], "excel-template")
            self.assertTrue(out.is_file())
            self.assertIn("Experiment", payload["sheets"])
            self.assertEqual(payload["files_created"], [out.as_posix()])
            self.assertEqual(payload["files_overwritten"], [])

            blocked = _run_cli(["init", "--excel-template", out, "--json"])
            self.assertEqual(blocked.returncode, 1)
            blocked_payload = json.loads(blocked.stdout)
            self.assertFalse(blocked_payload["ok"])
            self.assertIn("refusing to overwrite", blocked_payload["error"])

            forced = _run_cli(["init", "--excel-template", out, "--force", "--json"])
            self.assertEqual(forced.returncode, 0, forced.stderr + forced.stdout)
            forced_payload = json.loads(forced.stdout)
            self.assertEqual(forced_payload["files_created"], [])
            self.assertEqual(forced_payload["files_overwritten"], [out.as_posix()])

            combined = _run_cli(
                ["init", tmp / "project", "--excel-template", out, "--non-interactive"]
            )
            self.assertEqual(combined.returncode, 1)
            self.assertIn("omit PROJECT_DIR", combined.stderr)

    def test_template_self_import_validates_plans_and_is_canonical(self):
        with tempfile.TemporaryDirectory() as td:
            project = Path(td) / "study"
            proc = _run_cli(["init", project, "--from-excel", TEMPLATE_PATH, "--json"])
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            payload = json.loads(proc.stdout)
            self.assertTrue(payload["ok"])
            self.assertEqual(payload["mode"], "from-excel")
            self.assertEqual(payload["source"], "excel")
            self.assertEqual(payload["organism"], "human")
            self.assertEqual(len(payload["models"]), 1)
            self.assertEqual(payload["model"]["slug"], "condition")
            self.assertEqual(payload["excel"], TEMPLATE_PATH.as_posix())
            self.assertTrue((project / "samples.tsv").is_file())
            config_text = (project / "config.yaml").read_text(encoding="utf-8")
            self.assertNotIn("xlsx", config_text.lower())
            self.assertNotIn(".xlsx", config_text.lower())
            self.assertNotIn(TEMPLATE_PATH.name, config_text)
            readme = (project / "README.md").read_text(encoding="utf-8")
            self.assertIn("canonical", readme)
            self.assertIn("re-import", readme)
            samples_lines = (project / "samples.tsv").read_text(encoding="utf-8").splitlines()
            self.assertEqual(samples_lines[0].split("\t"), ["Sample names", "Condition"])
            self.assertIn("control_1\tcontrol", samples_lines[1:])

            validate = _run_cli(["validate", project / "config.yaml", "--json"])
            self.assertEqual(validate.returncode, 0, validate.stderr + validate.stdout)
            report = json.loads(validate.stdout)
            self.assertTrue(report["valid"])
            self.assertEqual(report["effective_design"]["model_count"], 1)
            self.assertEqual(report["preset"], "minimal")

            plan_path = Path(td) / "plan.json"
            plan = _run_cli(["plan", "--config", project / "config.yaml", "--out", plan_path])
            self.assertEqual(plan.returncode, 0, plan.stderr + plan.stdout)
            plan_data = json.loads(plan_path.read_text(encoding="utf-8"))
            self.assertIn("modern_de", plan_data["enabled_steps"])

            # Dry-run wiring uses the canonical config.yaml, not the workbook.
            fake = _make_fake_snakemake(Path(td))
            args_file = Path(td) / "fake_args.json"
            env = dict(os.environ)
            env["FAKE_SNAKEMAKE_ARGS_FILE"] = str(args_file)
            dry = _run_cli(
                [
                    "run",
                    "--snakemake-executable",
                    fake,
                    "--dry-run",
                    "--cores",
                    "1",
                    "--configfile",
                    project / "config.yaml",
                ],
                env=env,
            )
            self.assertEqual(dry.returncode, 0, dry.stderr + dry.stdout)
            captured = json.loads(args_file.read_text(encoding="utf-8"))
            self.assertEqual(
                [Path(path).resolve() for path in captured["configfiles"]],
                [(project / "config.yaml").resolve()],
            )
            self.assertIn("--dry-run", captured["argv"])

    def test_import_of_cli_generated_template_matches_committed_contract(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            generated = tmp / "template.xlsx"
            gen = _run_cli(["init", "--excel-template", generated, "--json"])
            self.assertEqual(gen.returncode, 0, gen.stderr + gen.stdout)
            project = tmp / "project"
            proc = _run_cli(["init", project, "--from-excel", generated, "--json"])
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            validate = _run_cli(["validate", project / "config.yaml"])
            self.assertEqual(validate.returncode, 0, validate.stderr + validate.stdout)


class ExcelValidWorkbookTests(unittest.TestCase):
    def test_multi_model_options_overrides_correlation_and_allowed_labels(self):
        def mutate(wb):
            ws_samples = wb["Samples"]
            ws_samples["C1"] = "Batch"
            ws_samples["D1"] = "Score"
            rows = [
                ("control_1", "control", "batch1", 1.5),
                ("control_2", "control", "batch2", 2.5),
                ("treatment_1", "treatment", "batch1", 3.5),
                ("treatment_2", "treatment", "batch2", 4.5),
            ]
            for idx, values in enumerate(rows, start=2):
                for col, value in enumerate(values, start=1):
                    ws_samples.cell(row=idx, column=col, value=value)
            ws_options = wb["Options"]
            ws_options.append(["Batch", "batch1; batch2", "Batch labels"])
            ws_exp = wb["Experiment"]
            for row in range(2, ws_exp.max_row + 1):
                field = ws_exp.cell(row=row, column=1).value
                if field == "results_dir":
                    ws_exp.cell(row=row, column=2, value="alt_results")
                elif field == "options":
                    ws_exp.cell(row=row, column=2, value="locale=en; counts_cache=off")
            ws_models = wb["Models"]
            ws_models["I2"] = "de_comparison.padj_cutoff=0.01; de_excel.top_n=100,50"
            ws_models.append(
                [
                    "Condition adjusted",
                    "condition_adjusted",
                    "~ Condition + Batch",
                    "",
                    "Condition:treatment:control",
                    "Condition=control; Batch=batch1",
                    "",
                    "enabled=true; method=spearman; predictor=Score",
                    "",
                ]
            )

        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            workbook = _mutate_workbook(tmp, "multi.xlsx", mutate)
            project = tmp / "project"
            proc = _run_cli(["init", project, "--from-excel", workbook, "--json"])
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            payload = json.loads(proc.stdout)
            self.assertEqual(len(payload["models"]), 2)
            config = yaml.safe_load((project / "config.yaml").read_text(encoding="utf-8"))
            self.assertEqual(config["locale"], "en")
            self.assertEqual(config["counts"]["cache"], "off")
            self.assertEqual(config["results_dir"], (project / "alt_results").resolve().as_posix())
            self.assertEqual(
                config["model_overrides"]["condition"]["de_comparison"]["padj_cutoff"], 0.01
            )
            self.assertEqual(config["model_overrides"]["condition"]["de_excel"]["top_n"], [100, 50])
            model2 = config["models"][1]
            self.assertEqual(model2["formula"], "~ Condition + Batch")
            self.assertEqual(
                model2["reference_levels"], {"Condition": "control", "Batch": "batch1"}
            )
            self.assertEqual(
                model2["correlation"],
                {"enabled": True, "method": "spearman", "predictor": "Score"},
            )
            samples_lines = (project / "samples.tsv").read_text(encoding="utf-8").splitlines()
            self.assertEqual(
                samples_lines[0].split("\t"), ["Sample names", "Condition", "Batch", "Score"]
            )
            self.assertEqual(
                samples_lines[1].split("\t"), ["control_1", "control", "batch1", "1.5"]
            )

            validate = _run_cli(["validate", project / "config.yaml"])
            self.assertEqual(validate.returncode, 0, validate.stderr + validate.stdout)
            plan = _run_cli(["plan", "--config", project / "config.yaml", "--stdout"])
            self.assertEqual(plan.returncode, 0, plan.stderr + plan.stdout)

    def test_paired_design_workbook_imports_and_validates(self):
        def mutate(wb):
            ws_samples = wb["Samples"]
            ws_samples["B1"] = "Subject"
            ws_samples["C1"] = "Condition"
            rows = [
                ("control_1", "subject1", "control"),
                ("control_2", "subject2", "control"),
                ("treatment_1", "subject1", "treatment"),
                ("treatment_2", "subject2", "treatment"),
            ]
            for idx, values in enumerate(rows, start=2):
                for col, value in enumerate(values, start=1):
                    ws_samples.cell(row=idx, column=col, value=value)
            ws_exp = wb["Experiment"]
            for row in range(2, ws_exp.max_row + 1):
                field = ws_exp.cell(row=row, column=1).value
                if field == "paired_subject_column":
                    ws_exp.cell(row=row, column=2, value="Subject")
                elif field == "paired_condition_column":
                    ws_exp.cell(row=row, column=2, value="Condition")
                elif field == "paired_design":
                    ws_exp.cell(row=row, column=2, value="paired")
                elif field == "paired_subject_effect":
                    ws_exp.cell(row=row, column=2, value="fixed")
            ws_models = wb["Models"]
            ws_models["C2"] = "~ Subject + Condition"
            ws_models["G2"] = "true"
            ws_models["F2"] = "Condition=control; Subject=subject1"
            ws_options = wb["Options"]
            ws_options["B2"] = "control; treatment"

        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            workbook = _mutate_workbook(tmp, "paired.xlsx", mutate)
            project = tmp / "paired_project"
            proc = _run_cli(["init", project, "--from-excel", workbook, "--json"])
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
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
            validate = _run_cli(["validate", project / "config.yaml"])
            self.assertEqual(validate.returncode, 0, validate.stderr + validate.stdout)

    def test_counts_dir_table_and_optional_options(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            project = tmp / "counts_project"
            counts_dir = project / "data" / "counts"
            counts_dir.mkdir(parents=True)
            for name in ("control_1", "control_2", "treatment_1", "treatment_2"):
                (counts_dir / f"{name}.txt").write_text("G1\t10\nG2\t20\n", encoding="utf-8")

            def counts_dir_mutation(wb):
                ws = wb["Experiment"]
                for row in range(2, ws.max_row + 1):
                    if ws.cell(row=row, column=1).value == "counts_dir":
                        ws.cell(row=row, column=2, value="data/counts")

            workbook = _mutate_workbook(tmp, "counts_dir.xlsx", counts_dir_mutation)
            proc = _run_cli(["init", project, "--from-excel", workbook, "--json"])
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            config = yaml.safe_load((project / "config.yaml").read_text(encoding="utf-8"))
            self.assertFalse(json.loads(proc.stdout)["counts"]["placeholder"])
            self.assertEqual(config["counts"]["dir"], counts_dir.resolve().as_posix())
            self.assertEqual(config["counts"]["suffix"], ".txt")
            self.assertIsNone(config["counts"]["table"])
            self.assertFalse((project / "counts").exists())
            validate = _run_cli(["validate", project / "config.yaml"])
            self.assertEqual(validate.returncode, 0, validate.stderr + validate.stdout)

            table = tmp / "counts.tsv"
            table.write_text(
                "gene_id\tcontrol_1\tcontrol_2\ttreatment_1\ttreatment_2\n"
                "G1\t10\t11\t12\t13\nG2\t20\t21\t22\t23\n",
                encoding="utf-8",
            )

            def counts_table_mutation(wb):
                ws = wb["Experiment"]
                for row in range(2, ws.max_row + 1):
                    field = ws.cell(row=row, column=1).value
                    if field == "counts_table":
                        ws.cell(row=row, column=2, value=table.as_posix())
                    elif field == "counts_suffix":
                        ws.cell(row=row, column=2, value=".tsv")

            table_project = tmp / "table_project"
            table_workbook = _mutate_workbook(tmp, "counts_table.xlsx", counts_table_mutation)
            table_proc = _run_cli(["init", table_project, "--from-excel", table_workbook, "--json"])
            self.assertEqual(table_proc.returncode, 0, table_proc.stderr + table_proc.stdout)
            table_config = yaml.safe_load(
                (table_project / "config.yaml").read_text(encoding="utf-8")
            )
            self.assertEqual(table_config["counts"]["table"], table.resolve().as_posix())
            self.assertEqual(table_config["counts"]["suffix"], ".tsv")
            validate_table = _run_cli(["validate", table_project / "config.yaml"])
            self.assertEqual(
                validate_table.returncode, 0, validate_table.stderr + validate_table.stdout
            )

            # Options is optional: removing it still imports a valid project and
            # the explicit Experiments options still apply.
            optional_project = tmp / "no_options_project"

            def remove_options(wb):
                wb.remove(wb["Options"])

            optional_workbook = _mutate_workbook(tmp, "no_options.xlsx", remove_options)
            optional_proc = _run_cli(
                ["init", optional_project, "--from-excel", optional_workbook, "--json"]
            )
            self.assertEqual(
                optional_proc.returncode, 0, optional_proc.stderr + optional_proc.stdout
            )
            validate_optional = _run_cli(["validate", optional_project / "config.yaml"])
            self.assertEqual(
                validate_optional.returncode,
                0,
                validate_optional.stderr + validate_optional.stdout,
            )


class ExcelDiagnosticsTests(unittest.TestCase):
    def _assert_import_error(
        self,
        tmp: Path,
        name: str,
        mutate,
        *,
        fragments,
        cell=None,
        sheet=None,
    ):
        workbook = _mutate_workbook(tmp, f"{name}.xlsx", mutate)
        project = tmp / f"project_{name}"
        proc = _run_cli(["init", project, "--from-excel", workbook, "--json"])
        self.assertEqual(proc.returncode, 1, proc.stdout + proc.stderr)
        self.assertEqual(proc.stderr, "")
        payload = json.loads(proc.stdout)
        self.assertFalse(payload["ok"])
        self.assertEqual(payload["command"], "init")
        self.assertTrue(payload["diagnostics"])
        all_text = json.dumps(payload["diagnostics"], ensure_ascii=False)
        for fragment in fragments:
            self.assertIn(fragment, all_text)
        if cell is not None:
            matched = [
                d
                for d in payload["diagnostics"]
                if d.get("cell") == cell and d.get("severity") == "error"
            ]
            self.assertTrue(matched, payload["diagnostics"])
            if sheet is not None:
                self.assertTrue(any(d.get("sheet") == sheet for d in matched))
        self.assertFalse(project.exists())
        return payload

    def test_missing_sheet_and_missing_columns(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            payload = self._assert_import_error(
                tmp,
                "missing_sheet",
                lambda wb: wb.remove(wb["Models"]),
                fragments=["missing required sheet 'Models'"],
            )
            msgs = _diag_messages(payload)
            self.assertTrue(any("missing_sheet" == d["code"] for d in payload["diagnostics"]))
            self.assertIn("Models", msgs[0])

            self._assert_import_error(
                tmp,
                "missing_sample_names_column",
                lambda wb: wb["Samples"].delete_cols(1),
                fragments=["missing required column 'Sample names'"],
                cell="A1",
                sheet="Samples",
            )
            self._assert_import_error(
                tmp,
                "missing_experiment_value_column",
                lambda wb: wb["Experiment"].delete_cols(2),
                fragments=["missing required column 'Value'"],
                cell="A1",
                sheet="Experiment",
            )

            def duplicate_sheet(wb):
                wb.create_sheet("Samples ")

            payload_dup = self._assert_import_error(
                tmp,
                "duplicate_sheet",
                duplicate_sheet,
                fragments=["duplicate sheet name 'Samples'"],
            )
            self.assertTrue(any(d["code"] == "duplicate_sheet" for d in payload_dup["diagnostics"]))

    def test_duplicate_and_blank_headers_and_unknown_model_column(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            self._assert_import_error(
                tmp,
                "duplicate_headers",
                lambda wb: _set_cell(wb, "Samples", "C1", "Condition"),
                fragments=["duplicate column header 'Condition'", "Samples!C1"],
                cell="C1",
                sheet="Samples",
            )

            def blank_header(wb):
                ws = wb["Samples"]
                ws["C1"] = None
                ws["C2"] = "x"

            self._assert_import_error(
                tmp,
                "blank_header",
                blank_header,
                fragments=["blank column header", "Samples!C1"],
                cell="C1",
                sheet="Samples",
            )

            def unknown_model_col(wb):
                ws = wb["Models"]
                ws["J1"] = "bogus"
                ws["J2"] = "value"

            self._assert_import_error(
                tmp,
                "unknown_model_column",
                unknown_model_col,
                fragments=["unknown column 'bogus'", "Models!J1"],
                cell="J1",
                sheet="Models",
            )

    def test_duplicate_sample_ids(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            payload = self._assert_import_error(
                tmp,
                "duplicate_samples",
                lambda wb: _set_cell(wb, "Samples", "A3", "control_1"),
                fragments=["duplicate sample name 'control_1'", "Samples!A3"],
                cell="A3",
                sheet="Samples",
            )
            self.assertTrue(
                any(d["code"] == "duplicate_sample_name" for d in payload["diagnostics"])
            )

    def test_unknown_predictor_and_unknown_contrast_column(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            self._assert_import_error(
                tmp,
                "unknown_predictor",
                lambda wb: _set_cell(wb, "Models", "C2", "~ Genotype"),
                fragments=["unknown predictor column", "Genotype", "Models!C2"],
                cell="C2",
                sheet="Models",
            )

            def unknown_contrast(wb):
                wb["Models"]["E2"] = "Genotype:mutant:wild_type"

            self._assert_import_error(
                tmp,
                "unknown_contrast_column",
                unknown_contrast,
                fragments=["unknown contrast predictor/group column 'Genotype'", "Models!E2"],
                cell="E2",
                sheet="Models",
            )

    def test_empty_required_cell(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            self._assert_import_error(
                tmp,
                "empty_organism",
                lambda wb: _set_cell(wb, "Experiment", "B2", None),
                fragments=[
                    "missing required value for Experiment field 'organism'",
                    "Experiment!B2",
                ],
                cell="B2",
                sheet="Experiment",
            )
            self._assert_import_error(
                tmp,
                "empty_sample_name",
                lambda wb: _set_cell(wb, "Samples", "A3", None),
                fragments=["missing sample name", "Samples!A3"],
                cell="A3",
                sheet="Samples",
            )
            self._assert_import_error(
                tmp,
                "empty_model_name",
                lambda wb: _set_cell(wb, "Models", "A2", None),
                fragments=["missing model name", "Models!A2"],
                cell="A2",
                sheet="Models",
            )

    def test_merged_cells_are_rejected(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)

            def merge(wb):
                wb["Samples"].merge_cells("A2:B2")

            self._assert_import_error(
                tmp,
                "merged",
                merge,
                fragments=["merged cells", "Samples!A2:B2", "not supported"],
                cell="A2:B2",
                sheet="Samples",
            )

    def test_formula_without_cached_value_is_rejected(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            payload = self._assert_import_error(
                tmp,
                "formula",
                lambda wb: _set_cell(wb, "Experiment", "C2", '=CONCAT("desc","ription")'),
                fragments=[
                    "formula cells are not evaluated",
                    "no cached value",
                    "Experiment!C2",
                ],
                cell="C2",
                sheet="Experiment",
            )
            self.assertTrue(
                any(d["code"] == "formula_without_cached_value" for d in payload["diagnostics"])
            )

    def test_bad_organism_species_and_unknown_field_options(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            self._assert_import_error(
                tmp,
                "bad_organism",
                lambda wb: _set_cell(wb, "Experiment", "B2", "martian"),
                fragments=["unknown organism profile 'martian'", "known profiles", "Experiment!B2"],
                cell="B2",
                sheet="Experiment",
            )
            self._assert_import_error(
                tmp,
                "bad_species",
                lambda wb: _set_cell(wb, "Experiment", "B3", "martian"),
                fragments=["unknown species 'martian'", "Experiment!B3"],
                cell="B3",
                sheet="Experiment",
            )

            def unknown_field(wb):
                wb["Experiment"].append(["not_a_field", "x", "bad"])

            self._assert_import_error(
                tmp,
                "unknown_field",
                unknown_field,
                fragments=["unknown Experiment field 'not_a_field'", "Experiment!A15"],
                cell="A15",
                sheet="Experiment",
            )

            def bad_options(wb):
                ws = wb["Experiment"]
                for row in range(2, ws.max_row + 1):
                    if ws.cell(row=row, column=1).value == "options":
                        ws.cell(row=row, column=2, value="locale=de; unknown_key=1")

            self._assert_import_error(
                tmp,
                "bad_options",
                bad_options,
                fragments=[
                    "invalid option locale='de'",
                    "unknown option 'unknown_key'",
                    "Experiment!B10",
                ],
                cell="B10",
                sheet="Experiment",
            )

    def test_invalid_contrast_formula_boolean(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            self._assert_import_error(
                tmp,
                "bad_contrast",
                lambda wb: _set_cell(wb, "Models", "E2", "Condition:treatment"),
                fragments=["invalid contrast", "FACTOR:NUMERATOR:DENOMINATOR", "Models!E2"],
                cell="E2",
                sheet="Models",
            )
            self._assert_import_error(
                tmp,
                "bad_formula",
                lambda wb: _set_cell(wb, "Models", "C2", "Condition"),
                fragments=["invalid design formula", "must start with '~'", "Models!C2"],
                cell="C2",
                sheet="Models",
            )
            self._assert_import_error(
                tmp,
                "bad_boolean",
                lambda wb: _set_cell(wb, "Models", "G2", "maybe"),
                fragments=["invalid boolean 'maybe'", "Models!G2"],
                cell="G2",
                sheet="Models",
            )

    def test_duplicate_model_names_and_slugs(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)

            def duplicate_row(wb):
                ws = wb["Models"]
                ws.append(
                    [
                        "Condition",
                        "condition",
                        "~ Condition",
                        "",
                        "Condition:treatment:control",
                        "Condition=control",
                    ]
                )

            payload = self._assert_import_error(
                tmp,
                "duplicate_models",
                duplicate_row,
                fragments=["duplicate model name 'Condition'", "duplicate model slug 'condition'"],
                cell="A3",
                sheet="Models",
            )
            codes = {d["code"] for d in payload["diagnostics"]}
            self.assertIn("duplicate_model_name", codes)
            self.assertIn("duplicate_model_slug", codes)

    def test_invalid_model_overrides_and_reference_levels(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            self._assert_import_error(
                tmp,
                "bad_overrides",
                lambda wb: _set_cell(wb, "Models", "I2", "formula=~ Condition"),
                fragments=["model_overrides key 'formula' is not overridable", "Models!I2"],
                cell="I2",
                sheet="Models",
            )
            self._assert_import_error(
                tmp,
                "bad_reference",
                lambda wb: _set_cell(wb, "Models", "F2", "Condition=missing_level"),
                fragments=[
                    "reference level 'missing_level' for column 'Condition' not observed",
                    "Models!F2",
                ],
                cell="F2",
                sheet="Models",
            )

    def test_allowed_label_and_options_column_validation(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            self._assert_import_error(
                tmp,
                "bad_allowed_label",
                lambda wb: _set_cell(wb, "Samples", "B2", "unknown_group"),
                fragments=[
                    "value 'unknown_group' is not an allowed label for column 'Condition'",
                    "Samples!B2",
                ],
                cell="B2",
                sheet="Samples",
            )

            def unknown_options_column(wb):
                wb["Options"].append(["NoSuchColumn", "a; b", "bad"])

            self._assert_import_error(
                tmp,
                "unknown_options_column",
                unknown_options_column,
                fragments=["Options column 'NoSuchColumn'", "Options!A3"],
                cell="A3",
                sheet="Options",
            )


class ExcelWorkflowTests(unittest.TestCase):
    def test_overwrite_protection_and_force(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            project = tmp / "project"
            first = _run_cli(["init", project, "--from-excel", TEMPLATE_PATH, "--json"])
            self.assertEqual(first.returncode, 0, first.stderr + first.stdout)
            (project / "notes.txt").write_text("keep me\n", encoding="utf-8")
            (project / "config.yaml").write_text("sentinel: keep\n", encoding="utf-8")

            blocked = _run_cli(["init", project, "--from-excel", TEMPLATE_PATH])
            self.assertEqual(blocked.returncode, 1)
            self.assertIn("refusing to overwrite", blocked.stderr)
            self.assertIn("config.yaml", blocked.stderr)
            self.assertEqual(
                (project / "config.yaml").read_text(encoding="utf-8"), "sentinel: keep\n"
            )

            forced = _run_cli(["init", project, "--from-excel", TEMPLATE_PATH, "--force", "--json"])
            self.assertEqual(forced.returncode, 0, forced.stderr + forced.stdout)
            payload = json.loads(forced.stdout)
            self.assertIn((project / "config.yaml").as_posix(), payload["files_overwritten"])
            self.assertEqual(payload["files_created"], [])
            self.assertIn("models:", (project / "config.yaml").read_text(encoding="utf-8"))
            self.assertEqual((project / "notes.txt").read_text(encoding="utf-8"), "keep me\n")

    def test_cli_mutually_exclusive_flags_and_missing_workbook_json_error(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            conflict = _run_cli(
                [
                    "init",
                    tmp / "p",
                    "--from-excel",
                    TEMPLATE_PATH,
                    "--organism",
                    "mouse",
                ]
            )
            self.assertEqual(conflict.returncode, 1)
            self.assertIn("source of truth", conflict.stderr)
            self.assertFalse((tmp / "p").exists())

            missing = _run_cli(
                [
                    "init",
                    tmp / "p",
                    "--from-excel",
                    tmp / "missing.xlsx",
                    "--json",
                ]
            )
            self.assertEqual(missing.returncode, 1)
            self.assertEqual(missing.stderr, "")
            payload = json.loads(missing.stdout)
            self.assertFalse(payload["ok"])
            self.assertIn("Excel workbook not found", payload["error"])
            self.assertTrue(payload["diagnostics"])
            self.assertIn("workbook_not_found", {d["code"] for d in payload["diagnostics"]})

            interactive = _run_cli(
                ["init", tmp / "p", "--from-excel", TEMPLATE_PATH, "--interactive"]
            )
            self.assertEqual(interactive.returncode, 1)
            self.assertIn("--interactive cannot be combined with --from-excel", interactive.stderr)

    def test_macro_and_external_link_handling_without_network(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            fake_macro = tmp / "macro.xlsx"
            with zipfile.ZipFile(TEMPLATE_PATH) as zin, zipfile.ZipFile(fake_macro, "w") as zout:
                for item in zin.infolist():
                    zout.writestr(item, zin.read(item.filename))
                zout.writestr("xl/vbaProject.bin", b"not a real macro")
            proc = _run_cli(["init", tmp / "p_macro", "--from-excel", fake_macro, "--json"])
            self.assertEqual(proc.returncode, 1)
            payload = json.loads(proc.stdout)
            self.assertTrue(any(d["code"] == "workbook_has_macros" for d in payload["diagnostics"]))
            self.assertFalse((tmp / "p_macro").exists())

            fake_link = tmp / "external_link.xlsx"
            with zipfile.ZipFile(TEMPLATE_PATH) as zin, zipfile.ZipFile(fake_link, "w") as zout:
                for item in zin.infolist():
                    zout.writestr(item, zin.read(item.filename))
                zout.writestr("xl/externalLinks/externalLink1.xml", b"<externalLink/>")
            parsed = excel_project.parse_workbook(fake_link, project_dir=tmp / "p_link", root=ROOT)
            codes = {d["code"] for d in parsed["diagnostics"]}
            self.assertIn("external_links_ignored", codes)
            warning = next(
                d for d in parsed["diagnostics"] if d["code"] == "external_links_ignored"
            )
            self.assertEqual(warning["severity"], "warning")
            self.assertIn("no network access", warning["message"])

            xlsm = tmp / "project.xlsm"
            shutil.copy(TEMPLATE_PATH, xlsm)
            try:
                proc_xlsm = _run_cli(["init", tmp / "p_xlsm", "--from-excel", xlsm, "--json"])
                self.assertEqual(proc_xlsm.returncode, 1)
                payload_xlsm = json.loads(proc_xlsm.stdout)
                self.assertTrue(
                    any(
                        d["code"] == "unsupported_workbook_type"
                        for d in payload_xlsm["diagnostics"]
                    )
                )
            finally:
                xlsm.unlink(missing_ok=True)

    def test_optional_openpyxl_dependency_is_not_required_for_non_excel_commands(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            out = io.StringIO()
            err = io.StringIO()
            with mock.patch.dict(sys.modules, {"openpyxl": None}):
                rc_import = init_mod._run_init(
                    [
                        str(tmp / "project_excel"),
                        "--from-excel",
                        str(TEMPLATE_PATH),
                        "--json",
                    ],
                    stdout=out,
                    stderr=err,
                )
            self.assertEqual(rc_import, 1)
            payload = json.loads(out.getvalue())
            self.assertFalse(payload["ok"])
            self.assertIn("openpyxl is required", payload["error"])
            self.assertIn("optional dependency", payload["error"])

            out2 = io.StringIO()
            err2 = io.StringIO()
            with mock.patch.dict(sys.modules, {"openpyxl": None}):
                rc_template = init_mod._run_init(
                    ["--excel-template", str(tmp / "tpl.xlsx")],
                    stdout=out2,
                    stderr=err2,
                )
            self.assertEqual(rc_template, 1)
            self.assertIn("openpyxl is required", err2.getvalue())

            out3 = io.StringIO()
            err3 = io.StringIO()
            project = tmp / "plain"
            with mock.patch.dict(sys.modules, {"openpyxl": None}):
                rc_plain = init_mod._run_init(
                    [str(project), "--non-interactive", "--json"],
                    stdout=out3,
                    stderr=err3,
                )
            self.assertEqual(rc_plain, 0, err3.getvalue() + out3.getvalue())
            self.assertTrue((project / "config.yaml").is_file())
            self.assertEqual(err3.getvalue(), "")


if __name__ == "__main__":
    unittest.main()
