"""Tests for the minimal input contract and safe default project layout (issue #93)."""

import copy
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import yaml

from helpers import ROOT

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
from analysis_plan import (  # noqa: E402
    build_analysis_plan,
    validate_analysis_plan,
)
from config_validation import (  # noqa: E402
    _fallback_schema_check,
    format_validation_report,
    validate_schema,
    validate_workflow_config,
)
from minimal_contract import (  # noqa: E402
    MINIMAL_EXAMPLE_CONFIG,
    MINIMAL_EXAMPLE_PATH,
    MINIMAL_REQUIRED_KEYS,
    OPTIONAL_SECTION_GROUPS,
    OPTIONAL_TOP_LEVEL_SECTIONS,
    minimal_contract_dict,
)
from step_registry import FLAG_SPECS  # noqa: E402

RTRANS_PY = ROOT / "bin" / "rtrans.py"
EXAMPLE_DIR = ROOT / "examples" / "minimal_project"
EXAMPLE_CONFIG = EXAMPLE_DIR / "config.yaml"


def _run_cli(args):
    return subprocess.run(
        [sys.executable, str(RTRANS_PY), *map(str, args)],
        cwd=ROOT,
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
    )


def _write_minimal_files(tmp: Path):
    samples = tmp / "samples.tsv"
    samples.write_text(
        "Sample names\tCondition\n"
        "SYN-M01\tcontrol\nSYN-M02\tcontrol\n"
        "SYN-M03\ttreatment\nSYN-M04\ttreatment\n",
        encoding="utf-8",
    )
    table = tmp / "counts.tsv"
    table.write_text(
        "gene_id\tSYN-M01\tSYN-M02\tSYN-M03\tSYN-M04\n"
        "SYN_G1\t10\t12\t50\t48\n"
        "SYN_G2\t20\t22\t21\t19\n"
        "SYN_G3\t5\t6\t7\t8\n",
        encoding="utf-8",
    )
    counts_dir = tmp / "counts"
    counts_dir.mkdir()
    for sample, values in (
        ("SYN-M01", (10, 20, 5)),
        ("SYN-M02", (12, 22, 6)),
        ("SYN-M03", (50, 21, 7)),
        ("SYN-M04", (48, 19, 8)),
    ):
        lines = ["gene_id\tcount"] + [
            f"{gene}\t{value}"
            for gene, value in zip(("SYN_G1", "SYN_G2", "SYN_G3"), values)
        ]
        (counts_dir / f"{sample}.tsv").write_text("\n".join(lines) + "\n", encoding="utf-8")
    return {
        "samples": samples.as_posix(),
        "table": table.as_posix(),
        "counts_dir": counts_dir.as_posix(),
        "results_dir": (tmp / "results").as_posix(),
    }


def _minimal_cfg(paths, *, counts_mode="table", **extra):
    counts = (
        {"table": paths["table"]}
        if counts_mode == "table"
        else {"dir": paths["counts_dir"], "suffix": ".tsv"}
    )
    cfg = {
        "species": "human",
        "results_dir": paths["results_dir"],
        "samples": paths["samples"],
        "counts": counts,
        "models": [
            {
                "name": "Condition",
                "slug": "condition",
                "formula": "~ Condition",
                "contrast": {
                    "factor": "Condition",
                    "numerator": "treatment",
                    "denominator": "control",
                },
                "reference_levels": {"Condition": "control"},
            }
        ],
    }
    cfg.update(extra)
    return cfg


class MinimalContractSchemaTests(unittest.TestCase):
    def test_contract_constants_match_schema_required_and_optional_sections(self):
        schema = yaml.safe_load(
            (ROOT / "workflow" / "schemas" / "config.schema.yaml").read_text(encoding="utf-8")
        )
        required = tuple(schema["required"])
        self.assertEqual(required, MINIMAL_REQUIRED_KEYS)
        optional = set(schema["properties"]) - set(required)
        self.assertEqual(set(OPTIONAL_TOP_LEVEL_SECTIONS), optional)
        grouped = [name for names in OPTIONAL_SECTION_GROUPS.values() for name in names]
        self.assertEqual(len(grouped), len(set(grouped)))
        self.assertEqual(set(grouped), optional)
        self.assertIn("parameters_file", optional)
        self.assertIn("reports", optional)
        self.assertIn("survival", optional)
        self.assertIn("wgcna", optional)
        contract = minimal_contract_dict()
        self.assertEqual(contract["required_keys"], list(MINIMAL_REQUIRED_KEYS))
        self.assertEqual(contract["example"], MINIMAL_EXAMPLE_PATH)

    def test_schema_descriptions_document_minimal_contract_and_optional_legacy(self):
        schema = yaml.safe_load(
            (ROOT / "workflow" / "schemas" / "config.schema.yaml").read_text(encoding="utf-8")
        )
        top_desc = str(schema.get("description", "")).lower()
        self.assertIn("minimal required input contract", top_desc)
        self.assertIn("parameters_file", top_desc)
        self.assertIn("opt-in", top_desc)
        counts = schema["properties"]["counts"]
        self.assertIn("anyOf", counts)
        self.assertNotIn("required", counts)
        self.assertIn("table", counts["properties"])
        self.assertIn("dir", counts["properties"])
        self.assertIn("suffix", counts["properties"])
        self.assertEqual(schema["properties"]["parameters_file"]["type"], ["string", "null"])
        self.assertIn("optional", schema["properties"]["parameters_file"]["description"].lower())


class MinimalExampleProjectTests(unittest.TestCase):
    def test_example_files_exist_and_are_synthetic(self):
        for rel in ("config.yaml", "samples.tsv", "counts.tsv", "README.md"):
            self.assertTrue((EXAMPLE_DIR / rel).is_file(), rel)
        cfg = yaml.safe_load(EXAMPLE_CONFIG.read_text(encoding="utf-8"))
        self.assertEqual(cfg["samples"], "examples/minimal_project/samples.tsv")
        self.assertEqual(cfg["counts"]["table"], "examples/minimal_project/counts.tsv")
        self.assertEqual(cfg["species"], "human")
        self.assertTrue((ROOT / cfg["samples"]).is_file())
        self.assertTrue((ROOT / cfg["counts"]["table"]).is_file())
        # Minimal example has no legacy workbook or opt-in/optional config blocks.
        for forbidden in (
            "parameters_file",
            "annotations",
            "analyses_groups",
            "wgcna_groups",
            "steps",
            "consistency",
            "survival",
            "time_course",
            "wgcna",
            "reports",
            "modern_de",
        ):
            self.assertNotIn(forbidden, cfg)
        samples_text = (EXAMPLE_DIR / "samples.tsv").read_text(encoding="utf-8")
        counts_text = (EXAMPLE_DIR / "counts.tsv").read_text(encoding="utf-8")
        self.assertIn("Sample names", samples_text)
        self.assertTrue(all(line.startswith("SYN") for line in samples_text.splitlines()[1:]))
        self.assertIn("gene_id", counts_text)
        self.assertTrue(all(line.startswith("SYN_") for line in counts_text.splitlines()[1:]))

    def test_example_validates_through_library_and_cli(self):
        cfg = yaml.safe_load(EXAMPLE_CONFIG.read_text(encoding="utf-8"))
        report = validate_workflow_config(copy.deepcopy(cfg), ROOT)
        self.assertTrue(report["valid"])
        self.assertEqual(report["warnings"], [])
        self.assertEqual(report["minimal_contract"]["required_keys"], list(MINIMAL_REQUIRED_KEYS))
        rendered = format_validation_report(report)
        self.assertIn("minimal contract:", rendered)
        self.assertIn("parameters_file=None", rendered)

        proc = _run_cli(["validate", str(EXAMPLE_CONFIG), "--json"])
        self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
        payload = json.loads(proc.stdout)
        self.assertTrue(payload["valid"])
        self.assertEqual(
            payload["minimal_contract"]["required_keys"], list(MINIMAL_REQUIRED_KEYS)
        )
        self.assertIn("parameters_file", payload["minimal_contract"]["optional_sections"])
        # Offline validation must not create a results directory in the repo.
        self.assertFalse((ROOT / "results" / "minimal_project" / "analysis_plan.json").exists())

    def test_example_plan_is_clear_deterministic_and_offline(self):
        cfg = yaml.safe_load(EXAMPLE_CONFIG.read_text(encoding="utf-8"))
        plan_a = build_analysis_plan(copy.deepcopy(cfg), ROOT)
        plan_b = build_analysis_plan(copy.deepcopy(cfg), ROOT)
        validate_analysis_plan(plan_a)
        self.assertEqual(
            json.dumps(plan_a, sort_keys=True), json.dumps(plan_b, sort_keys=True)
        )
        self.assertEqual(
            plan_a["enabled_steps"],
            [
                "annotation_resources",
                "modern_de_design",
                "modern_de_de",
                "modern_de_genesets",
                "modern_de_plots",
                "modern_de",
            ],
        )
        self.assertIsNone(plan_a["inputs"]["parameters_file"])
        self.assertNotIn("prepare", plan_a["dependencies"]["modern_de_design"])
        self.assertNotIn("prepare", plan_a["enabled_steps"])
        self.assertEqual(plan_a["skip_reasons"]["prepare"]["code"], "missing_legacy_parameters")
        self.assertEqual(plan_a["expected_outputs"]["top_manifests"], [])
        self.assertEqual(
            plan_a["expected_outputs"]["model_manifests"]["condition"],
            {"modern": "models/condition/modern/modern_de.manifest.json"},
        )
        optin_ids = {spec.id for spec in FLAG_SPECS if spec.kind == "optin"}
        for sid in optin_ids:
            self.assertFalse(plan_a["steps"][sid]["enabled"], sid)
            self.assertIn(
                plan_a["skip_reasons"][sid]["code"],
                {"disabled_by_config", "not_configured", "missing_prerequisite"},
                sid,
            )

        proc1 = _run_cli(
            ["plan", "--config", str(EXAMPLE_CONFIG), "--stdout"]
        )
        proc2 = _run_cli(
            ["plan", "--config", str(EXAMPLE_CONFIG), "--stdout"]
        )
        self.assertEqual(proc1.returncode, 0, proc1.stderr + proc1.stdout)
        self.assertEqual(proc2.returncode, 0, proc2.stderr + proc2.stdout)
        self.assertEqual(proc1.stdout, proc2.stdout)
        cli_plan = json.loads(proc1.stdout)
        validate_analysis_plan(cli_plan)
        self.assertEqual(cli_plan["enabled_steps"], plan_a["enabled_steps"])
        self.assertEqual(cli_plan["skip_reasons"], plan_a["skip_reasons"])
        self.assertFalse((ROOT / "results" / "minimal_project" / "analysis_plan.json").exists())


class MinimalContractValidationTests(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.tmp = Path(self._tmp.name)
        self.paths = _write_minimal_files(self.tmp)

    def tearDown(self):
        self._tmp.cleanup()

    def test_minimal_table_only_config_validates_and_plans(self):
        cfg = _minimal_cfg(self.paths, counts_mode="table")
        report = validate_workflow_config(copy.deepcopy(cfg), ROOT)
        self.assertTrue(report["valid"])
        plan = build_analysis_plan(copy.deepcopy(cfg), ROOT)
        validate_analysis_plan(plan)
        self.assertEqual(plan["inputs"]["counts"]["table"], self.paths["table"])
        self.assertTrue(plan["steps"]["modern_de"]["enabled"])
        self.assertEqual(plan["steps"]["prepare"]["skip_reason"]["code"],
                         "missing_legacy_parameters")

    def test_minimal_directory_counts_config_validates_and_plans(self):
        cfg = _minimal_cfg(self.paths, counts_mode="directory")
        report = validate_workflow_config(copy.deepcopy(cfg), ROOT)
        self.assertTrue(report["valid"])
        self.assertEqual(report["effective_design"]["counts"]["dir"], self.paths["counts_dir"])
        plan = build_analysis_plan(copy.deepcopy(cfg), ROOT)
        validate_analysis_plan(plan)
        self.assertEqual(plan["inputs"]["counts"]["dir"], self.paths["counts_dir"])
        self.assertEqual(plan["inputs"]["counts"]["suffix"], ".tsv")

    def test_counts_requires_table_or_directory_shape(self):
        cfg = _minimal_cfg(self.paths)
        cfg["counts"] = {}
        with self.assertRaises(ValueError) as ctx:
            validate_workflow_config(copy.deepcopy(cfg), ROOT)
        msg = str(ctx.exception)
        self.assertIn("counts", msg)
        with self.assertRaises(ValueError):
            validate_schema(copy.deepcopy(cfg), ROOT)
        # Fallback schema checker enforces the same alternative contract.
        schema = yaml.safe_load(
            (ROOT / "workflow" / "schemas" / "config.schema.yaml").read_text(encoding="utf-8")
        )
        errors = _fallback_schema_check(cfg, schema)
        self.assertTrue(any("counts.dir" in e for e in errors), errors)
        self.assertTrue(any("counts.suffix" in e for e in errors), errors)
        # Table-only form passes both real and fallback schema validation.
        table_cfg = _minimal_cfg(self.paths)
        validate_schema(copy.deepcopy(table_cfg), ROOT)
        self.assertEqual(_fallback_schema_check(table_cfg, schema), [])

    def test_missing_required_fields_list_contract_and_examples(self):
        base = _minimal_cfg(self.paths)
        for key in MINIMAL_REQUIRED_KEYS:
            with self.subTest(missing=key):
                cfg = copy.deepcopy(base)
                del cfg[key]
                with self.assertRaises(ValueError) as ctx:
                    validate_workflow_config(copy.deepcopy(cfg), ROOT)
                msg = str(ctx.exception)
                self.assertIn(key, msg)
                self.assertIn("Minimal required contract", msg)
                for required in MINIMAL_REQUIRED_KEYS:
                    self.assertIn(f"`{required}`", msg)
                self.assertIn("Optional sections", msg)
                self.assertIn("parameters_file", msg)
                self.assertIn("survival", msg)
                self.assertIn(MINIMAL_EXAMPLE_CONFIG, msg)
                self.assertTrue(hasattr(ctx.exception, "report"))
                self.assertFalse(ctx.exception.report["valid"])
                self.assertEqual(
                    ctx.exception.report["minimal_contract"]["required_keys"],
                    list(MINIMAL_REQUIRED_KEYS),
                )

    def test_unknown_key_error_mentions_contract_and_machine_readable_json(self):
        cfg = _minimal_cfg(self.paths)
        cfg["typo_option"] = True
        with self.assertRaises(ValueError) as ctx:
            validate_workflow_config(copy.deepcopy(cfg), ROOT)
        msg = str(ctx.exception)
        self.assertIn("typo_option", msg)
        self.assertIn("Unknown top-level key", msg)
        self.assertIn("Minimal required contract", msg)
        self.assertIn("parameters_file", msg)
        self.assertIn("opt-in", msg)

        cfg_path = self.tmp / "unknown_key.yaml"
        cfg_path.write_text(yaml.safe_dump(cfg, sort_keys=False), encoding="utf-8")
        proc = _run_cli(["validate", str(cfg_path), "--json"])
        self.assertEqual(proc.returncode, 1)
        payload = json.loads(proc.stdout)
        self.assertFalse(payload["valid"])
        self.assertIn("typo_option", payload["error"])
        self.assertIn("Minimal required contract", payload["error"])
        self.assertIn("Optional sections", payload["error"])
        self.assertEqual(
            payload["minimal_contract"]["required_keys"], list(MINIMAL_REQUIRED_KEYS)
        )
        self.assertEqual(payload["checks"][0]["name"], "schema")
        self.assertEqual(payload["checks"][0]["status"], "failed")
        self.assertIn("Configuration schema validation failed", proc.stderr)

    def test_unknown_model_key_and_fallback_messages_keep_semantics(self):
        cfg = _minimal_cfg(self.paths)
        cfg["models"][0]["bogus_field"] = 1
        with self.assertRaises(ValueError) as ctx:
            validate_workflow_config(copy.deepcopy(cfg), ROOT)
        msg = str(ctx.exception)
        self.assertIn("bogus_field", msg)
        self.assertIn("Minimal required contract", msg)

        cfg_nested = _minimal_cfg(self.paths)
        cfg_nested["steps"] = {"not_a_step": True}
        with self.assertRaises(ValueError) as nested_ctx:
            validate_workflow_config(copy.deepcopy(cfg_nested), ROOT)
        nested_msg = str(nested_ctx.exception)
        self.assertIn("not_a_step", nested_msg)
        self.assertIn("Minimal required contract", nested_msg)
        self.assertIn("Optional sections", nested_msg)

        schema = yaml.safe_load(
            (ROOT / "workflow" / "schemas" / "config.schema.yaml").read_text(encoding="utf-8")
        )
        errors = _fallback_schema_check({"typo_option": True}, schema)
        self.assertTrue(any("unknown top-level configuration key: 'typo_option'" in e for e in errors))
        self.assertTrue(any("missing required key: 'species'" in e for e in errors))

    def test_defaults_leave_optin_disabled_and_no_hidden_legacy_requirement(self):
        # No steps block, no preset, no parameters_file, no annotation config.
        cfg = _minimal_cfg(self.paths)
        report = validate_workflow_config(copy.deepcopy(cfg), ROOT)
        self.assertTrue(report["valid"])
        self.assertEqual(report["warnings"], [])
        plan = build_analysis_plan(copy.deepcopy(cfg), ROOT)
        validate_analysis_plan(plan)
        optin_ids = {spec.id for spec in FLAG_SPECS if spec.kind == "optin"}
        for sid in optin_ids:
            self.assertFalse(plan["steps"][sid]["enabled"], sid)
            self.assertIn(
                plan["skip_reasons"][sid]["code"],
                {"disabled_by_config", "not_configured", "missing_prerequisite"},
                sid,
            )
        # Hidden legacy requirements are explicit skips, not implicit failures.
        for sid in ("prepare", "de", "heatmaps", "indetails", "kegg_viz", "summaries"):
            self.assertFalse(plan["steps"][sid]["enabled"], sid)
            self.assertEqual(
                plan["skip_reasons"][sid]["code"], "missing_legacy_parameters", sid
            )
        self.assertIsNone(plan["inputs"]["parameters_file"])
        self.assertNotIn("prepare", plan["dependencies"]["modern_de_design"])
        self.assertNotIn("prepare", plan["dependencies"]["modern_de"])
        self.assertTrue(plan["steps"]["modern_de"]["enabled"])
        self.assertNotIn("parameters_file", plan["inputs"]["modern_de"])

    def test_existing_full_and_legacy_configs_remain_valid(self):
        repo_cfg = yaml.safe_load(
            (ROOT / "config" / "config.yaml").read_text(encoding="utf-8")
        )
        report = validate_workflow_config(copy.deepcopy(repo_cfg), ROOT)
        self.assertTrue(report["valid"])
        self.assertIsNotNone(report["effective_design"]["parameters_file"])
        repo_plan = build_analysis_plan(copy.deepcopy(repo_cfg), ROOT)
        validate_analysis_plan(repo_plan)
        self.assertTrue(repo_plan["steps"]["prepare"]["enabled"])
        self.assertIn("prepare", repo_plan["dependencies"]["modern_de_design"])

        # A legacy minimal preset with an explicit workbook keeps prepare/de.
        legacy_cfg = _minimal_cfg(
            self.paths,
            preset="minimal",
            parameters_file=(ROOT / "examples" / "RTrans.parameters.xlsx").as_posix(),
        )
        legacy_report = validate_workflow_config(copy.deepcopy(legacy_cfg), ROOT)
        self.assertTrue(legacy_report["valid"])
        legacy_plan = build_analysis_plan(copy.deepcopy(legacy_cfg), ROOT)
        validate_analysis_plan(legacy_plan)
        self.assertTrue(legacy_plan["steps"]["prepare"]["enabled"])
        self.assertTrue(legacy_plan["steps"]["de"]["enabled"])
        self.assertIn("prepare", legacy_plan["dependencies"]["modern_de_design"])
        self.assertNotIn("missing_legacy_parameters", {
            reason["code"] for reason in legacy_plan["skip_reasons"].values()
        })


if __name__ == "__main__":
    unittest.main()
