import os
import unittest

from helpers import ROOT


class RunManifestWiringTests(unittest.TestCase):
    def test_snakefile_includes_rule_and_target_and_all(self):
        text = (ROOT / "Snakefile").read_text(encoding="utf-8")
        self.assertIn('workflow", "rules", "run_manifest.smk"', text)
        self.assertIn("rule run_manifest_all:", text)
        self.assertIn("run_manifest_targets()", text)
        self.assertIn("all_targets()", text)
        rule = (ROOT / "workflow" / "rules" / "run_manifest.smk").read_text(encoding="utf-8")
        self.assertIn("rule run_manifest:", rule)
        self.assertIn("unpack(run_manifest_inputs)", rule)
        self.assertIn('os.path.join(RESULTS, "run_manifest.json")', rule)
        self.assertIn("validation_report", rule)
        self.assertIn('os.path.join(SCRIPTS_DIR, "rule_run_manifest.py")', rule)
        self.assertNotIn("    run:\n", rule)
        wrapper = (ROOT / "workflow" / "scripts" / "rule_run_manifest.py").read_text(
            encoding="utf-8"
        )
        self.assertIn("write_run_manifest", wrapper)
        self.assertIn('status="completed"', wrapper)

    def test_common_helpers_expose_run_manifest_targets_and_inputs(self):
        common = (ROOT / "workflow" / "rules" / "common.smk").read_text(encoding="utf-8")
        for needle in (
            "def pipeline_output_targets():",
            "def run_manifest_targets():",
            "def all_targets():",
            "def run_manifest_inputs(wildcards=None):",
            'os.path.join(RESULTS, "run_manifest.json")',
            '"run_manifest.py"',
            '"config_validation.py"',
            'inputs["env_lock"]',
        ):
            self.assertIn(needle, common)
        # Execute the run_manifest helper block with stubs to verify its logic.
        start = common.index("def run_manifest_targets():")
        end = common.index("def modern_de_inputs(wildcards):")
        text = common[start:end]
        ns = {
            "os": os, "ROOT": str(ROOT), "RESULTS": "results",
            "ANALYSIS_PLAN_TARGET": os.path.join("results", "analysis_plan.json"),
            "CONFIG_SOURCES": [str(ROOT / "config" / "config.yaml")],
            "ANALYSIS_PLAN": {
                "profile_source": {"path": "workflow/organisms.yaml"},
            },
            "config": {},
            "plan_step_state": lambda sid: {"enabled": True},
            "step_enabled": lambda path, default=True: default,
            "pipeline_output_targets": lambda: [os.path.join("results", "qc", "qc.manifest.json")],
            "legacy_prepare_targets": lambda: [os.path.join("results", "prepare.manifest.json")],
            "plan_model_manifests": lambda slug: {},
            "MODELS": [], "script_list": lambda *names: [os.path.join("workflow", "scripts", n) for n in names],
        }
        exec(text, ns)  # noqa: S102
        self.assertEqual(ns["run_manifest_targets"](),
                         [os.path.join("results", "run_manifest.json")])
        self.assertEqual(ns["all_targets"](), [
            os.path.join("results", "analysis_plan.json"),
            os.path.join("results", "qc", "qc.manifest.json"),
            os.path.join("results", "run_manifest.json"),
        ])
        ns["plan_step_state"] = lambda sid: {"enabled": False}
        self.assertEqual(ns["run_manifest_targets"](), [])
        ns["plan_step_state"] = lambda sid: {"enabled": True}
        inputs = ns["run_manifest_inputs"]()
        self.assertIn("plan", inputs)
        self.assertIn("scripts", inputs)
        self.assertIn("env_lock", inputs)
        self.assertTrue(any(k.startswith("output_") for k in inputs))

    def test_config_schema_and_converter_include_run_manifest(self):
        schema = (ROOT / "workflow" / "schemas" / "config.schema.yaml").read_text(encoding="utf-8")
        self.assertIn("run_manifest:", schema)
        self.assertIn("collect_r_packages:", schema)
        self.assertIn("rscript_timeout_seconds:", schema)
        self.assertIn("env_file:", schema)
        converter = (ROOT / "bin" / "rtrans-params-to-yaml.py").read_text(encoding="utf-8")
        # Step flags are registry-driven (issue #30/#48), not duplicated literals.
        self.assertIn("TOP_LEVEL_FLAG_SPECS", converter)
        self.assertIn("STEP_DEFAULTS", converter)
        registry = (
            ROOT / "workflow" / "scripts" / "step_registry.py"
        ).read_text(encoding="utf-8")
        self.assertIn(
            'StepFlagSpec("run_manifest", "run_manifest", True, "global")',
            registry,
        )
        cfg_text = (ROOT / "config" / "config.yaml").read_text(encoding="utf-8")
        self.assertIn("run_manifest: true", cfg_text)


if __name__ == "__main__":
    unittest.main()
