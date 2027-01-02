import copy
import importlib.util
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import yaml

from helpers import ROOT, counts_table_for_samples, make_workbook

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
import step_registry  # noqa: E402
from analysis_plan import (  # noqa: E402
    build_analysis_plan,
    validate_analysis_plan,
)
from config_validation import (  # noqa: E402
    _fallback_schema_check,
    _validate_preset_config,
    format_validation_report,
    validate_schema,
    validate_workflow_config,
)

CONVERTER = ROOT / "bin" / "rtrans-params-to-yaml.py"
CHECK_CONFIG = ROOT / "bin" / "check_config.py"
CHECK_RESULTS = ROOT / "bin" / "check_results.py"
ANALYSIS_PLAN_SCRIPT = ROOT / "workflow" / "scripts" / "analysis_plan.py"


def base_cfg(organism="human", species="human", **extra):
    # Legacy-organism plans historically include prepare/de; provide the
    # optional legacy parameters_file so those defaults stay enabled.
    cfg = {
        "species": species,
        "organism": organism,
        "results_dir": "results",
        "parameters_file": "examples/RTrans.parameters.xlsx",
        "models": [{"name": "M1", "slug": "m1"}],
    }
    cfg.update(extra)
    return cfg


def valid_cfg(**extra):
    """Minimal schema/validation-valid manual config (no consistency block)."""
    cfg = {
        "species": "human",
        "organism": "human",
        "results_dir": "results",
        "samples": "config/samples.tsv",
        "counts": {"dir": "counts_data", "suffix": ".txt", "table": None},
        "models": [{"name": "M1c vs M1b", "slug": "m1c_vs_m1b"}],
    }
    cfg.update(extra)
    return cfg


def load_check_results():
    spec = importlib.util.spec_from_file_location("check_results_presets_mod", CHECK_RESULTS)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def run_converter(xlsx, out_dir, *extra):
    return subprocess.run(
        [sys.executable, str(CONVERTER), str(xlsx), "--out-dir", str(out_dir), *extra],
        cwd=ROOT,
        capture_output=True,
        text=True,
    )


def write_yaml(path, data):
    Path(path).write_text(
        yaml.safe_dump(data, sort_keys=False, allow_unicode=True),
        encoding="utf-8",
    )
    return Path(path)


class StepRegistryPresetTests(unittest.TestCase):
    def test_preset_specs_are_registry_derived_and_cover_all_flags(self):
        self.assertEqual(step_registry.PRESET_NAMES, ("minimal", "core", "full"))
        specs_by_id = {spec.id: spec for spec in step_registry.FLAG_SPECS}
        expanded = {
            name: step_registry.preset_flag_values(name) for name in step_registry.PRESET_NAMES
        }
        all_flags = set(step_registry.FLAG_DEFAULTS)
        for name, values in expanded.items():
            self.assertEqual(set(values), all_flags, name)
            for sid in ("wgcna", "survival", "time_course"):
                self.assertTrue(specs_by_id[sid].kind == "optin")
                self.assertFalse(values[specs_by_id[sid].flag], (name, sid))
        # minimal: only prepare/de/modern_de are enabled by the preset.
        minimal_on = {f for f, v in expanded["minimal"].items() if v}
        self.assertEqual(minimal_on, {"prepare", "de", "modern_de"})
        # core is a strict subset of full.
        core_on = {f for f, v in expanded["core"].items() if v}
        full_on = {f for f, v in expanded["full"].items() if v}
        self.assertTrue(minimal_on < core_on < full_on)
        for spec in step_registry.FLAG_SPECS:
            self.assertEqual(
                expanded["full"][spec.flag],
                spec.kind != "optin",
                spec.id,
            )
        self.assertTrue(expanded["core"]["qc"])
        self.assertTrue(expanded["core"]["annotation_coverage"])
        self.assertTrue(expanded["core"]["reports"])
        self.assertTrue(expanded["core"]["run_manifest"])
        self.assertFalse(expanded["core"]["de_excel"])
        self.assertFalse(expanded["core"]["cross_model"])
        self.assertFalse(expanded["core"]["gene_lookup"])
        self.assertFalse(expanded["core"]["dashboard"])
        self.assertFalse(expanded["core"]["publication"])
        self.assertTrue(expanded["full"]["de_excel"])
        self.assertTrue(expanded["full"]["cross_model"])
        self.assertTrue(expanded["full"]["gene_lookup"])
        self.assertTrue(expanded["full"]["dashboard"])
        self.assertTrue(expanded["full"]["publication"])
        self.assertTrue(expanded["full"]["enrichment.go_classic"])
        self.assertTrue(expanded["full"]["expression_profiles.kegg"])
        self.assertFalse(expanded["full"]["survival"])
        # Unknown preset names are rejected explicitly.
        with self.assertRaises(ValueError):
            step_registry.preset_flag_values("turbo")
        with self.assertRaises(ValueError):
            step_registry.config_preset({"preset": "turbo"})
        with self.assertRaises(ValueError):
            step_registry.config_preset({"preset": 123})
        self.assertIsNone(step_registry.config_preset({}))
        self.assertIsNone(step_registry.config_preset({"preset": None}))

    def test_resolve_step_flags_precedence_explicit_over_preset_over_default(self):
        preset_cfg = {"preset": "minimal"}
        resolved = step_registry.resolve_step_flags(preset_cfg)
        self.assertEqual(resolved["prepare"], ("prepare", True, "preset"))
        self.assertEqual(resolved["modern_de"], ("modern_de", True, "preset"))
        self.assertEqual(resolved["de_excel"], ("de_excel", False, "preset"))
        self.assertEqual(
            resolved["enrichment_go_classic"], ("enrichment.go_classic", False, "preset")
        )

        override_cfg = {
            "preset": "minimal",
            "steps": {
                "de_excel": True,
                "prepare": False,
                "enrichment": {"go_classic": True},
            },
        }
        resolved2 = step_registry.resolve_step_flags(override_cfg)
        self.assertEqual(resolved2["de_excel"], ("de_excel", True, "config"))
        self.assertEqual(resolved2["prepare"], ("prepare", False, "config"))
        self.assertEqual(
            resolved2["enrichment_go_classic"],
            ("enrichment.go_classic", True, "config"),
        )
        self.assertEqual(resolved2["qc"], ("qc", False, "preset"))

        explicit_false = {
            "preset": "full",
            "steps": {"qc": False, "enrichment": {"go_classic": False}},
        }
        self.assertFalse(step_registry.effective_flag_value(explicit_false, "qc"))
        self.assertFalse(
            step_registry.effective_flag_value(explicit_false, "enrichment.go_classic")
        )
        self.assertTrue(step_registry.effective_flag_value(explicit_false, "de_excel"))
        self.assertFalse(step_registry.effective_flag_value(preset_cfg, "de_excel"))
        self.assertTrue(
            step_registry.effective_flag_value(preset_cfg, "de_excel", default=True) is False
        )
        # No preset keeps historical defaults; unknown paths use fallback.
        self.assertTrue(step_registry.effective_flag_value({}, "qc"))
        self.assertFalse(step_registry.effective_flag_value({}, "wgcna"))
        self.assertFalse(step_registry.effective_flag_value({}, "unknown.flag", default=False))
        self.assertTrue(step_registry.effective_flag_value({}, "unknown.flag", default=True))


class PresetPlanTests(unittest.TestCase):
    def test_minimal_core_full_preset_expansion_in_plan(self):
        minimal = build_analysis_plan(base_cfg("human", "human", preset="minimal"), ROOT)
        validate_analysis_plan(minimal)
        self.assertEqual(minimal["preset"]["name"], "minimal")
        self.assertNotIn("migration", minimal)
        expected_minimal = {
            "prepare",
            "de",
            "annotation_resources",
            "modern_de_design",
            "modern_de_de",
            "modern_de_genesets",
            "modern_de_plots",
            "modern_de",
        }
        self.assertEqual(set(minimal["enabled_steps"]), expected_minimal)
        for sid in (
            "heatmaps",
            "indetails",
            "kegg_viz",
            "summaries",
            "de_comparison",
            "de_excel",
            "enrichplot_viz",
            "cross_model",
            "gene_families",
            "gene_lookup",
            "overview",
            "qc",
            "annotation_coverage",
            "reports",
            "dashboard",
            "run_manifest",
            "publication",
            "wgcna",
            "survival",
            "time_course",
        ):
            self.assertFalse(minimal["steps"][sid]["enabled"], sid)
        self.assertEqual(minimal["steps"]["modern_de"]["flag_source"], "preset")
        self.assertEqual(minimal["steps"]["de_excel"]["flag_source"], "preset")
        self.assertEqual(minimal["skip_reasons"]["de_excel"]["code"], "disabled_by_config")
        self.assertEqual(
            minimal["skip_reasons"]["de_excel"]["detail"],
            "de_excel=false (preset)",
        )
        self.assertEqual(
            minimal["expected_outputs"]["model_manifests"]["m1"],
            {
                "modern": "models/m1/modern/modern_de.manifest.json",
                "de": "models/m1/de/de.manifest.json",
            },
        )
        self.assertEqual(
            [x["path"] for x in minimal["expected_outputs"]["top_manifests"]],
            ["prepare.manifest.json"],
        )
        self.assertEqual(minimal["expected_outputs"]["reports"], [])

        # minimal works for non-legacy organisms too (legacy steps not applicable).
        arab_minimal = build_analysis_plan(
            base_cfg("arabidopsis", "arabidopsis", preset="minimal"), ROOT
        )
        self.assertFalse(arab_minimal["steps"]["prepare"]["enabled"])
        self.assertEqual(
            arab_minimal["skip_reasons"]["prepare"]["code"],
            "not_applicable_for_organism",
        )
        self.assertTrue(arab_minimal["steps"]["modern_de"]["enabled"])
        self.assertFalse(arab_minimal["steps"]["qc"]["enabled"])
        self.assertEqual(
            arab_minimal["expected_outputs"]["model_manifests"]["m1"],
            {"modern": "models/m1/modern/modern_de.manifest.json"},
        )

        core = build_analysis_plan(base_cfg("human", "human", preset="core"), ROOT)
        validate_analysis_plan(core)
        self.assertEqual(core["preset"]["name"], "core")
        for sid in (
            "prepare",
            "de",
            "heatmaps",
            "indetails",
            "kegg_viz",
            "summaries",
            "modern_de",
            "de_comparison",
            "enrichplot_viz",
            "reports",
            "annotation_coverage",
            "qc",
            "run_manifest",
        ):
            self.assertTrue(core["steps"][sid]["enabled"], sid)
            self.assertEqual(core["steps"][sid]["flag_source"], "preset", sid)
        for sid in (
            "de_excel",
            "cross_model",
            "gene_families",
            "gene_lookup",
            "overview",
            "dashboard",
            "publication",
            "wgcna",
            "survival",
            "time_course",
            "enrichment_go_classic",
            "profile_kegg",
        ):
            self.assertFalse(core["steps"][sid]["enabled"], sid)
        mp_core = core["expected_outputs"]["model_manifests"]["m1"]
        self.assertIn("modern", mp_core)
        self.assertIn("de_comparison", mp_core)
        self.assertIn("enrichplot", mp_core)
        self.assertIn("de", mp_core)
        self.assertIn("heatmaps", mp_core)
        self.assertNotIn("de_excel", mp_core)
        self.assertEqual(
            [x["path"] for x in core["expected_outputs"]["top_manifests"]],
            [
                "prepare.manifest.json",
                "summaries/summaries.manifest.json",
                "annotation_coverage/annotation_coverage.manifest.json",
                "qc/qc.manifest.json",
                "run_manifest.json",
            ],
        )

        full = build_analysis_plan(base_cfg("human", "human", preset="full"), ROOT)
        validate_analysis_plan(full)
        self.assertEqual(full["preset"]["name"], "full")
        for sid in (
            "prepare",
            "de",
            "heatmaps",
            "indetails",
            "kegg_viz",
            "summaries",
            "modern_de",
            "de_comparison",
            "de_excel",
            "enrichplot_viz",
            "cross_model",
            "gene_families",
            "gene_lookup",
            "overview",
            "reports",
            "dashboard",
            "annotation_coverage",
            "qc",
            "run_manifest",
            "publication",
            "enrichment_go_classic",
            "enrichment_kegg_trends",
            "profile_kegg",
            "profile_topgo_enriched",
        ):
            self.assertTrue(full["steps"][sid]["enabled"], sid)
            self.assertTrue(full["steps"][sid]["flag_value"], sid)
            self.assertEqual(full["steps"][sid]["flag_source"], "preset", sid)
        # Opt-in steps are never enabled by a preset alone.
        for sid in ("wgcna", "survival", "time_course", "advanced_clustering"):
            self.assertFalse(full["steps"][sid]["enabled"], sid)
        mp_full = full["expected_outputs"]["model_manifests"]["m1"]
        self.assertIn("de_excel", mp_full)
        self.assertIn("enrichment_go_classic", mp_full)
        self.assertIn("profile_kegg", mp_full)
        top_full = [x["path"] for x in full["expected_outputs"]["top_manifests"]]
        for path in (
            "prepare.manifest.json",
            "summaries/summaries.manifest.json",
            "annotation_coverage/annotation_coverage.manifest.json",
            "qc/qc.manifest.json",
            "de_excel/de_excel.manifest.json",
            "cross_model/cross_model.manifest.json",
            "gene_families/gene_families.manifest.json",
            "gene_lookup/gene_lookup.manifest.json",
            "dashboard/dashboard.manifest.json",
            "overview/overview.manifest.json",
            "run_manifest.json",
            "publication/publication.manifest.json",
        ):
            self.assertIn(path, top_full)
        self.assertEqual(
            [x["path"] for x in full["expected_outputs"]["reports"]],
            ["models/m1/report/model_report.html", "reports/summary_report.html"],
        )
        # Legacy flags in full remain not applicable for legacy=false organisms.
        arab_full = build_analysis_plan(base_cfg("arabidopsis", "arabidopsis", preset="full"), ROOT)
        self.assertEqual(
            arab_full["skip_reasons"]["enrichment_go_classic"]["code"],
            "not_applicable_for_organism",
        )
        self.assertEqual(
            arab_full["skip_reasons"]["prepare"]["code"],
            "not_applicable_for_organism",
        )
        self.assertTrue(arab_full["steps"]["de_excel"]["enabled"])

    def test_explicit_per_step_flags_override_preset_in_plan_and_check_results(self):
        # explicit true overrides a preset false
        cfg = base_cfg(
            "human",
            "human",
            preset="minimal",
            steps={
                "qc": True,
                "de_excel": True,
                "enrichment": {"go_classic": True},
            },
        )
        plan = build_analysis_plan(cfg, ROOT)
        for sid in ("qc", "de_excel", "enrichment_go_classic"):
            self.assertTrue(plan["steps"][sid]["enabled"], sid)
            self.assertTrue(plan["steps"][sid]["flag_value"], sid)
            self.assertEqual(plan["steps"][sid]["flag_source"], "config", sid)
        # non-overridden flags still follow the preset
        self.assertFalse(plan["steps"]["cross_model"]["enabled"])
        self.assertEqual(plan["steps"]["cross_model"]["flag_source"], "preset")
        self.assertFalse(plan["steps"]["reports"]["enabled"])
        mp = plan["expected_outputs"]["model_manifests"]["m1"]
        self.assertIn("modern", mp)
        self.assertIn("de_excel", mp)
        self.assertIn("enrichment_go_classic", mp)
        self.assertIn("de", mp)
        top = [x["path"] for x in plan["expected_outputs"]["top_manifests"]]
        self.assertIn("qc/qc.manifest.json", top)
        self.assertIn("de_excel/de_excel.manifest.json", top)
        self.assertNotIn("cross_model/cross_model.manifest.json", top)
        self.assertNotIn("run_manifest.json", top)

        # explicit false overrides a preset true
        cfg_off = base_cfg(
            "human",
            "human",
            preset="full",
            steps={
                "qc": False,
                "de_excel": False,
                "enrichment": {"go_classic": False},
            },
        )
        plan_off = build_analysis_plan(cfg_off, ROOT)
        for sid in ("qc", "de_excel", "enrichment_go_classic"):
            self.assertFalse(plan_off["steps"][sid]["enabled"], sid)
            self.assertFalse(plan_off["steps"][sid]["flag_value"], sid)
            self.assertEqual(plan_off["steps"][sid]["flag_source"], "config", sid)
            self.assertEqual(plan_off["skip_reasons"][sid]["code"], "disabled_by_config", sid)
        self.assertTrue(plan_off["steps"]["cross_model"]["enabled"])
        self.assertEqual(plan_off["steps"]["cross_model"]["flag_source"], "preset")
        mp_off = plan_off["expected_outputs"]["model_manifests"]["m1"]
        self.assertNotIn("de_excel", mp_off)
        self.assertNotIn("enrichment_go_classic", mp_off)
        top_off = [x["path"] for x in plan_off["expected_outputs"]["top_manifests"]]
        self.assertNotIn("qc/qc.manifest.json", top_off)
        self.assertNotIn("de_excel/de_excel.manifest.json", top_off)
        self.assertIn("publication/publication.manifest.json", top_off)

        # check_results derives exactly the same expectations from the plan.
        mod = load_check_results()
        for cfg_item, plan_item in ((cfg, plan), (cfg_off, plan_off)):
            self.assertEqual(
                mod.expected_from_config(cfg_item, root=ROOT),
                mod.expected_from_plan(plan_item),
            )
            self.assertEqual(
                mod.expected_from_plan(plan_item)[0]["m1"],
                plan_item["expected_outputs"]["model_manifests"]["m1"],
            )

    def test_disabled_combinations_and_prerequisites_with_presets(self):
        # minimal + explicit modern_de=false: no modern outputs, legacy base only.
        cfg_no_modern = base_cfg("human", "human", preset="minimal", steps={"modern_de": False})
        plan = build_analysis_plan(cfg_no_modern, ROOT)
        self.assertFalse(plan["steps"]["modern_de"]["enabled"])
        for sid in (
            "modern_de_design",
            "modern_de_de",
            "modern_de_genesets",
            "modern_de_plots",
            "de_comparison",
            "de_excel",
            "enrichplot_viz",
            "cross_model",
            "gene_lookup",
        ):
            self.assertFalse(plan["steps"][sid]["enabled"], sid)
        self.assertEqual(plan["skip_reasons"]["modern_de"]["code"], "disabled_by_config")
        self.assertEqual(plan["skip_reasons"]["de_excel"]["code"], "disabled_by_config")
        self.assertNotIn("modern", plan["expected_outputs"]["model_manifests"]["m1"])
        self.assertEqual(set(plan["enabled_steps"]), {"prepare", "de"})

        # full + modern_de=false: modern dependants become missing_prerequisite.
        cfg_full_no_modern = base_cfg("human", "human", preset="full", steps={"modern_de": False})
        plan2 = build_analysis_plan(cfg_full_no_modern, ROOT)
        for sid in (
            "de_comparison",
            "de_excel",
            "enrichplot_viz",
            "cross_model",
            "gene_lookup",
        ):
            self.assertFalse(plan2["steps"][sid]["enabled"], sid)
            self.assertEqual(
                plan2["skip_reasons"][sid]["code"],
                "missing_prerequisite",
                sid,
            )
        mp2 = plan2["expected_outputs"]["model_manifests"]["m1"]
        self.assertNotIn("modern", mp2)
        self.assertNotIn("de_excel", mp2)
        self.assertNotIn("de_comparison", mp2)
        self.assertNotIn("enrichplot", mp2)
        # legacy core + enrichment still works and exposes manifests.
        self.assertIn("de", mp2)
        self.assertIn("enrichment_go_classic", mp2)
        # dashboard remains independent of modern_de.
        self.assertTrue(plan2["steps"]["dashboard"]["enabled"])

        # core + de=false: preset-enabled legacy dependants become
        # missing_prerequisite while modern stack still works.
        cfg_no_legacy_de = base_cfg("human", "human", preset="core", steps={"de": False})
        plan3 = build_analysis_plan(cfg_no_legacy_de, ROOT)
        for sid in ("heatmaps", "indetails", "kegg_viz", "summaries"):
            self.assertFalse(plan3["steps"][sid]["enabled"], sid)
            self.assertEqual(
                plan3["skip_reasons"][sid]["code"],
                "missing_prerequisite",
                sid,
            )
        # core disables legacy enrichment/profile flags via preset.
        for sid in ("enrichment_go_classic", "profile_kegg"):
            self.assertFalse(plan3["steps"][sid]["enabled"], sid)
            self.assertEqual(plan3["skip_reasons"][sid]["code"], "disabled_by_config", sid)
        self.assertTrue(plan3["steps"]["modern_de"]["enabled"])
        self.assertTrue(plan3["steps"]["de_comparison"]["enabled"])
        self.assertTrue(plan3["steps"]["enrichplot_viz"]["enabled"])
        self.assertNotIn("de", plan3["expected_outputs"]["model_manifests"]["m1"])
        self.assertNotIn("heatmaps", plan3["expected_outputs"]["model_manifests"]["m1"])

        # full + de=false: preset-enabled legacy enrichment/profile flags also
        # become missing_prerequisite.
        cfg_full_no_de = base_cfg("human", "human", preset="full", steps={"de": False})
        plan3b = build_analysis_plan(cfg_full_no_de, ROOT)
        for sid in (
            "heatmaps",
            "indetails",
            "kegg_viz",
            "summaries",
            "enrichment_go_classic",
            "profile_kegg",
        ):
            self.assertFalse(plan3b["steps"][sid]["enabled"], sid)
            self.assertEqual(
                plan3b["skip_reasons"][sid]["code"],
                "missing_prerequisite",
                sid,
            )
        self.assertTrue(plan3b["steps"]["modern_de"]["enabled"])

        # Opt-in steps require explicit flags/blocks even under full.
        cfg_optin = base_cfg(
            "human",
            "human",
            preset="minimal",
            steps={"wgcna": True},
            wgcna_groups="config/wgcna_groups.tsv",
        )
        plan4 = build_analysis_plan(cfg_optin, ROOT)
        self.assertTrue(plan4["steps"]["wgcna"]["enabled"])
        self.assertEqual(plan4["steps"]["wgcna"]["flag_source"], "config")

    def test_old_config_without_preset_keeps_defaults_and_reports_migration(self):
        old_cfg = base_cfg()
        plan = build_analysis_plan(old_cfg, ROOT)
        validate_analysis_plan(plan)
        self.assertNotIn("preset", plan)
        # Historical defaults keep old configs working unchanged.
        for sid in (
            "prepare",
            "de",
            "heatmaps",
            "indetails",
            "kegg_viz",
            "summaries",
            "modern_de",
            "de_comparison",
            "de_excel",
            "enrichplot_viz",
            "cross_model",
            "gene_families",
            "gene_lookup",
            "reports",
            "dashboard",
            "overview",
            "annotation_coverage",
            "qc",
            "run_manifest",
            "publication",
        ):
            self.assertTrue(plan["steps"][sid]["enabled"], sid)
            self.assertEqual(plan["steps"][sid]["flag_source"], "default", sid)
        self.assertFalse(plan["steps"]["wgcna"]["enabled"])
        migration = plan["migration"]
        self.assertTrue(migration["migration_needed"])
        self.assertIsNone(migration["preset"])
        self.assertFalse(migration["config_has_steps_block"])
        self.assertEqual(
            set(migration["default_enabled_step_ids"]),
            {
                "prepare",
                "de",
                "heatmaps",
                "indetails",
                "kegg_viz",
                "summaries",
                "modern_de",
                "de_comparison",
                "de_excel",
                "enrichplot_viz",
                "cross_model",
                "gene_families",
                "gene_lookup",
                "reports",
                "dashboard",
                "overview",
                "annotation_coverage",
                "qc",
                "run_manifest",
                "publication",
            },
        )
        self.assertIn("preset: minimal|core|full", migration["message"])
        self.assertIn("steps.qc", migration["message"])
        flags = {e["step"]: e["flag"] for e in migration["default_enabled_steps"]}
        self.assertEqual(flags["qc"], "qc")
        self.assertNotIn("wgcna", flags)

        # Explicitly configured flags are not part of the migration list.
        partial_cfg = base_cfg(steps={"qc": False, "modern_de": True})
        partial_plan = build_analysis_plan(partial_cfg, ROOT)
        partial_mig = partial_plan["migration"]
        self.assertTrue(partial_mig["config_has_steps_block"])
        self.assertNotIn("qc", partial_mig["default_enabled_step_ids"])
        self.assertNotIn("modern_de", partial_mig["default_enabled_step_ids"])
        self.assertIn("de_excel", partial_mig["default_enabled_step_ids"])
        self.assertFalse(partial_plan["steps"]["qc"]["enabled"])
        self.assertEqual(partial_plan["steps"]["qc"]["flag_source"], "config")

        # Explicitly configuring every default-enabled step removes migration.
        full_explicit = base_cfg(
            steps={
                "prepare": True,
                "de": True,
                "heatmaps": True,
                "indetails": True,
                "kegg_viz": True,
                "summaries": True,
                "modern_de": True,
                "de_comparison": True,
                "de_excel": True,
                "enrichplot_viz": True,
                "cross_model": True,
                "gene_families": True,
                "gene_lookup": True,
                "reports": True,
                "dashboard": True,
                "overview": True,
                "annotation_coverage": True,
                "qc": True,
                "run_manifest": True,
                "publication": True,
                "wgcna": False,
            }
        )
        explicit_plan = build_analysis_plan(full_explicit, ROOT)
        self.assertNotIn("migration", explicit_plan)

        # Repo config (all relevant flags explicit) has no migration/preset.
        repo_cfg = yaml.safe_load((ROOT / "config" / "config.yaml").read_text(encoding="utf-8"))
        repo_plan = build_analysis_plan(repo_cfg, ROOT)
        self.assertNotIn("preset", repo_plan)
        self.assertNotIn("migration", repo_plan)


class PresetValidationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.schema = yaml.safe_load(
            (ROOT / "workflow" / "schemas" / "config.schema.yaml").read_text(encoding="utf-8")
        )

    def test_schema_accepts_presets_and_rejects_invalid_values(self):
        self.assertIn("preset", self.schema["properties"])
        preset_schema = self.schema["properties"]["preset"]
        self.assertEqual(set(preset_schema["enum"]), {"minimal", "core", "full", None})
        for preset in ("minimal", "core", "full", None):
            cfg = valid_cfg(preset=preset)
            validate_schema(cfg, ROOT)
            self.assertEqual(_fallback_schema_check(cfg, self.schema), [])
        for bad in ("turbo", 5, ["minimal"]):
            cfg = valid_cfg(preset=bad)
            with self.assertRaises(ValueError) as ctx:
                validate_schema(cfg, ROOT)
            self.assertIn("preset", str(ctx.exception))
            errors = _fallback_schema_check(cfg, self.schema)
            self.assertTrue(any("preset" in e for e in errors), errors)
        self.assertEqual(_validate_preset_config({"preset": "core"}), ([], "core"))
        self.assertEqual(_validate_preset_config({}), ([], None))
        errors, name = _validate_preset_config({"preset": "turbo"})
        self.assertIsNone(name)
        self.assertTrue(any("preset" in e for e in errors))
        errors2, name2 = _validate_preset_config({"preset": 5})
        self.assertIsNone(name2)
        self.assertTrue(any("preset" in e for e in errors2))

    def test_validation_report_preset_check_and_migration_report(self):
        preset_cfg = valid_cfg(preset="core")
        report = validate_workflow_config(preset_cfg, ROOT)
        self.assertEqual(report["preset"], "core")
        self.assertFalse(report["migration"]["migration_needed"])
        self.assertEqual(report["warnings"], [])
        checks = {c["name"]: c for c in report["checks"]}
        self.assertEqual(checks["preset_config"]["status"], "passed")
        self.assertIn("preset='core'", checks["preset_config"]["detail"])
        self.assertIn("explicit steps.*", checks["preset_config"]["detail"])
        rendered = format_validation_report(report)
        self.assertIn("preset: core", rendered)
        self.assertIn("preset_config: passed", rendered)
        self.assertNotIn("migration:", rendered)

        # Preset + explicit per-step flags validates and keeps flags explicit.
        cfg = valid_cfg(preset="minimal", steps={"de_excel": True, "qc": False})
        report2 = validate_workflow_config(cfg, ROOT)
        self.assertEqual(report2["preset"], "minimal")
        self.assertFalse(report2["migration"]["migration_needed"])
        # malformed explicit flag is still rejected on top of a preset
        bad = copy.deepcopy(cfg)
        bad["steps"]["qc"] = "yes"
        with self.assertRaises(ValueError) as ctx:
            validate_workflow_config(bad, ROOT)
        self.assertIn("steps.qc", str(ctx.exception))

        # Old config without preset: migration block in report + rendered output.
        old_cfg = valid_cfg()
        old_cfg.pop("preset", None)
        report_old = validate_workflow_config(old_cfg, ROOT)
        self.assertIsNone(report_old["preset"])
        self.assertEqual(report_old["warnings"], [])
        migration = report_old["migration"]
        self.assertTrue(migration["migration_needed"])
        self.assertIn("qc", migration["default_enabled_step_ids"])
        self.assertIn("preset: minimal|core|full", migration["message"])
        self.assertIn("steps.qc", migration["message"])
        flags = {e["step"]: e["flag"] for e in migration["default_enabled_steps"]}
        self.assertEqual(flags["qc"], "qc")
        old_rendered = format_validation_report(report_old)
        self.assertIn("migration:", old_rendered)
        self.assertIn("default_enabled_steps", old_rendered)
        self.assertIn("no preset selected", old_rendered)

        # Repo config has all flags explicit: no migration report.
        repo_cfg = yaml.safe_load((ROOT / "config" / "config.yaml").read_text(encoding="utf-8"))
        repo_report = validate_workflow_config(repo_cfg, ROOT)
        self.assertEqual(repo_report["warnings"], [])
        self.assertFalse(repo_report["migration"]["migration_needed"])

        # Unknown preset rejected by validation with explicit message.
        with self.assertRaises(ValueError) as ctx:
            validate_workflow_config(valid_cfg(preset="turbo"), ROOT)
        self.assertIn("preset", str(ctx.exception))

    def test_check_config_and_analysis_plan_cli_report_migration(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            old_cfg = valid_cfg()
            cfg_path = write_yaml(tmp / "config.yaml", old_cfg)
            r = subprocess.run(
                [sys.executable, str(CHECK_CONFIG), str(cfg_path)],
                cwd=ROOT,
                capture_output=True,
                text=True,
            )
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            self.assertIn("OK:", r.stdout)
            self.assertIn("default_enabled_steps", r.stdout)
            self.assertIn("no preset selected", r.stdout)
            self.assertIn("preset_config: passed", r.stdout)

            r_json = subprocess.run(
                [sys.executable, str(CHECK_CONFIG), str(cfg_path), "--json"],
                cwd=ROOT,
                capture_output=True,
                text=True,
            )
            self.assertEqual(r_json.returncode, 0, r_json.stdout + r_json.stderr)
            payload = json.loads(r_json.stdout)
            self.assertIsNone(payload["preset"])
            self.assertTrue(payload["migration"]["migration_needed"])
            self.assertIn("qc", payload["migration"]["default_enabled_step_ids"])

            out_plan = tmp / "plan.json"
            rp = subprocess.run(
                [
                    sys.executable,
                    str(ANALYSIS_PLAN_SCRIPT),
                    "--root",
                    str(ROOT),
                    "--config",
                    str(cfg_path),
                    "--out",
                    str(out_plan),
                ],
                cwd=ROOT,
                capture_output=True,
                text=True,
            )
            self.assertEqual(rp.returncode, 0, rp.stdout + rp.stderr)
            self.assertIn("warning:", rp.stderr)
            self.assertIn("no preset selected", rp.stderr)
            plan = json.loads(out_plan.read_text(encoding="utf-8"))
            self.assertTrue(plan["migration"]["migration_needed"])
            validate_analysis_plan(plan)

            # Preset config CLI shows preset selection and no migration warning.
            preset_path = write_yaml(tmp / "preset.yaml", valid_cfg(preset="core"))
            rp2 = subprocess.run(
                [sys.executable, str(CHECK_CONFIG), str(preset_path)],
                cwd=ROOT,
                capture_output=True,
                text=True,
            )
            self.assertEqual(rp2.returncode, 0, rp2.stdout + rp2.stderr)
            self.assertIn("preset: core", rp2.stdout)
            self.assertNotIn("default_enabled_steps", rp2.stdout)

    def test_common_smk_step_enabled_uses_preset_precedence(self):
        text = (ROOT / "workflow" / "rules" / "common.smk").read_text(encoding="utf-8")
        self.assertIn("effective_flag_value", text)
        start = text.index("def step_enabled(")
        end = text.index("def manifest_path(")
        for cfg, path, expected in (
            ({"preset": "minimal"}, "prepare", True),
            ({"preset": "minimal"}, "de_excel", False),
            ({"preset": "minimal"}, "qc", False),
            ({"preset": "full"}, "de_excel", True),
            ({"preset": "full", "steps": {"qc": False}}, "qc", False),
            ({"preset": "minimal", "steps": {"qc": True}}, "qc", True),
            ({}, "qc", True),
            ({}, "wgcna", False),
        ):
            ns = {
                "config": cfg,
                "effective_flag_value": step_registry.effective_flag_value,
            }
            exec(compile(text[start:end], "common.smk", "exec"), ns)  # noqa: S102
            self.assertEqual(ns["step_enabled"](path), expected, (cfg, path))


class PresetConverterTests(unittest.TestCase):
    def _workbook(self, tmp):
        return make_workbook(
            tmp / "params.xlsx",
            ["Sample names", "Condition"],
            [
                ["s1", "control"],
                ["s2", "treatment"],
                ["s3", "control"],
                ["s4", "treatment"],
            ],
            basic_pairs=[("Species", "human"), ("Models to Test", "Condition")],
        )

    def test_converter_preset_output_expands_and_validates_consistently(self):
        mod = load_check_results()
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            xlsx = self._workbook(tmp)
            for preset in ("minimal", "core", "full"):
                with self.subTest(preset=preset):
                    out = tmp / f"config_{preset}"
                    res = run_converter(xlsx, out, "--preset", preset)
                    self.assertEqual(res.returncode, 0, res.stdout + res.stderr)
                    self.assertIn(f"Applied step preset: {preset}", res.stdout)
                    cfg_path = out / "config.yaml"
                    cfg = yaml.safe_load(cfg_path.read_text(encoding="utf-8"))
                    self.assertEqual(cfg["preset"], preset)
                    self.assertEqual(cfg["steps"], {})
                    validate_schema(cfg, ROOT)
                    cfg_val = copy.deepcopy(cfg)
                    table = counts_table_for_samples(out / "samples.tsv")
                    if table is not None:
                        cfg_val["counts"]["table"] = str(table).replace("\\", "/")
                    report = validate_workflow_config(cfg_val, ROOT)
                    self.assertEqual(report["preset"], preset)
                    self.assertFalse(report["migration"]["migration_needed"])
                    plan = json.loads((out / "analysis_plan.json").read_text(encoding="utf-8"))
                    validate_analysis_plan(plan)
                    self.assertEqual(plan["preset"]["name"], preset)
                    self.assertNotIn("migration", plan)
                    self.assertEqual(plan["steps"]["modern_de"]["flag_source"], "preset")
                    self.assertTrue(plan["steps"]["modern_de"]["enabled"])
                    self.assertEqual(plan["steps"]["qc"]["enabled"], preset in ("core", "full"))
                    self.assertEqual(plan["steps"]["de_excel"]["enabled"], preset == "full")
                    self.assertEqual(plan["steps"]["publication"]["enabled"], preset == "full")
                    expected = step_registry.preset_flag_values(preset)
                    self.assertEqual(
                        plan["steps"]["de_excel"]["flag_value"],
                        expected["de_excel"],
                    )
                    # check_results uses the same plan-derived expectations.
                    self.assertEqual(
                        mod.expected_from_config(cfg, root=ROOT),
                        mod.expected_from_plan(plan),
                    )
                    self.assertEqual(
                        mod.expected_from_config(cfg, root=ROOT)[0]["condition"],
                        plan["expected_outputs"]["model_manifests"]["condition"],
                    )

            # Default converter output remains explicit/preset-less.
            out_default = tmp / "config_default"
            res0 = run_converter(xlsx, out_default)
            self.assertEqual(res0.returncode, 0, res0.stdout + res0.stderr)
            cfg0 = yaml.safe_load((out_default / "config.yaml").read_text(encoding="utf-8"))
            self.assertNotIn("preset", cfg0)
            self.assertTrue(cfg0["steps"]["qc"])
            self.assertTrue(cfg0["steps"]["modern_de"])

            # Invalid preset is rejected explicitly by argparse.
            res_bad = run_converter(xlsx, tmp / "config_bad", "--preset", "turbo")
            self.assertNotEqual(res_bad.returncode, 0)
            self.assertIn("invalid choice", res_bad.stderr)

    def test_converter_preset_keeps_explicit_workbook_flags_authoritative(self):
        import openpyxl

        mod = load_check_results()
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            xlsx = self._workbook(tmp)
            wb = openpyxl.load_workbook(xlsx)
            ws = wb.create_sheet("Advanced parameters")
            ws.append(["Perform DE analysis", "True"])
            ws.append(["Create heatmaps", "False"])
            ws.append(["Perform classic GO enrichment", "False"])
            wb.save(xlsx)
            out = tmp / "config_full"
            res = run_converter(xlsx, out, "--preset", "full")
            self.assertEqual(res.returncode, 0, res.stdout + res.stderr)
            cfg = yaml.safe_load((out / "config.yaml").read_text(encoding="utf-8"))
            self.assertEqual(cfg["preset"], "full")
            self.assertEqual(
                cfg["steps"],
                {"de": True, "heatmaps": False, "enrichment": {"go_classic": False}},
            )
            cfg_val = copy.deepcopy(cfg)
            table = counts_table_for_samples(out / "samples.tsv")
            if table is not None:
                cfg_val["counts"]["table"] = str(table).replace("\\", "/")
            validate_workflow_config(cfg_val, ROOT)
            plan = json.loads((out / "analysis_plan.json").read_text(encoding="utf-8"))
            validate_analysis_plan(plan)
            self.assertEqual(plan["steps"]["de"]["flag_source"], "config")
            self.assertEqual(plan["steps"]["heatmaps"]["flag_source"], "config")
            self.assertFalse(plan["steps"]["heatmaps"]["enabled"])
            self.assertEqual(plan["steps"]["enrichment_go_classic"]["flag_source"], "config")
            self.assertFalse(plan["steps"]["enrichment_go_classic"]["enabled"])
            # Other full preset steps remain enabled from the preset.
            self.assertTrue(plan["steps"]["de_excel"]["enabled"])
            self.assertEqual(plan["steps"]["de_excel"]["flag_source"], "preset")
            self.assertTrue(plan["steps"]["cross_model"]["enabled"])
            mp = plan["expected_outputs"]["model_manifests"]["condition"]
            self.assertIn("modern", mp)
            self.assertIn("de_excel", mp)
            self.assertNotIn("heatmaps", mp)
            self.assertNotIn("enrichment_go_classic", mp)
            self.assertEqual(
                mod.expected_from_config(cfg, root=ROOT),
                mod.expected_from_plan(plan),
            )


if __name__ == "__main__":
    unittest.main()
