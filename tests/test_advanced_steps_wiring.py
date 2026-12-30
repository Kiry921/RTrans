import copy
import importlib.util
import json
import tempfile
import unittest
from pathlib import Path

import yaml

from helpers import ROOT

import sys

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
from analysis_plan import build_analysis_plan  # noqa: E402
from config_validation import validate_workflow_config  # noqa: E402
from run_manifest import collect_warnings_and_fallbacks  # noqa: E402


def base_cfg(**extra):
    cfg = {
        "species": "human",
        "organism": "human",
        "results_dir": "results",
        "models": [{"name": "M1", "slug": "m1"}],
    }
    cfg.update(extra)
    return cfg


ADV = (
    "de_uncertainty",
    "enrichment_modules",
    "pathway_activity_de",
    "plant_annotation",
    "regulator_activity",
    "contrast_meta",
    "robustness",
    "isoform_dtu",
    "external_validation",
    "reporting_checklist",
)


class AdvancedStepsWiringTests(unittest.TestCase):
    def test_plan_opt_in_all_steps(self):
        plan = build_analysis_plan(base_cfg(), ROOT)
        for sid in ADV:
            self.assertFalse(plan["steps"][sid]["enabled"], sid)
            self.assertEqual(plan["skip_reasons"][sid]["code"], "disabled_by_config", sid)
        cfg = base_cfg(
            steps={sid: True for sid in ADV},
            contrast_meta={"contrast_groups": {"g1": ["m1"]}},
            isoform_dtu={"transcript_counts": None},
        )
        plan = build_analysis_plan(cfg, ROOT)
        for sid in ADV:
            self.assertTrue(plan["steps"][sid]["enabled"], sid)
            self.assertIn(sid, plan["enabled_steps"], sid)
            self.assertIn(sid, plan["dependencies"]["run_manifest"], sid)
            self.assertTrue(plan["steps"][sid]["results_outputs"], sid)
            self.assertIn(
                {"label": f"({sid})", "step": sid, "path": f"{sid}/{sid}.manifest.json"},
                plan["expected_outputs"]["top_manifests"],
            )
        self.assertIn("plant_annotation", plan["dependencies"]["regulator_activity"])
        self.assertIn("gene_families", plan["dependencies"]["external_validation"])
        # missing modern_de prerequisite
        cfg_nomod = base_cfg(steps={"modern_de": False, **{sid: True for sid in ADV}})
        p = build_analysis_plan(cfg_nomod, ROOT)
        for sid in ADV:
            self.assertFalse(p["steps"][sid]["enabled"], sid)
            self.assertEqual(p["skip_reasons"][sid]["code"], "missing_prerequisite", sid)

    def test_schema_config_validation_and_docs_wiring(self):
        schema = (ROOT / "workflow" / "schemas" / "config.schema.yaml").read_text(encoding="utf-8")
        for sid in ADV:
            self.assertIn(f"{sid}: {{type: boolean}}", schema)
        cfg = yaml.safe_load((ROOT / "config" / "config.yaml").read_text(encoding="utf-8"))
        validate_workflow_config(copy.deepcopy(cfg), ROOT)
        cfg_ok = copy.deepcopy(cfg)
        cfg_ok["steps"].update({sid: True for sid in ADV})
        cfg_ok["de_uncertainty"] = {"padj_thresholds": [0.01, 0.05], "lfc_thresholds": [0, 1]}
        cfg_ok["enrichment_modules"] = {"jaccard_threshold": 0.3, "max_terms": 100}
        cfg_ok["plant_annotation"] = {
            "tf_mapping": None,
            "cazy_mapping": None,
            "mapman_mapping": None,
        }
        cfg_ok["regulator_activity"] = {
            "min_targets": 5,
            "top_targets": 50,
            "min_correlation": 0.5,
            "plantregmap_file": None,
            "plantregmap_profile": "arabidopsis",
            "plantregmap_evidence": ["FunTFBS", "literature"],
            "max_targets_per_tf": 500,
        }
        cfg_ok["contrast_meta"] = {"contrast_groups": {"org": ["m1c_vs_m1b"]}}
        cfg_ok["robustness"] = {
            "models": "all",
            "surrogate_pcs": 2,
            "edger_ql_loo": True,
            "edger_ql_max_loo_samples": 12,
            "voom_sample_weights": False,
            "correlated_subject_sensitivity": True,
            "paired_correlated_min_subjects": 3,
        }
        cfg_ok["isoform_dtu"] = {"transcript_counts": None, "models": ["m1c_vs_m1b"]}
        cfg_ok["external_validation"] = {"reference_species": ["medicago", "arabidopsis"]}
        cfg_ok["reporting_checklist"] = {}
        validate_workflow_config(copy.deepcopy(cfg_ok), ROOT)
        bad = copy.deepcopy(cfg)
        bad["de_uncertainty"] = {"unknown": 1}
        with self.assertRaises(ValueError):
            validate_workflow_config(bad, ROOT)
        bad = copy.deepcopy(cfg)
        bad["steps"]["de_uncertainty"] = "yes"
        with self.assertRaises(ValueError) as ctx:
            validate_workflow_config(bad, ROOT)
        self.assertIn("steps.de_uncertainty", str(ctx.exception))
        bad = copy.deepcopy(cfg)
        bad["robustness"] = {"edger_ql_loo": "yes"}
        with self.assertRaises(ValueError):
            validate_workflow_config(bad, ROOT)
        bad = copy.deepcopy(cfg)
        bad["robustness"] = {"edger_ql_max_loo_samples": 2}
        with self.assertRaises(ValueError):
            validate_workflow_config(bad, ROOT)
        snake = (ROOT / "Snakefile").read_text(encoding="utf-8")
        self.assertIn('workflow", "rules", "advanced_steps.smk"', snake)
        self.assertIn("rule advanced_all:", snake)
        for sid in ADV:
            self.assertIn(f"rule {sid}_all:", snake)
        common = (ROOT / "workflow" / "rules" / "common.smk").read_text(encoding="utf-8")
        for needle in (
            "def advanced_step_targets(",
            "def advanced_all_targets(",
            "def advanced_step_inputs(",
            "+ advanced_all_targets()",
        ):
            self.assertIn(needle, common)
        rules = (ROOT / "workflow" / "rules" / "advanced_steps.smk").read_text(encoding="utf-8")
        for sid in ADV:
            self.assertIn(f"rule {sid}:", rules)
            self.assertIn(f"{sid}.manifest.json", rules)
        for fn in (
            "advanced_steps.py",
            "step_pathway_activity_de.R",
            "step_robustness.R",
            "step_isoform_dtu.R",
        ):
            self.assertTrue((ROOT / "workflow" / "scripts" / fn).is_file(), fn)
        check = (ROOT / "bin" / "check_results.py").read_text(encoding="utf-8")
        self.assertIn('"de_uncertainty", "enrichment_modules", "pathway_activity_de"', check)

    def test_advanced_status_schema_and_exploratory_labels_wiring(self):
        sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
        import advanced_steps as adv

        self.assertEqual(
            adv.MANIFEST_STATUSES,
            ("ok", "partial", "empty", "unavailable", "error", "skipped"),
        )
        adv_py = (ROOT / "workflow" / "scripts" / "advanced_steps.py").read_text(encoding="utf-8")
        for needle in (
            "MANIFEST_STATUSES",
            "_derive_status",
            "heuristic_score",
            "heuristic_aucell_proxy",
            "method_class",
            "evidence_level",
            "prior_provenance",
            "caveats",
            "EXPLORATORY_METHOD_CLASS",
        ):
            self.assertIn(needle, adv_py)
        for fn in ("step_pathway_activity_de.R", "step_robustness.R", "step_isoform_dtu.R"):
            text = (ROOT / "workflow" / "scripts" / fn).read_text(encoding="utf-8")
            for status in ("partial", "empty", "unavailable", "skipped", "error"):
                self.assertIn(f'"{status}"', text, f"{fn}: {status}")
        iso = (ROOT / "workflow" / "scripts" / "step_isoform_dtu.R").read_text(encoding="utf-8")
        for needle in (
            "read_declared_samples",
            "ignored_non_sample_columns",
            "na_counts_excluded",
            "na_policy",
            "exclude_rows",
            "EXPLORATORY_METHOD_CLASS",
            "method_class",
            "evidence_level",
            "summarizeOverlaps",
            "ignore.strand = TRUE",
            "inter.feature = FALSE",
            "singleEnd = FALSE",
        ):
            self.assertIn(needle, iso)
        docs = (ROOT / "docs" / "advanced_steps.md").read_text(encoding="utf-8")
        for needle in (
            "`ok`",
            "`partial`",
            "`empty`",
            "`unavailable`",
            "`error`",
            "`skipped`",
            "evidence_level",
            "method_class",
            "na_policy",
            "DRIMSeq/DEXSeq/stageR",
            "не валидированные ULM/AUCell",
            "declared sample",
        ):
            self.assertIn(needle, docs)
        self.assertTrue((ROOT / "tests" / "test_advanced_steps.R").is_file())

    def test_check_results_expected_and_run_manifest_warning_ingestion(self):
        spec = importlib.util.spec_from_file_location(
            "check_results_adv_mod", ROOT / "bin" / "check_results.py"
        )
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        cfg = base_cfg(steps={"modern_de": True, "de_uncertainty": True, "isoform_dtu": True})
        _, tops, _ = mod.expected_from_config(cfg, root=ROOT)
        self.assertIn(("(de_uncertainty)", "de_uncertainty/de_uncertainty.manifest.json"), tops)
        self.assertIn(("(isoform_dtu)", "isoform_dtu/isoform_dtu.manifest.json"), tops)
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            res = root / "results"
            d = res / "isoform_dtu"
            d.mkdir(parents=True)
            (d / "isoform_dtu.manifest.json").write_text(
                json.dumps(
                    {
                        "step": "isoform_dtu",
                        "status": "unavailable",
                        "status_detail": "no transcript counts",
                        "warnings": [
                            {"code": "transcript_counts_unavailable", "message": "no counts"}
                        ],
                    }
                ),
                encoding="utf-8",
            )
            out = collect_warnings_and_fallbacks(
                root,
                {},
                {"expected_outputs": {"model_manifests": {}}, "skip_reasons": {}},
                None,
                res,
            )
            codes = {w["code"] for w in out["warnings"]}
            self.assertIn("isoform_dtu_transcript_counts_unavailable", codes)
            self.assertIn("isoform_dtu_unavailable", codes)


if __name__ == "__main__":
    unittest.main()
