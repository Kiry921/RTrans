import copy
import json
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import yaml

from helpers import (
    REPO_PLAN_FIXTURE,
    ROOT,
    make_workbook,
    write_minimal_run_manifest,
)

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
from analysis_plan import (  # noqa: E402
    PLAN_SCHEMA_VERSION,
    build_analysis_plan,
    export_analysis_plan,
    normalized_sha256,
    plan_report_summary,
    resolve_modern_gene_sets,
    resolve_organism_profile,
    validate_analysis_plan,
    write_analysis_plan,
)
from report_params import (  # noqa: E402
    load_report_params,
    validate_model_params,
    validate_summary_params,
    write_model_report_params,
    write_summary_report_params,
)

CONVERTER = ROOT / "bin" / "rtrans-params-to-yaml.py"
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


def plan_for(cfg, root=ROOT):
    return build_analysis_plan(cfg, root)


def write_manifest(base_dir: Path, step: str, model: str, files: dict):
    base_dir.mkdir(parents=True, exist_ok=True)
    listed, sizes = [], {}
    for rel, content in files.items():
        p = base_dir / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(content, encoding="utf-8")
        listed.append(rel)
        sizes[rel] = p.stat().st_size
    manifest = {
        "step": step,
        "model": model,
        "files": listed,
        "file_sizes": sizes,
        "status": "ok",
    }
    (base_dir / f"{step}.manifest.json").write_text(json.dumps(manifest), encoding="utf-8")


class AnalysisPlanProfileAndStepsTests(unittest.TestCase):
    def test_schema_and_required_sections(self):
        plan = plan_for(base_cfg())
        self.assertEqual(plan["schema_version"], PLAN_SCHEMA_VERSION)
        validate_analysis_plan(plan)
        for key in (
            "organism", "profile_source", "models", "steps", "enabled_steps",
            "dependencies", "inputs", "expected_outputs", "resources",
            "skip_reasons",
        ):
            self.assertIn(key, plan)
        self.assertEqual(plan["organism"]["profile_key"], "human")
        self.assertEqual(plan["organism"]["code"], "hsa")
        self.assertTrue(plan["organism"]["legacy"])
        self.assertEqual(plan["models"][0]["slug"], "m1")
        self.assertIn("resources", plan)
        self.assertTrue(plan["resources"]["organism_profiles"]["sha256"])
        self.assertEqual(len(plan["resources"]["organism_profiles"]["sha256"]), 64)
        self.assertIn("annotation", plan["resources"])
        self.assertIn("wikipathways", plan["resources"])
        self.assertIn("consistency", plan["resources"])

    def test_human_defaults_and_overrides(self):
        plan = plan_for(base_cfg("human", "human"))
        # Defaults for legacy animal profile: legacy steps and modern stack on,
        # WGCNA off by default, optional enrichment/profile DB flags off.
        for sid in ("prepare", "de", "heatmaps", "indetails", "kegg_viz",
                    "summaries", "modern_de", "de_comparison", "enrichplot_viz", "reports"):
            self.assertTrue(plan["steps"][sid]["enabled"], sid)
        self.assertFalse(plan["steps"]["wgcna"]["enabled"])
        self.assertEqual(plan["skip_reasons"]["wgcna"]["code"], "disabled_by_config")
        self.assertFalse(plan["steps"]["enrichment_go_classic"]["enabled"])
        self.assertEqual(
            plan["skip_reasons"]["enrichment_go_classic"]["code"],
            "disabled_by_config",
        )
        # run_manifest is enabled for any organism and depends on enabled steps
        self.assertTrue(plan["steps"]["run_manifest"]["enabled"])
        self.assertEqual(plan["steps"]["run_manifest"]["kind"], "provenance")
        self.assertIn("modern_de", plan["dependencies"]["run_manifest"])
        self.assertIn("run_manifest", plan["enabled_steps"])
        cfg_rm_off = base_cfg("human", "human", steps={"run_manifest": False})
        plan_rm_off = plan_for(cfg_rm_off)
        self.assertFalse(plan_rm_off["steps"]["run_manifest"]["enabled"])
        self.assertEqual(
            plan_rm_off["skip_reasons"]["run_manifest"]["code"], "disabled_by_config"
        )
        self.assertIsNone(plan_rm_off["expected_outputs"]["run_manifest"])
        self.assertNotIn("run_manifest.json",
                         [x["path"] for x in plan_rm_off["expected_outputs"]["top_manifests"]])

        mp = plan["expected_outputs"]["model_manifests"]["m1"]
        self.assertIn("modern", mp)
        self.assertIn("de_comparison", mp)
        self.assertIn("enrichplot", mp)
        self.assertIn("de", mp)
        self.assertIn("heatmaps", mp)
        self.assertIn("de_comparison", plan["dependencies"]["reports"])
        self.assertEqual(plan["dependencies"]["de_comparison"], ["modern_de"])
        self.assertTrue(plan["steps"]["annotation_coverage"]["enabled"])
        self.assertTrue(plan["steps"]["qc"]["enabled"])
        self.assertEqual(
            [x["path"] for x in plan["expected_outputs"]["top_manifests"]],
            [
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
            ],
        )
        self.assertTrue(plan["steps"]["run_manifest"]["enabled"])
        self.assertEqual(plan["expected_outputs"]["run_manifest"],
                         {"path": "run_manifest.json", "runs_dir": "runs"})
        self.assertEqual(
            [x["path"] for x in plan["expected_outputs"]["reports"]],
            ["models/m1/report/model_report.html", "reports/summary_report.html"],
        )
        self.assertIn("prepare", plan["dependencies"]["de"])
        self.assertIn("de", plan["dependencies"]["enrichplot_viz"])
        self.assertIn("modern_de", plan["dependencies"]["enrichplot_viz"])

        # Explicit flags override defaults.
        cfg = base_cfg("human", "human", steps={
            "prepare": False, "de": True, "heatmaps": False,
            "indetails": False, "kegg_viz": False, "summaries": False,
            "enrichment": {"go_classic": True},
            "expression_profiles": {"kegg": True},
            "modern_de": True, "enrichplot_viz": False, "reports": True,
            "wgcna": False, "annotation_coverage": False, "qc": False,
            "run_manifest": False, "cross_model": False, "gene_families": False,
            "gene_lookup": False, "overview": False, "publication": False,
            "dashboard": False, "de_excel": False,
        })
        plan2 = plan_for(cfg)
        self.assertFalse(plan2["steps"]["prepare"]["enabled"])
        self.assertTrue(plan2["steps"]["de"]["enabled"])
        self.assertFalse(plan2["steps"]["heatmaps"]["enabled"])
        self.assertEqual(plan2["steps"]["heatmaps"]["flag_source"], "config")
        self.assertTrue(plan2["steps"]["enrichment_go_classic"]["enabled"])
        self.assertTrue(plan2["steps"]["profile_kegg"]["enabled"])
        self.assertFalse(plan2["steps"]["enrichplot_viz"]["enabled"])
        self.assertEqual(
            plan2["skip_reasons"]["enrichplot_viz"]["code"], "disabled_by_config"
        )
        mp2 = plan2["expected_outputs"]["model_manifests"]["m1"]
        self.assertNotIn("heatmaps", mp2)
        self.assertIn("enrichment_go_classic", mp2)
        self.assertIn("profile_kegg", mp2)
        self.assertNotIn("enrichplot", mp2)
        self.assertFalse(plan2["steps"]["annotation_coverage"]["enabled"])
        self.assertFalse(plan2["steps"]["qc"]["enabled"])
        self.assertEqual(
            plan2["skip_reasons"]["annotation_coverage"]["code"], "disabled_by_config"
        )
        self.assertEqual(
            plan2["skip_reasons"]["qc"]["code"], "disabled_by_config"
        )
        self.assertFalse(plan2["steps"]["cross_model"]["enabled"])
        self.assertEqual(
            plan2["skip_reasons"]["cross_model"]["code"], "disabled_by_config"
        )
        self.assertEqual(plan2["expected_outputs"]["top_manifests"], [])

        # Disabling de marks de-dependent legacy steps as missing prerequisite.
        cfg3 = copy.deepcopy(cfg)
        cfg3["steps"]["de"] = False
        cfg3["steps"]["summaries"] = True
        cfg3["steps"]["enrichment"] = {"go_classic": True}
        plan3 = plan_for(cfg3)
        self.assertNotIn("de", plan3["expected_outputs"]["model_manifests"]["m1"])
        self.assertEqual(
            plan3["skip_reasons"]["enrichment_go_classic"]["code"],
            "missing_prerequisite",
        )
        self.assertEqual(
            plan3["skip_reasons"]["summaries"]["code"],
            "missing_prerequisite",
        )
        self.assertNotIn("enrichment_go_classic",
                         plan3["expected_outputs"]["model_manifests"]["m1"])
        self.assertEqual(plan3["expected_outputs"]["top_manifests"], [])

        # Enrichplot requires modern_de.
        cfg4 = base_cfg("human", "human", steps={
            "modern_de": False, "enrichplot_viz": True, "reports": False,
        })
        plan4 = plan_for(cfg4)
        self.assertFalse(plan4["steps"]["modern_de"]["enabled"])
        self.assertFalse(plan4["steps"]["enrichplot_viz"]["enabled"])
        self.assertEqual(
            plan4["skip_reasons"]["enrichplot_viz"]["code"], "missing_prerequisite"
        )
        self.assertNotIn("modern", plan4["expected_outputs"]["model_manifests"]["m1"])
        self.assertNotIn("enrichplot", plan4["expected_outputs"]["model_manifests"]["m1"])

    def test_cross_model_plan_and_prerequisites(self):
        plan = plan_for(base_cfg())
        st = plan["steps"]["cross_model"]
        self.assertTrue(st["enabled"])
        self.assertEqual(st["kind"], "modern")
        self.assertEqual(st["scope"], "global")
        self.assertEqual(plan["dependencies"]["cross_model"], ["modern_de"])
        self.assertIn("results/models/m1/modern/modern_de.manifest.json", st["inputs"])
        self.assertIn("cross_model/cross_model.manifest.json", st["results_outputs"])
        self.assertIn("cross_model/cross_model.html", st["results_outputs"])
        self.assertIn("cross_model", plan["enabled_steps"])
        self.assertIn(
            {"label": "(cross_model)", "step": "cross_model",
             "path": "cross_model/cross_model.manifest.json"},
            plan["expected_outputs"]["top_manifests"],
        )
        self.assertEqual(plan["inputs"]["cross_model"], {})

        # Explicit thresholds are carried in the plan inputs.
        cfg_thr = base_cfg(cross_model={"padj_threshold": 0.1, "lfc_threshold": 0.5})
        self.assertEqual(
            plan_for(cfg_thr)["inputs"]["cross_model"],
            {"padj_threshold": 0.1, "lfc_threshold": 0.5},
        )

        # Disabled explicitly.
        p_off = plan_for(base_cfg(steps={"cross_model": False}))
        self.assertFalse(p_off["steps"]["cross_model"]["enabled"])
        self.assertEqual(
            p_off["skip_reasons"]["cross_model"]["code"], "disabled_by_config"
        )
        self.assertEqual(p_off["steps"]["cross_model"]["results_outputs"], [])
        self.assertNotIn(
            "(cross_model)", [x["label"] for x in p_off["expected_outputs"]["top_manifests"]]
        )

        # Requires modern_de (missing prerequisite, never silently mixes).
        p_nomod = plan_for(base_cfg(steps={"modern_de": False}))
        self.assertFalse(p_nomod["steps"]["cross_model"]["enabled"])
        self.assertEqual(
            p_nomod["skip_reasons"]["cross_model"]["code"], "missing_prerequisite"
        )
        self.assertNotIn(
            "cross_model",
            [x["step"] for x in p_nomod["expected_outputs"]["top_manifests"]],
        )
        p_arab = plan_for(base_cfg("arabidopsis", "arabidopsis", steps={"modern_de": False}))
        self.assertFalse(p_arab["steps"]["cross_model"]["enabled"])
        self.assertEqual(
            p_arab["skip_reasons"]["cross_model"]["code"], "missing_prerequisite"
        )

    def test_arabidopsis_legacy_profile_disables_legacy_steps_by_default(self):
        # The issue #6 reproducer: steps flags omitted, legacy=false profile.
        cfg = base_cfg("arabidopsis", "arabidopsis")
        plan = plan_for(cfg)
        self.assertFalse(plan["organism"]["legacy"])
        for sid in ("prepare", "de", "heatmaps", "indetails", "kegg_viz",
                    "summaries"):
            self.assertFalse(plan["steps"][sid]["enabled"], sid)
            self.assertEqual(
                plan["skip_reasons"][sid]["code"],
                "not_applicable_for_organism",
                sid,
            )
            # omitted flags defaulted to true, but organism applicability wins
            self.assertTrue(plan["steps"][sid]["flag_value"], sid)
            self.assertEqual(plan["steps"][sid]["flag_source"], "default", sid)
        self.assertFalse(plan["steps"]["enrichment_go_classic"]["enabled"])
        self.assertFalse(plan["steps"]["profile_kegg"]["enabled"])
        # Modern stack and reports remain enabled; WGCNA default off.
        for sid in ("modern_de", "enrichplot_viz", "reports"):
            self.assertTrue(plan["steps"][sid]["enabled"], sid)
        self.assertFalse(plan["steps"]["wgcna"]["enabled"])
        mp = plan["expected_outputs"]["model_manifests"]["m1"]
        self.assertEqual(
            list(mp.keys()),
            ["modern", "de_comparison", "de_excel", "enrichplot"],
        )
        self.assertEqual(
            [x["path"] for x in plan["expected_outputs"]["top_manifests"]],
            [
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
            ],
        )
        self.assertEqual(
            [x["path"] for x in plan["expected_outputs"]["reports"]],
            ["models/m1/report/model_report.html", "reports/summary_report.html"],
        )
        # Arabidopsis profile gene sets include wikipathways, annotation is needed.
        self.assertTrue(plan["steps"]["annotation_resources"]["enabled"])
        self.assertTrue(plan["steps"]["wikipathways_gmt"]["enabled"])
        self.assertEqual(
            plan["inputs"]["modern_de"]["gene_sets"][:2], ["go_bp", "go_cc"]
        )

        # Explicit true cannot enable legacy steps for legacy=false organism.
        cfg2 = copy.deepcopy(cfg)
        cfg2["steps"] = {
            "prepare": True, "de": True, "heatmaps": True, "indetails": True,
            "kegg_viz": True, "summaries": True,
            "enrichment": {"go_classic": True},
            "expression_profiles": {"kegg": True},
            "modern_de": True, "enrichplot_viz": True, "reports": True,
        }
        plan2 = plan_for(cfg2)
        for sid in ("prepare", "de", "heatmaps", "enrichment_go_classic",
                    "profile_kegg", "summaries"):
            self.assertFalse(plan2["steps"][sid]["enabled"], sid)
            self.assertEqual(
                plan2["skip_reasons"][sid]["code"],
                "not_applicable_for_organism",
            )
            self.assertEqual(plan2["steps"][sid]["flag_source"], "config")
        self.assertNotIn("de", plan2["expected_outputs"]["model_manifests"]["m1"])

    def test_arabidopsis_modern_overrides_and_wgcna(self):
        cfg = base_cfg(
            "arabidopsis", "arabidopsis",
            steps={
                "modern_de": False,
                "enrichplot_viz": True,
                "reports": False,
                "wgcna": True,
            },
            wgcna_groups="config/wgcna_groups.tsv",
        )
        plan = plan_for(cfg)
        self.assertFalse(plan["steps"]["modern_de"]["enabled"])
        self.assertFalse(plan["steps"]["enrichplot_viz"]["enabled"])
        self.assertEqual(
            plan["skip_reasons"]["enrichplot_viz"]["code"], "missing_prerequisite"
        )
        self.assertFalse(plan["steps"]["reports"]["enabled"])
        self.assertEqual(
            plan["skip_reasons"]["reports"]["code"], "disabled_by_config"
        )
        self.assertTrue(plan["steps"]["wgcna"]["enabled"])
        self.assertEqual(plan["dependencies"]["wgcna"], ["annotation_resources"])
        self.assertTrue(plan["steps"]["annotation_resources"]["enabled"])
        self.assertEqual(
            [x["path"] for x in plan["expected_outputs"]["top_manifests"]],
            [
                "wgcna/wgcna.manifest.json",
                "annotation_coverage/annotation_coverage.manifest.json",
                "qc/qc.manifest.json",
                "gene_families/gene_families.manifest.json",
                "dashboard/dashboard.manifest.json",
                "overview/overview.manifest.json",
                "run_manifest.json",
                "publication/publication.manifest.json",
            ],
        )
        self.assertIn("config/wgcna_groups.tsv", plan["inputs"]["wgcna_groups"])
        # WGCNA enabled but groups missing -> explicit missing_prerequisite.
        cfg_no_groups = copy.deepcopy(cfg)
        cfg_no_groups["wgcna_groups"] = None
        plan_ng = plan_for(cfg_no_groups)
        self.assertFalse(plan_ng["steps"]["wgcna"]["enabled"])
        self.assertEqual(
            plan_ng["skip_reasons"]["wgcna"]["code"], "missing_prerequisite"
        )

    def test_custom_profile_and_legacy_override(self):
        custom_org = {
            "profile": "custom",
            "code": "atlant",
            "ensembl": {"source": "custom", "local_path": "/tmp/atlant.gtf"},
            "gene_sets": ["interpro"],
        }
        cfg = base_cfg(custom_org, "other")
        plan = plan_for(cfg)
        self.assertFalse(plan["organism"]["legacy"])
        self.assertEqual(plan["organism"]["profile_key"], "custom")
        self.assertEqual(plan["organism"]["code"], "atlant")
        for sid in ("prepare", "de", "heatmaps", "indetails", "kegg_viz",
                    "summaries", "enrichment_go_classic", "profile_kegg"):
            self.assertFalse(plan["steps"][sid]["enabled"], sid)
            self.assertEqual(
                plan["skip_reasons"][sid]["code"], "not_applicable_for_organism"
            )
        self.assertEqual(plan["expected_outputs"]["model_manifests"]["m1"],
                         {"modern": "models/m1/modern/modern_de.manifest.json",
                          "de_comparison": "models/m1/de_comparison/de_comparison.manifest.json",
                          "de_excel": "models/m1/de_excel/de_excel.manifest.json",
                          "enrichplot": "models/m1/enrichplot/enrichplot.manifest.json"})
        self.assertIn("interpro", plan["inputs"]["modern_de"]["gene_sets"])
        self.assertIn("resources/annotation_cache/atlant/annotation.manifest.json",
                      plan["resources"]["annotation"]["path"])
        self.assertEqual(
            plan["resources"]["organism_profiles"]["code"], "atlant"
        )

        # Explicit legacy=true override on a custom mapping re-enables legacy steps.
        legacy_org = dict(custom_org)
        legacy_org["legacy"] = True
        legacy_org["msigdb"] = False
        plan_legacy = plan_for(base_cfg(legacy_org, "other"))
        self.assertTrue(plan_legacy["organism"]["legacy"])
        self.assertTrue(plan_legacy["steps"]["prepare"]["enabled"])
        self.assertTrue(plan_legacy["steps"]["de"]["enabled"])
        self.assertIn("de", plan_legacy["expected_outputs"]["model_manifests"]["m1"])

        # Custom organism with WGCNA enabled (works for any organism).
        cfg_w = base_cfg(custom_org, "other", steps={"wgcna": True},
                         wgcna_groups="wg.tsv")
        plan_w = plan_for(cfg_w)
        self.assertTrue(plan_w["steps"]["wgcna"]["enabled"])
        self.assertIn("(wgcna)", [x["label"] for x in plan_w["expected_outputs"]["top_manifests"]])
        self.assertFalse(plan_w["steps"]["prepare"]["enabled"])

    def test_gene_sets_resolver_is_organism_aware(self):
        human = resolve_organism_profile({"organism": "human"}, ROOT)
        arab = resolve_organism_profile({"organism": "arabidopsis"}, ROOT)
        self.assertEqual(
            resolve_modern_gene_sets({"modern_de": {"gene_sets": ["H"]}}, human),
            ["H"],
        )
        self.assertEqual(
            resolve_modern_gene_sets({"modern_de": {"gene_sets": ["H"]}}, arab),
            resolve_modern_gene_sets({"modern_de": {}}, arab),
        )
        self.assertIn("go_bp", resolve_modern_gene_sets(
            {"modern_de": {"gene_sets": ["H"]}}, arab))

    def test_config_organisms_yaml_is_honoured(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            (root / "config").mkdir()
            (root / "config" / "organisms.yaml").write_text(
                yaml.safe_dump({"version": 1, "profiles": {
                    "demo": {
                        "code": "dmo", "name": "Demo", "legacy": False,
                        "msigdb": False, "gene_sets": ["go_bp"],
                    }
                }}),
                encoding="utf-8",
            )
            plan = plan_for(base_cfg("demo", "demo"), root=root)
            self.assertEqual(plan["organism"]["profile_key"], "demo")
            self.assertEqual(plan["organism"]["code"], "dmo")
            self.assertEqual(
                plan["profile_source"]["path"], "config/organisms.yaml"
            )
            self.assertFalse(plan["steps"]["prepare"]["enabled"])
            self.assertTrue(plan["steps"]["modern_de"]["enabled"])
            self.assertEqual(plan["inputs"]["modern_de"]["gene_sets"], ["go_bp"])

    def test_unknown_explicit_profile_still_rejected(self):
        with self.assertRaises(ValueError):
            resolve_organism_profile({"organism": "no_such_profile"}, ROOT)


class AnalysisPlanRepositorySnapshotTests(unittest.TestCase):
    def test_normalized_sha256_ignores_line_endings(self):
        self.assertEqual(
            normalized_sha256(b"a\r\nb\rc\n"),
            normalized_sha256(b"a\nb\nc\n"),
        )
        self.assertEqual(
            normalized_sha256("a\r\nb\n"),
            normalized_sha256(b"a\nb\n"),
        )
        self.assertNotEqual(
            normalized_sha256(b"a\nb\n"),
            normalized_sha256(b"a\nB\n"),
        )

    def test_repo_config_plan_matches_reference_snapshot(self):
        # Stage only the tracked config/profile inputs so generated resources
        # (annotation cache, WikiPathways GMT) on a developer machine cannot
        # create spurious drift; the fixture represents a clean checkout.
        with tempfile.TemporaryDirectory() as td:
            staged = Path(td)
            (staged / "config").mkdir(parents=True)
            (staged / "workflow").mkdir(parents=True)
            shutil.copyfile(
                ROOT / "config" / "config.yaml",
                staged / "config" / "config.yaml",
            )
            shutil.copyfile(
                ROOT / "workflow" / "organisms.yaml",
                staged / "workflow" / "organisms.yaml",
            )
            cfg = yaml.safe_load(
                (staged / "config" / "config.yaml").read_text(encoding="utf-8")
            )
            plan = build_analysis_plan(cfg, staged)
            out = staged / "results" / "analysis_plan.json"
            write_analysis_plan(out, plan)
            generated_bytes = out.read_bytes()
            expected_bytes = REPO_PLAN_FIXTURE.read_bytes()
            self.assertNotIn(b"\r\n", generated_bytes)
            generated_hash = normalized_sha256(generated_bytes)
            expected_hash = normalized_sha256(expected_bytes)
            rel_fixture = REPO_PLAN_FIXTURE.relative_to(ROOT).as_posix()
            self.assertEqual(
                generated_hash,
                expected_hash,
                "analysis_plan drift for repository config/profiles "
                f"(generated {generated_hash}, reference {expected_hash}); "
                f"regenerate {rel_fixture} from a clean checkout via "
                "`python workflow/scripts/analysis_plan.py --root . "
                "--config config/config.yaml --out "
                f"{rel_fixture}`; canonical runtime output is "
                "<results_dir>/analysis_plan.json",
            )
            self.assertEqual(
                plan,
                json.loads(expected_bytes.decode("utf-8")),
                "analysis plan JSON differs from the tracked reference fixture",
            )


class AnalysisPlanExportAndCheckResultsTests(unittest.TestCase):
    def test_export_roundtrip_and_cli(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            cfg = base_cfg("arabidopsis", "arabidopsis")
            cfg["results_dir"] = str(tmp / "results")
            plan, out = export_analysis_plan(cfg, ROOT)
            self.assertEqual(out, tmp / "results" / "analysis_plan.json")
            payload = json.loads(out.read_text(encoding="utf-8"))
            validate_analysis_plan(payload)
            self.assertEqual(payload["schema_version"], PLAN_SCHEMA_VERSION)
            self.assertEqual(
                payload["expected_outputs"]["model_manifests"]["m1"],
                {"modern": "models/m1/modern/modern_de.manifest.json",
                 "de_comparison": "models/m1/de_comparison/de_comparison.manifest.json",
                 "de_excel": "models/m1/de_excel/de_excel.manifest.json",
                 "enrichplot": "models/m1/enrichplot/enrichplot.manifest.json"},
            )
            self.assertNotIn("prepare", payload["enabled_steps"])

            cfg_path = tmp / "config.yaml"
            cfg_path.write_text(yaml.safe_dump(cfg), encoding="utf-8")
            out2 = tmp / "plan.json"
            r = subprocess.run(
                [sys.executable, str(ANALYSIS_PLAN_SCRIPT),
                 "--root", str(ROOT), "--config", str(cfg_path),
                 "--out", str(out2)],
                capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            payload2 = json.loads(out2.read_text(encoding="utf-8"))
            validate_analysis_plan(payload2)
            self.assertEqual(payload2["organism"]["profile_key"], "arabidopsis")
            self.assertEqual(
                payload2["skip_reasons"]["prepare"]["code"],
                "not_applicable_for_organism",
            )

    def test_check_results_expected_from_config_uses_profiles(self):
        import importlib.util
        spec = importlib.util.spec_from_file_location("check_results_mod", CHECK_RESULTS)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)

        # Arabidopsis with omitted legacy flags: never expects legacy manifests.
        cfg = base_cfg("arabidopsis", "arabidopsis")
        model_steps, tops, reports = mod.expected_from_config(
            cfg, root=ROOT
        )
        self.assertEqual(
            list(model_steps["m1"].keys()),
            ["modern", "de_comparison", "de_excel", "enrichplot"],
        )
        self.assertEqual(
            tops,
            [("(annotation_coverage)",
              "annotation_coverage/annotation_coverage.manifest.json"),
             ("(qc)", "qc/qc.manifest.json"),
             ("(de_excel)", "de_excel/de_excel.manifest.json"),
             ("(cross_model)", "cross_model/cross_model.manifest.json"),
             ("(gene_families)", "gene_families/gene_families.manifest.json"),
             ("(gene_lookup)", "gene_lookup/gene_lookup.manifest.json"),
             ("(dashboard)", "dashboard/dashboard.manifest.json"),
             ("(overview)", "overview/overview.manifest.json"),
             ("(run_manifest)", "run_manifest.json"),
             ("(publication)", "publication/publication.manifest.json")],
        )
        self.assertEqual(
            reports,
            [("m1", "models/m1/report/model_report.html"),
             ("(summary)", "reports/summary_report.html")],
        )

        # Human default still expects legacy steps.
        model_steps, tops, _ = mod.expected_from_config(
            base_cfg("human", "human"), root=ROOT
        )
        self.assertIn("de", model_steps["m1"])
        self.assertIn("(prepare)", [t[0] for t in tops])
        self.assertIn("(summaries)", [t[0] for t in tops])

        # WGCNA expected for any organism when enabled with groups.
        cfg_w = base_cfg(
            {"profile": "custom", "code": "atlant"}, "other",
            steps={"wgcna": True, "modern_de": True},
            wgcna_groups="wg.tsv",
        )
        model_steps, tops, _ = mod.expected_from_config(cfg_w, root=ROOT)
        self.assertIn("modern", model_steps["m1"])
        self.assertNotIn("de", model_steps["m1"])
        self.assertIn(("(wgcna)", "wgcna/wgcna.manifest.json"), tops)

        # WGCNA true without groups is skipped (missing prerequisite).
        cfg_ng = copy.deepcopy(cfg_w)
        cfg_ng["wgcna_groups"] = None
        _, tops_ng, _ = mod.expected_from_config(cfg_ng, root=ROOT)
        self.assertNotIn("(wgcna)", [t[0] for t in tops_ng])

    def test_check_results_cli_arabidopsis_and_custom_wgcna(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            res = tmp / "results"
            model_dir = res / "models" / "m1"
            write_manifest(model_dir / "modern", "modern_de", "m1",
                           {"de.tsv": "gene\tx\nA\t1\n"})
            write_manifest(model_dir / "de_comparison", "de_comparison", "m1",
                           {"de_method_pairs.tsv": "pair_id\n"})
            write_manifest(model_dir / "enrichplot", "enrichplot", "m1",
                           {"ora.tsv": "db\tterm\n"})
            write_manifest(model_dir / "de_excel", "de_excel", "m1",
                           {"de_excel.xlsx": "xlsx-bytes\n"})
            write_manifest(res / "de_excel", "de_excel", None,
                           {"de_excel.xlsx": "joint-xlsx-bytes\n"})
            (model_dir / "report").mkdir(parents=True)
            (model_dir / "report" / "model_report.html").write_text(
                "<html>ok</html>", encoding="utf-8")
            (res / "reports").mkdir(parents=True)
            (res / "reports" / "summary_report.html").write_text(
                "<html>ok</html>", encoding="utf-8")
            write_manifest(res / "annotation_coverage", "annotation_coverage", None,
                           {"annotation_coverage.html": "<html>ok</html>",
                            "annotation_coverage.tsv": "metric\tstatus\n"})
            write_manifest(res / "qc", "qc", None,
                           {"qc_report.html": "<html>ok</html>"})
            write_minimal_run_manifest(res)
            write_manifest(res / "cross_model", "cross_model", None,
                           {"cross_model.html": "<html>ok</html>",
                            "model_summary.tsv": "model\tslug\n"})
            write_manifest(res / "gene_lookup", "gene_lookup", None,
                           {"gene_lookup.html": "<html>ok</html>",
                            "gene_index.tsv": "gene_id\n"})
            write_manifest(res / "gene_families", "gene_families", None,
                           {"gene_families.tsv": "family_id\tfamily_name\tfamily_source\tfamily_source_version\tgene_id\tgene_symbol\n",
                            "family_index.tsv": "family_source\tfamily_id\tfamily_name\tfamily_source_version\tn_genes\n"})
            write_manifest(res / "overview", "overview", None,
                           {"overview_data.json": "{}\n",
                            "findings.tsv": "finding_id\tfinding_type\n",
                            "findings.json": "{}\n",
                            "family_summary.tsv": "family_source\tfamily_id\n"})
            (res / "index.html").write_text("<html>overview index</html>", encoding="utf-8")
            write_manifest(res / "publication", "publication", None,
                           {"methods.md": "# Methods\n"})

            cfg = {
                "species": "arabidopsis",
                "organism": "arabidopsis",
                "results_dir": str(res),
                "log_dir": str(tmp / "logs"),
                "counts": {"dir": "counts", "suffix": ".txt", "table": None},
                "samples": "samples.tsv",
                "models": [{"name": "M1", "slug": "m1"}],
                "steps": {"dashboard": False},
                # legacy flags intentionally omitted (issue #6 reproducer)
            }
            cfg_path = tmp / "config.yaml"
            cfg_path.write_text(yaml.safe_dump(cfg), encoding="utf-8")
            r = subprocess.run(
                [sys.executable, str(CHECK_RESULTS),
                 "--results", str(res), "--config", str(cfg_path)],
                capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            self.assertNotIn("de.manifest", r.stdout)

            # Custom profile + WGCNA is expected when enabled.
            cfg_custom = copy.deepcopy(cfg)
            cfg_custom["organism"] = {"profile": "custom", "code": "atlant"}
            cfg_custom["steps"] = {"wgcna": True, "modern_de": True,
                                   "enrichplot_viz": True, "reports": True,
                                   "dashboard": False}
            cfg_custom["wgcna_groups"] = "wgcna_groups.tsv"
            cfg_custom["samples"] = "samples.tsv"
            cfg_path.write_text(yaml.safe_dump(cfg_custom), encoding="utf-8")
            r = subprocess.run(
                [sys.executable, str(CHECK_RESULTS),
                 "--results", str(res), "--config", str(cfg_path)],
                capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 1)
            self.assertIn("wgcna/wgcna.manifest.json", r.stdout)
            write_manifest(res / "wgcna", "wgcna", None, {"wgcna.tsv": "x\n"})
            r = subprocess.run(
                [sys.executable, str(CHECK_RESULTS),
                 "--results", str(res), "--config", str(cfg_path)],
                capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)

    def test_converter_writes_plan_snapshot_and_enables_wgcna_for_nonlegacy(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            xlsx = make_workbook(
                tmp / "params.xlsx",
                ["Sample names", "Condition"],
                [["s1", "control"], ["s2", "treatment"], ["s3", "control"],
                 ["s4", "treatment"]],
                basic_pairs=[("Species", "arabidopsis"),
                             ("Models to Test", "Condition")],
                wgcna_rows=[["Sample names", "Trait"], ["s1", 0], ["s2", 1],
                            ["s3", 0], ["s4", 1]],
            )
            out = tmp / "config"
            r = subprocess.run(
                [sys.executable, str(CONVERTER), str(xlsx), "--out-dir", str(out)],
                cwd=ROOT, capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            cfg = yaml.safe_load((out / "config.yaml").read_text(encoding="utf-8"))
            self.assertTrue(cfg["steps"]["wgcna"])
            plan_path = out / "analysis_plan.json"
            self.assertTrue(plan_path.exists())
            plan = json.loads(plan_path.read_text(encoding="utf-8"))
            validate_analysis_plan(plan)
            self.assertEqual(plan["organism"]["profile_key"], "arabidopsis")
            self.assertFalse(plan["steps"]["prepare"]["enabled"])
            self.assertEqual(
                plan["skip_reasons"]["prepare"]["code"],
                "not_applicable_for_organism",
            )
            self.assertTrue(plan["steps"]["wgcna"]["enabled"])
            self.assertIn("wgcna/wgcna.manifest.json",
                          [x["path"] for x in plan["expected_outputs"]["top_manifests"]])

    def test_report_params_optional_plan_summary(self):
        plan = plan_for(base_cfg("arabidopsis", "arabidopsis", steps={"wgcna": True},
                                 wgcna_groups="wg.tsv"))
        summary = plan_report_summary(plan, slug="m1")
        self.assertEqual(summary["schema_version"], 1)
        self.assertIn("modern_de", summary["enabled_steps"])
        self.assertEqual(summary["model_steps"],
                         ["modern", "de_comparison", "de_excel", "enrichplot"])
        self.assertTrue(any(x["step"] == "prepare" and
                            x["code"] == "not_applicable_for_organism"
                            for x in summary["skipped_steps"]))
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            mpath = tmp / "model_report_params.json"
            write_model_report_params(
                mpath,
                root=str(ROOT),
                results_dir="results",
                slug="m1",
                model="M1",
                organism="Arabidopsis thaliana (ath)",
                manifests={"modern": "results/models/m1/modern/modern_de.manifest.json"},
                analysis_plan=summary,
            )
            payload = load_report_params(mpath, kind="model")
            self.assertEqual(payload["analysis_plan"]["enabled_steps"],
                             summary["enabled_steps"])

            spath = tmp / "summary_report_params.json"
            write_summary_report_params(
                spath,
                root=str(ROOT),
                results_dir="results",
                models=[{"name": "M1", "slug": "m1"}],
                manifests={"m1": {"modern": "results/models/m1/modern/modern_de.manifest.json"}},
                analysis_plan=plan_report_summary(plan),
            )
            payload2 = load_report_params(spath, kind="summary")
            self.assertEqual(payload2["analysis_plan"]["organism"]["code"], "ath")

            bad = dict(payload)
            bad["analysis_plan"] = {"schema_version": 2}
            with self.assertRaises(ValueError):
                validate_model_params(bad)
            bad2 = dict(payload2)
            bad2["analysis_plan"] = {"skipped_steps": ["not-an-object"]}
            with self.assertRaises(ValueError):
                validate_summary_params(bad2)


if __name__ == "__main__":
    unittest.main()
