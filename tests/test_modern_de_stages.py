import json
import re
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from helpers import ROOT, load_repo_plan_fixture

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
from analysis_plan import build_analysis_plan  # noqa: E402
from step_registry import MODERN_FEATURES  # noqa: E402

SCRIPTS = ROOT / "workflow" / "scripts"
CHECK = ROOT / "bin" / "check_results.py"
STAGE_IDS = (
    "modern_de_design", "modern_de_de", "modern_de_genesets", "modern_de_plots",
)


def _block(text, header_re, stop_re=r"\n(?:rule |def )"):
    m = re.search(header_re, text)
    if not m:
        raise AssertionError(f"block not found: {header_re}")
    start = m.start()
    rest = text[start + 1:]
    nxt = re.search(stop_re, rest)
    end = start + 1 + nxt.start() if nxt else len(text)
    return text[start:end]


def _rule(text, name):
    return _block(text, rf"(?m)^rule {re.escape(name)}:")


def _func(text, name):
    return _block(text, rf"(?m)^def {re.escape(name)}\(")


def _sources(script_text):
    return re.findall(r'source\(file\.path\(root,\s*"workflow",\s*"scripts",\s*"([^"]+)"\)\)',
                      script_text)


class ModernDeStagePlanTests(unittest.TestCase):
    def _cfg(self, **extra):
        cfg = {
            "species": "human",
            "organism": "human",
            "results_dir": "results",
            "models": [{"name": "M1", "slug": "m1"}],
        }
        cfg.update(extra)
        return cfg

    def test_plan_registers_stages_dependencies_and_outputs(self):
        plan = build_analysis_plan(self._cfg(), ROOT)
        for sid in STAGE_IDS:
            self.assertIn(sid, plan["steps"], sid)
            self.assertIn(sid, plan["enabled_steps"], sid)
            self.assertTrue(plan["steps"][sid]["enabled"], sid)
            self.assertEqual(plan["steps"][sid]["kind"], "modern", sid)
            self.assertEqual(plan["steps"][sid]["scope"], "per_model", sid)

        # Background-free modern DE design does not require legacy prepare
        # (legacy Excel steps are skipped with missing_legacy_parameters when
        # parameters_file is absent; issue #93).
        self.assertNotIn("prepare", plan["dependencies"]["modern_de_design"])
        self.assertIn("annotation_resources", plan["dependencies"]["modern_de_design"])
        self.assertEqual(plan["dependencies"]["modern_de_de"], ["modern_de_design"])
        self.assertIn("modern_de_design", plan["dependencies"]["modern_de_genesets"])
        self.assertIn("modern_de_de", plan["dependencies"]["modern_de_genesets"])
        self.assertIn("modern_de_design", plan["dependencies"]["modern_de_plots"])
        self.assertIn("modern_de_de", plan["dependencies"]["modern_de_plots"])
        self.assertNotIn("modern_de_genesets", plan["dependencies"]["modern_de_plots"])
        self.assertEqual(plan["dependencies"]["modern_de"], list(STAGE_IDS))

        # Final modern manifest contract stays the model manifest key; stage
        # manifests/state live in stage outputs only.
        mp = plan["expected_outputs"]["model_manifests"]["m1"]
        self.assertEqual(mp["modern"], "models/m1/modern/modern_de.manifest.json")
        for stage in ("design", "de", "genesets", "plots"):
            self.assertNotIn(f"modern_de_{stage}", mp)
            manifest_rel = f"models/m1/modern/stages/modern_de_{stage}.manifest.json"
            state_rel = f".modern_de_stages/m1/{stage}.rds"
            self.assertNotIn(manifest_rel, mp.values())
            self.assertIn(manifest_rel, plan["steps"][f"modern_de_{stage}"]["results_outputs"])
            self.assertIn(state_rel, plan["steps"][f"modern_de_{stage}"]["results_outputs"])
        self.assertIn("modern_de", plan["dependencies"]["run_manifest"])
        for sid in STAGE_IDS:
            self.assertIn(sid, plan["dependencies"]["run_manifest"])

        # Arabidopsis (no legacy Prepare dependency) keeps stages enabled
        # without a prepare prerequisite.
        plan_arab = build_analysis_plan(
            self._cfg(species="arabidopsis", organism="arabidopsis"), ROOT
        )
        self.assertNotIn("prepare", plan_arab["dependencies"]["modern_de_design"])
        self.assertEqual(
            plan_arab["expected_outputs"]["model_manifests"]["m1"],
            {
                "modern": "models/m1/modern/modern_de.manifest.json",
                "de_comparison": "models/m1/de_comparison/de_comparison.manifest.json",
                "de_excel": "models/m1/de_excel/de_excel.manifest.json",
                "enrichplot": "models/m1/enrichplot/enrichplot.manifest.json",
            },
        )

    def test_plan_disables_stages_with_modern_de_flag(self):
        plan = build_analysis_plan(self._cfg(steps={"modern_de": False}), ROOT)
        for sid in STAGE_IDS:
            self.assertFalse(plan["steps"][sid]["enabled"], sid)
            self.assertEqual(
                plan["skip_reasons"][sid]["code"], "disabled_by_config"
            )
            self.assertNotIn(sid, plan["enabled_steps"])
            self.assertEqual(plan["steps"][sid]["results_outputs"], [])
        self.assertNotIn("modern", plan["expected_outputs"]["model_manifests"]["m1"])

    def test_repo_plan_snapshot_includes_stages(self):
        snapshot = load_repo_plan_fixture()
        for sid in STAGE_IDS:
            self.assertIn(sid, snapshot["steps"], sid)
        self.assertEqual(snapshot["dependencies"]["modern_de"], list(STAGE_IDS))


class ModernDeStageWiringTests(unittest.TestCase):
    def setUp(self):
        self.smk = (ROOT / "workflow" / "rules" / "modern_de.smk").read_text(
            encoding="utf-8"
        )
        self.common = (ROOT / "workflow" / "rules" / "common.smk").read_text(
            encoding="utf-8"
        )
        self.snakefile = (ROOT / "Snakefile").read_text(encoding="utf-8")

    def test_snakefile_and_targets(self):
        self.assertIn('workflow", "rules", "modern_de.smk"', self.snakefile)
        for rule, helper in (
            ("modern_de_all", "modern_de_targets()"),
            ("modern_de_design_all", 'modern_de_stage_targets("design")'),
            ("modern_de_de_all", 'modern_de_stage_targets("de")'),
            ("modern_de_genesets_all", 'modern_de_stage_targets("genesets")'),
            ("modern_de_plots_all", 'modern_de_stage_targets("plots")'),
        ):
            self.assertIn(f"rule {rule}:", self.snakefile)
            self.assertIn(helper, self.snakefile)
        self.assertIn("modern_de_targets()", self.snakefile)
        self.assertIn("all_targets()", self.snakefile[self.snakefile.index("rule all:"):])
        self.assertIn("def modern_de_stage_state(slug, stage):", self.common)
        self.assertIn("def modern_de_stage_manifest(slug, stage):", self.common)
        self.assertIn("def modern_de_stage_targets(stage):", self.common)
        self.assertIn("def legacy_method_scripts():", self.common)

    def test_design_inputs_declare_sourced_helpers_and_legacy_data(self):
        design_inputs = _func(self.common, "modern_de_inputs")
        self.assertIn('"step_modern_de_design.R"', design_inputs)
        self.assertIn('"de_method_registry.R"', design_inputs)
        self.assertIn('"modern_de_shared.R"', design_inputs)
        self.assertIn('"modern_de_design_impl.R"', design_inputs)
        self.assertIn('"common.R"', design_inputs)
        self.assertIn('"annotation.R"', design_inputs)
        self.assertIn('"count_io.R"', design_inputs)
        self.assertIn('"count_cache.R"', design_inputs)
        self.assertIn('"modern_de_design"', design_inputs)
        self.assertIn("legacy_annotation", design_inputs)
        for forbidden in (
            "step_modern_de_de.R", "step_modern_de_genesets.R",
            "step_modern_de_plots.R", "step_modern_de_manifest.R",
            "modern_de_de_impl.R", "modern_de_genesets_impl.R",
            "modern_de_plots_impl.R", "modern_de_manifest_impl.R",
        ):
            self.assertNotIn(forbidden, design_inputs, forbidden)
        design_rule = _rule(self.smk, "modern_de_design")
        self.assertIn("unpack(modern_de_inputs)", design_rule)
        self.assertIn('modern_de_stage_state("{model}", "design")', design_rule)
        self.assertIn('modern_de_stage_manifest("{model}", "design")', design_rule)
        self.assertIn('"step_modern_de_design.R"', design_rule)

    def test_de_rule_inputs_and_scripts(self):
        de_inputs = _func(self.smk, "modern_de_de_inputs")
        de_rule = _rule(self.smk, "modern_de_de")
        self.assertIn('modern_de_stage_state(wildcards.model, "design")', de_inputs)
        self.assertIn('modern_de_stage_manifest(wildcards.model, "design")', de_inputs)
        for name in ("step_modern_de_de.R", "de_method_registry.R",
                     "modern_de_shared.R", "modern_de_de_impl.R",
                     "modern_de_correlation_impl.R", "common.R"):
            self.assertIn(f'"{name}"', de_inputs)
        for forbidden in (
            "step_modern_de_design.R", "modern_de_design_impl.R",
            "step_modern_de_genesets.R", "modern_de_genesets_impl.R",
            "step_modern_de_plots.R", "modern_de_plots_impl.R",
            "step_modern_de_manifest.R", "modern_de_manifest_impl.R",
            "annotation.R",
        ):
            self.assertNotIn(forbidden, de_inputs, forbidden)
        self.assertIn("unpack(modern_de_de_inputs)", de_rule)
        self.assertIn("--features", de_rule)
        self.assertIn('modern_de_stage_state("{model}", "de")', de_rule)

    def test_genesets_rule_depends_on_design_and_de_not_plots(self):
        gs_inputs = _func(self.smk, "modern_de_genesets_inputs")
        gs_rule = _rule(self.smk, "modern_de_genesets")
        self.assertIn('modern_de_stage_state(wildcards.model, "design")', gs_inputs)
        self.assertIn('modern_de_stage_state(wildcards.model, "de")', gs_inputs)
        self.assertIn("ANNOTATION_MANIFEST", gs_inputs)
        for name in ("step_modern_de_genesets.R", "modern_de_shared.R",
                     "modern_de_genesets_impl.R", "common.R", "annotation.R"):
            self.assertIn(f'"{name}"', gs_inputs)
        for forbidden in (
            "step_modern_de_design.R", "modern_de_design_impl.R",
            "step_modern_de_de.R", "modern_de_de_impl.R",
            "step_modern_de_plots.R", "modern_de_plots_impl.R",
            "plots_state", "plots_manifest",
        ):
            self.assertNotIn(forbidden, gs_inputs, forbidden)
        self.assertNotIn("plots_state", gs_rule)
        self.assertNotIn("plots_manifest", gs_rule)
        self.assertIn("--gene-sets", gs_rule)

    def test_plots_rule_reads_only_design_and_de(self):
        plots_inputs = _func(self.smk, "modern_de_plots_inputs")
        plots_rule = _rule(self.smk, "modern_de_plots")
        self.assertIn('modern_de_stage_state(wildcards.model, "design")', plots_inputs)
        self.assertIn('modern_de_stage_state(wildcards.model, "de")', plots_inputs)
        for name in ("step_modern_de_plots.R", "modern_de_shared.R",
                     "modern_de_plots_impl.R", "common.R"):
            self.assertIn(f'"{name}"', plots_inputs)
        for forbidden in (
            "step_modern_de_design.R", "modern_de_design_impl.R",
            "step_modern_de_de.R", "modern_de_de_impl.R",
            "step_modern_de_genesets.R", "modern_de_genesets_impl.R",
            "step_modern_de_manifest.R", "modern_de_manifest_impl.R",
            "annotation.R", "genesets_state", "genesets_manifest",
        ):
            self.assertNotIn(forbidden, plots_inputs, forbidden)
        self.assertNotIn("genesets_state", plots_rule)
        self.assertNotIn("genesets_manifest", plots_rule)
        self.assertIn("unpack(modern_de_plots_inputs)", plots_rule)

    def test_final_rule_aggregates_all_stages_without_their_impl_scripts(self):
        final_inputs = _func(self.smk, "modern_de_final_inputs")
        final_rule = _rule(self.smk, "modern_de")
        self.assertIn('for stage in ("design", "de", "genesets", "plots"):', final_inputs)
        self.assertIn("modern_de_stage_state(slug, stage)", final_inputs)
        self.assertIn("modern_de_stage_manifest(slug, stage)", final_inputs)
        for name in ("step_modern_de_manifest.R", "modern_de_shared.R",
                     "modern_de_manifest_impl.R", "common.R"):
            self.assertIn(f'"{name}"', final_inputs)
        for forbidden in (
            "step_modern_de_design.R", "modern_de_design_impl.R",
            "step_modern_de_de.R", "modern_de_de_impl.R",
            "step_modern_de_genesets.R", "modern_de_genesets_impl.R",
            "step_modern_de_plots.R", "modern_de_plots_impl.R",
            "step_modern_de.R",
            "annotation.R", "count_io.R",
        ):
            self.assertNotIn(forbidden, final_inputs, forbidden)
        self.assertIn("unpack(modern_de_final_inputs)", final_rule)
        self.assertIn('"modern", "modern_de.manifest.json"', final_rule.replace("\\", "/"))
        self.assertIn("--features", final_rule)
        self.assertIn("--gene-sets", final_rule)

    def test_r_scripts_source_exact_stage_helpers(self):
        expected = {
            "step_modern_de_design.R": [
                "common.R", "annotation.R", "count_io.R", "count_cache.R",
                "de_method_registry.R", "modern_de_shared.R",
                "modern_de_design_impl.R",
            ],
            "step_modern_de_de.R": [
                "common.R", "de_method_registry.R", "modern_de_shared.R",
                "modern_de_de_impl.R", "modern_de_correlation_impl.R",
            ],
            "step_modern_de_genesets.R": [
                "common.R", "annotation.R", "modern_de_shared.R",
                "modern_de_genesets_impl.R",
            ],
            "step_modern_de_plots.R": [
                "common.R", "modern_de_shared.R", "modern_de_plots_impl.R",
            ],
            "step_modern_de_manifest.R": [
                "common.R", "modern_de_shared.R", "modern_de_manifest_impl.R",
            ],
            "step_modern_de.R": [
                "common.R", "annotation.R", "count_io.R", "count_cache.R",
                "de_method_registry.R", "modern_de_shared.R",
                "modern_de_design_impl.R", "modern_de_de_impl.R",
                "modern_de_correlation_impl.R",
                "modern_de_genesets_impl.R", "modern_de_plots_impl.R",
                "modern_de_manifest_impl.R",
            ],
        }
        for name, files in expected.items():
            text = (SCRIPTS / name).read_text(encoding="utf-8")
            self.assertEqual(_sources(text), files, name)
            self.assertIn("--root argument is required", text, name)
        shared = (SCRIPTS / "modern_de_shared.R").read_text(encoding="utf-8")
        for cli in ('args[["results-dir"]]', 'args[["species"]]', 'args[["model"]]',
                    'args[["slug"]]', 'args[["samples"]]', 'args[["features"]]',
                    'args[["gene-sets"]]', 'args[["organism-profile-b64"]]',
                    'args[["model-spec-b64"]]'):
            self.assertIn(cli, shared, cli)
        design = (SCRIPTS / "modern_de_design_impl.R").read_text(encoding="utf-8")
        for cli in ('args[["counts-dir"]]', 'args[["counts-suffix"]]',
                    'args[["counts-table"]]', 'args[["merge-separator"]]',
                    'args[["fractional-policy"]]'):
            self.assertIn(cli, design, cli)

    def test_msigdb_species_resolution_and_manifest_wiring(self):
        common = (SCRIPTS / "common.R").read_text(encoding="utf-8")
        self.assertIn("msigdb_normalize_species", common)
        self.assertIn("resolve_msigdb_species", common)
        self.assertIn("msigdb_species_msigdbr_arg", common)
        self.assertIn("refusing to silently default to human", common)
        genesets = (SCRIPTS / "modern_de_genesets_impl.R").read_text(encoding="utf-8")
        self.assertIn("modern_de_resolve_msigdb_species", genesets)
        self.assertIn("modern_de_msigdb_cache_path", genesets)
        self.assertIn("msigdb_species", genesets)
        self.assertIn("msigdbr_database_mode", genesets)
        self.assertIn("msigdbr_species", genesets)
        self.assertIn("database_mode", common)
        self.assertNotIn('"human"\n}', genesets)
        enrichplot = (SCRIPTS / "step_enrichplot_viz.R").read_text(encoding="utf-8")
        self.assertIn("resolve_msigdb_species", enrichplot)
        self.assertIn("msigdb_species_msigdbr_arg", enrichplot)
        self.assertNotIn("msig_species_ora", enrichplot)
        manifest_impl = (SCRIPTS / "modern_de_manifest_impl.R").read_text(encoding="utf-8")
        self.assertIn("msigdb_species", manifest_impl)
        self.assertIn("msigdbr_database_mode", manifest_impl)

    def test_edger_ql_feature_wiring_and_contract(self):
        self.assertIn("edger_ql", MODERN_FEATURES)
        registry_json = (SCRIPTS / "de_method_registry.json").read_text(encoding="utf-8")
        self.assertIn('"edger_ql"', registry_json)
        schema = (ROOT / "workflow" / "schemas" / "config.schema.yaml").read_text(
            encoding="utf-8"
        )
        self.assertIn("edger_ql", schema)
        shared = (SCRIPTS / "modern_de_shared.R").read_text(encoding="utf-8")
        self.assertIn('if ("edger_ql" %in% features) need_pkgs <- c(need_pkgs, "edgeR")', shared)
        de_impl = (SCRIPTS / "modern_de_de_impl.R").read_text(encoding="utf-8")
        for needle in (
            "DGEList(counts = counts_nz)",
            "normLibSizes",
            "calcNormFactors",
            "estimateDisp(dge, design, robust = TRUE)",
            "glmQLFit(dge, design, robust = TRUE, legacy = FALSE)",
            "glmQLFTest",
            "topTags(qlftest, n = Inf, adjust.method = \"BH\", sort.by = \"none\")",
            "de_edger_ql.tsv",
            "edgeR QL F-test",
        ):
            self.assertIn(needle, de_impl, needle)
        de_step = (SCRIPTS / "step_modern_de_de.R").read_text(encoding="utf-8")
        self.assertIn("edger_ql", de_step)
        self.assertIn("owned_patterns", de_step)
        plots = (SCRIPTS / "modern_de_plots_impl.R").read_text(encoding="utf-8")
        self.assertIn('read_de("de_edger_ql.tsv")', plots)
        self.assertIn('"edger_ql"', plots)
        manifest = (SCRIPTS / "modern_de_manifest_impl.R").read_text(encoding="utf-8")
        for needle in (
            "edger_ql",
            "edger_ql_version",
            "edger_ql_output_file",
            "edger_ql_effect",
            "de_methods_run",
        ):
            self.assertIn(needle, manifest, needle)

        plan = build_analysis_plan(
            {
                "species": "human",
                "organism": "human",
                "results_dir": "results",
                "models": [{"name": "M1", "slug": "m1"}],
                "modern_de": {"features": ["edger_ql", "plots"]},
            },
            ROOT,
        )
        self.assertEqual(plan["inputs"]["modern_de"]["features"], ["edger_ql", "plots"])

    def test_legacy_code_declared_in_legacy_rules(self):
        self.assertEqual(
            (ROOT / "workflow" / "rules" / "prepare.smk").read_text(encoding="utf-8")
            .count("legacy = legacy_method_scripts()"),
            1,
        )
        self.assertEqual(
            (ROOT / "workflow" / "rules" / "de.smk").read_text(encoding="utf-8")
            .count("legacy = legacy_method_scripts()"),
            1,
        )
        self.assertEqual(
            (ROOT / "workflow" / "rules" / "model_steps.smk")
            .read_text(encoding="utf-8").count("legacy = legacy_method_scripts()"),
            7,
        )
        # Real legacy RTrans method scripts exist and are returned by helper.
        methods = list((ROOT / "legacy" / "RTrans_main_scripts").glob("RTrans.methods*.R"))
        self.assertTrue(methods)

    def test_report_rules_declare_templates_and_helpers(self):
        reports = (ROOT / "workflow" / "rules" / "reports.smk").read_text(encoding="utf-8")
        ri = _func(reports, "report_inputs")
        self.assertIn('"model_report.qmd"', ri)
        for helper in ("report_params.py", "analysis_plan.py", "report_redaction.py"):
            self.assertIn(f'"{helper}"', ri)
        sri = _func(reports, "summary_report_inputs")
        self.assertIn('"summary_report.qmd"', sri)
        for helper in ("analysis_plan.py", "report_params.py", "report_redaction.py"):
            self.assertIn(f'"{helper}"', sri)
        for sid in ("report_params", "summary_report_params"):
            block = _rule(reports, sid)
            self.assertIn('"report_params.py"', block)
            self.assertIn('"analysis_plan.py"', block)
        for rule_name in ("report", "summary_report"):
            block = _rule(reports, rule_name)
            self.assertIn("unpack(", block)
            self.assertIn("quarto render", block)


class ModernDeStageCheckResultsTests(unittest.TestCase):
    def _write(self, path: Path, text: str):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8", newline="\n")

    def _build_modern(self, root: Path, with_stages=True):
        modern = root / "models" / "m1" / "modern"
        files = {
            "cpm_matrix.tsv": "gene_id\tctrl_1\nG1\t1.0\n",
            "de_limma_voom.tsv": "gene_id\tlogFC\nG1\t0.5\n",
            "plots/volcano_limma_voom.png": "png\n",
        }
        for rel, content in files.items():
            self._write(modern / rel, content)
        stage_files = {
            "design": ["cpm_matrix.tsv"],
            "de": ["de_limma_voom.tsv"],
            "genesets": [],
            "plots": ["plots/volcano_limma_voom.png"],
        }
        stage_status = {
            "design": "ok",
            "de": "ok",
            "genesets": "skipped (no gene-set features requested)",
            "plots": "ok",
        }
        stage_meta = []
        if with_stages:
            for stage in ("design", "de", "genesets", "plots"):
                listed = stage_files[stage]
                sizes = {rel: (modern / rel).stat().st_size for rel in listed}
                sm = {
                    "step": f"modern_de_{stage}",
                    "stage": stage,
                    "model": "M1",
                    "slug": "m1",
                    "status": stage_status[stage],
                    "files": listed,
                    "file_sizes": sizes,
                }
                self._write(
                    modern / "stages" / f"modern_de_{stage}.manifest.json",
                    json.dumps(sm),
                )
                stage_meta.append({
                    "stage": stage,
                    "manifest": f"stages/modern_de_{stage}.manifest.json",
                    "status": stage_status[stage],
                    "files": listed,
                })
        manifest = {
            "step": "modern_de",
            "model": "M1",
            "slug": "m1",
            "status": "ok",
            "files": list(files),
            "file_sizes": {rel: (modern / rel).stat().st_size for rel in files},
        }
        if with_stages:
            manifest["stages"] = stage_meta
        self._write(modern / "modern_de.manifest.json", json.dumps(manifest))
        return modern

    def _run_check(self, results: Path):
        return subprocess.run(
            [sys.executable, str(CHECK), "--results", str(results)],
            capture_output=True, text=True,
        )

    def test_stage_manifests_consistent_passes_and_legacy_without_stages_passes(self):
        with tempfile.TemporaryDirectory() as td:
            results = Path(td) / "results"
            self._build_modern(results, with_stages=True)
            r = self._run_check(results)
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)

        with tempfile.TemporaryDirectory() as td:
            results = Path(td) / "results"
            self._build_modern(results, with_stages=False)
            r = self._run_check(results)
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)

    def test_stage_manifest_missing_file_and_status_drift_fail(self):
        with tempfile.TemporaryDirectory() as td:
            results = Path(td) / "results"
            modern = self._build_modern(results, with_stages=True)
            (modern / "plots" / "volcano_limma_voom.png").unlink()
            r = self._run_check(results)
            self.assertEqual(r.returncode, 1)
            self.assertIn("missing", (r.stdout + r.stderr).lower())

        with tempfile.TemporaryDirectory() as td:
            results = Path(td) / "results"
            modern = self._build_modern(results, with_stages=True)
            sm_path = modern / "stages" / "modern_de_de.manifest.json"
            sm = json.loads(sm_path.read_text(encoding="utf-8"))
            sm["status"] = "different-status"
            self._write(sm_path, json.dumps(sm))
            r = self._run_check(results)
            self.assertEqual(r.returncode, 1)
            self.assertIn("status differs", r.stdout + r.stderr)

        with tempfile.TemporaryDirectory() as td:
            results = Path(td) / "results"
            self._build_modern(results, with_stages=True)
            manifest_path = results / "models" / "m1" / "modern" / "modern_de.manifest.json"
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
            manifest.pop("stages")
            self._write(manifest_path, json.dumps(manifest))
            r = self._run_check(results)
            self.assertEqual(r.returncode, 1)
            self.assertIn("stages", r.stdout + r.stderr)

    def test_stage_manifest_file_not_in_final_manifest_fails(self):
        with tempfile.TemporaryDirectory() as td:
            results = Path(td) / "results"
            modern = self._build_modern(results, with_stages=True)
            extra_rel = "de_extra.tsv"
            self._write(modern / extra_rel, "gene_id\nG1\n")
            sm_path = modern / "stages" / "modern_de_de.manifest.json"
            sm = json.loads(sm_path.read_text(encoding="utf-8"))
            sm["files"].append(extra_rel)
            sm["file_sizes"][extra_rel] = (modern / extra_rel).stat().st_size
            self._write(sm_path, json.dumps(sm))
            r = self._run_check(results)
            self.assertEqual(r.returncode, 1)
            self.assertIn("not declared", r.stdout + r.stderr)


if __name__ == "__main__":
    unittest.main()
