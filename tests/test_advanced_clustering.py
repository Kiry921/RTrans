import copy
import importlib.util
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import yaml

from helpers import ROOT, counts_table_for_samples, load_repo_plan_fixture, make_workbook

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
from analysis_plan import build_analysis_plan, plan_report_summary  # noqa: E402
from advanced_clustering_metadata import (  # noqa: E402
    AC_DEFAULTS,
    resolve_advanced_clustering_config,
    subset_sample_filter,
)
from config_validation import validate_workflow_config  # noqa: E402
from run_manifest import collect_warnings_and_fallbacks  # noqa: E402

CONVERTER = ROOT / "bin" / "rtrans-params-to-yaml.py"
CHECK_RESULTS = ROOT / "bin" / "check_results.py"


def ac_base(**overrides):
    cfg = {
        "distance_metric": "pearson",
        "gene_counts": [50, 100],
        "methods": ["ward.D2", "average"],
        "bootstrap_replicates": 10,
        "seed": 1,
        "threads": 1,
        "min_cluster_size": 2,
        "k_range": [2, 4],
        "min_samples": 3,
    }
    cfg.update(overrides)
    return cfg


def write_samples(path, rows=None, extra_columns=None):
    if rows is None:
        rows = [
            ["S1", "control", "B1"],
            ["S2", "control", "B1"],
            ["S3", "treatment", "B2"],
            ["S4", "treatment", "B2"],
            ["S5", "control", "B2"],
        ]
    header = ["Sample names", "Condition", "Batch"]
    if extra_columns:
        header.extend(extra_columns)
    lines = ["\t".join(header)]
    for row in rows:
        lines.append("\t".join(str(x) for x in row))
    Path(path).write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
    return Path(path)


def minimal_cfg(samples, advanced_clustering=None, steps=None, models=None, **extra):
    counts_table = counts_table_for_samples(samples)
    cfg = {
        "species": "human",
        "organism": "human",
        "results_dir": "results",
        "samples": str(samples).replace("\\", "/"),
        "counts": {
            "dir": "counts_data",
            "suffix": ".txt",
            "table": str(counts_table).replace("\\", "/") if counts_table else None,
        },
        "models": models if models is not None else [{"name": "Condition", "slug": "condition"}],
    }
    if advanced_clustering is not None:
        cfg["advanced_clustering"] = copy.deepcopy(advanced_clustering)
    if steps is not None:
        cfg["steps"] = copy.deepcopy(steps)
    cfg.update(extra)
    return cfg


def base_plan_cfg(**extra):
    cfg = {
        "species": "human",
        "organism": "human",
        "results_dir": "results",
        "models": [{"name": "M1", "slug": "m1"}],
    }
    cfg.update(extra)
    return cfg


class AdvancedClusteringMetadataTests(unittest.TestCase):
    def test_resolve_defaults_and_valid_config(self):
        cfg, errs = resolve_advanced_clustering_config(ac_base())
        self.assertEqual(errs, [])
        self.assertEqual(cfg["distance_metric"], "pearson")
        self.assertEqual(cfg["gene_counts"], [50, 100])
        self.assertEqual(cfg["methods"], ["ward.D2", "average"])
        self.assertEqual(cfg["bootstrap_replicates"], 10)
        self.assertEqual(cfg["seed"], 1)
        self.assertEqual(cfg["threads"], 1)
        self.assertEqual(cfg["min_cluster_size"], 2)
        self.assertEqual(cfg["k_range"], [2, 4])
        self.assertIsNone(cfg["k"])
        self.assertIsNone(cfg["gene_count"])
        self.assertIsNone(cfg["override_reason"])
        self.assertEqual(cfg["subsets"], [])

        defaults, errs_defaults = resolve_advanced_clustering_config({})
        self.assertEqual(errs_defaults, [])
        for key, value in AC_DEFAULTS.items():
            self.assertEqual(defaults[key], value, key)

        cfg_manual, errs_manual = resolve_advanced_clustering_config(ac_base(
            k=3, gene_count=25, override_reason="known design",
            subsets=[
                {"name": "sub1", "model": "m1", "samples": ["S1", "S2"]},
                {"name": "sub2", "column": "Condition", "values": ["control"]},
                {"name": "empty", "samples": []},
            ],
        ))
        self.assertEqual(errs_manual, [])
        self.assertEqual(cfg_manual["k"], 3)
        self.assertEqual(cfg_manual["gene_count"], 25)
        self.assertEqual(cfg_manual["override_reason"], "known design")
        self.assertEqual(len(cfg_manual["subsets"]), 3)
        self.assertEqual(cfg_manual["subsets"][2]["samples"], [])

        all_metrics = [
            "pearson", "spearman", "euclidean", "manhattan", "canberra", "maximum"
        ]
        for metric in all_metrics:
            _, errs = resolve_advanced_clustering_config(ac_base(distance_metric=metric))
            self.assertEqual(errs, [], metric)
        for method in (
            "ward.D2", "ward.D", "single", "complete", "average",
            "mcquitty", "median", "centroid",
        ):
            _, errs = resolve_advanced_clustering_config(ac_base(methods=[method]))
            self.assertEqual(errs, [], method)

    def test_resolve_config_errors(self):
        cases = [
            ("not_mapping", "yes", "must be a mapping"),
            ("unknown_key", ac_base(unknown_key=1), "unknown"),
            ("bad_metric", ac_base(distance_metric="cosine"), "distance_metric"),
            ("gene_counts_empty", ac_base(gene_counts=[]), "gene_counts"),
            ("gene_counts_small", ac_base(gene_counts=[1]), "gene_counts"),
            ("gene_counts_duplicate", ac_base(gene_counts=[50, 50]), "duplicate"),
            ("gene_counts_bool", ac_base(gene_counts=[True]), "gene_counts"),
            ("methods_empty", ac_base(methods=[]), "methods"),
            ("bad_method", ac_base(methods=["magic"]), "methods"),
            ("methods_duplicate", ac_base(methods=["average", "average"]), "duplicate"),
            ("bootstrap_low", ac_base(bootstrap_replicates=1), "bootstrap_replicates"),
            ("seed_negative", ac_base(seed=-1), "seed"),
            ("threads_zero", ac_base(threads=0), "threads"),
            ("min_cluster_zero", ac_base(min_cluster_size=0), "min_cluster_size"),
            ("min_samples_low", ac_base(min_samples=2), "min_samples"),
            ("k_range_len", ac_base(k_range=[2]), "k_range"),
            ("k_range_order", ac_base(k_range=[5, 2]), "k_range"),
            ("k_range_min", ac_base(k_range=[1, 4]), "k_range"),
            ("k_low", ac_base(k=1), "`advanced_clustering.k`"),
            ("gene_count_low", ac_base(gene_count=1), "gene_count"),
            ("override_reason_blank", ac_base(override_reason="  "), "override_reason"),
            ("subsets_not_list", ac_base(subsets={"name": "x"}), "subsets"),
            ("subset_not_mapping", ac_base(subsets=["x"]), "subsets"),
            ("subset_missing_name", ac_base(subsets=[{"samples": ["S1"]}]), "name"),
            ("subset_bad_name", ac_base(subsets=[{"name": "bad name", "samples": ["S1"]}]), "name"),
            ("subset_reserved_name", ac_base(subsets=[{"name": "global", "samples": ["S1"]}]), "reserved"),
            ("subset_duplicate_name", ac_base(subsets=[
                {"name": "a", "samples": ["S1"]}, {"name": "a", "samples": ["S2"]}
            ]), "duplicated"),
            ("subset_unknown_key", ac_base(subsets=[{"name": "a", "samples": ["S1"], "x": 1}]), "unknown"),
            ("subset_both_selectors", ac_base(subsets=[
                {"name": "a", "samples": ["S1"], "column": "Condition", "values": ["control"]}
            ]), "not both"),
            ("subset_no_selector", ac_base(subsets=[{"name": "a"}]), "samples"),
            ("subset_bad_samples", ac_base(subsets=[{"name": "a", "samples": [1]}]), "samples"),
            ("subset_dup_samples", ac_base(subsets=[{"name": "a", "samples": ["S1", "S1"]}]), "duplicate"),
            ("subset_column_only", ac_base(subsets=[{"name": "a", "column": "Condition"}]), "values"),
            ("subset_values_empty", ac_base(subsets=[{"name": "a", "column": "Condition", "values": []}]), "values"),
            ("subset_values_bad", ac_base(subsets=[{"name": "a", "column": "Condition", "values": [True]}]), "values"),
        ]
        for label, raw, needle in cases:
            with self.subTest(case=label):
                _, errs = resolve_advanced_clustering_config(raw)
                self.assertTrue(errs, label)
                self.assertTrue(any(needle in e for e in errs), (label, errs))

    def test_subset_sample_filter(self):
        header = ["Sample names", "Condition", "Batch"]
        rows = [
            ["S1", "control", "B1"],
            ["S2", "control", "B2"],
            ["S3", "treatment", "B1"],
        ]
        ids, issues = subset_sample_filter(header, rows, {"samples": ["S3", "S1"]})
        self.assertEqual(ids, ["S3", "S1"])
        self.assertEqual(issues, [])
        ids, issues = subset_sample_filter(header, rows, {"samples": ["S1", "NOPE"]})
        self.assertEqual(ids, ["S1"])
        self.assertEqual(issues[0]["code"], "unknown_samples")
        ids, issues = subset_sample_filter(
            header, rows, {"column": "Condition", "values": ["control"]}
        )
        self.assertEqual(ids, ["S1", "S2"])
        self.assertEqual(issues, [])
        ids, issues = subset_sample_filter(
            header, rows, {"column": "Batch", "values": ["B9"]}
        )
        self.assertEqual(ids, [])
        self.assertEqual(issues[0]["code"], "empty_subset")
        ids, issues = subset_sample_filter(
            header, rows, {"column": "Nope", "values": ["x"]}
        )
        self.assertEqual(ids, [])
        self.assertEqual(issues[0]["code"], "missing_column")
        ids, issues = subset_sample_filter(header, rows, {"samples": []})
        self.assertEqual(ids, [])
        self.assertEqual(issues[0]["code"], "empty_subset")


class AdvancedClusteringConfigValidationTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.samples = write_samples(Path(self.tmp.name) / "samples.tsv")

    def test_configured_config_valid_with_subsets(self):
        cfg = minimal_cfg(
            self.samples,
            advanced_clustering=ac_base(subsets=[
                {"name": "ctrl", "model": "condition", "column": "Condition",
                 "values": ["control"]},
                {"name": "ids", "samples": ["S1", "S2"]},
            ]),
        )
        report = validate_workflow_config(cfg, ROOT)
        checks = {c["name"]: c["status"] for c in report["checks"]}
        self.assertEqual(checks["advanced_clustering_config"], "passed")
        self.assertEqual(checks["advanced_clustering_subsets"], "passed")
        self.assertEqual(report["warnings"], [])
        self.assertIn("advanced_clustering", report["effective_design"])

    def test_repo_config_without_block_remains_valid(self):
        base = yaml.safe_load((ROOT / "config" / "config.yaml").read_text(encoding="utf-8"))
        report = validate_workflow_config(copy.deepcopy(base), ROOT)
        checks = {c["name"]: c["status"] for c in report["checks"]}
        self.assertEqual(checks["advanced_clustering_config"], "passed")
        self.assertEqual(report["warnings"], [])

    def test_structural_errors(self):
        cases = [
            ("step_without_block",
             minimal_cfg(self.samples, steps={"advanced_clustering": True}),
             "no `advanced_clustering:` configuration block"),
            ("not_mapping",
             minimal_cfg(self.samples, advanced_clustering="yes"),
             "advanced_clustering"),
            ("unknown_key",
             minimal_cfg(self.samples, advanced_clustering=ac_base(unknown=1)),
             "unknown"),
            ("bad_metric",
             minimal_cfg(self.samples, advanced_clustering=ac_base(distance_metric="magic")),
             "distance_metric"),
            ("bad_method",
             minimal_cfg(self.samples, advanced_clustering=ac_base(methods=["magic"])),
             "methods"),
            ("bad_gene_counts",
             minimal_cfg(self.samples, advanced_clustering=ac_base(gene_counts=[1])),
             "gene_counts"),
            ("bad_k_range",
             minimal_cfg(self.samples, advanced_clustering=ac_base(k_range=[5, 2])),
             "k_range"),
            ("bad_bootstrap",
             minimal_cfg(self.samples, advanced_clustering=ac_base(bootstrap_replicates=1)),
             "bootstrap_replicates"),
            ("bad_threads",
             minimal_cfg(self.samples, advanced_clustering=ac_base(threads=0)),
             "threads"),
            ("unknown_subset_model",
             minimal_cfg(self.samples, advanced_clustering=ac_base(subsets=[
                 {"name": "sub", "model": "nope", "samples": ["S1"]}
             ])),
             "unknown model slug"),
            ("unknown_sample",
             minimal_cfg(self.samples, advanced_clustering=ac_base(subsets=[
                 {"name": "sub", "samples": ["NOPE"]}
             ])),
             "unknown sample"),
            ("missing_column",
             minimal_cfg(self.samples, advanced_clustering=ac_base(subsets=[
                 {"name": "sub", "column": "Nope", "values": ["x"]}
             ])),
             "not found in the samples table"),
            ("step_flag_not_bool",
             minimal_cfg(self.samples, advanced_clustering=ac_base(),
                         steps={"advanced_clustering": "yes"}),
             "steps.advanced_clustering"),
        ]
        for label, cfg, needle in cases:
            with self.subTest(case=label):
                with self.assertRaises(ValueError) as ctx:
                    validate_workflow_config(cfg, ROOT)
                self.assertIn(needle, str(ctx.exception))

    def test_subset_and_sample_warnings_are_explicit(self):
        cfg = minimal_cfg(
            self.samples,
            advanced_clustering=ac_base(
                k=2,
                subsets=[{"name": "empty", "column": "Condition", "values": ["absent"]}],
            ),
        )
        report = validate_workflow_config(cfg, ROOT)
        checks = {c["name"]: c["status"] for c in report["checks"]}
        self.assertEqual(checks["advanced_clustering_config"], "passed")
        self.assertEqual(checks["advanced_clustering_subsets"], "warning")
        codes = {w["code"] for w in report["warnings"]}
        self.assertIn("advanced_clustering_empty_subset", codes)
        self.assertIn("advanced_clustering_override_without_reason", codes)

        few = write_samples(
            Path(self.tmp.name) / "samples_few.tsv",
            rows=[["S1", "control", "B1"], ["S2", "treatment", "B2"]],
        )
        cfg_few = minimal_cfg(few, advanced_clustering=ac_base(min_samples=4))
        report_few = validate_workflow_config(cfg_few, ROOT)
        codes_few = {w["code"] for w in report_few["warnings"]}
        self.assertIn("advanced_clustering_too_few_samples", codes_few)
        checks_few = {c["name"]: c["status"] for c in report_few["checks"]}
        self.assertEqual(checks_few["advanced_clustering_subsets"], "warning")

        cfg_reason = minimal_cfg(
            self.samples,
            advanced_clustering=ac_base(k=2, override_reason="manual QC review"),
        )
        report_reason = validate_workflow_config(cfg_reason, ROOT)
        codes_reason = {w["code"] for w in report_reason["warnings"]}
        self.assertNotIn("advanced_clustering_override_without_reason", codes_reason)


class AdvancedClusteringAnalysisPlanTests(unittest.TestCase):
    def test_plan_default_not_configured(self):
        plan = build_analysis_plan(base_plan_cfg(), ROOT)
        self.assertFalse(plan["steps"]["advanced_clustering"]["enabled"])
        self.assertEqual(
            plan["skip_reasons"]["advanced_clustering"]["code"], "not_configured"
        )
        self.assertNotIn("advanced_clustering", plan["enabled_steps"])
        self.assertNotIn(
            "advanced_clustering/advanced_clustering.manifest.json",
            [x["path"] for x in plan["expected_outputs"]["top_manifests"]],
        )
        summary = plan_report_summary(plan)
        self.assertTrue(
            any(
                x["step"] == "advanced_clustering" and x["code"] == "not_configured"
                for x in summary["skipped_steps"]
            )
        )

    def test_plan_enabled_outputs_dependencies_and_flags(self):
        cfg = base_plan_cfg(advanced_clustering=ac_base())
        plan = build_analysis_plan(cfg, ROOT)
        self.assertTrue(plan["steps"]["advanced_clustering"]["enabled"])
        self.assertIn("advanced_clustering", plan["enabled_steps"])
        self.assertNotIn("advanced_clustering", plan["skip_reasons"])
        self.assertEqual(plan["steps"]["advanced_clustering"]["kind"], "analysis")
        self.assertEqual(plan["steps"]["advanced_clustering"]["scope"], "global")
        rels = plan["steps"]["advanced_clustering"]["results_outputs"]
        for rel in (
            "advanced_clustering/advanced_clustering.manifest.json",
            "advanced_clustering/advanced_clustering.html",
            "advanced_clustering/advanced_clustering_summary.tsv",
            "advanced_clustering/advanced_clustering_methods.tsv",
            "advanced_clustering/advanced_clustering_diagnostics.tsv",
        ):
            self.assertIn(rel, rels)
        top = [x["path"] for x in plan["expected_outputs"]["top_manifests"]]
        self.assertIn("advanced_clustering/advanced_clustering.manifest.json", top)
        self.assertIn("advanced_clustering", plan["dependencies"]["reports"])
        self.assertIn(
            "results/advanced_clustering/advanced_clustering.manifest.json",
            plan["steps"]["reports"]["inputs"],
        )
        self.assertIn("advanced_clustering", plan["dependencies"]["run_manifest"])
        self.assertIn("advanced_clustering", plan["dependencies"]["overview"])
        self.assertEqual(
            plan["inputs"]["advanced_clustering"]["distance_metric"], "pearson"
        )

        plan_off = build_analysis_plan(
            base_plan_cfg(advanced_clustering=ac_base(),
                          steps={"advanced_clustering": False}),
            ROOT,
        )
        self.assertFalse(plan_off["steps"]["advanced_clustering"]["enabled"])
        self.assertEqual(
            plan_off["skip_reasons"]["advanced_clustering"]["code"],
            "disabled_by_config",
        )
        plan_missing = build_analysis_plan(
            base_plan_cfg(steps={"advanced_clustering": True}), ROOT
        )
        self.assertFalse(plan_missing["steps"]["advanced_clustering"]["enabled"])
        self.assertEqual(
            plan_missing["skip_reasons"]["advanced_clustering"]["code"], "not_configured"
        )
        self.assertIn(
            "requires an explicit `advanced_clustering:`",
            plan_missing["skip_reasons"]["advanced_clustering"]["detail"],
        )
        plan_arab = build_analysis_plan(
            base_plan_cfg(organism="arabidopsis", species="arabidopsis",
                          advanced_clustering=ac_base()),
            ROOT,
        )
        self.assertTrue(plan_arab["steps"]["advanced_clustering"]["enabled"])

    def test_converter_default_snapshot_not_configured(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            xlsx = make_workbook(
                tmp / "params.xlsx",
                ["Sample names", "Condition"],
                [["s1", "control"], ["s2", "treatment"], ["s3", "control"],
                 ["s4", "treatment"]],
                basic_pairs=[("Species", "human"), ("Models to Test", "Condition")],
            )
            out = tmp / "config"
            r = subprocess.run(
                [sys.executable, str(CONVERTER), str(xlsx), "--out-dir", str(out)],
                cwd=ROOT, capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            cfg = yaml.safe_load((out / "config.yaml").read_text(encoding="utf-8"))
            self.assertNotIn("advanced_clustering", cfg)
            plan = json.loads((out / "analysis_plan.json").read_text(encoding="utf-8"))
            self.assertFalse(plan["steps"]["advanced_clustering"]["enabled"])
            self.assertEqual(
                plan["skip_reasons"]["advanced_clustering"]["code"], "not_configured"
            )

    def test_repo_plan_snapshot_has_advanced_clustering_not_configured(self):
        snapshot = load_repo_plan_fixture()
        self.assertIn("advanced_clustering", snapshot["steps"])
        self.assertFalse(snapshot["steps"]["advanced_clustering"]["enabled"])
        self.assertEqual(
            snapshot["skip_reasons"]["advanced_clustering"]["code"], "not_configured"
        )
        self.assertNotIn(
            "(advanced_clustering)",
            [x["label"] for x in snapshot["expected_outputs"]["top_manifests"]],
        )


class AdvancedClusteringCheckResultsTests(unittest.TestCase):
    def _module(self):
        spec = importlib.util.spec_from_file_location(
            "check_results_advanced_clustering", CHECK_RESULTS
        )
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        return mod

    def test_expected_from_config_and_manifest_scan(self):
        mod = self._module()
        cfg = {
            "species": "human",
            "organism": "human",
            "models": [{"name": "M1", "slug": "m1"}],
            "steps": {"modern_de": True, "advanced_clustering": True},
            "advanced_clustering": ac_base(),
        }
        _, top, _ = mod.expected_from_config(cfg)
        self.assertIn(
            ("(advanced_clustering)",
             "advanced_clustering/advanced_clustering.manifest.json"),
            top,
        )
        cfg_off = copy.deepcopy(cfg)
        cfg_off["steps"]["advanced_clustering"] = False
        _, top_off, _ = mod.expected_from_config(cfg_off)
        self.assertNotIn("(advanced_clustering)", [lbl for lbl, _ in top_off])
        cfg_noblock = copy.deepcopy(cfg)
        cfg_noblock.pop("advanced_clustering")
        _, top_noblock, _ = mod.expected_from_config(cfg_noblock)
        self.assertNotIn("(advanced_clustering)", [lbl for lbl, _ in top_noblock])

        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            res = tmp / "results"
            (res / "models").mkdir(parents=True)
            ac_dir = res / "advanced_clustering"
            (ac_dir / "global").mkdir(parents=True)
            files = {
                "advanced_clustering.html": "<html><body>ok</body></html>",
                "advanced_clustering_summary.tsv": "scope\tstatus\n",
                "advanced_clustering_methods.tsv": "key\tvalue\n",
                "advanced_clustering_diagnostics.tsv": "scope\tcode\n",
                "global/distance_matrix.tsv": "sample\tS1\nS1\t0\n",
                "global/dendrogram.nwk": "(S1:1,S2:1);\n",
                "global/branches.tsv": "node_id\tsupport_bp\n",
            }
            sizes = {}
            for rel, content in files.items():
                p = ac_dir / rel
                p.parent.mkdir(parents=True, exist_ok=True)
                p.write_text(content, encoding="utf-8")
                sizes[rel] = p.stat().st_size
            manifest = {
                "step": "advanced_clustering",
                "status": "ok",
                "files": list(files),
                "file_sizes": sizes,
            }
            (ac_dir / "advanced_clustering.manifest.json").write_text(
                json.dumps(manifest), encoding="utf-8"
            )
            r = subprocess.run(
                [sys.executable, str(CHECK_RESULTS), "--results", str(res)],
                capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            self.assertIn("(advanced_clustering)", r.stdout)

            (ac_dir / "global" / "stale.tsv").write_text("x\n", encoding="utf-8")
            r = subprocess.run(
                [sys.executable, str(CHECK_RESULTS), "--results", str(res)],
                capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 1)
            self.assertIn("not listed in manifest", r.stdout)
            (ac_dir / "global" / "stale.tsv").unlink()

            (ac_dir / "advanced_clustering.html").write_text(
                "<html><body>changed and longer content</body></html>",
                encoding="utf-8",
            )
            r = subprocess.run(
                [sys.executable, str(CHECK_RESULTS), "--results", str(res)],
                capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 1)
            self.assertIn("changed size", r.stdout)

            for rel, content in files.items():
                (ac_dir / rel).write_text(content, encoding="utf-8")
                sizes[rel] = (ac_dir / rel).stat().st_size
            (ac_dir / "advanced_clustering.manifest.json").write_text(
                json.dumps({**manifest, "file_sizes": sizes}), encoding="utf-8"
            )
            cfg_scan = {
                "species": "human",
                "organism": "human",
                "models": [{"name": "M1", "slug": "m1"}],
                "steps": {
                    "prepare": False, "de": False, "heatmaps": False,
                    "indetails": False, "kegg_viz": False, "enrichment": {},
                    "expression_profiles": {}, "summaries": False,
                    "wgcna": False, "modern_de": False, "enrichplot_viz": False,
                    "de_comparison": False, "run_manifest": False,
                    "cross_model": False, "annotation_coverage": False,
                    "qc": False, "reports": False, "gene_lookup": False,
                    "gene_families": False, "overview": False,
                    "dashboard": False, "publication": False,
                    "de_excel": False, "survival": False, "time_course": False,
                    "batch_sensitivity": False, "advanced_clustering": True,
                },
                "advanced_clustering": ac_base(),
            }
            cfg_path = tmp / "config.yaml"
            cfg_path.write_text(yaml.safe_dump(cfg_scan), encoding="utf-8")
            r = subprocess.run(
                [sys.executable, str(CHECK_RESULTS), "--results", str(res),
                 "--config", str(cfg_path)],
                capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            self.assertIn("(advanced_clustering)", r.stdout)
            (ac_dir / "advanced_clustering.manifest.json").unlink()
            r = subprocess.run(
                [sys.executable, str(CHECK_RESULTS), "--results", str(res),
                 "--config", str(cfg_path)],
                capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 1)
            self.assertIn("expected manifest missing", r.stdout)


class AdvancedClusteringWiringTests(unittest.TestCase):
    def test_rule_common_snakefile_reports_overview_and_run_manifest_wiring(self):
        snake = (ROOT / "Snakefile").read_text(encoding="utf-8")
        self.assertIn("advanced_clustering.smk", snake)
        self.assertIn("rule advanced_clustering_all:", snake)
        self.assertIn("advanced_clustering_targets()", snake)
        smk = (ROOT / "workflow" / "rules" / "advanced_clustering.smk").read_text(
            encoding="utf-8"
        )
        for needle in (
            "rule advanced_clustering:", "step_advanced_clustering.R",
            "advanced_clustering_b64", "advanced_clustering.manifest.json",
            "advanced_clustering.html", "benchmarks",
            "advanced_clustering_mem_mb",
        ):
            self.assertIn(needle, smk)
        common = (ROOT / "workflow" / "rules" / "common.smk").read_text(encoding="utf-8")
        for needle in (
            "def advanced_clustering_config_b64",
            "def advanced_clustering_targets",
            "def advanced_clustering_inputs",
            "advanced_clustering_targets()",
        ):
            self.assertIn(needle, common)
        reports = (ROOT / "workflow" / "rules" / "reports.smk").read_text(
            encoding="utf-8"
        )
        self.assertIn("advanced_clustering_manifest", reports)
        overview = (ROOT / "workflow" / "scripts" / "overview.py").read_text(
            encoding="utf-8"
        )
        self.assertIn('"path": "advanced_clustering/advanced_clustering.html"', overview)
        for lang in ("en", "ru"):
            catalog = json.loads(
                (ROOT / "workflow" / "scripts" / "locales" / f"{lang}.json").read_text(
                    encoding="utf-8"
                )
            )
            self.assertIn("seg.s616", catalog["messages"])
            self.assertIn("seg.s617", catalog["messages"])
        run_manifest = (ROOT / "workflow" / "scripts" / "run_manifest.py").read_text(
            encoding="utf-8"
        )
        self.assertIn("advanced_clustering.manifest.json", run_manifest)
        self.assertIn('"advanced_clustering"', run_manifest)
        bench = yaml.safe_load(
            (ROOT / "benchmarks" / "resource_defaults.yaml").read_text(encoding="utf-8")
        )
        self.assertIn("advanced_clustering", bench["defaults"])
        spec = bench["defaults"]["advanced_clustering"]
        self.assertEqual(spec["rule_file"], "workflow/rules/advanced_clustering.smk")
        self.assertEqual(spec["mem_mb"]["default"], 8000)

    def test_schema_scripts_docs_ci_and_offline_static(self):
        schema = yaml.safe_load(
            (ROOT / "workflow" / "schemas" / "config.schema.yaml").read_text(
                encoding="utf-8"
            )
        )
        self.assertIn("advanced_clustering", schema["properties"])
        ac_schema = schema["properties"]["advanced_clustering"]
        self.assertIn("advanced_clustering", schema["properties"]["steps"]["properties"])
        for key in (
            "distance_metric", "gene_counts", "methods", "bootstrap_replicates",
            "seed", "threads", "min_cluster_size", "k_range", "k", "gene_count",
            "override_reason", "min_samples", "subsets",
        ):
            self.assertIn(key, ac_schema["properties"], key)
        self.assertEqual(ac_schema["properties"]["distance_metric"]["enum"], [
            "pearson", "spearman", "euclidean", "manhattan", "canberra", "maximum"
        ])
        subset_props = ac_schema["properties"]["subsets"]["items"]["properties"]
        for key in ("name", "model", "description", "samples", "column", "values"):
            self.assertIn(key, subset_props, key)

        r_script = (ROOT / "workflow" / "scripts" / "advanced_clustering.R").read_text(
            encoding="utf-8"
        )
        step_script = (
            ROOT / "workflow" / "scripts" / "step_advanced_clustering.R"
        ).read_text(encoding="utf-8")
        self.assertIn("ac_html_escape <- function", r_script)
        for esc in ("&amp;", "&lt;", "&gt;", "&quot;", "&#39;"):
            self.assertIn(esc, r_script)
        for needle in (
            "ac_resolve_config", "ac_sample_distances", "ac_select_candidates",
            "ac_run_scope", "ac_bootstrap_support", "ac_to_newick",
            "ac_silhouette", "ac_mds_coordinates",
        ):
            self.assertIn(needle, r_script)
        self.assertIn("not a p-value", r_script)
        self.assertIn("stability", r_script)
        self.assertIn("advanced_clustering.manifest.json", step_script)
        self.assertIn("counts_modified", step_script)
        # Offline standalone HTML: no scripts, external assets or URLs.
        for forbidden in ("<script", "src=", "@import", "https://", "cdn."):
            self.assertNotIn(forbidden, r_script)
        cleaned = r_script.replace("http://www.w3.org/2000/svg", "")
        self.assertNotIn("http://", cleaned)

        ci_text = (ROOT / ".github" / "workflows" / "ci.yml").read_text(encoding="utf-8")
        self.assertIn("Rscript tests/test_advanced_clustering.R", ci_text)
        self.assertTrue((ROOT / "tests" / "test_advanced_clustering.R").exists())
        self.assertTrue((ROOT / "docs" / "advanced_clustering.md").exists())
        readme = (ROOT / "README.md").read_text(encoding="utf-8")
        self.assertIn("docs/advanced_clustering.md", readme)
        self.assertIn("advanced_clustering_all", readme)

    def test_run_manifest_ingests_advanced_clustering_warnings(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            res = tmp / "results"
            ac_dir = res / "advanced_clustering"
            ac_dir.mkdir(parents=True)
            manifest = {
                "step": "advanced_clustering",
                "status": "skipped",
                "warnings": [
                    {"code": "too_few_samples", "severity": "warning",
                     "message": "scope global skipped: too few samples"}
                ],
                "files": [],
                "file_sizes": {},
            }
            (ac_dir / "advanced_clustering.manifest.json").write_text(
                json.dumps(manifest), encoding="utf-8"
            )
            cfg = base_plan_cfg(steps={"advanced_clustering": True},
                                advanced_clustering=ac_base())
            plan = build_analysis_plan(cfg, ROOT)
            result = collect_warnings_and_fallbacks(tmp, cfg, plan, None, res)
            codes = {
                w.get("code") for w in result["warnings"] if isinstance(w, dict)
            }
            self.assertIn("too_few_samples", codes)
            self.assertIn("advanced_clustering_all_scopes_skipped", codes)


if __name__ == "__main__":
    unittest.main()
