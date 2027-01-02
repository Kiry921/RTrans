import copy
import importlib.util
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import yaml

from helpers import ROOT, counts_table_for_samples, load_repo_plan_fixture

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
from analysis_plan import build_analysis_plan, plan_report_summary  # noqa: E402
from bias_diagnostics_metadata import (  # noqa: E402
    assign_bins,
    resolve_bias_diagnostics_config,
    validate_transcript_lengths_table,
)
from config_validation import validate_workflow_config  # noqa: E402
from run_manifest import collect_warnings_and_fallbacks  # noqa: E402

CHECK_RESULTS = ROOT / "bin" / "check_results.py"


def write_samples(path, rows=None):
    rows = rows or [
        ["s1", "control"], ["s2", "control"],
        ["s3", "treatment"], ["s4", "treatment"],
    ]
    header = "Sample names\tCondition\n"
    body = "".join("\t".join(r) + "\n" for r in rows)
    Path(path).write_text(header + body, encoding="utf-8", newline="\n")
    return Path(path)


def write_lengths(path, n=60, gene_prefix="G", start=450.0, end=8500.0):
    lines = ["gene_id\ttranscript_length\tnote"]
    for i in range(1, n + 1):
        frac = (i - 1) / max(1, n - 1)
        # Geometric spacing so log2 lengths are distinct across bins.
        length = round(start * ((end / start) ** frac), 4)
        lines.append(f"{gene_prefix}{i:03d}\t{length}\tok")
    Path(path).write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
    return Path(path)


def bias_base(path, **overrides):
    cfg = {
        "transcript_lengths": {
            "source": "user_tsv", "path": str(path).replace("\\", "/"),
            "gene_column": "gene_id", "length_column": "transcript_length",
        },
        "expression_level": {"pseudocount": 1.0},
        "binning": {"n_bins": 5, "method": "quantile", "min_genes_per_bin": 2},
        "diagnostics": {
            "min_genes": 20, "min_bins": 3, "min_genes_per_bin": 2,
            "confounding_alpha": 0.05, "confounding_threshold": 0.3,
            "padj_threshold": 0.05, "lfc_threshold": 1.0, "plots": False,
        },
        "logfc_adjustment": {
            "enabled": False, "strength": 0.5, "mode": "fit",
            "bad_fit_policy": "ignore", "min_fit_genes": 10,
            "min_fit_r2": 0.05, "max_fit_pvalue": 0.05,
        },
    }
    for key, value in overrides.items():
        cfg[key] = value
    return cfg


def minimal_cfg(samples, bias=None, steps=None, models=None, **extra):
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
    if bias is not None:
        cfg["bias_diagnostics"] = copy.deepcopy(bias)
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


class BiasMetadataTests(unittest.TestCase):
    def test_resolve_config_defaults_and_errors(self):
        cfg = {
            "transcript_lengths": {"source": "user_tsv", "path": "lengths.tsv"},
            "binning": {"n_bins": 5, "min_genes_per_bin": 2},
            "diagnostics": {"min_genes": 20, "min_bins": 3, "min_genes_per_bin": 2},
            "logfc_adjustment": {"enabled": False},
        }
        res, errs = resolve_bias_diagnostics_config(cfg)
        self.assertEqual(errs, [])
        self.assertEqual(res["transcript_lengths"]["gene_column"], "gene_id")
        self.assertEqual(res["transcript_lengths"]["length_column"], "transcript_length")
        self.assertEqual(res["diagnostics"]["min_genes"], 20)
        self.assertFalse(res["logfc_adjustment"]["enabled"])
        self.assertEqual(res["logfc_adjustment"]["strength"], 1.0)
        self.assertEqual(res["logfc_adjustment"]["mode"], "fit")
        res_force, errs_force = resolve_bias_diagnostics_config({
            **cfg,
            "logfc_adjustment": {
                "enabled": True, "strength": 0.5, "mode": "force",
                "forced_slope": 0.4, "forced_intercept": 0.1,
            },
        })
        self.assertEqual(errs_force, [])
        self.assertEqual(res_force["logfc_adjustment"]["forced_slope"], 0.4)
        self.assertEqual(res_force["logfc_adjustment"]["forced_intercept"], 0.1)

        cases = [
            ("not_mapping", "yes", "must be a mapping"),
            ("missing_tl", {}, "transcript_lengths"),
            ("unknown_top", {**cfg, "unknown_key": 1}, "unknown"),
            ("missing_path", {
                **cfg, "transcript_lengths": {"source": "user_tsv"},
            }, "path"),
            ("path_with_annotation", {
                **cfg,
                "transcript_lengths": {
                    "source": "organism_annotation", "path": "x.tsv",
                },
            }, "only valid with source='user_tsv'"),
            ("user_with_annotation_table", {
                **cfg,
                "transcript_lengths": {
                    "source": "user_tsv", "path": "x.tsv",
                    "annotation_table": "y.tsv",
                },
            }, "annotation_table"),
            ("invalid_source", {
                **cfg, "transcript_lengths": {"source": "magic"},
            }, "source"),
            ("strength_high", {
                **cfg, "logfc_adjustment": {"enabled": True, "strength": 1.5},
            }, "strength"),
            ("strength_negative", {
                **cfg, "logfc_adjustment": {"enabled": True, "strength": -0.1},
            }, "strength"),
            ("strength_bool", {
                **cfg, "logfc_adjustment": {"enabled": True, "strength": True},
            }, "strength"),
            ("bad_policy", {
                **cfg, "logfc_adjustment": {"enabled": True, "bad_fit_policy": "magic"},
            }, "bad_fit_policy"),
            ("fit_with_forced_slope", {
                **cfg, "logfc_adjustment": {
                    "enabled": True, "mode": "fit", "forced_slope": 0.2,
                },
            }, "conflicting forced-fit"),
            ("fit_with_forced_intercept", {
                **cfg, "logfc_adjustment": {
                    "enabled": True, "mode": "fit", "forced_intercept": 0.1,
                },
            }, "conflicting forced-fit"),
            ("force_missing_slope", {
                **cfg, "logfc_adjustment": {
                    "enabled": True, "mode": "force", "forced_intercept": 0.1,
                },
            }, "forced_slope"),
            ("force_missing_intercept", {
                **cfg, "logfc_adjustment": {
                    "enabled": True, "mode": "force", "forced_slope": 0.2,
                },
            }, "forced_intercept"),
            ("bad_mode", {
                **cfg, "logfc_adjustment": {"enabled": True, "mode": "magic"},
            }, "mode"),
            ("n_bins_low", {
                **cfg, "binning": {"n_bins": 1},
            }, "n_bins"),
            ("min_bins_gt_n_bins", {
                **cfg,
                "binning": {"n_bins": 3},
                "diagnostics": {"min_genes": 20, "min_bins": 5},
            }, "min_bins"),
            ("min_genes_too_small", {
                **cfg,
                "binning": {"n_bins": 5, "min_genes_per_bin": 5},
                "diagnostics": {"min_genes": 10, "min_bins": 3},
            }, "too small"),
            ("pseudocount_negative", {
                **cfg, "expression_level": {"pseudocount": -1},
            }, "pseudocount"),
            ("unknown_binning", {
                **cfg, "binning": {"n_bins": 5, "unknown": 1},
            }, "unknown"),
            ("unknown_adjustment", {
                **cfg, "logfc_adjustment": {"enabled": True, "unknown": 1},
            }, "unknown"),
        ]
        for label, raw, needle in cases:
            with self.subTest(case=label):
                _, errs = resolve_bias_diagnostics_config(raw)
                self.assertTrue(errs, label)
                self.assertTrue(any(needle in e for e in errs), (label, errs))

    def test_assign_bins_deterministic_and_errors(self):
        values = [float(i) for i in range(100)]
        out1 = assign_bins(values, n_bins=5, method="quantile",
                           min_bins=3, min_genes_per_bin=2)
        out2 = assign_bins(values, n_bins=5, method="quantile",
                           min_bins=3, min_genes_per_bin=2)
        self.assertEqual(out1["errors"], [])
        self.assertEqual(out1["bins"], out2["bins"])
        self.assertEqual(out1["breaks"], out2["breaks"])
        self.assertEqual(len(out1["breaks"]), 6)
        self.assertEqual(sum(out1["counts"].values()), 100)
        equal = assign_bins(values, n_bins=4, method="equal_width",
                            min_bins=2, min_genes_per_bin=1)
        self.assertEqual(equal["errors"], [])
        const = assign_bins([1.0] * 20, n_bins=5, method="quantile",
                            min_bins=3, min_genes_per_bin=1)
        self.assertTrue(any("too few bins" in e for e in const["errors"]))
        too_few_per_bin = assign_bins(values, n_bins=5, method="quantile",
                                      min_bins=3, min_genes_per_bin=30)
        self.assertTrue(any("too few genes" in e for e in too_few_per_bin["errors"]))

    def test_validate_transcript_lengths_table(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            good = write_lengths(tmp / "lengths.tsv")
            res = validate_transcript_lengths_table(
                good, n_bins=5, method="quantile", min_genes=20,
                min_bins=3, min_genes_per_bin=2,
            )
            self.assertTrue(res["ok"], res["errors"])
            self.assertEqual(res["summary"]["n_valid_genes"], 60)
            self.assertEqual(res["summary"]["n_bins_observed"], 5)

            cases = [
                ("missing_file", tmp / "nope.tsv", {}, "not found"),
                ("missing_column", None, {"gene_column": "no_such"}, "missing gene column"),
                ("too_few_genes", None, {"min_genes": 200}, "too few valid genes"),
                ("too_few_bins", None, {"min_bins": 8, "min_genes_per_bin": 1},
                 "too few bins"),
                ("too_few_per_bin", None, {"min_genes_per_bin": 30}, "too few genes"),
            ]
            for label, path, kwargs, needle in cases:
                with self.subTest(case=label):
                    p = path if path is not None else good
                    opts = {"n_bins": 5, "method": "quantile", "min_genes": 20,
                            "min_bins": 3, "min_genes_per_bin": 2}
                    opts.update(kwargs)
                    r = validate_transcript_lengths_table(p, **opts)
                    self.assertFalse(r["ok"], label)
                    self.assertTrue(any(needle in e for e in r["errors"]),
                                    (label, r["errors"]))

            raw = good.read_text(encoding="utf-8").splitlines()
            dup = tmp / "dup.tsv"
            dup.write_text("\n".join(raw + [raw[1]]) + "\n", encoding="utf-8")
            r = validate_transcript_lengths_table(dup, min_genes=20, min_bins=3,
                                                  min_genes_per_bin=2)
            self.assertTrue(any("duplicate gene" in e for e in r["errors"]), r["errors"])

            missing = tmp / "missing.tsv"
            lines = raw[:]
            lines[1] = "\t".join(["NA", lines[1].split("\t")[1], "ok"])
            missing.write_text("\n".join(lines) + "\n", encoding="utf-8")
            r = validate_transcript_lengths_table(missing, min_genes=20, min_bins=3,
                                                  min_genes_per_bin=2)
            self.assertTrue(any("missing/empty gene ID" in e for e in r["errors"]), r["errors"])

            nonpos = tmp / "nonpos.tsv"
            lines = raw[:]
            parts = lines[1].split("\t")
            parts[1] = "0"
            lines[1] = "\t".join(parts)
            nonpos.write_text("\n".join(lines) + "\n", encoding="utf-8")
            r = validate_transcript_lengths_table(nonpos, min_genes=20, min_bins=3,
                                                  min_genes_per_bin=2)
            self.assertTrue(any("non-positive" in e for e in r["errors"]), r["errors"])

            invalid = tmp / "invalid.tsv"
            lines = raw[:]
            parts = lines[1].split("\t")
            parts[1] = "not_a_number"
            lines[1] = "\t".join(parts)
            invalid.write_text("\n".join(lines) + "\n", encoding="utf-8")
            r = validate_transcript_lengths_table(invalid, min_genes=20, min_bins=3,
                                                  min_genes_per_bin=2)
            self.assertTrue(any("missing/non-numeric" in e for e in r["errors"]), r["errors"])


class BiasConfigValidationTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.dir = Path(self.tmp.name)
        self.samples = write_samples(self.dir / "samples.tsv")
        self.lengths = write_lengths(self.dir / "lengths.tsv")

    def test_configured_valid_and_repo_default_valid(self):
        cfg = minimal_cfg(self.samples, bias=bias_base(self.lengths))
        report = validate_workflow_config(cfg, ROOT)
        checks = {c["name"]: c["status"] for c in report["checks"]}
        self.assertEqual(checks["bias_diagnostics_config"], "passed")
        self.assertEqual(checks["bias_diagnostics_inputs"], "passed")
        self.assertEqual(report["warnings"], [])
        self.assertIn("bias_diagnostics", report["effective_design"])

        plus = minimal_cfg(self.samples, bias=bias_base(
            self.lengths,
            logfc_adjustment={
                "enabled": True, "strength": 0.5, "mode": "fit",
                "bad_fit_policy": "ignore", "min_fit_genes": 10,
                "min_fit_r2": 0.05, "max_fit_pvalue": 0.05,
            },
        ))
        report_adj = validate_workflow_config(plus, ROOT)
        checks_adj = {c["name"]: c["status"] for c in report_adj["checks"]}
        self.assertEqual(checks_adj["bias_diagnostics_config"], "passed")
        self.assertEqual(report_adj["warnings"], [])

        force = minimal_cfg(self.samples, bias=bias_base(
            self.lengths,
            logfc_adjustment={
                "enabled": True, "strength": 0.5, "mode": "force",
                "forced_slope": 0.4, "forced_intercept": 0.1,
            },
        ))
        report_force = validate_workflow_config(force, ROOT)
        self.assertEqual(
            {c["name"]: c["status"] for c in report_force["checks"]}["bias_diagnostics_config"],
            "passed",
        )

        base = yaml.safe_load((ROOT / "config" / "config.yaml").read_text(encoding="utf-8"))
        report_repo = validate_workflow_config(copy.deepcopy(base), ROOT)
        self.assertEqual(
            {c["name"]: c["status"] for c in report_repo["checks"]}["bias_diagnostics_config"],
            "passed",
        )
        self.assertEqual(report_repo["warnings"], [])

    def test_organism_annotation_source(self):
        root = self.dir / "project_root"
        (root / "workflow" / "schemas").mkdir(parents=True, exist_ok=True)
        (root / "workflow" / "organisms.yaml").write_text(
            (ROOT / "workflow" / "organisms.yaml").read_text(encoding="utf-8"),
            encoding="utf-8",
        )
        (root / "workflow" / "schemas" / "config.schema.yaml").write_text(
            (ROOT / "workflow" / "schemas" / "config.schema.yaml").read_text(
                encoding="utf-8"
            ),
            encoding="utf-8",
        )
        ann_cache = root / "resources" / "annotation_cache" / "hsa"
        ann_cache.mkdir(parents=True)
        table = write_lengths(ann_cache / "transcript_lengths.tsv")
        cfg = minimal_cfg(self.samples, bias=bias_base(
            None, transcript_lengths={"source": "organism_annotation"},
        ))
        report = validate_workflow_config(cfg, root)
        self.assertEqual(
            {c["name"]: c["status"] for c in report["checks"]}["bias_diagnostics_inputs"],
            "passed",
        )
        self.assertTrue(table.exists())

        explicit = write_lengths(self.dir / "explicit_lengths.tsv")
        cfg_exp = minimal_cfg(self.samples, bias=bias_base(
            None,
            transcript_lengths={
                "source": "organism_annotation",
                "annotation_table": str(explicit).replace("\\", "/"),
            },
        ))
        report_exp = validate_workflow_config(cfg_exp, ROOT)
        self.assertEqual(
            {c["name"]: c["status"] for c in report_exp["checks"]}["bias_diagnostics_inputs"],
            "passed",
        )

        cfg_missing = minimal_cfg(self.samples, bias=bias_base(
            None, transcript_lengths={"source": "organism_annotation"},
        ))
        with self.assertRaises(ValueError) as ctx:
            validate_workflow_config(cfg_missing, ROOT)
        self.assertIn("no transcript-length table", str(ctx.exception))

    def test_structural_and_table_errors(self):
        def bad_lengths(name, content):
            p = self.dir / name
            p.write_text(content, encoding="utf-8")
            return p

        dup_lines = (self.lengths.read_text(encoding="utf-8").splitlines())
        dup = bad_lengths("dup_lengths.tsv", "\n".join(dup_lines + [dup_lines[1]]) + "\n")
        missing_id_lines = dup_lines[:]
        parts = missing_id_lines[1].split("\t")
        parts[0] = "NA"
        missing_id_lines[1] = "\t".join(parts)
        missing_id = bad_lengths("missing_id_lengths.tsv",
                                 "\n".join(missing_id_lines) + "\n")
        nonpos_lines = dup_lines[:]
        parts = nonpos_lines[1].split("\t")
        parts[1] = "0"
        nonpos_lines[1] = "\t".join(parts)
        nonpos = bad_lengths("nonpos_lengths.tsv", "\n".join(nonpos_lines) + "\n")
        short = write_lengths(self.dir / "short_lengths.tsv", n=5)

        cases = [
            ("step_without_block",
             minimal_cfg(self.samples, steps={"bias_diagnostics": True}),
             "no `bias_diagnostics:` configuration block"),
            ("missing_transcript_lengths",
             minimal_cfg(self.samples, bias={"diagnostics": {}}),
             "transcript_lengths"),
            ("unknown_key",
             minimal_cfg(self.samples, bias=bias_base(self.lengths, unknown_key=1)),
             "unknown"),
            ("missing_path",
             minimal_cfg(self.samples, bias=bias_base(
                 None, transcript_lengths={"source": "user_tsv"},
             )),
             "path"),
            ("missing_file",
             minimal_cfg(self.samples, bias=bias_base(self.dir / "nope.tsv")),
             "not found"),
            ("duplicate_genes",
             minimal_cfg(self.samples, bias=bias_base(dup)),
             "duplicate gene"),
            ("missing_genes",
             minimal_cfg(self.samples, bias=bias_base(missing_id)),
             "missing/empty gene ID"),
            ("nonpositive_lengths",
             minimal_cfg(self.samples, bias=bias_base(nonpos)),
             "non-positive"),
            ("too_few_genes",
             minimal_cfg(self.samples, bias=bias_base(short)),
             "too few valid genes"),
            ("forced_fit_conflict",
             minimal_cfg(self.samples, bias=bias_base(
                 self.lengths,
                 logfc_adjustment={
                     "enabled": True, "mode": "fit", "forced_slope": 0.2,
                 },
             )),
             "conflicting forced-fit"),
            ("force_missing_intercept",
             minimal_cfg(self.samples, bias=bias_base(
                 self.lengths,
                 logfc_adjustment={
                     "enabled": True, "mode": "force", "forced_slope": 0.2,
                 },
             )),
             "forced_intercept"),
            ("invalid_strength",
             minimal_cfg(self.samples, bias=bias_base(
                 self.lengths, logfc_adjustment={"enabled": True, "strength": 1.5},
             )),
             "strength"),
            ("step_flag_not_bool",
             minimal_cfg(self.samples, bias=bias_base(self.lengths),
                         steps={"bias_diagnostics": "yes"}),
             "steps.bias_diagnostics"),
        ]
        for label, cfg, needle in cases:
            with self.subTest(case=label):
                with self.assertRaises(ValueError) as ctx:
                    validate_workflow_config(cfg, ROOT)
                self.assertIn(needle, str(ctx.exception))


class BiasAnalysisPlanTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.dir = Path(cls.tmp.name)
        cls.lengths = write_lengths(cls.dir / "lengths.tsv")

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_plan_default_not_configured(self):
        plan = build_analysis_plan(base_plan_cfg(), ROOT)
        self.assertFalse(plan["steps"]["bias_diagnostics"]["enabled"])
        self.assertEqual(plan["skip_reasons"]["bias_diagnostics"]["code"], "not_configured")
        self.assertNotIn("bias_diagnostics", plan["enabled_steps"])
        self.assertNotIn(
            "bias_diagnostics/bias_diagnostics.manifest.json",
            [x["path"] for x in plan["expected_outputs"]["top_manifests"]],
        )
        summary = plan_report_summary(plan)
        self.assertTrue(any(x["step"] == "bias_diagnostics" and x["code"] == "not_configured"
                            for x in summary["skipped_steps"]))

    def test_plan_enabled_outputs_dependencies_and_branch(self):
        cfg = base_plan_cfg(bias_diagnostics=bias_base(self.lengths))
        plan = build_analysis_plan(cfg, ROOT)
        st = plan["steps"]["bias_diagnostics"]
        self.assertTrue(st["enabled"])
        self.assertIn("bias_diagnostics", plan["enabled_steps"])
        self.assertNotIn("bias_diagnostics", plan["skip_reasons"])
        self.assertEqual(st["kind"], "analysis")
        self.assertEqual(st["scope"], "global")
        for rel in (
            "bias_diagnostics/bias_diagnostics.manifest.json",
            "bias_diagnostics/bias_diagnostics.html",
            "bias_diagnostics/bias_diagnostics_gene_lengths.tsv",
            "bias_diagnostics/bias_diagnostics_expression.tsv",
            "bias_diagnostics/bias_diagnostics_bins.tsv",
            "bias_diagnostics/bias_diagnostics_associations.tsv",
            "bias_diagnostics/bias_diagnostics_group_confounding.tsv",
            "bias_diagnostics/bias_diagnostics_group_bins.tsv",
            "bias_diagnostics/bias_diagnostics_models.tsv",
            "bias_diagnostics/bias_diagnostics_diagnostics.tsv",
            "bias_diagnostics/bias_diagnostics_methods.tsv",
        ):
            self.assertIn(rel, st["results_outputs"])
        self.assertNotIn(
            "bias_diagnostics/transcript_length_adjusted/branch_manifest.json",
            st["results_outputs"],
        )
        top = [x["path"] for x in plan["expected_outputs"]["top_manifests"]]
        self.assertIn("bias_diagnostics/bias_diagnostics.manifest.json", top)
        self.assertIn("bias_diagnostics", plan["dependencies"]["reports"])
        self.assertIn("results/bias_diagnostics/bias_diagnostics.manifest.json",
                      plan["steps"]["reports"]["inputs"])
        self.assertIn("bias_diagnostics", plan["dependencies"]["run_manifest"])
        self.assertIn("modern_de", plan["dependencies"]["bias_diagnostics"])
        self.assertIn("results/models/m1/modern/modern_de.manifest.json",
                      plan["steps"]["bias_diagnostics"]["inputs"])
        self.assertIn("lengths.tsv",
                      plan["inputs"]["bias_diagnostics"]["transcript_lengths"]["path"])
        self.assertEqual(plan["inputs"]["bias_diagnostics"]["logfc_adjustment"]["enabled"], False)

        # Path must be declared as an input in the plan.
        self.assertTrue(
            any(str(p).replace("\\", "/").endswith("lengths.tsv")
                for p in plan["steps"]["bias_diagnostics"]["inputs"]),
            plan["steps"]["bias_diagnostics"]["inputs"],
        )

        cfg_adj = base_plan_cfg(bias_diagnostics=bias_base(
            self.lengths,
            logfc_adjustment={"enabled": True, "strength": 0.5, "mode": "fit"},
        ))
        plan_adj = build_analysis_plan(cfg_adj, ROOT)
        rels_adj = plan_adj["steps"]["bias_diagnostics"]["results_outputs"]
        self.assertIn("bias_diagnostics/bias_diagnostics_adjustment_summary.tsv", rels_adj)
        self.assertIn(
            "bias_diagnostics/transcript_length_adjusted/branch_manifest.json",
            rels_adj,
        )

        plan_off = build_analysis_plan(
            base_plan_cfg(bias_diagnostics=bias_base(self.lengths),
                          steps={"bias_diagnostics": False}),
            ROOT,
        )
        self.assertFalse(plan_off["steps"]["bias_diagnostics"]["enabled"])
        self.assertEqual(plan_off["skip_reasons"]["bias_diagnostics"]["code"],
                         "disabled_by_config")

        plan_missing = build_analysis_plan(
            base_plan_cfg(steps={"bias_diagnostics": True}), ROOT
        )
        self.assertFalse(plan_missing["steps"]["bias_diagnostics"]["enabled"])
        self.assertEqual(plan_missing["skip_reasons"]["bias_diagnostics"]["code"],
                         "not_configured")
        self.assertIn("requires an explicit `bias_diagnostics:`",
                      plan_missing["skip_reasons"]["bias_diagnostics"]["detail"])

        plan_arab = build_analysis_plan(
            base_plan_cfg(organism="arabidopsis", species="arabidopsis",
                          bias_diagnostics=bias_base(self.lengths)),
            ROOT,
        )
        self.assertTrue(plan_arab["steps"]["bias_diagnostics"]["enabled"])

    def test_repo_plan_snapshot_has_bias_not_configured(self):
        snapshot = load_repo_plan_fixture()
        self.assertIn("bias_diagnostics", snapshot["steps"])
        self.assertFalse(snapshot["steps"]["bias_diagnostics"]["enabled"])
        self.assertEqual(snapshot["skip_reasons"]["bias_diagnostics"]["code"],
                         "not_configured")
        self.assertIn("bias_diagnostics", snapshot["inputs"])


class BiasCheckResultsTests(unittest.TestCase):
    def _module(self):
        spec = importlib.util.spec_from_file_location(
            "check_results_bias_diagnostics", CHECK_RESULTS
        )
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        return mod

    def test_expected_from_config_and_manifest_scan(self):
        mod = self._module()
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            lengths = write_lengths(tmp / "lengths.tsv")
            cfg = {
                "species": "human",
                "organism": "human",
                "models": [{"name": "M1", "slug": "m1"}],
                "steps": {"modern_de": True, "bias_diagnostics": True},
                "bias_diagnostics": bias_base(lengths),
            }
            _, top, _ = mod.expected_from_config(cfg)
            self.assertIn(
                ("(bias_diagnostics)", "bias_diagnostics/bias_diagnostics.manifest.json"),
                top,
            )
            cfg_off = copy.deepcopy(cfg)
            cfg_off["steps"]["bias_diagnostics"] = False
            _, top_off, _ = mod.expected_from_config(cfg_off)
            self.assertNotIn("(bias_diagnostics)", [lbl for lbl, _ in top_off])
            cfg_nob = copy.deepcopy(cfg)
            cfg_nob.pop("bias_diagnostics")
            _, top_nob, _ = mod.expected_from_config(cfg_nob)
            self.assertNotIn("(bias_diagnostics)", [lbl for lbl, _ in top_nob])

            res = tmp / "results"
            (res / "models").mkdir(parents=True)
            bd_dir = res / "bias_diagnostics"
            branch = bd_dir / "transcript_length_adjusted" / "models" / "m1"
            branch.mkdir(parents=True)
            files = {
                "bias_diagnostics.html": "<html><body>ok</body></html>",
                "bias_diagnostics_gene_lengths.tsv": "gene_id\ttranscript_length\n",
                "bias_diagnostics_expression.tsv": "gene_id\tmean_log2_cpm\n",
                "bias_diagnostics_bins.tsv": "model\tbin\n",
                "bias_diagnostics_associations.tsv": "model\tmethod\n",
                "transcript_length_adjusted/branch_manifest.json": "{}",
                "transcript_length_adjusted/models/m1/limma_voom_logfc_adjusted.tsv":
                    "gene_id\tadjusted_logFC\n",
            }
            sizes = {}
            for rel, content in files.items():
                p = bd_dir / rel
                p.write_text(content, encoding="utf-8")
                sizes[rel] = p.stat().st_size
            manifest = {
                "step": "bias_diagnostics",
                "status": "ok",
                "counts_modified": False,
                "default_de_modified": False,
                "files": list(files),
                "file_sizes": sizes,
                "adjusted_branch": {
                    "enabled": True,
                    "variant": "transcript_length_adjusted",
                    "exploratory": True,
                    "status": "ok",
                },
            }
            (bd_dir / "bias_diagnostics.manifest.json").write_text(
                json.dumps(manifest), encoding="utf-8"
            )
            r = subprocess.run(
                [sys.executable, str(CHECK_RESULTS), "--results", str(res)],
                capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            self.assertIn("(bias_diagnostics)", r.stdout)

            # stale/foreign file detection (including nested branch dir)
            (bd_dir / "stale.tsv").write_text("x\n", encoding="utf-8")
            r = subprocess.run(
                [sys.executable, str(CHECK_RESULTS), "--results", str(res)],
                capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 1)
            self.assertIn("not listed in manifest", r.stdout)
            (bd_dir / "stale.tsv").unlink()

            # missing branch file listed in manifest
            (branch / "limma_voom_logfc_adjusted.tsv").unlink()
            r = subprocess.run(
                [sys.executable, str(CHECK_RESULTS), "--results", str(res)],
                capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 1)
            self.assertIn("manifest files missing", r.stdout)
            (branch / "limma_voom_logfc_adjusted.tsv").write_text(
                files["transcript_length_adjusted/models/m1/limma_voom_logfc_adjusted.tsv"],
                encoding="utf-8",
            )
            sizes = {}
            for rel in files:
                sizes[rel] = (bd_dir / rel).stat().st_size
            manifest["file_sizes"] = sizes
            (bd_dir / "bias_diagnostics.manifest.json").write_text(
                json.dumps(manifest), encoding="utf-8"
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
                    "batch_sensitivity": False, "bias_diagnostics": True,
                },
                "bias_diagnostics": bias_base(lengths),
            }
            cfg_path = tmp / "config.yaml"
            cfg_path.write_text(yaml.safe_dump(cfg_scan), encoding="utf-8")
            r = subprocess.run(
                [sys.executable, str(CHECK_RESULTS), "--results", str(res),
                 "--config", str(cfg_path)],
                capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            self.assertIn("(bias_diagnostics)", r.stdout)
            (bd_dir / "bias_diagnostics.manifest.json").unlink()
            r = subprocess.run(
                [sys.executable, str(CHECK_RESULTS), "--results", str(res),
                 "--config", str(cfg_path)],
                capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 1)
            self.assertIn("expected manifest missing", r.stdout)


class BiasRunManifestTests(unittest.TestCase):
    def test_warnings_and_branch_guards_ingested(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            root = tmp / "project"
            root.mkdir()
            res = root / "results"
            bd_dir = res / "bias_diagnostics"
            bd_dir.mkdir(parents=True)
            manifest = {
                "step": "bias_diagnostics",
                "status": "ok_with_warnings",
                "counts_modified": False,
                "default_de_modified": False,
                "warnings": [{
                    "code": "bias_length_logfc_association_detected",
                    "severity": "warning",
                    "message": "transcript length associated with logFC",
                }],
                "adjusted_branch": {
                    "enabled": True,
                    "variant": "transcript_length_adjusted",
                    "exploratory": True,
                    "status": "skipped_bad_fit",
                    "reason": "bad_fit:non_significant_fit",
                },
            }
            (bd_dir / "bias_diagnostics.manifest.json").write_text(
                json.dumps(manifest), encoding="utf-8"
            )
            out = collect_warnings_and_fallbacks(
                root, {"reporting": {}}, {"skip_reasons": {}}, None, res
            )
            codes = {w["code"] for w in out["warnings"]}
            self.assertIn("bias_length_logfc_association_detected", codes)
            self.assertIn("bias_diagnostics_adjusted_skipped", codes)
            sources = {w["source"] for w in out["warnings"]}
            self.assertIn("bias_diagnostics", sources)

            bad = dict(manifest)
            bad["counts_modified"] = True
            bad["default_de_modified"] = True
            bad["adjusted_branch"] = {
                "enabled": True,
                "variant": "wrong_variant",
                "exploratory": False,
                "status": "ok",
            }
            (bd_dir / "bias_diagnostics.manifest.json").write_text(
                json.dumps(bad), encoding="utf-8"
            )
            out_bad = collect_warnings_and_fallbacks(
                root, {"reporting": {}}, {"skip_reasons": {}}, None, res
            )
            codes_bad = {w["code"] for w in out_bad["warnings"]}
            self.assertIn("bias_diagnostics_counts_modified", codes_bad)
            self.assertIn("bias_diagnostics_default_de_modified", codes_bad)
            self.assertIn("bias_diagnostics_variant_invalid", codes_bad)
            self.assertIn("bias_diagnostics_adjusted_not_exploratory", codes_bad)


class BiasDiagnosticsWiringTests(unittest.TestCase):
    def test_wiring_and_docs(self):
        snake = (ROOT / "Snakefile").read_text(encoding="utf-8")
        self.assertIn("bias_diagnostics.smk", snake)
        self.assertIn("rule bias_diagnostics_all:", snake)
        self.assertIn("bias_diagnostics_targets()", snake)
        smk = (ROOT / "workflow" / "rules" / "bias_diagnostics.smk").read_text(
            encoding="utf-8"
        )
        for needle in (
            "rule bias_diagnostics:", "step_bias_diagnostics.R",
            "bias_diagnostics_b64", "bias_diagnostics.manifest.json",
            "bias_diagnostics.html", "bias_diagnostics_gene_lengths.tsv",
            "bias_diagnostics_expression.tsv", "bias_diagnostics_bins.tsv",
            "bias_diagnostics_associations.tsv", "benchmarks",
            "bias_diagnostics_mem_mb", "organism_b64",
        ):
            self.assertIn(needle, smk)
        common = (ROOT / "workflow" / "rules" / "common.smk").read_text(encoding="utf-8")
        for needle in (
            "def bias_diagnostics_config_b64", "def bias_diagnostics_targets",
            "def bias_diagnostics_inputs", "bias_diagnostics_targets()",
        ):
            self.assertIn(needle, common)
        reports = (ROOT / "workflow" / "rules" / "reports.smk").read_text(
            encoding="utf-8"
        )
        self.assertIn("bias_diagnostics_manifest", reports)
        run_manifest = (ROOT / "workflow" / "scripts" / "run_manifest.py").read_text(
            encoding="utf-8"
        )
        for needle in (
            "bias_diagnostics.manifest.json", "bias_diagnostics",
            "bias_diagnostics_default_de_modified", "transcript_length_adjusted",
        ):
            self.assertIn(needle, run_manifest)
        check_results = (ROOT / "bin" / "check_results.py").read_text(encoding="utf-8")
        self.assertIn("bias_diagnostics.html", check_results)
        self.assertIn("(bias_diagnostics)", check_results)
        redaction = (ROOT / "workflow" / "scripts" / "report_redaction.py").read_text(
            encoding="utf-8"
        )
        self.assertIn('"bias_diagnostics"', redaction)
        redaction_r = (ROOT / "workflow" / "scripts" / "report_redaction.R").read_text(
            encoding="utf-8"
        )
        self.assertIn('"bias_diagnostics"', redaction_r)
        schema = yaml.safe_load(
            (ROOT / "workflow" / "schemas" / "config.schema.yaml").read_text(
                encoding="utf-8"
            )
        )
        self.assertIn("bias_diagnostics", schema["properties"])
        self.assertIn("bias_diagnostics", schema["properties"]["steps"]["properties"])
        bd_schema = schema["properties"]["bias_diagnostics"]
        for key in (
            "transcript_lengths", "expression_level", "binning",
            "diagnostics", "logfc_adjustment",
        ):
            self.assertIn(key, bd_schema["properties"])
        for key in (
            "source", "path", "annotation_table", "gene_column", "length_column",
        ):
            self.assertIn(key, bd_schema["properties"]["transcript_lengths"]["properties"])
        for key in (
            "enabled", "strength", "mode", "forced_slope", "forced_intercept",
            "bad_fit_policy", "min_fit_genes", "min_fit_r2", "max_fit_pvalue",
        ):
            self.assertIn(key, bd_schema["properties"]["logfc_adjustment"]["properties"])
        r_script = (ROOT / "workflow" / "scripts" / "bias_diagnostics.R").read_text(
            encoding="utf-8"
        )
        step_script = (ROOT / "workflow" / "scripts" / "step_bias_diagnostics.R").read_text(
            encoding="utf-8"
        )
        for needle in (
            "bd_html_escape", "bd_resolve_config", "bd_assign_bins",
            "bd_validate_length_table", "bd_adjust_table",
            "bd_group_confounding", "BD_VARIANT",
        ):
            self.assertIn(needle, r_script)
        for needle in (
            "counts_modified = FALSE", "default_de_modified = FALSE",
            "transcript_length_adjusted", "input_annotation_hash",
            "bias_diagnostics.manifest.json", "variant",
        ):
            self.assertIn(needle, step_script)
        for esc in ("&amp;", "&lt;", "&gt;", "&quot;", "&#39;"):
            self.assertIn(esc, r_script)
        for forbidden in ("<script", "src=", "@import", "https://", "cdn."):
            self.assertNotIn(forbidden, r_script)
        cleaned = r_script.replace("http://www.w3.org/2000/svg", "")
        self.assertNotIn("http://", cleaned)

        bench = yaml.safe_load(
            (ROOT / "benchmarks" / "resource_defaults.yaml").read_text(encoding="utf-8")
        )
        self.assertIn("bias_diagnostics", bench["defaults"])
        spec = bench["defaults"]["bias_diagnostics"]
        self.assertEqual(spec["rule_file"], "workflow/rules/bias_diagnostics.smk")
        self.assertEqual(spec["mem_mb"]["default"], 8000)

        ci = (ROOT / ".github" / "workflows" / "ci.yml").read_text(encoding="utf-8")
        self.assertIn("Rscript tests/test_bias_diagnostics.R", ci)
        self.assertTrue((ROOT / "tests" / "test_bias_diagnostics.R").exists())
        self.assertTrue((ROOT / "docs" / "bias_diagnostics.md").exists())
        self.assertTrue((ROOT / "workflow" / "scripts" / "bias_diagnostics_metadata.py").exists())


if __name__ == "__main__":
    unittest.main()
