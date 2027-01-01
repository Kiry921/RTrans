import copy
import json
import sys
import tempfile
import unittest
from pathlib import Path

import yaml

from helpers import ROOT

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
from analysis_plan import build_analysis_plan, plan_report_summary  # noqa: E402
from config_validation import validate_workflow_config  # noqa: E402
from large_dataset import (  # noqa: E402
    DEFAULT_CAPS,
    DEFAULT_THRESHOLDS,
    POLICY_TABLE,
    collect_dataset_metrics,
    downsample_items,
    large_dataset_manifest_block,
    normalize_large_dataset_config,
    policy_table,
    resolve_large_dataset_state,
    summarize_records,
    truncate_items,
)
from de_excel import run_joint_step, run_model_step  # noqa: E402
import overview as ov_mod  # noqa: E402
from dashboard import write_dashboard  # noqa: E402
from analysis_plan import resolve_organism_profile  # noqa: E402

import openpyxl  # noqa: E402

from test_overview import make_fixture as make_overview_fixture  # noqa: E402


def large_cfg(mode="always", **overrides):
    cfg = {"mode": mode}
    if "thresholds" in overrides:
        cfg["thresholds"] = overrides["thresholds"]
    if "caps" in overrides:
        cfg["caps"] = overrides["caps"]
    if "seed" in overrides:
        cfg["seed"] = overrides["seed"]
    return cfg


class LargeDatasetPolicyTests(unittest.TestCase):
    def test_normalize_defaults_and_absent(self):
        cfg, errors = normalize_large_dataset_config(None)
        self.assertEqual(errors, [])
        self.assertEqual(cfg["mode"], "never")
        cfg2, errors2 = normalize_large_dataset_config({"mode": "auto"})
        self.assertEqual(errors2, [])
        self.assertEqual(cfg2["mode"], "auto")
        self.assertEqual(cfg2["seed"], 20260101)
        self.assertEqual(cfg2["thresholds"], DEFAULT_THRESHOLDS)
        self.assertEqual(cfg2["caps"], DEFAULT_CAPS)
        cfg3, errors3 = normalize_large_dataset_config(
            {
                "mode": "always",
                "seed": 7,
                "thresholds": {"min_samples": 0, "min_genes": 5, "min_input_bytes": 10},
                "caps": {"max_table_rows": 12, "max_display_samples": 3},
            }
        )
        self.assertEqual(errors3, [])
        self.assertEqual(cfg3["seed"], 7)
        self.assertEqual(cfg3["thresholds"]["min_samples"], 0)
        self.assertEqual(cfg3["caps"]["max_table_rows"], 12)

    def test_normalize_validation_errors(self):
        cases = [
            ("not-mapping", {"x": 1}),
            ("bad-mode", {"mode": "sometimes"}),
            ("bad-seed-neg", {"mode": "always", "seed": -1}),
            ("bad-seed-bool", {"mode": "always", "seed": True}),
            ("bad-thr-type", {"mode": "always", "thresholds": []}),
            ("bad-thr-neg", {"mode": "auto", "thresholds": {"min_samples": -1}}),
            ("bad-thr-float", {"mode": "auto", "thresholds": {"min_genes": 1.5}}),
            ("bad-thr-bool", {"mode": "auto", "thresholds": {"min_genes": True}}),
            ("bad-caps-type", {"mode": "always", "caps": []}),
            ("bad-caps-zero", {"mode": "always", "caps": {"max_table_rows": 0}}),
            ("bad-caps-neg", {"mode": "always", "caps": {"max_display_samples": -2}}),
            ("bad-caps-bool", {"mode": "always", "caps": {"max_heatmap_genes": True}}),
            ("unknown-top", {"mode": "always", "bogus": 1}),
            ("unknown-thr", {"mode": "always", "thresholds": {"bogus": 1}}),
            ("unknown-cap", {"mode": "always", "caps": {"bogus": 1}}),
            (
                "auto-no-thresholds",
                {
                    "mode": "auto",
                    "thresholds": {
                        "min_samples": 0,
                        "min_genes": 0,
                        "min_input_bytes": 0,
                    },
                },
            ),
        ]
        for label, raw in cases:
            with self.subTest(label=label):
                _, errors = normalize_large_dataset_config(raw)
                self.assertTrue(errors, f"{label} should be rejected")
        _, errors = normalize_large_dataset_config("bad")
        self.assertTrue(any("must be a mapping" in e for e in errors))

    def test_activation_boundaries_auto_always_never(self):
        raw = {
            "mode": "auto",
            "thresholds": {
                "min_samples": 5,
                "min_genes": 10,
                "min_input_bytes": 1000,
            },
        }
        below = resolve_large_dataset_state(
            raw, n_samples=4, n_genes=9, input_bytes=999
        )
        self.assertFalse(below["active"])
        self.assertEqual(below["reason_code"], "auto_below_thresholds")
        at = resolve_large_dataset_state(
            raw, n_samples=5, n_genes=0, input_bytes=0
        )
        self.assertTrue(at["active"])
        self.assertEqual(at["reason_code"], "auto_threshold_reached")
        self.assertEqual(at["triggered"], ["n_samples"])
        at_genes = resolve_large_dataset_state(
            raw, n_samples=0, n_genes=10, input_bytes=0
        )
        self.assertTrue(at_genes["active"])
        self.assertEqual(at_genes["triggered"], ["n_genes"])
        at_bytes = resolve_large_dataset_state(
            raw, n_samples=0, n_genes=0, input_bytes=1000
        )
        self.assertTrue(at_bytes["active"])
        self.assertEqual(at_bytes["triggered"], ["input_bytes"])
        above = resolve_large_dataset_state(
            raw, n_samples=50, n_genes=500, input_bytes=100000
        )
        self.assertTrue(above["active"])
        self.assertEqual(
            set(above["triggered"]), {"n_samples", "n_genes", "input_bytes"}
        )
        # thresholds of 0 disable their dimension; missing metrics never trigger
        zero_dim = {
            "mode": "auto",
            "thresholds": {"min_samples": 0, "min_genes": 10, "min_input_bytes": 0},
        }
        self.assertFalse(
            resolve_large_dataset_state(
                zero_dim, n_samples=1000000, n_genes=None, input_bytes=10**12
            )["active"]
        )
        self.assertTrue(
            resolve_large_dataset_state(zero_dim, n_genes=10)["active"]
        )
        # always / never / absent
        always = resolve_large_dataset_state({"mode": "always"})
        self.assertTrue(always["active"])
        self.assertEqual(always["reason_code"], "mode_always")
        never = resolve_large_dataset_state({"mode": "never"})
        self.assertFalse(never["active"])
        self.assertEqual(never["reason_code"], "mode_never")
        absent = resolve_large_dataset_state(None, n_samples=1000000)
        self.assertFalse(absent["active"])
        self.assertFalse(absent["configured"])
        self.assertEqual(absent["reason_code"], "not_configured")
        self.assertEqual(absent["mode"], "never")

    def test_downsampling_is_deterministic_and_records_omissions(self):
        items = [f"S{i:02d}" for i in range(1, 31)]
        first = downsample_items(
            items, 5, 42, namespace="unit:test", artifact="unit.artifact"
        )
        second = downsample_items(
            items, 5, 42, namespace="unit:test", artifact="unit.artifact"
        )
        other_seed = downsample_items(
            items, 5, 43, namespace="unit:test", artifact="unit.artifact"
        )
        self.assertEqual(first["items"], second["items"])
        self.assertEqual(first["indices"], second["indices"])
        self.assertEqual(first["indices"], sorted(first["indices"]))
        self.assertNotEqual(first["items"], other_seed["items"])
        self.assertEqual(len(first["items"]), 5)
        rec = first["record"]
        self.assertEqual(rec["action"], "downsample")
        self.assertEqual(rec["seed"], 42)
        self.assertEqual(rec["original"], 30)
        self.assertEqual(rec["shown"], 5)
        self.assertEqual(rec["omitted"], 25)
        self.assertEqual(len(rec["omitted_ids"]), 25)
        self.assertEqual(
            sorted(rec["omitted_ids"] + first["items"]), sorted(items)
        )
        no_cap = downsample_items(
            items, 100, 42, namespace="unit:test", artifact="unit.artifact"
        )
        self.assertIsNone(no_cap["record"])
        self.assertEqual(no_cap["items"], items)

    def test_omitted_ids_listing_is_bounded_and_truncated_explicitly(self):
        items = [f"G{i:04d}" for i in range(200)]
        res = downsample_items(
            items, 10, 1, namespace="unit:bounded", artifact="unit.bounded"
        )
        rec = res["record"]
        self.assertEqual(rec["omitted"], 190)
        self.assertEqual(rec["omitted_ids_total"], 190)
        self.assertEqual(len(rec["omitted_ids"]), 100)
        self.assertTrue(rec["omitted_ids_truncated"])
        tr = truncate_items(
            items, 10, artifact="unit.truncate", reason_code="large_dataset_cap"
        )
        self.assertEqual(tr["record"]["action"], "truncate")
        self.assertEqual(tr["record"]["omitted"], 190)
        self.assertEqual(tr["items"], items[:10])

    def test_policy_table_covers_affected_artifacts_and_caps(self):
        table = policy_table()
        self.assertEqual(table, list(POLICY_TABLE))
        artifacts = {entry["artifact"] for entry in table}
        for needle in (
            "de_excel.Expression_CPM",
            "de_excel.Expression_log2CPM",
            "de_excel.CPM_profiles",
            "dashboard.tables",
            "dashboard.volcano",
            "dashboard.heatmap",
            "overview.findings",
            "overview.families_embedded",
            "reports.report_params",
            "run_manifest.summary",
        ):
            self.assertIn(needle, artifacts)
        for entry in table:
            self.assertTrue(entry["statistics_unchanged"], entry["artifact"])
            self.assertIn(entry["action"], {
                "replace_with_group_summary_or_seeded_sample_downsample+gene_cap",
                "group_mean_median_summary",
                "seeded_sample_downsample+gene_cap",
                "group_mean_median_summary+gene_cap",
                "truncate_or_omit_when_group_summary_replaces_per_sample",
                "row_cap",
                "deterministic_point_cap",
                "gene_cap+seeded_sample_downsample",
                "cap_findings",
                "cap_embedded_families",
                "cap_embedded_family_members",
                "metadata_only_status",
                "metadata_only_status+aggregated_records",
            })
            for cap_key in entry["cap_keys"]:
                self.assertIn(cap_key, DEFAULT_CAPS, entry["artifact"])

    def test_manifest_block_summary_and_record_validation_fields(self):
        state = resolve_large_dataset_state(
            {"mode": "always", "seed": 9, "caps": {"max_display_samples": 2}}
        )
        records = [
            downsample_items(
                ["a", "b", "c"], 2, 9, namespace="u", artifact="u.a"
            )["record"]
        ]
        block = large_dataset_manifest_block(state, records)
        self.assertTrue(block["active"])
        self.assertEqual(block["mode"], "always")
        self.assertEqual(block["seed"], 9)
        self.assertEqual(block["summary"]["n_records"], 1)
        self.assertEqual(block["summary"]["by_action"], {"downsample": 1})
        self.assertEqual(block["summary"]["total_omitted"], 1)
        self.assertEqual(summarize_records(records)["n_records"], 1)


class LargeDatasetMetricsPlanAndValidationTests(unittest.TestCase):
    def _make_dataset_root(self, tmp, n_samples=4, n_genes=6, count_bytes_pad=0):
        tmp = Path(tmp)
        (tmp / "config").mkdir(parents=True, exist_ok=True)
        lines = ["Sample names\tCondition"]
        for i in range(1, n_samples + 1):
            lines.append(f"S{i}\t{'control' if i % 2 else 'treatment'}")
        (tmp / "config" / "samples.tsv").write_text(
            "\n".join(lines) + "\n", encoding="utf-8", newline="\n"
        )
        counts = tmp / "counts"
        counts.mkdir(parents=True, exist_ok=True)
        rows = ["gene_id\tS1\tS2"]
        for i in range(1, n_genes + 1):
            rows.append(f"G{i}\t{i}\t{i + 1}")
        text = "\n".join(rows) + "\n"
        if count_bytes_pad:
            text += "#" * count_bytes_pad + "\n"
        (counts / "sample1.txt").write_text(text, encoding="utf-8", newline="\n")
        cfg = {
            "species": "human",
            "organism": "human",
            "results_dir": "results",
            "samples": "config/samples.tsv",
            "counts": {"dir": "counts", "suffix": ".txt", "table": None},
            "models": [{"name": "M1", "slug": "m1"}],
        }
        return tmp, cfg

    def test_collect_dataset_metrics_exact_boundaries(self):
        with tempfile.TemporaryDirectory() as td:
            root, cfg = self._make_dataset_root(td, n_samples=4, n_genes=6)
            metrics = collect_dataset_metrics(root, cfg)
            self.assertEqual(metrics["n_samples"], 4)
            self.assertEqual(metrics["n_genes"], 6)
            self.assertEqual(
                metrics["n_input_bytes"],
                (Path(root) / "counts" / "sample1.txt").stat().st_size,
            )
            self.assertEqual(metrics["n_count_files"], 1)
            self.assertTrue(metrics["inputs_found"]["samples"])
            self.assertTrue(metrics["inputs_found"]["counts"])

    def test_plan_activation_boundaries_and_report_summary(self):
        with tempfile.TemporaryDirectory() as td:
            root, cfg = self._make_dataset_root(td, n_samples=4, n_genes=6)
            profile = resolve_organism_profile(cfg, ROOT)
            raw = large_cfg(
                "auto",
                thresholds={
                    "min_samples": 4,
                    "min_genes": 0,
                    "min_input_bytes": 0,
                },
                caps={"max_display_samples": 3},
                seed=123,
            )
            cfg_at = copy.deepcopy(cfg)
            cfg_at["large_dataset"] = raw
            plan_at = build_analysis_plan(cfg_at, root, profile=profile)
            state = plan_at["large_dataset"]
            self.assertTrue(state["active"])
            self.assertEqual(state["reason_code"], "auto_threshold_reached")
            self.assertEqual(state["thresholds"]["min_samples"], 4)
            self.assertEqual(state["caps"]["max_display_samples"], 3)
            self.assertEqual(state["seed"], 123)
            self.assertEqual(state["metrics"]["n_samples"], 4)
            self.assertEqual(state["policy_table"], policy_table())
            self.assertEqual(plan_at["inputs"]["large_dataset"], raw)
            summary = plan_report_summary(plan_at)
            self.assertEqual(summary["large_dataset"]["active"], True)
            self.assertEqual(summary["large_dataset"]["reason_code"], "auto_threshold_reached")

            cfg_below = copy.deepcopy(cfg)
            cfg_below["large_dataset"] = large_cfg(
                "auto",
                thresholds={
                    "min_samples": 5,
                    "min_genes": 0,
                    "min_input_bytes": 0,
                },
            )
            plan_below = build_analysis_plan(cfg_below, root, profile=profile)
            self.assertFalse(plan_below["large_dataset"]["active"])
            self.assertEqual(
                plan_below["large_dataset"]["reason_code"], "auto_below_thresholds"
            )

            cfg_always = copy.deepcopy(cfg)
            cfg_always["large_dataset"] = large_cfg("always")
            plan_always = build_analysis_plan(cfg_always, root, profile=profile)
            self.assertTrue(plan_always["large_dataset"]["active"])
            self.assertEqual(plan_always["large_dataset"]["reason_code"], "mode_always")

            cfg_never = copy.deepcopy(cfg)
            cfg_never["large_dataset"] = large_cfg("never")
            plan_never = build_analysis_plan(cfg_never, root, profile=profile)
            self.assertFalse(plan_never["large_dataset"]["active"])
            self.assertEqual(plan_never["large_dataset"]["reason_code"], "mode_never")

            plan_absent = build_analysis_plan(copy.deepcopy(cfg), root, profile=profile)
            self.assertFalse(plan_absent["large_dataset"]["active"])
            self.assertEqual(
                plan_absent["large_dataset"]["reason_code"], "not_configured"
            )
            # Large-dataset policy only adds status metadata: steps, outputs,
            # dependencies and canonical inference pipeline are identical.
            self.assertEqual(plan_absent["steps"], plan_always["steps"])
            self.assertEqual(
                plan_absent["enabled_steps"], plan_always["enabled_steps"]
            )
            self.assertEqual(
                plan_absent["dependencies"], plan_always["dependencies"]
            )
            self.assertEqual(
                plan_absent["expected_outputs"], plan_always["expected_outputs"]
            )

    def test_config_validation_accepts_and_rejects_large_dataset(self):
        base = yaml.safe_load((ROOT / "config" / "config.yaml").read_text(encoding="utf-8"))
        for raw in (
            None,
            large_cfg("auto"),
            large_cfg(
                "always",
                seed=5,
                thresholds={"min_samples": 1, "min_genes": 2, "min_input_bytes": 3},
                caps={"max_table_rows": 25, "max_display_samples": 10},
            ),
            large_cfg("never"),
        ):
            cfg = copy.deepcopy(base)
            cfg["large_dataset"] = raw
            cfg["steps"] = copy.deepcopy(cfg.get("steps") or {})
            cfg["steps"]["de_excel"] = True
            validate_workflow_config(cfg, ROOT)
        bad_cases = [
            {"mode": "sometimes"},
            {"mode": "auto", "thresholds": {"min_samples": -1}},
            {"mode": "always", "caps": {"max_table_rows": 0}},
            {"mode": "always", "unknown": 1},
            {"mode": "auto", "thresholds": {"min_samples": 0, "min_genes": 0, "min_input_bytes": 0}},
        ]
        for raw in bad_cases:
            cfg = copy.deepcopy(base)
            cfg["large_dataset"] = raw
            with self.assertRaises(ValueError) as ctx:
                validate_workflow_config(cfg, ROOT)
            self.assertIn("large_dataset", str(ctx.exception))


def _write_tsv(path, header, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = ["\t".join(str(x) for x in header)]
    for row in rows:
        lines.append("\t".join("" if x is None else str(x) for x in row))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")


def _make_de_excel_fixture(root, n_samples=6, n_genes=4):
    root = Path(root)
    samples = root / "samples.tsv"
    _write_tsv(
        samples,
        ["Sample names", "Condition", "Batch"],
        [
            [f"s{i}", "control" if i % 2 else "treatment", f"B{i % 2}"]
            for i in range(1, n_samples + 1)
        ],
    )
    modern = root / "results" / "models" / "m1" / "modern"
    modern.mkdir(parents=True, exist_ok=True)
    sample_names = [f"s{i}" for i in range(1, n_samples + 1)]
    cpm_lines = ["gene_id\t" + "\t".join(sample_names)]
    for g in range(1, n_genes + 1):
        cpm_lines.append(
            f"G{g}\t" + "\t".join(str(100 * g + 10 * s) for s in range(1, n_samples + 1))
        )
    de_lines = [
        "gene_id\tbaseMean\tlog2FoldChange\tlfcSE\tstat\tpvalue\tpadj\tlog2FoldChange_MLE\tsymbol\tbiotype"
    ]
    for g in range(1, n_genes + 1):
        lfc = 2.5 if g % 2 else -2.0
        padj = 0.001 * g
        de_lines.append(
            f"G{g}\t100\t{lfc}\t0.2\t4.0\t{padj}\t{padj}\t{lfc}\tSYM{g}\tprotein_coding"
        )
    limma_lines = [
        "gene_id\tAveExpr\tlogFC\tt\tpvalue\tpadj\tB\tsymbol"
    ]
    for g in range(1, n_genes + 1):
        lfc = 2.3 if g % 2 else -1.9
        padj = 0.002 * g
        limma_lines.append(f"G{g}\t5\t{lfc}\t4.0\t{padj}\t{padj}\t1\tSYM{g}")
    files = {
        "de_deseq2_apeglm.tsv": "\n".join(de_lines) + "\n",
        "de_limma_voom.tsv": "\n".join(limma_lines) + "\n",
        "cpm_matrix.tsv": "\n".join(cpm_lines) + "\n",
    }
    listed, sizes = [], {}
    for rel, content in files.items():
        p = modern / rel
        p.write_text(content, encoding="utf-8", newline="\n")
        listed.append(rel)
        sizes[rel] = p.stat().st_size
    manifest = {
        "step": "modern_de",
        "model": "M1",
        "slug": "m1",
        "organism": "hsa",
        "status": "ok",
        "method": "deseq2/limma",
        "features": ["deseq2", "limma_voom"],
        "design_formula": "~ Condition + Batch",
        "design_formula_used": "~ Condition + Batch",
        "formula_source": "config",
        "coefficient": "Conditiontreatment",
        "limma_effect": "Condition:treatment_vs_control",
        "contrast": {
            "factor": "Condition",
            "numerator": "treatment",
            "denominator": "control",
        },
        "effect_description": "Condition: treatment vs control",
        "deseq2_coefficient": "Condition_treatment_vs_control",
        "deseq2_output_file": "de_deseq2_apeglm.tsv",
        "deseq2_shrinkage": {
            "requested": "apeglm",
            "actual": "apeglm",
            "applied": True,
            "fallback": False,
            "estimate": "apeglm-shrunk log2FC",
            "method_label": "DESeq2 + apeglm",
            "coefficient_sign": 1,
        },
        "counts_validation": {
            "fractional_counts": {"policy": "reject", "n_values": 0},
            "merge_separator": ",",
        },
        "counts_cache": {"status": "hit", "mode": "auto", "cache_key": "k123"},
        "counts_source": "counts_data",
        "samples_used": sample_names,
        "n_genes_input": n_genes,
        "n_genes_tested": n_genes,
        "files": listed,
        "file_sizes": sizes,
    }
    (modern / "modern_de.manifest.json").write_text(
        json.dumps(manifest, indent=2), encoding="utf-8", newline="\n"
    )
    return samples


def _write_de_excel_config(root, large_dataset=None, de_excel=None, models=None):
    cfg = {
        "species": "human",
        "organism": "human",
        "results_dir": "results",
        "samples": "samples.tsv",
        "counts": {"dir": "counts", "suffix": ".txt", "table": None},
        "models": models or [{"name": "M1", "slug": "m1"}],
        "steps": {"modern_de": True, "de_excel": True},
    }
    if de_excel is not None:
        cfg["de_excel"] = de_excel
    if large_dataset is not None:
        cfg["large_dataset"] = large_dataset
    path = Path(root) / "config" / "config.yaml"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(yaml.safe_dump(cfg, sort_keys=False), encoding="utf-8", newline="\n")
    return path


def _sheet_values(wb, name):
    ws = wb[name]
    return [[cell for cell in row] for row in ws.iter_rows(values_only=True)]


class LargeDatasetDeExcelTests(unittest.TestCase):
    def test_group_summary_replaces_per_sample_and_de_statistics_unchanged(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            _make_de_excel_fixture(root, n_samples=6, n_genes=4)
            cfg_base = _write_de_excel_config(root, de_excel={"group_column": "Condition"})
            res_base = run_model_step(
                root=root,
                results_dir="results",
                config_path=cfg_base,
                samples_path=root / "samples.tsv",
                slug="m1",
                model="M1",
                organism="hsa",
            )
            base_bytes = Path(res_base["workbook_path"]).read_bytes()
            base_de = _sheet_values(
                openpyxl.load_workbook(res_base["workbook_path"]), "DE_DESeq2_apeglm"
            )
            self.assertNotIn("large_dataset", res_base["manifest"])

            cfg_never = _write_de_excel_config(
                root,
                de_excel={"group_column": "Condition"},
                large_dataset={"mode": "never"},
            )
            res_never = run_model_step(
                root=root,
                results_dir="results",
                config_path=cfg_never,
                samples_path=root / "samples.tsv",
                slug="m1",
                model="M1",
                organism="hsa",
            )
            self.assertEqual(Path(res_never["workbook_path"]).read_bytes(), base_bytes)
            self.assertIn("large_dataset", res_never["manifest"])
            self.assertFalse(res_never["manifest"]["large_dataset"]["active"])
            self.assertEqual(res_never["manifest"]["large_dataset"]["reason_code"], "mode_never")

            ld = large_cfg(
                "always",
                seed=42,
                caps={"max_display_samples": 2, "max_expression_genes": 2},
            )
            cfg_on = _write_de_excel_config(
                root,
                de_excel={"group_column": "Condition"},
                large_dataset=ld,
            )
            res_on = run_model_step(
                root=root,
                results_dir="results",
                config_path=cfg_on,
                samples_path=root / "samples.tsv",
                slug="m1",
                model="M1",
                organism="hsa",
            )
            wb_on = openpyxl.load_workbook(res_on["workbook_path"])
            self.assertNotIn("Expression_CPM", wb_on.sheetnames)
            self.assertNotIn("Expression_log2CPM", wb_on.sheetnames)
            self.assertIn("Expression_group_CPM", wb_on.sheetnames)
            self.assertIn("Expression_group_log2CPM", wb_on.sheetnames)
            self.assertEqual(
                _sheet_values(wb_on, "DE_DESeq2_apeglm"), base_de,
                "DE statistical sheet must be unchanged by large_dataset mode",
            )
            summary_text = " | ".join(
                str(v) for row in _sheet_values(wb_on, "Summary") for v in row if v is not None
            )
            self.assertIn("large_dataset", summary_text)
            self.assertIn("large_dataset_group_summary_replaces_per_sample", summary_text)
            self.assertIn("large_dataset_max_expression_genes", summary_text)
            ld_block = res_on["manifest"]["large_dataset"]
            self.assertTrue(ld_block["active"])
            self.assertEqual(ld_block["seed"], 42)
            self.assertEqual(ld_block["reason_code"], "mode_always")
            reasons = {r["reason_code"] for r in ld_block["records"]}
            self.assertIn("large_dataset_group_summary_replaces_per_sample", reasons)
            self.assertIn("large_dataset_max_expression_genes", reasons)
            omit_recs = [
                r for r in ld_block["records"]
                if r["reason_code"] == "large_dataset_group_summary_replaces_per_sample"
            ]
            self.assertTrue(omit_recs)
            for rec in omit_recs:
                self.assertEqual(rec["action"], "omit")
                self.assertEqual(rec["original"], 6)
                self.assertEqual(rec["shown"], 0)
                self.assertEqual(rec["omitted"], 6)
                self.assertEqual(len(rec["omitted_ids"]), 6)

    def test_seeded_sample_downsampling_bounds_display_and_is_deterministic(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            _make_de_excel_fixture(root, n_samples=6, n_genes=4)
            ld = large_cfg(
                "always",
                seed=99,
                caps={"max_display_samples": 2, "max_expression_genes": 10},
            )
            cfg = _write_de_excel_config(root, large_dataset=ld)
            res1 = run_model_step(
                root=root,
                results_dir="results",
                config_path=cfg,
                samples_path=root / "samples.tsv",
                slug="m1",
                model="M1",
                organism="hsa",
            )
            res2 = run_model_step(
                root=root,
                results_dir="results",
                config_path=cfg,
                samples_path=root / "samples.tsv",
                slug="m1",
                model="M1",
                organism="hsa",
            )
            wb = openpyxl.load_workbook(res1["workbook_path"])
            self.assertIn("Expression_CPM", wb.sheetnames)
            header = [c.value for c in wb["Expression_CPM"][1]]
            expected = downsample_items(
                [f"s{i}" for i in range(1, 7)],
                2,
                99,
                namespace="de_excel:Expression_CPM",
                artifact="de_excel.Expression_CPM",
            )["items"]
            self.assertEqual(header, ["gene_id"] + expected)
            self.assertEqual(len(_sheet_values(wb, "Expression_CPM")), 1 + 4)
            recs = res1["manifest"]["large_dataset"]["records"]
            ds = [r for r in recs if r["action"] == "downsample"]
            self.assertEqual(len(ds), 1)
            ds = ds[0]
            self.assertEqual(ds["artifact"], "de_excel.Expression_CPM")
            self.assertEqual(ds["seed"], 99)
            self.assertEqual(ds["cap"], 2)
            self.assertEqual(ds["original"], 6)
            self.assertEqual(ds["shown"], 2)
            self.assertEqual(ds["omitted"], 4)
            self.assertEqual(len(ds["omitted_ids"]), 4)
            self.assertEqual(
                sorted(ds["omitted_ids"] + expected),
                [f"s{i}" for i in range(1, 7)],
            )
            self.assertEqual(res1["manifest"], res2["manifest"])
            self.assertEqual(
                Path(res1["workbook_path"]).read_bytes(),
                Path(res2["workbook_path"]).read_bytes(),
            )

    def test_joint_profiles_are_bounded_but_top_statistics_unchanged(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            _make_de_excel_fixture(root, n_samples=6, n_genes=4)
            cfg_base = _write_de_excel_config(root)
            base = run_joint_step(
                root=root,
                results_dir="results",
                config_path=cfg_base,
                samples_path=root / "samples.tsv",
                models=[{"name": "M1", "slug": "m1"}],
                organism="hsa",
            )
            base_wb = openpyxl.load_workbook(base["workbook_path"])
            base_top = _sheet_values(base_wb, "Top_50")
            base_header_cols = len(base_wb["CPM_profiles"][1])
            ld = large_cfg(
                "always",
                seed=7,
                caps={"max_display_samples": 2, "max_expression_genes": 1},
            )
            cfg_on = _write_de_excel_config(root, large_dataset=ld)
            on = run_joint_step(
                root=root,
                results_dir="results",
                config_path=cfg_on,
                samples_path=root / "samples.tsv",
                models=[{"name": "M1", "slug": "m1"}],
                organism="hsa",
            )
            on_wb = openpyxl.load_workbook(on["workbook_path"])
            self.assertEqual(_sheet_values(on_wb, "Top_50"), base_top)
            self.assertLess(
                len(on_wb["CPM_profiles"][1]), base_header_cols
            )
            self.assertLessEqual(on_wb["CPM_profiles"].max_row, 1 + 1)
            block = on["manifest"]["large_dataset"]
            artifacts = {r["artifact"] for r in block["records"]}
            reasons = {r["reason_code"] for r in block["records"]}
            self.assertTrue(any(a.startswith("de_excel.CPM_profiles") for a in artifacts))
            self.assertIn("large_dataset_max_display_samples", reasons)
            self.assertIn("large_dataset_max_expression_genes", reasons)
            summary_text = " | ".join(
                str(v) for row in _sheet_values(on_wb, "Summary") for v in row if v is not None
            )
            self.assertIn("large_dataset", summary_text)


class LargeDatasetDashboardOverviewTests(unittest.TestCase):
    def _dashboard_fixture(self, tmp, large_dataset=None):
        tmp = Path(tmp)
        config_dir = tmp / "config"
        config_dir.mkdir(parents=True, exist_ok=True)
        (config_dir / "samples.tsv").write_text(
            "Sample names\tCondition\n"
            + "".join(f"s{i}\t{'control' if i % 2 else 'treatment'}\n" for i in range(1, 6)),
            encoding="utf-8",
            newline="\n",
        )
        cfg = {
            "species": "human",
            "organism": "human",
            "results_dir": "results",
            "samples": "config/samples.tsv",
            "models": [{"name": "M1", "slug": "m1"}],
            "steps": {
                "prepare": False, "de": False, "heatmaps": False, "indetails": False,
                "kegg_viz": False, "enrichment": {}, "expression_profiles": {},
                "summaries": False, "wgcna": False, "modern_de": True,
                "de_comparison": False, "enrichplot_viz": False,
                "cross_model": False, "annotation_coverage": False, "qc": False,
                "gene_families": False, "overview": False, "run_manifest": False,
                "reports": False, "dashboard": True,
            },
            "dashboard": {"max_table_rows": 20, "max_volcano_points": 20, "max_heatmap_genes": 10},
        }
        if large_dataset is not None:
            cfg["large_dataset"] = large_dataset
        profile = resolve_organism_profile(cfg, ROOT)
        plan = build_analysis_plan(cfg, tmp, profile=profile)
        res = tmp / "results"
        modern = res / "models" / "m1" / "modern"
        modern.mkdir(parents=True, exist_ok=True)
        de_text = "gene_id\tsymbol\tbaseMean\tlog2FoldChange\tlfcSE\tstat\tpvalue\tpadj\n"
        for i in range(1, 9):
            de_text += f"g{i}\tG{i}\t100\t{2 + i / 10}\t0.2\t4\t0.001\t0.001\n"
        cpm_text = "gene_id\ts1\ts2\ts3\ts4\ts5\n"
        for i in range(1, 9):
            cpm_text += f"g{i}\t" + "\t".join(str(10 * i + s) for s in range(1, 6)) + "\n"
        files = {
            "de_deseq2_apeglm.tsv": de_text,
            "cpm_matrix.tsv": cpm_text,
        }
        listed, sizes = [], {}
        for rel, content in files.items():
            p = modern / rel
            p.write_text(content, encoding="utf-8", newline="\n")
            listed.append(rel)
            sizes[rel] = p.stat().st_size
        manifest = {
            "step": "modern_de", "model": "M1", "slug": "m1", "status": "ok",
            "method": "deseq2/limma", "features": ["deseq2"],
            "samples_used": ["s1", "s2", "s3", "s4", "s5"], "n_genes_tested": 8,
            "files": listed, "file_sizes": sizes,
        }
        (modern / "modern_de.manifest.json").write_text(
            json.dumps(manifest, indent=2), encoding="utf-8", newline="\n"
        )
        return tmp, cfg, plan

    def test_dashboard_large_mode_bounds_caps_and_records_deterministic_downsample(self):
        with tempfile.TemporaryDirectory() as td:
            tmp, cfg, plan = self._dashboard_fixture(
                td,
                large_dataset=large_cfg(
                    "always",
                    seed=11,
                    caps={
                        "max_table_rows": 3,
                        "max_volcano_points": 2,
                        "max_heatmap_genes": 2,
                        "max_display_samples": 2,
                    },
                ),
            )
            res = tmp / "results"
            result = write_dashboard(
                res / "dashboard" / "dashboard.manifest.json",
                root=tmp, results_dir="results", plan=plan,
                options=cfg["dashboard"], config=cfg, created="2026-01-01T00:00:00Z",
            )
            manifest = result["manifest"]
            payload = result["payload"]
            self.assertEqual(manifest["data_caps"]["max_table_rows"], 3)
            self.assertEqual(manifest["data_caps"]["max_display_samples"], 2)
            self.assertEqual(payload["large_dataset"]["active"], True)
            self.assertEqual(payload["large_dataset"]["seed"], 11)
            self.assertTrue(manifest["caveats"])
            self.assertIn("Large-dataset reporting mode is active", " ".join(manifest["caveats"]))
            html = Path(result["html_path"]).read_text(encoding="utf-8")
            self.assertIn("Large-dataset reporting mode is active", html)
            records = manifest["large_dataset"]["records"]
            ds = [r for r in records if r["action"] == "downsample"]
            self.assertTrue(ds)
            hm_ds = next(r for r in ds if r["artifact"].startswith("dashboard.heatmap:"))
            self.assertEqual(hm_ds["seed"], 11)
            self.assertEqual(hm_ds["original"], 5)
            self.assertEqual(hm_ds["shown"], 2)
            self.assertEqual(hm_ds["omitted"], 3)
            self.assertEqual(len(hm_ds["omitted_ids"]), 3)
            heatmap = payload["models"][0]["heatmap"]
            self.assertEqual(len(heatmap["samples"]), 2)
            self.assertTrue(heatmap["samples_downsampled"])
            expected = downsample_items(
                [f"s{i}" for i in range(1, 6)],
                2,
                11,
                namespace="dashboard:heatmap:m1",
                artifact="dashboard.heatmap:m1",
            )["items"]
            self.assertEqual(heatmap["samples"], expected)
            self.assertTrue(any(r["action"] == "truncate" and r["artifact"].startswith("dashboard.tables:")
                                for r in records))
            self.assertTrue(any(r["artifact"].startswith("dashboard.volcano:") for r in records))

    def test_dashboard_mode_never_matches_baseline_payload_and_html(self):
        with tempfile.TemporaryDirectory() as td:
            tmp, cfg_base, plan_base = self._dashboard_fixture(Path(td) / "a")
            res_base = tmp / "results"
            base = write_dashboard(
                res_base / "dashboard" / "dashboard.manifest.json",
                root=tmp, results_dir="results", plan=plan_base,
                options=cfg_base["dashboard"], config=cfg_base,
                created="2026-01-01T00:00:00Z",
            )
            with tempfile.TemporaryDirectory() as td2:
                tmp2, cfg_never, plan_never = self._dashboard_fixture(
                    Path(td2), large_dataset={"mode": "never"}
                )
                res2 = tmp2 / "results"
                never = write_dashboard(
                    res2 / "dashboard" / "dashboard.manifest.json",
                    root=tmp2, results_dir="results", plan=plan_never,
                    options=cfg_never["dashboard"], config=cfg_never,
                    created="2026-01-01T00:00:00Z",
                )
                self.assertEqual(base["payload"], never["payload"])
                self.assertEqual(
                    Path(base["html_path"]).read_text(encoding="utf-8"),
                    Path(never["html_path"]).read_text(encoding="utf-8"),
                )
                self.assertIn("large_dataset", never["manifest"])
                self.assertFalse(never["manifest"]["large_dataset"]["active"])
                self.assertEqual(
                    never["manifest"]["large_dataset"]["reason_code"], "mode_never"
                )
                base_minus = dict(base["manifest"])
                base_minus.pop("large_dataset", None)
                never_minus = dict(never["manifest"])
                never_minus.pop("large_dataset", None)
                self.assertEqual(base_minus, never_minus)

    def test_overview_large_mode_caps_findings_families_and_records(self):
        with tempfile.TemporaryDirectory() as td:
            fx = make_overview_fixture(td)
            cfg = {
                "large_dataset": large_cfg(
                    "always",
                    seed=5,
                    caps={
                        "max_findings": 1,
                        "max_families_embedded": 1,
                        "max_family_members_embedded": 2,
                    },
                )
            }
            manifest, payload = ov_mod.generate_overview(
                fx["root"], config=cfg, created="2026-01-01T00:00:00Z"
            )
            self.assertTrue(manifest["large_dataset"]["active"])
            self.assertEqual(manifest["large_dataset"]["reason_code"], "mode_always")
            self.assertEqual(payload["options"]["max_gene_findings"], 1)
            self.assertEqual(payload["options"]["max_family_findings"], 1)
            self.assertEqual(payload["options"]["max_qc_findings"], 1)
            self.assertEqual(payload["options"]["max_families_embedded"], 1)
            self.assertEqual(payload["options"]["max_family_members_embedded"], 2)
            self.assertEqual(payload["limits"]["large_dataset_mode"], "always")
            self.assertEqual(payload["limits"]["large_dataset_active"], True)
            records = manifest["large_dataset"]["records"]
            self.assertTrue(records)
            self.assertTrue(any(r["omitted"] > 0 for r in records))
            for rec in records:
                self.assertIn(rec["action"], ("truncate", "downsample", "omit"))
                self.assertIn("reason_code", rec)
                self.assertIn("original", rec)
                self.assertIn("shown", rec)
            self.assertIn("Large-dataset reporting mode is active", " ".join(payload["caveats"]))
            html = (Path(fx["results"]) / "index.html").read_text(encoding="utf-8")
            self.assertIn("Large-dataset reporting mode is active", html)
            self.assertTrue(payload["truncation"]["any_truncated"])

            with tempfile.TemporaryDirectory() as td2:
                fx2 = make_overview_fixture(td2)
                base_m, base_p = ov_mod.generate_overview(
                    fx2["root"], created="2026-01-01T00:00:00Z"
                )
                with tempfile.TemporaryDirectory() as td3:
                    fx3 = make_overview_fixture(td3)
                    never_m, never_p = ov_mod.generate_overview(
                        fx3["root"], config={"large_dataset": {"mode": "never"}},
                        created="2026-01-01T00:00:00Z",
                    )
                    self.assertEqual(base_p, never_p)
                    self.assertIn("large_dataset", never_m)
                    self.assertFalse(never_m["large_dataset"]["active"])
                    base_minus = dict(base_m)
                    base_minus.pop("large_dataset", None)
                    never_minus = dict(never_m)
                    never_minus.pop("large_dataset", None)
                    self.assertEqual(base_minus, never_minus)
                    self.assertNotIn("large_dataset", base_p)

    def test_run_manifest_records_state_and_reporting_summary(self):
        from test_run_manifest import make_plan, make_project, write_run

        with tempfile.TemporaryDirectory() as td:
            root, _cfg, _cfg_path = make_project(Path(td))
            res = root / "results"
            dash_dir = res / "dashboard"
            dash_dir.mkdir(parents=True, exist_ok=True)
            record = {
                "artifact": "dashboard.tables:t",
                "action": "truncate",
                "reason_code": "large_dataset_max_table_rows",
                "reason": "cap",
                "original": 10,
                "shown": 5,
                "omitted": 5,
                "omitted_ids": [],
                "omitted_ids_total": 0,
                "omitted_ids_truncated": False,
            }
            (dash_dir / "dashboard.manifest.json").write_text(
                json.dumps({
                    "step": "dashboard",
                    "large_dataset": {
                        "mode": "always",
                        "active": True,
                        "reason_code": "mode_always",
                        "records": [record],
                        "summary": {
                            "n_records": 1,
                            "by_action": {"truncate": 1},
                            "by_reason_code": {"large_dataset_max_table_rows": 1},
                            "total_omitted": 5,
                            "artifacts": ["dashboard.tables:t"],
                        },
                    },
                }),
                encoding="utf-8",
            )
            plan = make_plan()
            plan["large_dataset"] = {
                "configured": True,
                "mode": "always",
                "active": True,
                "reason_code": "mode_always",
                "reason": "forced",
                "seed": 5,
                "thresholds": {},
                "caps": {},
                "metrics": {},
                "threshold_checks": [],
                "triggered": [],
            }
            plan["expected_outputs"]["top_manifests"].append(
                {"label": "(dashboard)", "step": "dashboard",
                 "path": "dashboard/dashboard.manifest.json"}
            )
            result = write_run(root, _cfg, plan, results_dir=res)
            m = result["manifest"]
            self.assertIn("large_dataset", m)
            self.assertTrue(m["large_dataset"]["active"])
            self.assertEqual(m["large_dataset"]["mode"], "always")
            self.assertEqual(m["large_dataset"]["reporting_records_total"], 1)
            self.assertEqual(
                m["large_dataset"]["reporting_manifests"][0]["manifest"],
                "dashboard/dashboard.manifest.json",
            )
            codes = {w["code"] for w in m["warnings"]}
            self.assertIn("large_dataset_reporting_active", codes)

            plan_absent = make_plan()
            result_absent = write_run(
                root, _cfg, plan_absent, results_dir=root / "results_absent"
            )
            m_absent = result_absent["manifest"]
            self.assertEqual(
                m_absent["large_dataset"]["reason_code"], "not_configured"
            )
            self.assertNotIn(
                "large_dataset_reporting_active",
                {w["code"] for w in m_absent["warnings"]},
            )

    def test_check_results_large_dataset_manifest_validation(self):
        import importlib.util
        spec = importlib.util.spec_from_file_location(
            "check_results_mod", ROOT / "bin" / "check_results.py"
        )
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        with tempfile.TemporaryDirectory() as td:
            res = Path(td) / "results"
            res.mkdir(parents=True, exist_ok=True)
            plan = {
                "large_dataset": {
                    "configured": True,
                    "mode": "always",
                    "active": True,
                    "reason_code": "mode_always",
                },
                "expected_outputs": {
                    "model_manifests": {
                        "m1": {
                            "de_excel": "models/m1/de_excel/de_excel.manifest.json"
                        }
                    },
                    "top_manifests": [
                        {"step": "dashboard", "path": "dashboard/dashboard.manifest.json"},
                        {"step": "overview", "path": "overview/overview.manifest.json"},
                    ],
                },
            }
            manifest_path = res / "models" / "m1" / "de_excel" / "de_excel.manifest.json"
            manifest_path.parent.mkdir(parents=True, exist_ok=True)
            manifest_path.write_text(
                json.dumps({"step": "de_excel"}), encoding="utf-8"
            )
            for rel in (
                "dashboard/dashboard.manifest.json",
                "overview/overview.manifest.json",
            ):
                p = res / rel
                p.parent.mkdir(parents=True, exist_ok=True)
                p.write_text(
                    json.dumps({"step": rel.split("/")[0]}), encoding="utf-8"
                )
            probs = mod.check_large_dataset_manifests(res, plan)
            self.assertTrue(probs)
            self.assertTrue(any("de_excel" in p and "no large_dataset" in p for p in probs))
            self.assertTrue(any("dashboard" in p and "no large_dataset" in p for p in probs))
            # Provide matching manifests with a valid record.
            valid_block = {
                "mode": "always",
                "active": True,
                "reason_code": "mode_always",
                "records": [
                    {
                        "artifact": "dashboard.tables:x",
                        "action": "truncate",
                        "reason_code": "large_dataset_max_table_rows",
                        "reason": "cap",
                        "original": 10,
                        "shown": 5,
                        "omitted": 5,
                    }
                ],
            }
            for rel in (
                "dashboard/dashboard.manifest.json",
                "overview/overview.manifest.json",
            ):
                p = res / rel
                p.parent.mkdir(parents=True, exist_ok=True)
                p.write_text(
                    json.dumps({"step": rel.split("/")[0], "large_dataset": valid_block}),
                    encoding="utf-8",
                )
            manifest_path.write_text(
                json.dumps({"step": "de_excel", "large_dataset": valid_block}),
                encoding="utf-8",
            )
            probs2 = mod.check_large_dataset_manifests(res, plan)
            self.assertEqual(probs2, [])


if __name__ == "__main__":
    unittest.main()
