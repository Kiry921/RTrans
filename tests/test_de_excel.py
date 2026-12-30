import base64
import json
import math
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import openpyxl

from helpers import ROOT

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
from de_excel import (  # noqa: E402
    run_joint_step,
    run_model_step,
)

STEP = ROOT / "workflow" / "scripts" / "step_de_excel.py"


def write_tsv(path: Path, header, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\t".join(str(x) for x in header) + "\n")
        for row in rows:
            fh.write("\t".join("" if x is None else str(x) for x in row) + "\n")


def add_model(results: Path, slug: str, model: str, files: dict, extra: dict = None,
              organism="hsa"):
    modern = results / "models" / slug / "modern"
    modern.mkdir(parents=True, exist_ok=True)
    sizes = {}
    for rel, content in files.items():
        p = modern / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(content, encoding="utf-8", newline="\n")
        sizes[rel] = p.stat().st_size
    manifest = {
        "step": "modern_de",
        "model": model,
        "slug": slug,
        "organism": organism,
        "files": list(files.keys()),
        "file_sizes": sizes,
    }
    if extra:
        manifest.update(extra)
    (modern / "modern_de.manifest.json").write_text(
        json.dumps(manifest, indent=2), encoding="utf-8", newline="\n"
    )
    return manifest


def make_samples(root: Path):
    samples = root / "samples.tsv"
    write_tsv(
        samples,
        ["Sample names", "Condition", "Batch", "Age"],
        [
            ["s1", "control", "B1", 21],
            ["s2", "treatment", "B1", 22],
            ["s3", "control", "B2", 23],
            ["s4", "treatment", "B2", 24],
        ],
    )
    return samples


def make_config(root: Path, de_excel=None, models=None):
    import yaml
    cfg = {
        "species": "human",
        "organism": "human",
        "results_dir": "results",
        "samples": "samples.tsv",
        "counts": {"dir": "counts", "suffix": ".txt", "table": None},
        "models": models or [{"name": "M1", "slug": "m1"}],
        "steps": {"de_excel": True},
    }
    if de_excel is not None:
        cfg["de_excel"] = de_excel
    path = root / "config" / "config.yaml"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(yaml.safe_dump(cfg, sort_keys=False), encoding="utf-8", newline="\n")
    return path, cfg


def cf_entries(ws):
    out = []
    for cf in ws.conditional_formatting:
        for rule in cf.rules:
            out.append((str(cf.sqref), rule))
    return out


def data_bar_colors(ws):
    colors = []
    for _sqref, rule in cf_entries(ws):
        if rule.type == "dataBar" and rule.dataBar is not None:
            color = rule.dataBar.color
            if color is not None and color.rgb:
                colors.append(str(color.rgb).upper())
    return colors


def color_scale_rules(ws):
    return [rule for _sqref, rule in cf_entries(ws) if rule.type == "colorScale"]


def all_cell_strings(ws):
    vals = []
    for row in ws.iter_rows(values_only=True):
        for v in row:
            if v is not None:
                vals.append(str(v))
    return vals


def header_map(ws):
    headers = [ws.cell(1, c).value for c in range(1, ws.max_column + 1)]
    return {h: i + 1 for i, h in enumerate(headers)}


def row_dicts(ws):
    headers = [ws.cell(1, c).value for c in range(1, ws.max_column + 1)]
    out = []
    for r in range(2, ws.max_row + 1):
        out.append({h: ws.cell(r, c).value for c, h in enumerate(headers, start=1)})
    return out


def base_manifest_extra(**extra):
    data = {
        "method": "deseq2/limma",
        "features": ["deseq2", "limma_voom", "limma_trend"],
        "design_formula": "~ Condition + Batch",
        "design_formula_used": "~ Condition + Batch",
        "formula_source": "config",
        "coefficient": "Conditiontreatment",
        "limma_effect": "Condition:treatment_vs_control",
        "contrast": {"factor": "Condition", "numerator": "treatment", "denominator": "control"},
        "reference_levels": {"Condition": "control", "Batch": "B1"},
        "effect_description": "Condition: treatment vs control",
        "deseq2_coefficient": "Condition_treatment_vs_control",
        "deseq2_output_file": "de_deseq2_apeglm.tsv",
        "deseq2_shrinkage": {
            "requested": "apeglm", "actual": "apeglm", "applied": True,
            "fallback": False, "estimate": "apeglm-shrunk log2FC",
            "method_label": "DESeq2 + apeglm", "coefficient_sign": 1,
        },
        "counts_validation": {
            "fractional_counts": {"policy": "reject", "n_values": 0},
            "merge_separator": ",",
        },
        "counts_cache": {"status": "hit", "mode": "auto", "cache_key": "k123"},
        "counts_source": "counts_data",
        "samples_used": ["s1", "s2", "s3", "s4"],
        "n_genes_input": 4,
        "n_genes_tested": 4,
    }
    data.update(extra)
    return data


def standard_inferential_files():
    return {
        "de_deseq2_apeglm.tsv": (
            "gene_id\tbaseMean\tlog2FoldChange\tlfcSE\tstat\tpvalue\tpadj\tlog2FoldChange_MLE\tsymbol\tbiotype\n"
            "G1\t100\t2.5\t0.2\t5\t0.001\t0.01\t2.4\tSYM1\tprotein_coding\n"
            "G2\t50\t-2.0\t0.3\t-4\t0.0001\t0.001\t-2.1\tSYM2\tprotein_coding\n"
            "G3\t10\t0.5\t0.5\t1\t0.2\t0.5\t0.5\tSYM3\tprotein_coding\n"
            "G4\t20\tNA\t0.2\t1\tNA\tNA\tNA\tNA\tNA\n"
        ),
        "de_limma_voom.tsv": (
            "gene_id\tAveExpr\tlogFC\tt\tpvalue\tpadj\tB\tsymbol\n"
            "G1\t5\t2.4\t4\t0.002\t0.02\t1\tSYM1\n"
            "G2\t4\t-2.1\t5\t0.0002\t0.002\t2\tSYM2\n"
            "G3\t3\t0.4\t0.5\t0.3\t0.6\t0\tSYM3\n"
            "G4\t2\tNA\tNA\tNA\tNA\tNA\tNA\n"
        ),
        "de_limma_trend.tsv": (
            "gene_id\tAveExpr\tlogFC\tt\tpvalue\tpadj\tB\tsymbol\n"
            "G1\t5\t2.3\t3.5\t0.003\t0.03\t1\tSYM1\n"
            "G2\t4\t-2.0\t4.5\t0.0003\t0.003\t2\tSYM2\n"
            "G3\t3\t0.4\t0.5\t0.3\t0.6\t0\tSYM3\n"
            "G4\t2\tNA\tNA\tNA\tNA\tNA\tNA\n"
        ),
        "cpm_matrix.tsv": (
            "gene_id\ts1\ts2\ts3\ts4\n"
            "G1\t10\t100\t0\t50\n"
            "G2\t5\tNA\t20\t30\n"
            "G3\t1\t2\t3\t4\n"
            "G4\t0\t0\t0\t0\n"
        ),
    }


def build_simple_inferential(root: Path):
    results = root / "results"
    samples = make_samples(root)
    files = standard_inferential_files()
    add_model(results, "m1", "M1", files, base_manifest_extra())
    return results, samples


class PerModelWorkbookTests(unittest.TestCase):
    def test_inferential_workbook_sheets_formatting_summary_and_manifest(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            results, samples = build_simple_inferential(root)
            cfg_path, _ = make_config(root)
            plan_path = root / "analysis_plan.json"
            plan_path.write_text(json.dumps({
                "skip_reasons": {
                    "wgcna": {"code": "disabled_by_config", "detail": "steps.wgcna=false"},
                },
            }), encoding="utf-8")
            result = run_model_step(
                root=root, results_dir=results, config_path=cfg_path,
                samples_path=samples, slug="m1", model="M1", organism="hsa",
                plan_path=plan_path,
            )
            self.assertTrue(Path(result["workbook_path"]).exists())
            manifest = result["manifest"]
            self.assertEqual(manifest["step"], "de_excel")
            self.assertEqual(manifest["scope"], "model")
            self.assertEqual(manifest["model_class"], "inferential")
            self.assertEqual(manifest["files"], ["de_excel.xlsx"])
            self.assertEqual(
                manifest["file_sizes"]["de_excel.xlsx"],
                Path(result["workbook_path"]).stat().st_size,
            )
            self.assertEqual(manifest["thresholds"]["padj_threshold"], 0.05)
            self.assertEqual(manifest["thresholds"]["lfc_threshold"], 1.0)
            self.assertTrue(manifest["descriptive"] is False)
            self.assertEqual(manifest["expression"]["status"], "ok")
            self.assertIn("cpm_matrix.tsv", manifest["expression"]["source"])
            self.assertEqual(
                {m["method_key"]: m["status"] for m in manifest["methods"]},
                {
                    "deseq2_apeglm": "ok",
                    "limma_voom": "ok",
                    "limma_trend": "ok",
                    "edger_ql": "not_requested",
                },
            )
            self.assertIn("disabled_by_config",
                          {s["code"] for s in manifest["skipped_steps"]})
            self.assertEqual(manifest["counts_cache"]["status"], "hit")
            self.assertIn("fractional_counts", json.dumps(manifest["counts_validation"]))
            self.assertIn("modern_de.manifest.json", manifest["provenance"]["modern_de_manifest"])

            wb = openpyxl.load_workbook(result["workbook_path"])
            self.assertEqual(
                wb.sheetnames,
                ["Summary", "DE_DESeq2_apeglm", "DE_limma_voom", "DE_limma_trend",
                 "Methods", "Expression_CPM", "Expression_log2CPM", "Sample_metadata"],
            )
            for name in ("DE_DESeq2_apeglm", "DE_limma_voom", "DE_limma_trend",
                         "Methods", "Expression_CPM", "Expression_log2CPM",
                         "Sample_metadata", "Summary"):
                ws = wb[name]
                self.assertEqual(ws.freeze_panes, "A2", name)
                self.assertIsNotNone(ws.auto_filter.ref, name)
            ws = wb["DE_DESeq2_apeglm"]
            hdr = header_map(ws)
            for col in ("method_status", "gene_id", "symbol", "log2FoldChange",
                        "pvalue", "padj", "significant"):
                self.assertIn(col, hdr)
            rows = row_dicts(ws)
            # sorted by (padj, |log2FC| desc, gene_id): G2 (padj .001), G1 (.01), G3 (.5), G4 (NA)
            self.assertEqual([r["gene_id"] for r in rows], ["G2", "G1", "G3", "G4"])
            self.assertTrue(str(rows[0]["method_status"]).startswith("inferential"))
            self.assertEqual(rows[0]["significant"], "yes")
            self.assertEqual(rows[1]["significant"], "yes")
            self.assertEqual(rows[2]["significant"], "no")
            self.assertEqual(rows[3]["log2FoldChange"], "NA")
            self.assertEqual(rows[3]["padj"], "NA")
            self.assertEqual(rows[3]["significant"], "no")
            # Direction-aware log2FC data bars (orange up / blue down)
            colors = data_bar_colors(ws)
            self.assertIn("FFE26500", colors)
            self.assertIn("FF1D88EA", colors)
            # p/FDR three-color scales
            scales = color_scale_rules(ws)
            self.assertGreaterEqual(len(scales), 2)
            for rule in scales:
                self.assertEqual(len(rule.colorScale.color), 3)
            # CPM color scales and log2CPM data bars
            self.assertGreaterEqual(len(color_scale_rules(wb["Expression_CPM"])), 4)
            self.assertIn("FFFFB910", data_bar_colors(wb["Expression_log2CPM"]))
            # Expression values: explicit NA for missing/zero log2CPM
            cpm_ws = wb["Expression_CPM"]
            cpm_rows = row_dicts(cpm_ws)
            by_gene = {r["gene_id"]: r for r in cpm_rows}
            self.assertEqual(by_gene["G1"]["s3"], 0)
            self.assertEqual(by_gene["G2"]["s2"], "NA")
            log_rows = {r["gene_id"]: r for r in row_dicts(wb["Expression_log2CPM"])}
            self.assertEqual(log_rows["G1"]["s3"], "NA")
            self.assertEqual(log_rows["G2"]["s2"], "NA")
            self.assertAlmostEqual(log_rows["G1"]["s2"], math.log2(100), places=6)
            # Sample metadata
            sm_ws = wb["Sample_metadata"]
            sm_rows = row_dicts(sm_ws)
            self.assertEqual([r["Sample names"] for r in sm_rows], ["s1", "s2", "s3", "s4"])
            self.assertEqual(sm_rows[0]["used_in_model"], "yes")
            self.assertEqual(sm_rows[0]["in_cpm_matrix"], "yes")
            # Summary contains required design/thresholds/fallbacks/provenance
            summary_text = " | ".join(all_cell_strings(wb["Summary"]))
            for needle in (
                "~ Condition + Batch", "Condition:treatment_vs_control",
                "Condition=control", "Batch=B1", "0.05", "1.0",
                "fractional_counts", "hit", "disabled_by_config",
                "modern_de.manifest.json", "de_excel.xlsx",
            ):
                self.assertIn(needle, summary_text)
            methods = row_dicts(wb["Methods"])
            self.assertEqual(
                {m["method_key"]: m["status"] for m in methods},
                {
                    "deseq2_apeglm": "ok",
                    "limma_voom": "ok",
                    "limma_trend": "ok",
                    "edger_ql": "not_requested",
                },
            )
            self.assertGreater(max(ws.column_dimensions["A"].width or 0, 1), 5)

    def test_manifest_limits_and_summary_visibility_for_caps(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            results, samples = build_simple_inferential(root)
            cfg_path, _ = make_config(root, de_excel={
                "max_genes": 2,
                "max_formatted_cells": 0,
            })
            result = run_model_step(
                root=root, results_dir=results, config_path=cfg_path,
                samples_path=samples, slug="m1", model="M1", organism="hsa",
            )
            manifest = result["manifest"]
            limits = manifest["limits"]
            self.assertEqual(limits["max_genes"], 2)
            self.assertEqual(limits["max_formatted_cells"], 0)
            self.assertTrue(limits["applied"]["max_genes"])
            self.assertTrue(limits["applied"]["max_formatted_cells"])
            self.assertTrue(limits["truncated"])
            self.assertIn("DE_DESeq2_apeglm", limits["truncated_sheets"])
            self.assertIn("max_genes_truncated", limits["truncated_warning_codes"])
            self.assertTrue(manifest["truncation"]["any_truncated"])
            self.assertTrue(manifest["truncation"]["formatted_cells_truncated"])
            wb = openpyxl.load_workbook(result["workbook_path"])
            rows = row_dicts(wb["DE_DESeq2_apeglm"])
            self.assertEqual(len(rows), 2)
            summary_text = " | ".join(all_cell_strings(wb["Summary"]))
            self.assertIn("truncation_summary", summary_text)
            self.assertIn("truncated=True", summary_text)
            self.assertIn("DE_DESeq2_apeglm", summary_text)
            self.assertIn("max_formatted_cells=0", summary_text)
            methods = {m["method_key"]: m for m in manifest["methods"]}
            self.assertTrue(methods["deseq2_apeglm"]["truncated"])
            self.assertEqual(methods["deseq2_apeglm"]["rows_written"], 2)

    def test_deseq2_mle_fallback_and_descriptive_two_sample(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            results = root / "results"
            samples = make_samples(root)
            cfg_path, _ = make_config(root, models=[
                {"name": "M1", "slug": "m1"}, {"name": "M2", "slug": "m2"},
            ])
            # M1: explicit MLE fallback
            m1_files = {
                "de_deseq2_mle.tsv": (
                    "gene_id\tbaseMean\tlog2FoldChange\tlfcSE\tstat\tpvalue\tpadj\tlog2FoldChange_MLE\tsymbol\n"
                    "G1\t100\t1.8\t0.2\t4\t0.001\t0.01\t1.8\tSYM1\n"
                    "G2\t50\t-1.5\t0.3\t-3\t0.002\t0.02\t-1.5\tSYM2\n"
                ),
                "cpm_matrix.tsv": "gene_id\ts1\ts2\nG1\t10\t20\nG2\t5\t5\n",
            }
            m1_extra = base_manifest_extra(
                features=["deseq2"],
                deseq2_output_file="de_deseq2_mle.tsv",
                deseq2_shrinkage={
                    "requested": "apeglm", "actual": "MLE", "applied": False,
                    "fallback": True, "estimate": "MLE log2FC (unshrunken)",
                    "method_label": "DESeq2 (MLE log2FC; apeglm failed)",
                    "reason": "apeglm lfcShrink failed: test",
                    "output_file": "de_deseq2_mle.tsv",
                    "coefficient_sign": -1,
                },
            )
            add_model(results, "m1", "M1", m1_files, m1_extra)
            res1 = run_model_step(
                root=root, results_dir=results, config_path=cfg_path,
                samples_path=samples, slug="m1", model="M1", organism="hsa",
            )
            wb1 = openpyxl.load_workbook(res1["workbook_path"])
            self.assertIn("DE_DESeq2_MLE", wb1.sheetnames)
            self.assertNotIn("DE_DESeq2_apeglm", wb1.sheetnames)
            rows = row_dicts(wb1["DE_DESeq2_MLE"])
            self.assertTrue(all("fallback" in str(r["method_status"]).lower() for r in rows))
            self.assertTrue(any("MLE" in str(r["method_status"]) for r in rows))
            self.assertIn("apeglm lfcShrink failed", " | ".join(all_cell_strings(wb1["Summary"])))
            self.assertTrue(res1["manifest"]["descriptive"] is False)
            self.assertTrue(res1["manifest"]["deseq2_shrinkage"]["fallback"])
            self.assertEqual(
                [f["code"] for f in res1["manifest"]["fallbacks"]],
                ["deseq2_shrinkage_mle"],
            )
            self.assertEqual(res1["manifest"]["design"]["coefficient_sign"], -1)

            # M2: descriptive two-sample (no p-values, never significant)
            m2_files = {
                "de_log2fc_only.tsv": (
                    "gene_id\tbaseMean\tlog2FoldChange\tlfcSE\tstat\tpvalue\tpadj\tsymbol\n"
                    "DG1\t10\t5.0\tNA\tNA\t0.01\t0.02\tDSYM\n"
                    "DG2\t20\t-3.0\tNA\tNA\tNA\tNA\tDSYM2\n"
                ),
                "cpm_matrix.tsv": "gene_id\ts1\ts2\nDG1\t10\t50\nDG2\t20\t5\n",
            }
            add_model(results, "m2", "M2", m2_files, {
                "method": "two_sample_log2fc_only",
                "features": [],
                "two_sample_groups": {"numerator": "treatment", "denominator": "control"},
                "effect_description": "descriptive log2FC: treatment vs control (no p-values)",
            })
            res2 = run_model_step(
                root=root, results_dir=results, config_path=cfg_path,
                samples_path=samples, slug="m2", model="M2", organism="hsa",
            )
            self.assertEqual(res2["manifest"]["model_class"], "descriptive")
            self.assertTrue(res2["manifest"]["descriptive"])
            self.assertIn("descriptive; no p-values", res2["manifest"]["status_detail"])
            wb2 = openpyxl.load_workbook(res2["workbook_path"])
            self.assertIn("DE_two_sample_log2FC", wb2.sheetnames)
            ws = wb2["DE_two_sample_log2FC"]
            rows = row_dicts(ws)
            self.assertEqual([r["gene_id"] for r in rows], ["DG1", "DG2"])
            for r in rows:
                self.assertEqual(r["method_status"], "descriptive; no p-values")
                self.assertEqual(r["pvalue"], "NA")
                self.assertEqual(r["padj"], "NA")
                self.assertNotIn("significant", r)
            self.assertEqual(len(color_scale_rules(ws)), 0)
            self.assertIn("FFE26500", data_bar_colors(ws))
            self.assertIn("FF1D88EA", data_bar_colors(ws))
            summary_text = " | ".join(all_cell_strings(wb2["Summary"]))
            self.assertIn("descriptive; no p-values", summary_text)
            self.assertIn("two_sample:treatment_vs_control", summary_text)
            methods = {m["method_key"]: m["status"] for m in row_dicts(wb2["Methods"])}
            self.assertEqual(methods["two_sample_log2fc_only"], "ok")
            self.assertEqual(methods["deseq2"], "not_applicable")

    def test_missing_methods_na_legacy_cpm_fallback_and_unavailable_cpm(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            results = root / "results"
            samples = make_samples(root)
            cfg_path, _ = make_config(root, models=[
                {"name": "M1", "slug": "m1"}, {"name": "M2", "slug": "m2"},
            ])
            files = {
                "de_limma_voom.tsv": (
                    "gene_id\tAveExpr\tlogFC\tt\tpvalue\tpadj\tB\tsymbol\n"
                    "G1\t5\t2.4\t4\t0.002\t0.02\t1\tSYM1\n"
                    "G2\t4\tNA\tNA\tNA\tNA\tNA\tNA\n"
                ),
            }
            extra = base_manifest_extra(
                features=["deseq2", "limma_voom", "limma_trend"],
                deseq2_output_file=None,
                deseq2_shrinkage=None,
            )
            # remove None fields to simulate missing declarations
            add_model(results, "m1", "M1", files, extra)
            # Legacy CPMs.tsv layout: header sample names only (no gene column)
            cpm_path = results / "CPMs.tsv"
            write_tsv(
                cpm_path, ["s1", "s2", "s3", "s4"],
                [
                    ["G1", 10, 100, 0, 50],
                    ["G2", 5, "NA", 20, 30],
                ],
            )
            prep_path = results / "prepare.manifest.json"
            prep_path.write_text(json.dumps({
                "step": "prepare",
                "files": ["CPMs.tsv"],
                "file_sizes": {"CPMs.tsv": cpm_path.stat().st_size},
            }), encoding="utf-8")
            # Manifest must not declare cpm_matrix.tsv; add legacy alignment record
            manifest_path = results / "models" / "m1" / "modern" / "modern_de.manifest.json"
            man = json.loads(manifest_path.read_text(encoding="utf-8"))
            man["legacy_cpm_alignment"] = {"n_cpm_genes": 2, "source": "legacy Prepare CPMs.tsv"}
            manifest_path.write_text(json.dumps(man), encoding="utf-8")
            res1 = run_model_step(
                root=root, results_dir=results, config_path=cfg_path,
                samples_path=samples, slug="m1", model="M1", organism="hsa",
                legacy_cpm=cpm_path, legacy_prepare_manifest=prep_path,
            )
            wb1 = openpyxl.load_workbook(res1["workbook_path"])
            self.assertNotIn("DE_DESeq2_apeglm", wb1.sheetnames)
            self.assertNotIn("DE_DESeq2_MLE", wb1.sheetnames)
            self.assertNotIn("DE_limma_trend", wb1.sheetnames)
            self.assertIn("DE_limma_voom", wb1.sheetnames)
            methods = {m["method_key"]: m for m in row_dicts(wb1["Methods"])}
            self.assertEqual(methods["deseq2"]["status"], "missing")
            self.assertEqual(methods["limma_trend"]["status"], "missing")
            self.assertEqual(methods["limma_voom"]["status"], "ok")
            rows = row_dicts(wb1["DE_limma_voom"])
            self.assertEqual(rows[1]["logFC"], "NA")
            self.assertEqual(rows[1]["padj"], "NA")
            # Legacy CPM fallback parsed (header without gene column)
            cpm_rows = {r["gene_id"]: r for r in row_dicts(wb1["Expression_CPM"])}
            self.assertEqual(cpm_rows["G1"]["s2"], 100)
            self.assertEqual(cpm_rows["G2"]["s2"], "NA")
            log_rows = {r["gene_id"]: r for r in row_dicts(wb1["Expression_log2CPM"])}
            self.assertEqual(log_rows["G1"]["s3"], "NA")  # CPM == 0 -> NA
            self.assertAlmostEqual(log_rows["G1"]["s2"], math.log2(100), places=6)
            self.assertTrue(res1["manifest"]["expression"]["legacy_fallback"])
            self.assertTrue(res1["manifest"]["legacy_cpm_fallback"])
            self.assertEqual(
                [f["code"] for f in res1["manifest"]["fallbacks"]],
                ["legacy_cpm_fallback"],
            )
            summary_text = " | ".join(all_cell_strings(wb1["Summary"]))
            self.assertIn("legacy results/CPMs.tsv", summary_text)
            self.assertIn("legacy_cpm_fallback", summary_text)
            self.assertIn("missing", summary_text)

            # M2: no CPM source at all -> explicit status, no silent zero fill
            add_model(results, "m2", "M2", {
                "de_limma_voom.tsv": (
                    "gene_id\tlogFC\tpvalue\tpadj\nG1\t2.0\t0.01\t0.02\n"
                ),
            }, {
                "method": "deseq2/limma",
                "features": ["limma_voom"],
            })
            res2 = run_model_step(
                root=root, results_dir=results, config_path=cfg_path,
                samples_path=samples, slug="m2", model="M2", organism="hsa",
            )
            wb2 = openpyxl.load_workbook(res2["workbook_path"])
            for name in ("Expression_CPM", "Expression_log2CPM"):
                ws = wb2[name]
                self.assertEqual(ws.cell(1, 1).value, "gene_id")
                self.assertEqual(ws.cell(1, 2).value, "status")
                self.assertEqual(ws.cell(2, 1).value, "NA")
                self.assertIn("unavailable", str(ws.cell(2, 2).value))
            self.assertNotEqual(res2["manifest"]["expression"]["status"], "ok")
            self.assertTrue(any(
                w["code"] == "cpm_source_unavailable"
                for w in res2["manifest"]["warnings"]
            ))


def build_joint_project(root: Path, descriptive=True):
    results = root / "results"
    samples = make_samples(root)
    # m1 inferential: DESeq2 + limma-voom
    m1_files = {
        "de_deseq2_apeglm.tsv": (
            "gene_id\tbaseMean\tlog2FoldChange\tlfcSE\tstat\tpvalue\tpadj\tsymbol\n"
            "G1\t100\t2.5\t0.2\t5\t0.001\t0.001\tSYM1\n"
            "G2\t50\t2.0\t0.3\t4\t0.01\t0.01\tSYM2\n"
            "G3\t30\t1.2\t0.3\t3\t0.01\t0.01\tSYM3\n"
            "G4\t30\t1.2\t0.3\t3\t0.01\t0.01\tSYM4\n"
            "G5\t20\t0.5\t0.3\t1\t0.2\t0.2\tSYM5\n"
            "G6\t10\t1.5\tNA\tNA\tNA\tNA\tSYM6\n"
        ),
        "de_limma_voom.tsv": (
            "gene_id\tAveExpr\tlogFC\tt\tpvalue\tpadj\tB\tsymbol\n"
            "G1\t5\t2.4\t4\t0.002\t0.002\t1\tSYM1\n"
            "G2\t4\t2.1\t4\t0.02\t0.02\t2\tSYM2\n"
            "G3\t3\t1.1\t3\t0.02\t0.02\t1\tSYM3\n"
            "G4\t3\t1.1\t3\t0.02\t0.02\t1\tSYM4\n"
            "G5\t2\t0.4\t1\t0.3\t0.3\t0\tSYM5\n"
            "G6\t1\t1.4\tNA\tNA\tNA\tNA\tSYM6\n"
        ),
        "cpm_matrix.tsv": (
            "gene_id\ts1\ts2\ts3\ts4\n"
            "G1\t10\t100\t0\t50\n"
            "G2\t20\t80\t5\t40\n"
            "G3\t30\t60\t10\t30\n"
            "G4\t40\t50\t15\t20\n"
            "G5\t5\t10\t2\t3\n"
            "G6\t0\t0\t0\t0\n"
        ),
    }
    add_model(results, "m1", "M1", m1_files, base_manifest_extra())
    # m2 inferential with reversed direction, limma-voom only
    m2_files = {
        "de_limma_voom.tsv": (
            "gene_id\tAveExpr\tlogFC\tt\tpvalue\tpadj\tB\tsymbol\n"
            "G1\t5\t2.2\t4\t0.0005\t0.0005\t1\tSYM1\n"
            "G2\t4\t1.5\t3\t0.03\t0.03\t1\tSYM2\n"
            "G7\t2\t1.0\t2\tNA\tNA\t0\tSYM7\n"
        ),
        "cpm_matrix.tsv": (
            "gene_id\ts1\ts2\ts3\ts4\n"
            "G1\t15\t120\t2\t55\n"
            "G2\t25\t70\t8\t45\n"
            "G7\t5\t5\t5\t5\n"
        ),
    }
    add_model(results, "m2", "M2", m2_files, {
        "method": "deseq2/limma",
        "features": ["limma_voom"],
        "design_formula": "~ Condition",
        "contrast": {"factor": "Condition", "numerator": "control", "denominator": "treatment"},
        "reference_levels": {"Condition": "treatment"},
        "limma_effect": "Condition:control_vs_treatment",
        "effect_description": "Condition: control vs treatment",
    })
    if descriptive:
        m3_files = {
            "de_log2fc_only.tsv": (
                "gene_id\tbaseMean\tlog2FoldChange\tlfcSE\tstat\tpvalue\tpadj\tsymbol\n"
                "DG1\t10\t5.0\tNA\tNA\tNA\tNA\tDSYM1\n"
                "DG2\t20\t-3.0\tNA\tNA\tNA\tNA\tDSYM2\n"
            ),
            "cpm_matrix.tsv": (
                "gene_id\ts1\ts2\ts3\ts4\n"
                "DG1\t10\t50\t20\t60\n"
                "DG2\t20\t5\t30\t10\n"
            ),
        }
        add_model(results, "m3", "M3", m3_files, {
            "method": "two_sample_log2fc_only",
            "features": [],
            "two_sample_groups": {"numerator": "treatment", "denominator": "control"},
            "effect_description": "descriptive log2FC: treatment vs control (no p-values)",
        })
    models = [
        {"name": "M1", "slug": "m1"},
        {"name": "M2", "slug": "m2"},
    ]
    if descriptive:
        models.append({"name": "M3", "slug": "m3"})
    return results, samples, models


class JointWorkbookTests(unittest.TestCase):
    def test_joint_ranking_ties_descriptive_separation_and_profiles(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            results, samples, models = build_joint_project(root, descriptive=True)
            cfg_path, _ = make_config(root, models=models)
            plan_path = root / "analysis_plan.json"
            plan_path.write_text(json.dumps({"skip_reasons": {}}), encoding="utf-8")
            result = run_joint_step(
                root=root, results_dir=results, config_path=cfg_path,
                samples_path=samples, models=models, organism="hsa",
                plan_path=plan_path,
            )
            manifest = result["manifest"]
            self.assertEqual(manifest["scope"], "joint")
            self.assertEqual(manifest["files"], ["de_excel.xlsx"])
            self.assertEqual(
                manifest["file_sizes"]["de_excel.xlsx"],
                Path(result["workbook_path"]).stat().st_size,
            )
            self.assertEqual(manifest["models_included"], ["m1", "m2", "m3"])
            self.assertEqual(manifest["descriptive_models"], ["m3"])
            self.assertEqual(manifest["inferential_models"], ["m1", "m2"])
            self.assertEqual(manifest["thresholds"]["padj_threshold"], 0.05)
            self.assertEqual(manifest["thresholds"]["lfc_threshold"], 1.0)
            self.assertEqual(
                manifest["ranking_counts"],
                {
                    "genes_inferential_seen": 7,
                    "genes_with_valid_inferential_pvalue": 5,
                    "genes_significant_ranked": 4,
                    "genes_excluded_no_valid_pvalue": 2,
                    "genes_valid_not_significant": 1,
                },
            )
            self.assertIn("multiple_directions",
                          {w["code"] for w in manifest["warnings"]})
            self.assertEqual(len(manifest["top_n"]), 4)
            self.assertEqual(
                [t["sheet_name"] for t in manifest["top_n"]],
                ["Top_5000", "Top_1000", "Top_100", "Top_50"],
            )
            for t in manifest["top_n"]:
                self.assertEqual(t["n_passing"], 4)
                self.assertEqual(t["rows_written"], 4)
                self.assertIn("fewer genes than requested", t["status"])
            self.assertTrue(manifest["status_detail"])

            wb = openpyxl.load_workbook(result["workbook_path"])
            for name in (
                "Summary", "Models", "Methods", "Top_5000", "Top_1000", "Top_100",
                "Top_50", "TopN_status", "Excluded_genes", "LogFC_inferential",
                "Padj_inferential", "LogFC_descriptive", "CPM_profiles",
                "log2CPM_profiles", "Sample_metadata",
            ):
                self.assertIn(name, wb.sheetnames)
            for name in ("Top_5000", "Top_1000", "Top_100", "Top_50",
                         "LogFC_inferential", "Padj_inferential",
                         "LogFC_descriptive", "CPM_profiles",
                         "log2CPM_profiles", "Models", "Methods", "Summary"):
                ws = wb[name]
                self.assertEqual(ws.freeze_panes, "A2", name)
                self.assertIsNotNone(ws.auto_filter.ref, name)

            # Top-N deterministic ranking: G1, G2, then G3/G4 tie broken by gene_id
            ws_top = wb["Top_50"]
            rows = row_dicts(ws_top)
            self.assertEqual([r["gene_id"] for r in rows], ["G1", "G2", "G3", "G4"])
            self.assertEqual([r["rank"] for r in rows], [1, 2, 3, 4])
            self.assertEqual(rows[0]["n_models_significant"], 2)
            self.assertEqual(rows[0]["n_methods_significant"], 3)
            self.assertEqual(rows[1]["n_models_significant"], 2)
            self.assertEqual(rows[1]["n_methods_significant"], 3)
            self.assertEqual(rows[2]["n_models_significant"], 1)
            self.assertEqual(rows[2]["n_methods_significant"], 2)
            self.assertLessEqual(rows[0]["min_padj"], rows[1]["min_padj"])
            self.assertEqual(rows[2]["min_padj"], rows[3]["min_padj"])
            self.assertEqual(rows[2]["max_abs_log2FC"], rows[3]["max_abs_log2FC"])
            # Top sheets contain no descriptive genes and no invalid-p genes
            all_top_genes = {r["gene_id"] for name in ("Top_5000", "Top_1000", "Top_100", "Top_50")
                             for r in row_dicts(wb[name])}
            self.assertNotIn("G5", all_top_genes)
            self.assertNotIn("G6", all_top_genes)
            self.assertNotIn("G7", all_top_genes)
            self.assertNotIn("DG1", all_top_genes)
            self.assertIn("FFE26500", data_bar_colors(ws_top))
            self.assertIn("FF1D88EA", data_bar_colors(wb["LogFC_descriptive"]))
            self.assertGreaterEqual(len(color_scale_rules(ws_top)), 2)

            # Excluded_genes lists genes without valid inferential p-values
            excluded = row_dicts(wb["Excluded_genes"])
            self.assertEqual({r["gene_id"] for r in excluded}, {"G6", "G7"})
            for r in excluded:
                self.assertIn("no valid inferential p-value", r["reason"])

            # Descriptive sheet is separate and explicitly marked
            desc = row_dicts(wb["LogFC_descriptive"])
            self.assertEqual({r["gene_id"] for r in desc}, {"DG1", "DG2"})
            self.assertEqual({r["slug"] for r in desc}, {"m3"})
            for r in desc:
                self.assertEqual(r["method_status"], "descriptive; no p-values")
            self.assertEqual(desc[0]["gene_id"], "DG1")  # sorted by |log2FC|

            # Inferential LogFC/Padj sheets: per-method columns labelled with direction
            log_headers = [wb["LogFC_inferential"].cell(1, c).value
                           for c in range(1, wb["LogFC_inferential"].max_column + 1)]
            self.assertTrue(any("m1:deseq2_apeglm" in str(h) and "treatment_vs_control" in str(h)
                                for h in log_headers))
            self.assertTrue(any("m2:limma_voom" in str(h) and "control_vs_treatment" in str(h)
                                for h in log_headers))
            self.assertFalse(any("DG1" in str(h) for h in log_headers))
            log_rows = row_dicts(wb["LogFC_inferential"])
            self.assertEqual([r["gene_id"] for r in log_rows], ["G1", "G2", "G3", "G4"])
            self.assertEqual({r["gene_id"] for r in log_rows}.intersection({"DG1", "DG2"}), set())
            padj_headers = [wb["Padj_inferential"].cell(1, c).value
                            for c in range(1, wb["Padj_inferential"].max_column + 1)]
            self.assertFalse(any("descriptive" in str(h).lower() for h in padj_headers))
            self.assertGreaterEqual(len(color_scale_rules(wb["Padj_inferential"])), 1)

            # CPM / log2CPM profiles across models for selected top genes
            cpm_headers = [wb["CPM_profiles"].cell(1, c).value
                           for c in range(1, wb["CPM_profiles"].max_column + 1)]
            self.assertIn("m1:s1", cpm_headers)
            self.assertIn("m2:s1", cpm_headers)
            self.assertIn("m3:s1", cpm_headers)
            cpm_rows = {r["gene_id"]: r for r in row_dicts(wb["CPM_profiles"])}
            self.assertEqual(set(cpm_rows), {"G1", "G2", "G3", "G4"})
            self.assertEqual(cpm_rows["G1"]["m1:s2"], 100)
            self.assertEqual(cpm_rows["G1"]["m2:s2"], 120)
            self.assertEqual(cpm_rows["G1"]["m3:s2"], "NA")  # gene absent in model CPM
            log_rows_cpm = {r["gene_id"]: r for r in row_dicts(wb["log2CPM_profiles"])}
            self.assertEqual(log_rows_cpm["G1"]["m1:s3"], "NA")  # CPM 0 -> NA
            self.assertGreaterEqual(len(color_scale_rules(wb["CPM_profiles"])), 4)
            self.assertIn("FFFFB910", data_bar_colors(wb["log2CPM_profiles"]))

            # Models sheet: descriptive significance status explicit
            models_rows = {r["slug"]: r for r in row_dicts(wb["Models"])}
            self.assertEqual(models_rows["m1"]["model_class"], "inferential")
            self.assertEqual(models_rows["m3"]["model_class"], "descriptive")
            self.assertEqual(models_rows["m3"]["n_significant"], "NA")
            self.assertIn("descriptive; no p-values", models_rows["m3"]["significance_status"])

            # Summary contains ranking/thresholds/policy/provenance/top statuses
            summary_text = " | ".join(all_cell_strings(wb["Summary"]))
            for needle in (
                "n_models_significant", "min_padj", "max_abs_log2FC",
                "padj_threshold", "0.05", "lfc_threshold",
                "descriptive; no p-values", "Top_50", "fewer genes than requested",
                "multiple_directions", "modern_de.manifest.json",
            ):
                self.assertIn(needle, summary_text)
            top_status = row_dicts(wb["TopN_status"])
            self.assertEqual(len(top_status), 4)
            self.assertTrue(all(r["rows_written"] == 4 for r in top_status))
            self.assertTrue(all(r["n_passing"] == 4 for r in top_status))

            # Joint vs per-model consistency for the same DE table
            res_m1 = run_model_step(
                root=root, results_dir=results, config_path=cfg_path,
                samples_path=samples, slug="m1", model="M1", organism="hsa",
            )
            wb_m1 = openpyxl.load_workbook(res_m1["workbook_path"])
            per_rows = {r["gene_id"]: r for r in row_dicts(wb_m1["DE_DESeq2_apeglm"])}
            top_by_gene = {r["gene_id"]: r for r in rows}
            self.assertAlmostEqual(
                float(per_rows["G1"]["log2FoldChange"]),
                float(top_by_gene["G1"]["m1:deseq2_apeglm:log2FC"]),
                places=6,
            )
            self.assertAlmostEqual(
                float(per_rows["G1"]["padj"]),
                float(top_by_gene["G1"]["m1:deseq2_apeglm:padj"]),
                places=9,
            )

    def test_joint_custom_top_n_max_models_max_genes_and_tie_break(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            results, samples, models = build_joint_project(root, descriptive=True)
            cfg_path, _ = make_config(root, de_excel={
                "top_n": [3, 1],
                "padj_threshold": 0.05,
                "lfc_threshold": 1.0,
                "max_genes": 2,
                "max_models": 1,
            }, models=models)
            result = run_joint_step(
                root=root, results_dir=results, config_path=cfg_path,
                samples_path=samples, models=models, organism="hsa",
            )
            manifest = result["manifest"]
            self.assertEqual(manifest["models_included"], ["m1"])
            self.assertEqual(manifest["models_excluded_by_max_models"], ["m2", "m3"])
            self.assertIn("max_models_truncated",
                          {w["code"] for w in manifest["warnings"]})
            self.assertEqual([t["sheet_name"] for t in manifest["top_n"]],
                             ["Top_3", "Top_1"])
            self.assertTrue(manifest["top_n"][0]["capped_by_max_genes"])
            self.assertEqual(manifest["top_n"][0]["effective_limit"], 2)
            self.assertFalse(manifest["top_n"][1]["capped_by_max_genes"])
            self.assertEqual(manifest["top_n"][1]["effective_limit"], 1)
            self.assertEqual(manifest["top_n"][0]["rows_written"], 2)
            self.assertEqual(manifest["top_n"][1]["rows_written"], 1)
            # Only m1 inferential genes: G1, G2 significant; G3/G4 tie for 3rd
            # but effective limit is 2 due to max_genes; ranking still deterministic.
            wb = openpyxl.load_workbook(result["workbook_path"])
            self.assertIn("Top_3", wb.sheetnames)
            self.assertIn("Top_1", wb.sheetnames)
            self.assertNotIn("Top_5000", wb.sheetnames)
            top3 = row_dicts(wb["Top_3"])
            self.assertEqual([r["gene_id"] for r in top3], ["G1", "G2"])
            top1 = row_dicts(wb["Top_1"])
            self.assertEqual([r["gene_id"] for r in top1], ["G1"])
            models_rows = {r["slug"]: r for r in row_dicts(wb["Models"])}
            self.assertEqual(models_rows["m1"]["included"], True)
            self.assertEqual(models_rows["m2"]["included"], False)
            self.assertEqual(models_rows["m2"]["status"], "excluded_by_max_models")
            self.assertEqual(models_rows["m3"]["included"], False)
            # max_genes caps per-model DE sheet rows and profiles
            de_ws = wb["LogFC_inferential"]
            self.assertEqual(de_ws.max_row - 1, 2)
            # m2/m3 excluded from profile columns
            cpm_headers = [wb["CPM_profiles"].cell(1, c).value
                           for c in range(1, wb["CPM_profiles"].max_column + 1)]
            self.assertTrue(any(str(h).startswith("m1:") for h in cpm_headers))
            self.assertFalse(any(str(h).startswith("m2:") for h in cpm_headers))
            self.assertFalse(any(str(h).startswith("m3:") for h in cpm_headers))
            self.assertIn("max_genes_truncated",
                          {w["code"] for w in manifest["warnings"]})

    def test_joint_manifest_limits_and_summary_visibility(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            results, samples, models = build_joint_project(root, descriptive=True)
            cfg_path, _ = make_config(root, de_excel={
                "top_n": [3, 1],
                "max_genes": 2,
                "max_models": 1,
                "max_formatted_cells": 0,
            }, models=models)
            result = run_joint_step(
                root=root, results_dir=results, config_path=cfg_path,
                samples_path=samples, models=models, organism="hsa",
            )
            manifest = result["manifest"]
            limits = manifest["limits"]
            self.assertEqual(limits["max_models"], 1)
            self.assertEqual(limits["max_genes"], 2)
            self.assertTrue(limits["applied"]["max_models"])
            self.assertTrue(limits["applied"]["max_genes"])
            self.assertTrue(limits["truncated"])
            self.assertIn("Models", limits["truncated_sheets"])
            self.assertIn("max_models_truncated", limits["truncated_warning_codes"])
            self.assertTrue(manifest["truncation"]["any_truncated"])
            self.assertEqual(
                manifest["truncation"]["models_excluded_by_max_models"], ["m2", "m3"]
            )
            wb = openpyxl.load_workbook(result["workbook_path"])
            summary_text = " | ".join(all_cell_strings(wb["Summary"]))
            self.assertIn("truncation_summary", summary_text)
            self.assertIn("truncated=True", summary_text)
            self.assertIn("max_models=1", summary_text)
            self.assertIn("max_genes=2", summary_text)
            self.assertEqual(len(row_dicts(wb["Top_3"])), 2)

    def test_joint_descriptive_only_and_no_inferential(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            results, samples, _models = build_joint_project(root, descriptive=True)
            models = [{"name": "M3", "slug": "m3"}]
            cfg_path, _ = make_config(root, de_excel={"top_n": [10, 5]}, models=models)
            result = run_joint_step(
                root=root, results_dir=results, config_path=cfg_path,
                samples_path=samples, models=models, organism="hsa",
            )
            manifest = result["manifest"]
            self.assertEqual(manifest["inferential_models"], [])
            self.assertEqual(manifest["descriptive_models"], ["m3"])
            self.assertEqual(manifest["ranking_counts"]["genes_significant_ranked"], 0)
            self.assertIn("no_inferential_models",
                          {w["code"] for w in manifest["warnings"]})
            self.assertIn("no inferential models", manifest["status_detail"])
            for t in manifest["top_n"]:
                self.assertEqual(t["rows_written"], 0)
                self.assertIn("empty", t["status"])
            wb = openpyxl.load_workbook(result["workbook_path"])
            for name in ("Top_10", "Top_5"):
                ws = wb[name]
                self.assertEqual(ws.max_row, 1)  # header only, no fake rows
                self.assertEqual(ws.freeze_panes, "A2")
            self.assertGreaterEqual(len(row_dicts(wb["LogFC_descriptive"])), 2)
            self.assertEqual(wb["LogFC_inferential"].max_column, 2)
            self.assertEqual(wb["LogFC_inferential"].max_row, 1)
            self.assertEqual(wb["Padj_inferential"].max_row, 1)
            # Descriptive-only profiles select descriptive top genes explicitly
            cpm_rows = row_dicts(wb["CPM_profiles"])
            self.assertEqual(cpm_rows[0]["gene_id"], "DG1")
            self.assertIn("descriptive_only", manifest["profile_selection"]["source"])

    def test_joint_unavailable_model_and_per_model_missing_manifest(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            results, samples, models = build_joint_project(root, descriptive=False)
            models.append({"name": "M4", "slug": "m4"})
            cfg_path, _ = make_config(root, models=models)
            # Joint workbook records unavailable model explicitly and still succeeds
            result = run_joint_step(
                root=root, results_dir=results, config_path=cfg_path,
                samples_path=samples, models=models, organism="hsa",
            )
            manifest = result["manifest"]
            self.assertIn("m4", manifest["unavailable_models"])
            self.assertIn("unavailable models", manifest["status_detail"])
            wb = openpyxl.load_workbook(result["workbook_path"])
            rows = {r["slug"]: r for r in row_dicts(wb["Models"])}
            self.assertEqual(rows["m4"]["model_class"], "unavailable")
            self.assertEqual(rows["m4"]["status"], "unavailable")
            # Per-model step fails loudly when the active manifest is missing
            with self.assertRaises(ValueError):
                run_model_step(
                    root=root, results_dir=results, config_path=cfg_path,
                    samples_path=samples, slug="m4", model="M4", organism="hsa",
                )
            # Identity mismatch (stale manifest) fails in per-model mode
            with self.assertRaises(ValueError):
                run_model_step(
                    root=root, results_dir=results, config_path=cfg_path,
                    samples_path=samples, slug="m1", model="WRONG", organism="hsa",
                )

    def test_cli_generates_model_and_joint_workbooks_deterministically(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            results, samples, models = build_joint_project(root, descriptive=True)
            cfg_path, _ = make_config(root, models=models)
            out_model = results / "models" / "m1" / "de_excel"
            cmd_model = [
                sys.executable, str(STEP), "--root", str(root),
                "--results-dir", str(results), "--config", str(cfg_path),
                "--samples", str(samples), "--mode", "model", "--slug", "m1",
                "--model", "M1", "--organism", "hsa", "--out-dir", str(out_model),
            ]
            r = subprocess.run(cmd_model, capture_output=True, text=True)
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            first_bytes = (out_model / "de_excel.xlsx").read_bytes()
            first_manifest = (out_model / "de_excel.manifest.json").read_bytes()
            r2 = subprocess.run(cmd_model, capture_output=True, text=True)
            self.assertEqual(r2.returncode, 0, r2.stdout + r2.stderr)
            self.assertEqual((out_model / "de_excel.xlsx").read_bytes(), first_bytes)
            self.assertEqual((out_model / "de_excel.manifest.json").read_bytes(), first_manifest)
            out_joint = results / "de_excel"
            models_b64 = base64.b64encode(json.dumps(models).encode("utf-8")).decode("ascii")
            cmd_joint = [
                sys.executable, str(STEP), "--root", str(root),
                "--results-dir", str(results), "--config", str(cfg_path),
                "--samples", str(samples), "--mode", "joint",
                "--models-b64", models_b64, "--organism", "hsa",
                "--out-dir", str(out_joint),
            ]
            r3 = subprocess.run(cmd_joint, capture_output=True, text=True)
            self.assertEqual(r3.returncode, 0, r3.stdout + r3.stderr)
            self.assertTrue((out_joint / "de_excel.xlsx").exists())
            manifest = json.loads((out_joint / "de_excel.manifest.json").read_text(encoding="utf-8"))
            self.assertEqual(manifest["models_included"], ["m1", "m2", "m3"])
            self.assertEqual(
                manifest["file_sizes"]["de_excel.xlsx"],
                (out_joint / "de_excel.xlsx").stat().st_size,
            )


if __name__ == "__main__":
    unittest.main()
