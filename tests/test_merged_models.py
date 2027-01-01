"""Tests for opt-in conservative merged-model consensus tables (issue #82)."""

from __future__ import annotations

import copy
import csv
import hashlib
import importlib.util
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import yaml

from helpers import ROOT

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
import merged_models as mm  # noqa: E402
from analysis_plan import build_analysis_plan  # noqa: E402
from config_validation import validate_schema, validate_workflow_config  # noqa: E402
from overview import generate_overview  # noqa: E402
from run_manifest import collect_warnings_and_fallbacks  # noqa: E402

CHECK_RESULTS = ROOT / "bin" / "check_results.py"


def _sha_ids(ids):
    vals = sorted({str(x) for x in ids if str(x).strip()})
    return hashlib.sha256("\n".join(vals).encode("utf-8")).hexdigest()


def _tsv(path, header, rows):
    lines = ["\t".join(str(h) for h in header)]
    for row in rows:
        vals = [row.get(h) if isinstance(row, dict) else row[i] for i, h in enumerate(header)]
        lines.append("\t".join("" if v is None else str(v) for v in vals))
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")


def _write_json(path, payload):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def _configured_model_rows(slugs):
    return [{"name": f"Model {s}", "slug": s} for s in slugs]


def add_model(
    root,
    slug,
    rows,
    *,
    method="deseq2_apeglm",
    manifest_method="deseq2/limma",
    organism="hsa",
    contrast=None,
    effect_description="Condition: treatment vs control",
    deseq2_contrast="same",
    limma_effect="Condition:treatment_vs_control",
    coefficient=None,
    deseq2_shrinkage=None,
    design_formula="~ Condition",
    design_columns=None,
    predictors=None,
    samples_used=None,
    include_universe_hash=True,
    declared_files=None,
    extra_manifest=None,
    table_override=None,
):
    results = Path(root) / "results"
    modern = results / "models" / slug / "modern"
    modern.mkdir(parents=True, exist_ok=True)
    spec = mm.get_method(method)
    table_name = table_override or spec["output_file"]
    if method.startswith("deseq2"):
        effect_col = "log2FoldChange"
    elif method == "edger_ql":
        effect_col = "logFC"
    else:
        effect_col = "logFC"
    header = ["gene_id", effect_col, "pvalue", "padj", "symbol"]
    table_path = modern / table_name
    _tsv(table_path, header, rows)
    if contrast is None:
        contrast = {"factor": "Condition", "numerator": "treatment", "denominator": "control"}
    if deseq2_contrast == "same":
        deseq2_contrast = dict(contrast) if isinstance(contrast, dict) else list(contrast)
    files = list(declared_files) if declared_files is not None else [table_name]
    sizes = {}
    if table_name in files and table_path.is_file():
        sizes[table_name] = table_path.stat().st_size
    ids = []
    for row in rows:
        if isinstance(row, dict):
            gid = row.get("gene_id")
        else:
            gid = row[0]
        if gid is not None and str(gid).strip() and str(gid).strip().upper() not in ("NA", "NAN"):
            ids.append(str(gid).strip())
    manifest = {
        "step": "modern_de",
        "model": slug,
        "slug": slug,
        "organism": organism,
        "method": manifest_method,
        "status": "ok",
        "effect_description": effect_description,
        "contrast": contrast,
        "limma_effect": limma_effect,
        "coefficient": coefficient,
        "design_formula_used": design_formula,
        "design_columns": design_columns if design_columns is not None else ["(Intercept)", "Conditiontreatment"],
        "predictors": predictors if predictors is not None else ["Condition"],
        "samples_used": samples_used if samples_used is not None else ["s1", "s2", "s3", "s4"],
        "n_samples_used": len(samples_used) if samples_used is not None else 4,
        "files": files,
        "file_sizes": {k: v for k, v in sizes.items() if k in files},
    }
    if deseq2_contrast is not None:
        manifest["deseq2_contrast"] = deseq2_contrast
    if deseq2_shrinkage is not None:
        manifest["deseq2_shrinkage"] = deseq2_shrinkage
    if include_universe_hash and ids:
        manifest["gene_universe_hash"] = _sha_ids(ids)
        manifest["gene_universe_hash_algorithm"] = "sha256"
        manifest["gene_universe_size"] = len(set(ids))
    if extra_manifest:
        manifest.update(extra_manifest)
    _write_json(modern / "modern_de.manifest.json", manifest)
    return modern / "modern_de.manifest.json"


def base_config(slugs=("m1", "m2"), merged_models=None, **extra):
    cfg = {
        "species": "human",
        "organism": "human",
        "results_dir": "results",
        "models": _configured_model_rows(slugs),
    }
    if merged_models is not None:
        cfg["merged_models"] = merged_models
    cfg.update(extra)
    return cfg


def group(entries, group_id="combo", merging_method="min"):
    out = {"id": group_id, "members": entries}
    if merging_method is not None:
        out["merging_method"] = merging_method
    return out


def member(model, method="deseq2_apeglm"):
    return {"model": model, "method": method}


def read_tsv(path):
    with open(path, "r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _rows_for(slug, values):
    """values: gene_id -> (logFC, pvalue, padj)."""
    return [
        {"gene_id": gid, "log2FoldChange": vals[0], "logFC": vals[0],
         "pvalue": vals[1], "padj": vals[2], "symbol": gid}
        for gid, vals in values.items()
    ]


class MergedModelsUnitTests(unittest.TestCase):
    def test_same_sign_merge_conservative_rule_and_columns(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            add_model(root, "m1", _rows_for("m1", {
                "G1": (2.0, 0.001, 0.01),
                "G2": (-2.5, 0.02, 0.05),
                "G3": (1.5, 0.03, 0.04),
            }))
            add_model(root, "m2", _rows_for("m2", {
                "G1": (1.0, 0.01, 0.05),
                "G2": (-1.5, 0.001, 0.01),
                "G3": (1.0, 0.04, 0.06),
            }))
            cfg = base_config(merged_models=[group([member("m1"), member("m2")])])
            manifest, out = mm.generate_merged_models(root, "results", config=cfg)
            self.assertEqual(manifest["step"], "merged_models")
            self.assertEqual(manifest["status"], "ok", manifest["status_detail"])
            self.assertIn("merged_models_summary.tsv", manifest["files"])
            rows = read_tsv(out / "combo" / "merged_de.tsv")
            by = {r["gene_id"]: r for r in rows}
            self.assertEqual(set(by), {"G1", "G2", "G3"})
            # same sign: signed smallest |logFC|, max pvalue, max padj
            self.assertAlmostEqual(float(by["G1"]["selected_logFC"]), 1.0)
            self.assertAlmostEqual(float(by["G1"]["selected_pvalue"]), 0.01)
            self.assertAlmostEqual(float(by["G1"]["selected_padj"]), 0.05)
            self.assertAlmostEqual(float(by["G2"]["selected_logFC"]), -1.5)
            self.assertAlmostEqual(float(by["G2"]["selected_pvalue"]), 0.02)
            self.assertAlmostEqual(float(by["G2"]["selected_padj"]), 0.05)
            self.assertAlmostEqual(float(by["G3"]["selected_logFC"]), 1.0)
            self.assertAlmostEqual(float(by["G3"]["selected_pvalue"]), 0.04)
            self.assertAlmostEqual(float(by["G3"]["selected_padj"]), 0.06)
            self.assertEqual(by["G1"]["merge_status"], "same_sign")
            self.assertIn("logFC_m1", by["G1"])
            self.assertIn("pvalue_m1", by["G1"])
            self.assertIn("padj_m1", by["G1"])
            self.assertIn("logFC_m2", by["G1"])
            self.assertAlmostEqual(float(by["G1"]["logFC_m1"]), 2.0)
            self.assertAlmostEqual(float(by["G1"]["logFC_m2"]), 1.0)
            summary = read_tsv(out / "merged_models_summary.tsv")
            self.assertEqual(summary[0]["id"], "combo")
            self.assertEqual(summary[0]["status"], "ok")
            self.assertEqual(summary[0]["n_same_sign"], "3")
            self.assertEqual(summary[0]["compatibility_status"], "compatible")
            group_manifest = json.loads(
                (out / "combo" / "merged_de.manifest.json").read_text(encoding="utf-8")
            )
            self.assertEqual(group_manifest["merge_rules"]["merging_method"], "min")
            self.assertIn("interpretation", group_manifest)
            self.assertIn("compatibility_checks", group_manifest)
            self.assertIn("compatibility_fingerprints", group_manifest)
            self.assertTrue(group_manifest["compatibility"]["member_fingerprints"])

    def test_sign_disagreement_zero_and_missing_explicit(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            add_model(root, "m1", _rows_for("m1", {
                "G1": (2.0, 0.001, 0.01),
                "G2": (0.0, 0.02, 0.03),
                "G3": (1.5, 0.01, 0.02),
                "G4": (1.2, 0.01, 0.02),
                "ONLY1": (4.0, 0.001, 0.01),
            }))
            add_model(root, "m2", _rows_for("m2", {
                "G1": (-1.0, 0.01, 0.05),
                "G2": (2.5, 0.001, 0.01),
                "G3": ("NA", 0.01, 0.02),
                "G4": (1.1, "NaN", 0.02),
                "ONLY2": (1.0, 0.01, 0.02),
            }))
            cfg = base_config(merged_models=[group([member("m1"), member("m2")])])
            manifest, out = mm.generate_merged_models(root, "results", config=cfg)
            self.assertEqual(manifest["status"], "ok", manifest["status_detail"])
            rows = read_tsv(out / "combo" / "merged_de.tsv")
            by = {r["gene_id"]: r for r in rows}
            self.assertNotIn("ONLY1", by)
            self.assertNotIn("ONLY2", by)
            # sign disagreement
            self.assertEqual(by["G1"]["merge_status"], "sign_disagreement")
            self.assertAlmostEqual(float(by["G1"]["selected_logFC"]), 0.0)
            self.assertAlmostEqual(float(by["G1"]["selected_pvalue"]), 1.0)
            self.assertAlmostEqual(float(by["G1"]["selected_padj"]), 1.0)
            self.assertAlmostEqual(float(by["G1"]["logFC_m1"]), 2.0)
            self.assertAlmostEqual(float(by["G1"]["logFC_m2"]), -1.0)
            # any zero member logFC -> zero rule
            self.assertEqual(by["G2"]["merge_status"], "zero_lfc")
            self.assertAlmostEqual(float(by["G2"]["selected_logFC"]), 0.0)
            self.assertAlmostEqual(float(by["G2"]["selected_pvalue"]), 1.0)
            self.assertAlmostEqual(float(by["G2"]["selected_padj"]), 1.0)
            # missing/non-finite values explicit NA (never coerced to 0/1)
            for gid in ("G3", "G4"):
                self.assertEqual(by[gid]["merge_status"], "missing_value")
                self.assertEqual(by[gid]["selected_logFC"], "NA")
                self.assertEqual(by[gid]["selected_pvalue"], "NA")
                self.assertEqual(by[gid]["selected_padj"], "NA")
            self.assertEqual(by["G3"]["logFC_m2"], "NA")
            self.assertEqual(by["G4"]["pvalue_m2"], "NA")
            group_manifest = json.loads(
                (out / "combo" / "merged_de.manifest.json").read_text(encoding="utf-8")
            )
            self.assertEqual(group_manifest["counts"]["sign_disagreement"], 1)
            self.assertEqual(group_manifest["counts"]["zero_lfc"], 1)
            self.assertEqual(group_manifest["counts"]["missing_value"], 2)
            inter = group_manifest["intersection"]
            self.assertEqual(inter["n_genes_intersection"], 4)
            self.assertEqual(inter["n_genes_dropped_intersection"], 2)
            self.assertEqual(inter["dropped_gene_ids"], ["ONLY1", "ONLY2"])
            summary = read_tsv(out / "merged_models_summary.tsv")[0]
            self.assertEqual(summary["n_sign_disagreement"], "1")
            self.assertEqual(summary["n_zero_lfc"], "1")
            self.assertEqual(summary["n_missing_value"], "2")

    def test_identical_models_and_tie_handling(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            rows = _rows_for("m1", {"G1": (1.0, 0.05, 0.10), "G2": (-1.5, 0.01, 0.02)})
            add_model(root, "m1", copy.deepcopy(rows))
            add_model(root, "m2", copy.deepcopy(rows))
            cfg = base_config(merged_models=[group([member("m1"), member("m2")])])
            manifest, out = mm.generate_merged_models(root, "results", config=cfg)
            self.assertEqual(manifest["status"], "ok", manifest["status_detail"])
            by = {r["gene_id"]: r for r in read_tsv(out / "combo" / "merged_de.tsv")}
            self.assertAlmostEqual(float(by["G1"]["selected_logFC"]), 1.0)
            self.assertAlmostEqual(float(by["G1"]["selected_pvalue"]), 0.05)
            self.assertAlmostEqual(float(by["G1"]["selected_padj"]), 0.10)
            self.assertAlmostEqual(float(by["G2"]["selected_logFC"]), -1.5)
            # exact tie: first member in configured order is recorded deterministically
            self.assertEqual(by["G1"]["selected_logFC_member"], "m1")
            self.assertEqual(by["G1"]["selected_pvalue_member"], "m1")
            self.assertEqual(by["G1"]["selected_padj_member"], "m1")
            self.assertEqual(by["G2"]["selected_logFC_member"], "m1")

    def test_duplicate_and_invalid_rows_recorded(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            # duplicate G1 rows in m1 -> dropped from usable member genes
            add_model(root, "m1", [
                {"gene_id": "G1", "log2FoldChange": 2.0, "pvalue": 0.001, "padj": 0.01, "symbol": "G1"},
                {"gene_id": "G1", "log2FoldChange": 1.0, "pvalue": 0.02, "padj": 0.03, "symbol": "G1"},
                {"gene_id": "", "log2FoldChange": 5.0, "pvalue": 0.001, "padj": 0.01, "symbol": ""},
                {"gene_id": "G2", "log2FoldChange": 1.2, "pvalue": 0.01, "padj": 0.02, "symbol": "G2"},
            ], include_universe_hash=False)
            add_model(root, "m2", _rows_for("m2", {
                "G1": (1.5, 0.01, 0.02),
                "G2": (1.1, 0.02, 0.03),
            }), include_universe_hash=False)
            cfg = base_config(merged_models=[group([member("m1"), member("m2")])])
            manifest, out = mm.generate_merged_models(root, "results", config=cfg)
            self.assertEqual(manifest["status"], "ok", manifest["status_detail"])
            by = {r["gene_id"]: r for r in read_tsv(out / "combo" / "merged_de.tsv")}
            self.assertNotIn("G1", by)
            self.assertIn("G2", by)
            gm = json.loads((out / "combo" / "merged_de.manifest.json").read_text(encoding="utf-8"))
            self.assertEqual(gm["table_issue_counts"]["n_duplicate_rows"], 1)
            self.assertEqual(gm["table_issue_counts"]["n_invalid_rows"], 1)
            member_m1 = next(m for m in gm["members"] if m["member_key"] == "m1")
            self.assertEqual(member_m1["n_duplicate_rows"], 1)
            self.assertEqual(member_m1["duplicate_gene_ids"], ["G1"])
            self.assertEqual(member_m1["n_invalid_rows"], 1)
            self.assertIn("G1", gm["intersection"]["dropped_gene_ids"])


class MergedModelsCompatibilityTests(unittest.TestCase):
    def test_identifier_space_mismatch_refused(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            add_model(root, "m1", _rows_for("m1", {"G1": (1.0, 0.01, 0.02)}), organism="hsa")
            add_model(root, "m2", _rows_for("m2", {"G1": (1.0, 0.01, 0.02)}), organism="mmu")
            cfg = base_config(merged_models=[group([member("m1"), member("m2")])])
            manifest, out = mm.generate_merged_models(root, "results", config=cfg)
            self.assertNotEqual(manifest["status"], "ok")
            self.assertEqual(manifest["groups"][0]["status"], "incompatible")
            self.assertFalse((out / "combo" / "merged_de.tsv").exists())
            gm = json.loads((out / "combo" / "merged_de.manifest.json").read_text(encoding="utf-8"))
            issue_checks = {c["check"] for c in gm["compatibility"]["checks"] if c["status"] == "failed"}
            self.assertIn("gene_identifier_space", issue_checks)
            self.assertEqual(gm["compatibility"]["status"], "incompatible")
            summary = read_tsv(out / "merged_models_summary.tsv")[0]
            self.assertEqual(summary["status"], "incompatible")
            self.assertEqual(summary["merged_de_path"], "NA")

    def test_identifier_class_mismatch_refused(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            add_model(root, "m1", _rows_for("m1", {"ENSG000001": (1.0, 0.01, 0.02)}))
            add_model(root, "m2", _rows_for("m2", {"AT1G01010": (1.0, 0.01, 0.02)}))
            cfg = base_config(merged_models=[group([member("m1"), member("m2")])])
            manifest, out = mm.generate_merged_models(root, "results", config=cfg)
            self.assertEqual(manifest["groups"][0]["status"], "incompatible")
            gm = json.loads((out / "combo" / "merged_de.manifest.json").read_text(encoding="utf-8"))
            self.assertTrue(any(c["check"] == "gene_identifier_space" for c in gm["compatibility_checks"] if c["status"] == "failed"))

    def test_unavailable_method_table_refused(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            add_model(root, "m1", _rows_for("m1", {"G1": (1.0, 0.01, 0.02)}), method="deseq2_apeglm")
            # manifest exists but limma_voom table is not declared/present
            add_model(root, "m2", _rows_for("m2", {"G1": (1.0, 0.01, 0.02)}),
                      method="deseq2_apeglm", declared_files=["de_deseq2_apeglm.tsv"])
            cfg = base_config(merged_models=[group([
                member("m1", "deseq2_apeglm"),
                member("m2", "limma_voom"),
            ])])
            manifest, out = mm.generate_merged_models(root, "results", config=cfg)
            self.assertEqual(manifest["status"], "unavailable")
            self.assertEqual(manifest["groups"][0]["status"], "unavailable")
            self.assertFalse((out / "combo" / "merged_de.tsv").exists())
            gm = json.loads((out / "combo" / "merged_de.manifest.json").read_text(encoding="utf-8"))
            self.assertIn("not declared", gm["members"][1]["reason"])

    def test_opposite_contrast_orientation_refused(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            add_model(root, "m1", _rows_for("m1", {"G1": (1.0, 0.01, 0.02)}),
                      contrast={"factor": "Condition", "numerator": "treatment", "denominator": "control"},
                      limma_effect="Condition:treatment_vs_control")
            add_model(root, "m2", _rows_for("m2", {"G1": (1.0, 0.01, 0.02)}),
                      contrast={"factor": "Condition", "numerator": "control", "denominator": "treatment"},
                      deseq2_contrast={"factor": "Condition", "numerator": "control", "denominator": "treatment"},
                      limma_effect="Condition:control_vs_treatment",
                      effect_description="Condition: control vs treatment")
            cfg = base_config(merged_models=[group([member("m1"), member("m2")])])
            manifest, out = mm.generate_merged_models(root, "results", config=cfg)
            self.assertEqual(manifest["status"], "error")
            self.assertEqual(manifest["groups"][0]["status"], "incompatible")
            self.assertFalse((out / "combo" / "merged_de.tsv").exists())
            gm = json.loads((out / "combo" / "merged_de.manifest.json").read_text(encoding="utf-8"))
            checks = {c["check"]: c for c in gm["compatibility"]["checks"]}
            self.assertEqual(checks["contrast_orientation_compatible"]["status"], "failed")
            self.assertIn("opposite contrast orientation", checks["contrast_orientation_compatible"]["detail"])

    def test_ambiguous_or_unverified_contrast_refused(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            add_model(root, "m1", _rows_for("m1", {"G1": (1.0, 0.01, 0.02)}))
            add_model(root, "m2", _rows_for("m2", {"G1": (1.0, 0.01, 0.02)}),
                      contrast={"factor": "Genotype", "numerator": "mutant", "denominator": "wildtype"},
                      deseq2_contrast={"factor": "Genotype", "numerator": "mutant", "denominator": "wildtype"},
                      limma_effect="Genotype:mutant_vs_wildtype",
                      effect_description="Genotype: mutant vs wildtype")
            cfg = base_config(merged_models=[group([member("m1"), member("m2")])])
            manifest, out = mm.generate_merged_models(root, "results", config=cfg)
            gm = json.loads((out / "combo" / "merged_de.manifest.json").read_text(encoding="utf-8"))
            self.assertEqual(gm["status"], "incompatible")
            checks = {c["check"]: c for c in gm["compatibility"]["checks"]}
            self.assertEqual(checks["contrast_orientation_compatible"]["status"], "failed")

            # missing effect_description -> direction cannot be verified
            add_model(root, "m2", _rows_for("m2", {"G1": (1.0, 0.01, 0.02)}),
                      effect_description="")
            manifest2, out2 = mm.generate_merged_models(
                root, "results",
                config=base_config(merged_models=[group([member("m1"), member("m2")])]),
                out_dir=str(Path(root) / "results" / "merged_models_2"),
            )
            gm2 = json.loads((out2 / "combo" / "merged_de.manifest.json").read_text(encoding="utf-8"))
            self.assertEqual(gm2["status"], "incompatible")
            checks2 = {c["check"]: c for c in gm2["compatibility"]["checks"]}
            self.assertEqual(checks2["effect_direction_verified"]["status"], "failed")

    def test_descriptive_model_and_method_rejected_explicitly(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            add_model(root, "m1", _rows_for("m1", {"G1": (1.0, 0.01, 0.02)}))
            add_model(root, "m2", _rows_for("m2", {"G1": (1.0, 0.01, 0.02)}),
                      manifest_method="two_sample_log2fc_only")
            cfg = base_config(merged_models=[group([member("m1"), member("m2")])])
            manifest, out = mm.generate_merged_models(root, "results", config=cfg)
            self.assertNotEqual(manifest["status"], "ok")
            self.assertEqual(manifest["groups"][0]["status"], "incompatible")
            gm = json.loads((out / "combo" / "merged_de.manifest.json").read_text(encoding="utf-8"))
            self.assertIn("descriptive", gm["status_detail"])
            self.assertFalse((out / "combo" / "merged_de.tsv").exists())

            # descriptive registry method rejected by config validation/normalization
            cfg_bad = base_config(merged_models=[group([
                member("m1", "deseq2_apeglm"),
                member("m2", "two_sample_log2fc_only"),
            ])])
            errors = mm.validate_merged_models_config(cfg_bad)
            self.assertTrue(any("descriptive" in e for e in errors), errors)

    def test_supported_inferential_methods_and_method_comparability_recorded(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            rows = _rows_for("m", {"G1": (2.0, 0.001, 0.01), "G2": (-1.0, 0.02, 0.04)})
            add_model(root, "m1", rows, method="deseq2_apeglm")
            add_model(root, "m2", rows, method="limma_voom")
            add_model(root, "m3", rows, method="limma_trend")
            add_model(root, "m4", rows, method="edger_ql")
            add_model(root, "m5", rows, method="deseq2_mle")
            cfg = base_config(
                slugs=("m1", "m2", "m3", "m4", "m5"),
                merged_models=[group([
                    member("m1", "deseq2_apeglm"),
                    member("m2", "limma_voom"),
                    member("m3", "limma_trend"),
                    member("m4", "edger_ql"),
                    member("m5", "deseq2_mle"),
                ])],
            )
            manifest, out = mm.generate_merged_models(root, "results", config=cfg)
            self.assertEqual(manifest["status"], "ok", manifest["status_detail"])
            gm = json.loads((out / "combo" / "merged_de.manifest.json").read_text(encoding="utf-8"))
            mc = gm["compatibility"]["method_comparability"]
            self.assertEqual(mc["status"], "caveat")
            self.assertIn("mixed shrunken/unshrunken", mc["note"])
            methods = [m["method"] for m in gm["members"]]
            self.assertEqual(methods, ["deseq2_apeglm", "limma_voom", "limma_trend", "edger_ql", "deseq2_mle"])
            rows_out = read_tsv(out / "combo" / "merged_de.tsv")
            self.assertEqual(len(rows_out), 2)
            self.assertIn("logFC_m4", rows_out[0])


class MergedModelsIntegrationTests(unittest.TestCase):
    def test_config_validation_schema_and_errors(self):
        schema = yaml.safe_load(
            (ROOT / "workflow" / "schemas" / "config.schema.yaml").read_text(encoding="utf-8")
        )
        self.assertIn("merged_models", schema["properties"])
        self.assertIn("merged_models", schema["properties"]["steps"]["properties"])
        self.assertEqual(
            schema["properties"]["merged_models"]["items"]["properties"]["merging_method"]["enum"],
            ["min"],
        )
        cfg_ok = base_config(
            merged_models=[group([member("m1"), member("m2")])],
            samples="samples.tsv",
            counts={"dir": "counts", "suffix": ".txt", "table": None},
        )
        validate_schema(cfg_ok, ROOT)
        self.assertEqual(mm.validate_merged_models_config(cfg_ok), [])

        # repo config copy passes full validation with merged_models configured
        repo_cfg = yaml.safe_load((ROOT / "config" / "config.yaml").read_text(encoding="utf-8"))
        cfg_repo_ok = copy.deepcopy(repo_cfg)
        cfg_repo_ok["steps"] = dict(cfg_repo_ok.get("steps") or {})
        cfg_repo_ok["steps"]["merged_models"] = True
        cfg_repo_ok["merged_models"] = [group([
            member("m1c_vs_m1b", "deseq2_apeglm"),
            member("bone_vs_ln", "limma_voom"),
        ])]
        validate_workflow_config(copy.deepcopy(cfg_repo_ok), ROOT)

        bad_cases = [
            ("unknown model", [group([member("m1"), member("nope")])]),
            ("unknown method", [group([member("m1", "not_a_method")])]),
            ("unsupported merging", [group([member("m1"), member("m2")], merging_method="max")]),
            ("missing members", [{"id": "x", "members": []}]),
            ("empty id", [{"id": "", "members": [member("m1"), member("m2")]}]),
            ("duplicate id", [
                group([member("m1"), member("m2")], group_id="dup"),
                group([member("m1"), member("m2")], group_id="dup"),
            ]),
            ("duplicate member", [group([member("m1"), member("m1")])]),
            ("missing method field", [{"id": "x", "members": [{"model": "m1"}]}]),
            ("descriptive method", [group([member("m1"), member("m2", "two_sample_log2fc_only")])]),
            ("not list", {"id": "x"}),
        ]
        for label, raw in bad_cases:
            with self.subTest(label=label):
                errs = mm.validate_merged_models_config(base_config(merged_models=raw))
                self.assertTrue(errs, label)
        # schema also rejects unsupported merging_method / unknown method enum
        with self.assertRaises(ValueError):
            validate_schema(
                base_config(merged_models=[group(
                    [member("m1"), member("m2")], merging_method="mean"
                )]),
                ROOT,
            )
        with self.assertRaises(ValueError):
            validate_schema(
                base_config(merged_models=[group([member("m1", "bogus"), member("m2")])]),
                ROOT,
            )
        # workflow validation rejects non-boolean steps flag and descriptive method explicitly
        cfg_bad_flag = copy.deepcopy(repo_cfg)
        cfg_bad_flag["steps"] = dict(cfg_bad_flag.get("steps") or {})
        cfg_bad_flag["steps"]["merged_models"] = "yes"
        with self.assertRaises(ValueError) as ctx:
            validate_workflow_config(cfg_bad_flag, ROOT)
        self.assertIn("steps.merged_models", str(ctx.exception))
        cfg_bad_desc = copy.deepcopy(repo_cfg)
        cfg_bad_desc["merged_models"] = [group([
            member("m1c_vs_m1b", "deseq2_apeglm"),
            member("bone_vs_ln", "two_sample_log2fc_only"),
        ])]
        with self.assertRaises(ValueError) as ctx2:
            validate_workflow_config(cfg_bad_desc, ROOT)
        self.assertIn("descriptive", str(ctx2.exception))

    def test_planner_opt_in_dependencies_skip_reasons_and_outputs(self):
        cfg = base_config(merged_models=[group([member("m1"), member("m2")], group_id="combo")])
        plan = build_analysis_plan(cfg, ROOT)
        st = plan["steps"]["merged_models"]
        self.assertTrue(st["enabled"], plan["skip_reasons"].get("merged_models"))
        self.assertEqual(plan["dependencies"]["merged_models"], ["modern_de"])
        self.assertIn("merged_models", plan["enabled_steps"])
        self.assertIn("merged_models", plan["dependencies"]["run_manifest"])
        self.assertIn("merged_models", plan["dependencies"]["overview"])
        self.assertIn("merged_models", plan["dependencies"]["reports"])
        self.assertIn(
            {"label": "(merged_models)", "step": "merged_models",
             "path": "merged_models/merged_models.manifest.json"},
            plan["expected_outputs"]["top_manifests"],
        )
        self.assertIn("merged_models/merged_models.manifest.json", st["results_outputs"])
        self.assertIn("merged_models/merged_models_summary.tsv", st["results_outputs"])
        self.assertIn("merged_models/combo/merged_de.tsv", st["results_outputs"])
        self.assertIn("merged_models/combo/merged_de.manifest.json", st["results_outputs"])
        self.assertIn(
            "results/merged_models/merged_models.manifest.json",
            plan["steps"]["overview"]["inputs"],
        )
        self.assertIn(
            "results/merged_models/merged_models.manifest.json",
            plan["steps"]["reports"]["inputs"],
        )
        self.assertIn("results/models/m1/modern/modern_de.manifest.json", st["inputs"])
        self.assertIn("results/models/m2/modern/modern_de.manifest.json", st["inputs"])
        self.assertEqual(plan["inputs"]["merged_models"], cfg["merged_models"])

        # default: opt-in disabled with clear skip reason
        plan_off = build_analysis_plan(base_config(), ROOT)
        self.assertFalse(plan_off["steps"]["merged_models"]["enabled"])
        self.assertEqual(
            plan_off["skip_reasons"]["merged_models"]["code"], "not_configured"
        )
        self.assertNotIn(
            "merged_models",
            [x["step"] for x in plan_off["expected_outputs"]["top_manifests"]],
        )
        # explicit false beats configured block
        plan_disabled = build_analysis_plan(
            base_config(
                merged_models=[group([member("m1"), member("m2")])],
                steps={"merged_models": False},
            ),
            ROOT,
        )
        self.assertFalse(plan_disabled["steps"]["merged_models"]["enabled"])
        self.assertEqual(
            plan_disabled["skip_reasons"]["merged_models"]["code"], "disabled_by_config"
        )
        # explicit true without config -> not_configured
        plan_true = build_analysis_plan(base_config(steps={"merged_models": True}), ROOT)
        self.assertFalse(plan_true["steps"]["merged_models"]["enabled"])
        self.assertEqual(
            plan_true["skip_reasons"]["merged_models"]["code"], "not_configured"
        )
        # requires modern_de
        plan_nomod = build_analysis_plan(
            base_config(
                merged_models=[group([member("m1"), member("m2")])],
                steps={"modern_de": False},
            ),
            ROOT,
        )
        self.assertFalse(plan_nomod["steps"]["merged_models"]["enabled"])
        self.assertEqual(
            plan_nomod["skip_reasons"]["merged_models"]["code"], "missing_prerequisite"
        )
        # rules/snakefile/common wiring
        snake = (ROOT / "Snakefile").read_text(encoding="utf-8")
        self.assertIn('workflow", "rules", "merged_models.smk"', snake)
        self.assertIn("rule merged_models_all:", snake)
        self.assertIn("merged_models_targets()", snake)
        common = (ROOT / "workflow" / "rules" / "common.smk").read_text(encoding="utf-8")
        for needle in ("def merged_models_targets():", "def merged_models_inputs(",
                       "merged_models_targets()"):
            self.assertIn(needle, common)
        rules = (ROOT / "workflow" / "rules" / "merged_models.smk").read_text(encoding="utf-8")
        self.assertIn("rule merged_models:", rules)
        self.assertIn("merged_models.manifest.json", rules)
        self.assertIn("merged_models.py", rules)

    def test_check_results_expected_cli_and_stale_detection(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            add_model(root, "m1", _rows_for("m1", {"G1": (2.0, 0.001, 0.01), "G2": (-1.5, 0.01, 0.02)}))
            add_model(root, "m2", _rows_for("m2", {"G1": (1.0, 0.01, 0.05), "G2": (-1.0, 0.02, 0.04)}))
            cfg = base_config(merged_models=[group([member("m1"), member("m2")], group_id="combo")])
            mm.generate_merged_models(root, "results", config=cfg)

            spec = importlib.util.spec_from_file_location("check_results_mm_mod", CHECK_RESULTS)
            mod = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(mod)
            _, tops, _ = mod.expected_from_config(cfg, root=ROOT)
            self.assertIn(("(merged_models)", "merged_models/merged_models.manifest.json"), tops)
            _, tops_off, _ = mod.expected_from_config(base_config(), root=ROOT)
            self.assertNotIn("(merged_models)", [t[0] for t in tops_off])

            # CLI config mode on isolated config (minimal other steps disabled)
            res = root / "results"
            cfg_path = root / "config.yaml"
            cli_cfg = {
                "species": "human",
                "organism": "human",
                "results_dir": str(res),
                "log_dir": str(root / "logs"),
                "counts": {"dir": "counts", "suffix": ".txt", "table": None},
                "samples": "samples.tsv",
                "models": cfg["models"],
                "merged_models": cfg["merged_models"],
                "steps": {
                    "prepare": False, "de": False, "heatmaps": False,
                    "indetails": False, "kegg_viz": False, "enrichment": {},
                    "expression_profiles": {}, "summaries": False, "wgcna": False,
                    "modern_de": True, "de_comparison": False, "de_excel": False,
                    "enrichplot_viz": False, "cross_model": False,
                    "gene_families": False, "gene_lookup": False,
                    "annotation_coverage": False, "qc": False,
                    "reports": False, "publication": False, "dashboard": False,
                    "overview": False, "run_manifest": False,
                },
            }
            cfg_path.write_text(yaml.safe_dump(cli_cfg, sort_keys=False), encoding="utf-8")
            # modern manifests expected by plan check_results; only top-level merged manifest checked
            r = subprocess.run(
                [sys.executable, str(CHECK_RESULTS), "--results", str(res), "--config", str(cfg_path)],
                capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            self.assertIn("merged_models", r.stdout)
            # stale unlisted file in merged_models detected
            stale = res / "merged_models" / "stale.tsv"
            stale.write_text("stale\n", encoding="utf-8")
            r2 = subprocess.run(
                [sys.executable, str(CHECK_RESULTS), "--results", str(res), "--config", str(cfg_path)],
                capture_output=True, text=True,
            )
            self.assertEqual(r2.returncode, 1, r2.stdout + r2.stderr)
            self.assertIn("not listed in manifest", r2.stdout)

    def test_run_manifest_warning_ingestion(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            add_model(root, "m1", _rows_for("m1", {"G1": (2.0, 0.001, 0.01)}))
            add_model(root, "m2", _rows_for("m2", {"G1": (1.0, 0.01, 0.05)}), organism="mmu")
            cfg = base_config(merged_models=[group([member("m1"), member("m2")])])
            mm.generate_merged_models(root, "results", config=cfg)
            plan = build_analysis_plan(cfg, ROOT)
            out = collect_warnings_and_fallbacks(
                root, cfg, plan, None, (root / "results").resolve()
            )
            codes = {w["code"] for w in out["warnings"]}
            self.assertIn("merged_models_compatibility_failed", codes)
            self.assertIn("merged_models_error", codes)
            self.assertTrue(any(w["source"] == "merged_models" for w in out["warnings"]))
            # compatible group is ok and produces no compatibility warnings
            add_model(root, "m3", _rows_for("m3", {"G1": (1.5, 0.001, 0.02)}),
                      method="limma_voom")
            cfg_ok = base_config(
                slugs=("m1", "m2", "m3"),
                merged_models=[group([member("m1", "deseq2_apeglm"),
                                      member("m3", "limma_voom")], group_id="combo2")],
            )
            mm.generate_merged_models(root, "results", config=cfg_ok)
            out_ok = collect_warnings_and_fallbacks(
                root, cfg_ok, build_analysis_plan(cfg_ok, ROOT), None,
                (root / "results").resolve(),
            )
            self.assertFalse(
                any(
                    w["source"] == "merged_models"
                    and w.get("severity") not in ("info", "warning")
                    for w in out_ok["warnings"]
                ),
                [w for w in out_ok["warnings"] if w["source"] == "merged_models"],
            )
            self.assertNotIn(
                "merged_models_compatibility_failed",
                {w["code"] for w in out_ok["warnings"]},
            )

    def test_overview_summary_finding_table_and_manifest(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            add_model(root, "m1", _rows_for("m1", {"G1": (2.0, 0.001, 0.01), "G2": (-1.0, 0.02, 0.05)}))
            add_model(root, "m2", _rows_for("m2", {"G1": (1.0, 0.01, 0.05), "G2": (-1.0, 0.02, 0.04)}))
            cfg = base_config(merged_models=[group([member("m1"), member("m2")], group_id="combo")])
            mm.generate_merged_models(root, "results", config=cfg)
            plan = {
                "schema_version": 1,
                "species": "human",
                "results_dir": "results",
                "organism": {"profile_key": "human", "code": "hsa", "name": "Homo sapiens",
                             "kingdom": "animal", "legacy": True},
                "models": cfg["models"],
                "model_slugs": [m["slug"] for m in cfg["models"]],
                "steps": {
                    "modern_de": {"id": "modern_de", "enabled": True, "applicable": True,
                                  "kind": "modern", "scope": "per_model", "skip_reason": None},
                    "merged_models": {"id": "merged_models", "enabled": True,
                                      "applicable": True, "kind": "modern",
                                      "scope": "global", "skip_reason": None},
                },
                "expected_outputs": {
                    "model_manifests": {
                        m["slug"]: {"modern": f"models/{m['slug']}/modern/modern_de.manifest.json"}
                        for m in cfg["models"]
                    },
                    "top_manifests": [],
                },
                "inputs": {},
            }
            _write_json(root / "results" / "analysis_plan.json", plan)
            manifest, payload = generate_overview(
                root=root,
                results_dir="results",
                out_dir=root / "results" / "overview",
                html_path=root / "results" / "index.html",
                config=cfg,
                plan=plan,
            )
            self.assertEqual(payload["merged_models"]["status"], "ok")
            self.assertEqual(manifest["merged_models"]["status"], "ok")
            self.assertGreaterEqual(payload["merged_models"]["n_groups"], 1)
            findings = [f for f in payload["findings"] if f["type"] == "merged_models_group"]
            self.assertTrue(findings)
            self.assertEqual(findings[0]["subject_id"], "combo")
            self.assertIn("conservative", payload["merged_models"]["caveat"].lower())
            html = (root / "results" / "index.html").read_text(encoding="utf-8")
            self.assertIn("merged_models", html)
            self.assertIn("combo", html)
            self.assertTrue(any("not independent replication" in c.lower()
                                for c in payload["caveats"]))

    def test_cli_integration(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            add_model(root, "m1", _rows_for("m1", {"G1": (2.0, 0.001, 0.01)}))
            add_model(root, "m2", _rows_for("m2", {"G1": (1.0, 0.01, 0.05)}))
            cfg = base_config(merged_models=[group([member("m1"), member("m2")], group_id="combo")])
            cfg_path = root / "config.yaml"
            cfg_path.write_text(yaml.safe_dump(cfg, sort_keys=False), encoding="utf-8")
            r = subprocess.run(
                [sys.executable, str(ROOT / "workflow" / "scripts" / "merged_models.py"),
                 "--root", str(root), "--results-dir", "results",
                 "--config", str(cfg_path)],
                capture_output=True, text=True,
            )
            self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
            payload = json.loads(r.stdout)
            self.assertEqual(payload["status"], "ok")
            self.assertIn("n_groups", payload)


if __name__ == "__main__":
    unittest.main()
