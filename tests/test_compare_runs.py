from __future__ import annotations

import copy
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import yaml

from helpers import ROOT

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
import compare_runs as cr  # noqa: E402
from run_manifest import (  # noqa: E402
    sha256_file,
    write_run_manifest,
)

RTRANS_PY = ROOT / "bin" / "rtrans.py"
RTRANS_LAUNCHER = ROOT / "bin" / "rtrans"
CHECK_CONFIG = ROOT / "bin" / "check_config.py"


def deep_update(base: dict, extra: dict) -> dict:
    out = copy.deepcopy(base)
    for key, value in (extra or {}).items():
        if isinstance(value, dict) and isinstance(out.get(key), dict):
            out[key] = deep_update(out[key], value)
        else:
            out[key] = copy.deepcopy(value)
    return out


def default_deseq_rows():
    return [
        ("g1", "2.0", "0.001", "2.0"),
        ("g2", "-1.5", "0.002", "-1.5"),
        ("g3", "0.5", "0.2", "0.5"),
        ("g4", "3.0", "0.0001", "3.0"),
        ("g5", "-0.2", "0.8", "-0.2"),
    ]


def default_limma_rows():
    return [
        ("g1", "1.8", "0.002"),
        ("g2", "-1.4", "0.003"),
        ("g3", "0.4", "0.3"),
        ("g4", "2.8", "0.0002"),
        ("g5", "-0.1", "0.9"),
    ]


def default_descriptive_rows():
    return [
        ("g1", "2.2"), ("g2", "-1.8"), ("g3", "0.4"), ("g4", "3.1"), ("g5", "-0.3"),
    ]


def write_tsv(path: Path, header: list, rows: list) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = ["\t".join(header)] + ["\t".join(str(c) for c in row) for row in rows]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")


def make_plan(models: list, annotation_sha: str, skip_reasons: dict | None = None) -> dict:
    model_manifests = {
        m["slug"]: {"modern": f"models/{m['slug']}/modern/modern_de.manifest.json"}
        for m in models
    }
    return {
        "schema_version": 1,
        "organism": {
            "profile_key": "human", "code": "hsa", "name": "Homo sapiens",
            "kingdom": "animal", "legacy": True,
        },
        "profile_source": {
            "path": "workflow/organisms.yaml", "sha256": "1" * 64, "resolved": True,
        },
        "models": copy.deepcopy(models),
        "model_slugs": [m["slug"] for m in models],
        "steps": {},
        "enabled_steps": ["modern_de", "de_comparison", "run_manifest"],
        "dependencies": {"run_manifest": ["modern_de"]},
        "skip_reasons": skip_reasons if skip_reasons is not None else {
            "wgcna": {"code": "disabled_by_config", "detail": "steps.wgcna=false (default)"},
        },
        "inputs": {
            "samples": "config/samples.tsv",
            "counts": {"resolved_inputs": []},
            "modern_de": {"features": ["deseq2", "limma_voom"], "gene_sets": ["H"]},
        },
        "expected_outputs": {
            "model_manifests": model_manifests,
            "top_manifests": [
                {"label": "(run_manifest)", "step": "run_manifest", "path": "run_manifest.json"},
            ],
            "reports": [],
        },
        "resources": {
            "organism_profiles": {"file": "workflow/organisms.yaml"},
            "annotation": {
                "path": "resources/annotation_cache/hsa/annotation.manifest.json",
                "exists": True,
                "sha256": annotation_sha,
                "manifest": {
                    "collections": {
                        "GO": {"status": "ok", "source": "go", "n_terms": 10},
                    }
                },
            },
            "wikipathways": {
                "gmt_file": "resources/wikipathways/wikipathways-current.gmt",
                "exists": True, "sha256": "9" * 64,
            },
        },
    }


def default_model_manifest(slug: str, model_name: str, *,
                           descriptive: bool = False, with_limma: bool = True) -> dict:
    if descriptive:
        return {
            "step": "modern_de",
            "model": model_name,
            "slug": slug,
            "organism": "hsa",
            "method": "two_sample_log2fc_only",
            "design_formula": "~ condition",
            "design_formula_used": "~ condition",
            "design_columns": ["(Intercept)", "condition_treat"],
            "predictors": ["condition"],
            "predictor_map": ["condition"],
            "reference_levels": {"condition": "control"},
            "coefficient": None,
            "limma_effect": None,
            "deseq2_coefficient": None,
            "deseq2_contrast": None,
            "contrast": None,
            "effect_description": "descriptive log2FC: treat vs control (no p-values)",
            "two_sample_groups": {"denominator": "control", "numerator": "treat"},
            "deseq2_output_file": None,
            "deseq2_shrinkage": None,
            "samples_used": ["s1", "s2"],
            "n_samples_used": 2,
            "features": [],
            "files": ["de_log2fc_only.tsv"],
        }
    files = ["de_deseq2_apeglm.tsv"]
    if with_limma:
        files.append("de_limma_voom.tsv")
    return {
        "step": "modern_de",
        "model": model_name,
        "slug": slug,
        "organism": "hsa",
        "method": "deseq2/limma",
        "design_formula": "~ condition",
        "design_formula_used": "~ condition",
        "design_columns": ["(Intercept)", "condition_treat"],
        "predictors": ["condition"],
        "predictor_map": ["condition"],
        "reference_levels": {"condition": "control"},
        "coefficient": "conditioncontrol_vs_treat" if False else "condition_treat_vs_control",
        "limma_effect": "condition:treat_vs_control",
        "deseq2_coefficient": "condition_treat_vs_control",
        "deseq2_contrast": ["condition", "treat", "control"],
        "contrast": {"factor": "condition", "numerator": "treat", "denominator": "control"},
        "effect_description": "condition: treat vs control",
        "deseq2_output_file": "de_deseq2_apeglm.tsv",
        "deseq2_shrinkage": {
            "requested": "apeglm", "actual": "apeglm", "applied": True,
            "fallback": False, "estimate": "apeglm-shrunk log2FC",
            "method_label": "DESeq2 + apeglm", "coefficient_sign": 1,
        },
        "samples_used": ["s1", "s2", "s3"],
        "n_samples_used": 3,
        "features": ["deseq2", "limma_voom"],
        "files": files,
    }


def build_snapshot(base: Path, *, name: str = "snap", descriptive: bool = False,
                   with_limma: bool = True, tables: dict | None = None,
                   model_fields: dict | None = None, model_fields_by_slug: dict | None = None,
                   samples_text: str | None = None, config_updates: dict | None = None,
                   annotation_sha: str = "2" * 64, skip_reasons: dict | None = None,
                   extra_model: bool = False, env_text: str | None = None,
                   snakemake_times: dict | None = None, extra_files: dict | None = None,
                   per_model_fields: dict | None = None) -> dict:
    root = base / name
    (root / "config").mkdir(parents=True, exist_ok=True)
    (root / "workflow" / "envs").mkdir(parents=True, exist_ok=True)
    (root / "workflow" / "scripts").mkdir(parents=True, exist_ok=True)
    (root / "config" / "samples.tsv").write_text(
        samples_text if samples_text is not None else
        "Sample names\tCondition\ns1\tcontrol\ns2\ttreat\ns3\ttreat\n",
        encoding="utf-8", newline="\n",
    )
    (root / "workflow" / "envs" / "rtrans.yaml").write_text(
        env_text if env_text is not None else
        "name: demo\nchannels:\n  - conda-forge\ndependencies:\n  - python=3.12\n  - r-base=4.5\n",
        encoding="utf-8", newline="\n",
    )
    # Small workflow code file so workflow_code hash exists and can change.
    (root / "workflow" / "scripts" / "dummy.R").write_text(
        "dummy <- function() 1\n", encoding="utf-8", newline="\n",
    )
    models = [{"name": "M1", "slug": "m1"}]
    if extra_model:
        models.append({"name": "M2", "slug": "m2"})
    cfg = {
        "species": "human",
        "organism": "human",
        "results_dir": "results",
        "samples": "config/samples.tsv",
        "counts": {"dir": "counts", "suffix": ".txt", "table": None},
        "models": copy.deepcopy(models),
        "steps": {"run_manifest": True, "modern_de": True, "de_comparison": True,
                  "wgcna": False},
        "modern_de": {"features": [] if descriptive else (
            ["deseq2", "limma_voom"] if with_limma else ["deseq2"]
        )},
        "resources": {"de_threads": 1, "mem_mb": 8000},
        "de_comparison": {"padj_cutoff": 0.05, "lfc_cutoff": 1.0},
    }
    cfg = deep_update(cfg, config_updates or {})
    (root / "config" / "config.yaml").write_text(yaml.safe_dump(cfg, sort_keys=False),
                                                 encoding="utf-8", newline="\n")
    plan = make_plan(models, annotation_sha, skip_reasons)
    results = root / "results"
    for idx, m in enumerate(models):
        slug = m["slug"]
        modern_dir = results / "models" / slug / "modern"
        modern_dir.mkdir(parents=True, exist_ok=True)
        mm = default_model_manifest(slug, m["name"], descriptive=descriptive,
                                    with_limma=with_limma)
        overrides = {}
        if model_fields_by_slug and slug in model_fields_by_slug:
            overrides.update(model_fields_by_slug[slug])
        if per_model_fields and slug in per_model_fields:
            overrides.update(per_model_fields[slug])
        if idx == 0 and model_fields:
            overrides.update(model_fields)
        for key, value in overrides.items():
            if value is _DROP:
                mm.pop(key, None)
            else:
                mm[key] = copy.deepcopy(value)
        if not descriptive:
            if "de_deseq2_apeglm.tsv" in mm.get("files", []):
                header = ["gene_id", "log2FoldChange", "padj", "log2FoldChange_MLE"]
                write_tsv(modern_dir / "de_deseq2_apeglm.tsv", header,
                          tables.get("de_deseq2_apeglm.tsv", default_deseq_rows())
                          if tables is not None else default_deseq_rows())
            if "de_deseq2_mle.tsv" in mm.get("files", []):
                header = ["gene_id", "log2FoldChange", "padj", "log2FoldChange_MLE"]
                write_tsv(modern_dir / "de_deseq2_mle.tsv", header,
                          tables.get("de_deseq2_mle.tsv", default_deseq_rows())
                          if tables is not None else default_deseq_rows())
            if "de_limma_voom.tsv" in mm.get("files", []):
                header = ["gene_id", "logFC", "padj"]
                write_tsv(modern_dir / "de_limma_voom.tsv", header,
                          tables.get("de_limma_voom.tsv", default_limma_rows())
                          if tables is not None else default_limma_rows())
            if "de_limma_trend.tsv" in mm.get("files", []):
                header = ["gene_id", "logFC", "padj"]
                write_tsv(modern_dir / "de_limma_trend.tsv", header,
                          tables.get("de_limma_trend.tsv", default_limma_rows())
                          if tables is not None else default_limma_rows())
            if tables and slug == "m1" and "de_log2fc_only.tsv" in tables:
                write_tsv(modern_dir / "de_log2fc_only.tsv", ["gene_id", "log2FoldChange"],
                          tables["de_log2fc_only.tsv"])
        else:
            write_tsv(modern_dir / "de_log2fc_only.tsv", ["gene_id", "log2FoldChange"],
                      tables.get("de_log2fc_only.tsv", default_descriptive_rows())
                      if tables is not None else default_descriptive_rows())
        (modern_dir / "modern_de.manifest.json").write_text(
            json.dumps(mm, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
        )
        if not descriptive and with_limma and idx == 0:
            # optional limma trend table if requested via model_fields files
            if "de_limma_trend.tsv" in mm.get("files", []):
                write_tsv(modern_dir / "de_limma_trend.tsv", ["gene_id", "logFC", "padj"],
                          tables.get("de_limma_trend.tsv") if tables and "de_limma_trend.tsv" in tables
                          else default_limma_rows())
    if extra_files:
        for rel, content in extra_files.items():
            p = results / rel
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_text(content, encoding="utf-8", newline="\n")
    if snakemake_times:
        meta_dir = root / ".snakemake" / "metadata"
        meta_dir.mkdir(parents=True, exist_ok=True)
        for i, (rule, (start, end)) in enumerate(sorted(snakemake_times.items())):
            (meta_dir / f"job{i}").write_text(json.dumps({
                "rule": rule, "jobid": i + 1, "starttime": float(start),
                "endtime": float(end), "status": "finished",
                "output": [f"results/{rule}.txt"],
            }), encoding="utf-8")
    out = write_run_manifest(
        root, cfg, results_dir=str(results), plan=plan,
        config_files=[root / "config" / "config.yaml"],
        mode="new", status="completed",
        output_path=results / "run_manifest.json",
        options={"collect_r_packages": False},
    )
    return {
        "root": root, "results": results, "config": cfg, "plan": plan,
        "manifest": out["manifest"], "run_id": out["manifest"]["run_id"],
        "archive_dir": Path(out["archive_dir"]),
    }


class _Drop:
    pass


_DROP = _Drop()


class CompareUnitTests(unittest.TestCase):
    def test_deep_diff_explicit(self):
        a = {"x": 1, "nested": {"a": [1, 2], "b": "old"}, "removed": True,
             "models": [{"slug": "m1", "v": 1}, {"slug": "m2", "v": 2}]}
        b = {"x": 1, "nested": {"a": [2, 1, 3], "b": "new"}, "added": False,
             "models": [{"slug": "m1", "v": 1}, {"slug": "m2", "v": 3}, {"slug": "m3", "v": 4}]}
        diffs = cr.deep_diff(a, b)
        by_path = {d["path"]: d for d in diffs}
        self.assertEqual(by_path["nested.b"]["change"], "changed")
        self.assertEqual(by_path["removed"]["change"], "removed")
        self.assertEqual(by_path["added"]["change"], "added")
        self.assertIn("nested.a[+3]", by_path)
        self.assertEqual(by_path["nested.a[+3]"]["change"], "added")
        self.assertEqual(by_path["models[slug=m2].v"]["change"], "changed")
        self.assertEqual(by_path["models[slug=m3]"]["change"], "added")
        # Scalar list reorder alone is not reported as a difference.
        self.assertEqual(cr.deep_diff({"l": [1, 2]}, {"l": [2, 1]}), [])

    def test_pearson_spearman_edge_cases(self):
        r, status, reason = cr._pearson([1.0, 2.0, 3.0], [2.0, 4.0, 6.0])
        self.assertEqual(status, "ok")
        self.assertAlmostEqual(r, 1.0)
        r, status, reason = cr._pearson([1.0, 2.0, 3.0], [6.0, 4.0, 2.0])
        self.assertAlmostEqual(r, -1.0)
        r, status, reason = cr._pearson([1.0, 2.0, 3.0], [1.0, 1.0, 1.0])
        self.assertIsNone(r)
        self.assertEqual(status, "zero_variance")
        self.assertIn("variance", reason)
        r, status, reason = cr._pearson([1.0, 2.0], [1.0, 2.0])
        self.assertIsNone(r)
        self.assertEqual(status, "insufficient_shared_finite_genes")
        r, status, reason = cr._spearman([1.0, 2.0, 3.0, 4.0], [10.0, 20.0, 30.0, 40.0])
        self.assertEqual(status, "ok")
        self.assertAlmostEqual(r, 1.0)
        r, status, reason = cr._spearman([1.0, 2.0, 3.0], [5.0, 5.0, 5.0])
        self.assertIsNone(r)
        self.assertEqual(status, "zero_rank_variance")

    def test_parse_number_and_norm_contrast(self):
        self.assertEqual(cr._parse_number("1.5"), (1.5, False))
        self.assertEqual(cr._parse_number(" NA "), (None, False))
        self.assertEqual(cr._parse_number(""), (None, False))
        value, bad = cr._parse_number("oops")
        self.assertIsNone(value)
        self.assertTrue(bad)
        self.assertEqual(cr._norm_contrast({"factor": "c", "numerator": "t", "denominator": "b"}),
                         ["c", "t", "b"])
        self.assertEqual(cr._norm_contrast(["c", "t", "b"]), ["c", "t", "b"])
        self.assertEqual(cr._norm_contrast(["c", "t"]), "invalid")
        self.assertIsNone(cr._norm_contrast(None))

    def test_threshold_resolution_sources_and_mismatch(self):
        def side(cfg):
            return {"manifest": {"resolved_config": cfg}}
        ok = cr._resolve_thresholds(side({"de_comparison": {"padj_cutoff": 0.1, "lfc_cutoff": 2.0}}),
                                    side({"de_comparison": {"padj_cutoff": 0.1, "lfc_cutoff": 2.0}}),
                                    None, None)
        self.assertEqual(ok["padj_cutoff"], 0.1)
        self.assertEqual(ok["lfc_cutoff"], 2.0)
        self.assertEqual(ok["padj_cutoff_source"], "config_shared")
        mismatch = cr._resolve_thresholds(side({"de_comparison": {"padj_cutoff": 0.1}}),
                                          side({"de_comparison": {"padj_cutoff": 0.01}}),
                                          None, None)
        self.assertEqual(mismatch["padj_cutoff"], 0.05)
        self.assertEqual(mismatch["padj_cutoff_source"], "default_config_mismatch")
        self.assertTrue(any("differs or is missing" in n for n in mismatch["notes"]))
        cli = cr._resolve_thresholds(side({}), side({}), 0.2, 1.5)
        self.assertEqual(cli["padj_cutoff"], 0.2)
        self.assertEqual(cli["lfc_cutoff"], 1.5)
        self.assertEqual(cli["padj_cutoff_source"], "cli")
        with self.assertRaises(cr.CompareError):
            cr._resolve_thresholds(side({}), side({}), 0.0, None)
        with self.assertRaises(cr.CompareError):
            cr._resolve_thresholds(side({}), side({}), None, -1.0)

    def test_output_names_are_safe(self):
        self.assertEqual(cr._safe_name("run: 1/a"), "run_1_a")
        self.assertEqual(cr._safe_name(""), "run")

    def test_table_comparison_uses_explicit_thresholds_and_categories(self):
        def table(rows):
            return {
                "n_rows": len(rows), "n_genes": len(rows), "n_missing_gene_id": 0,
                "invalid_lfc_values": 0, "invalid_padj_values": 0,
                "lfc_column": "log2FoldChange", "padj_column": "padj",
                "rows": {g: {"gene_id": g, "lfc": lfc, "padj": padj}
                         for g, lfc, padj in rows},
                "gene_ids": sorted(g for g, _, _ in rows),
            }
        a = table([("g1", 2.0, 0.01), ("g2", 0.5, 0.001)])
        b = table([("g1", -2.0, 0.01), ("g2", 0.6, 0.001)])
        tight = cr._compare_tables(a, b, ["g1", "g2"], [], [], "deseq2_apeglm",
                                   {"padj_cutoff": 0.05, "lfc_cutoff": 1.0})
        self.assertEqual(tight["tables"]["significance"]["n_significant_a"], 1)
        self.assertEqual(tight["tables"]["significance"]["n_significant_b"], 1)
        self.assertEqual(tight["tables"]["significance"]["both_significant_opposite_direction_genes"], ["g1"])
        # With a smaller |log2FC| cutoff g2 becomes significant on both sides.
        loose = cr._compare_tables(a, b, ["g1", "g2"], [], [], "deseq2_apeglm",
                                   {"padj_cutoff": 0.05, "lfc_cutoff": 0.1})
        self.assertEqual(loose["tables"]["significance"]["n_significant_a"], 2)
        self.assertEqual(loose["tables"]["significance"]["n_significant_b"], 2)
        cats = {r["gene_id"]: r["category"] for r in tight["gene_rows"]}
        self.assertEqual(cats["g1"], "both_significant_opposite_direction")
        self.assertEqual(cats["g2"], "estimate_changed")


class CompareIntegrationTests(unittest.TestCase):
    def _compare(self, snap_a, snap_b, **kwargs):
        return cr.run_comparison(str(snap_a["archive_dir"]), str(snap_b["archive_dir"]), **kwargs)

    def test_identical_runs_same_results_root(self):
        with tempfile.TemporaryDirectory() as td:
            base = Path(td)
            snap = build_snapshot(base, name="project")
            # Write a second run on the same results dir / unchanged artifacts.
            out2 = write_run_manifest(
                snap["root"], snap["config"], results_dir=str(snap["results"]),
                plan=snap["plan"], config_files=[snap["root"] / "config" / "config.yaml"],
                mode="new", status="completed",
                output_path=snap["results"] / "run_manifest.json",
                options={"collect_r_packages": False},
            )
            result = cr.run_comparison(str(snap["archive_dir"]), out2["archive_dir"])
            report = result["report"]
            self.assertNotEqual(snap["run_id"], out2["manifest"]["run_id"])
            self.assertEqual(report["status"], "identical")
            self.assertTrue(report["summary"]["identical"])
            self.assertTrue(report["summary"]["semantic_identical"])
            self.assertEqual(report["summary"]["blocking"]["total"], 0)
            for section in ("config", "samples", "inputs", "design", "software",
                            "resources", "artifacts", "warnings"):
                self.assertFalse(report["differences"][section]["changed"], section)
            self.assertFalse(report["effects"]["changed"])
            self.assertEqual(report["effects"]["counts"]["compared"], 2)
            self.assertEqual(report["effects"]["counts"]["incompatible"], 0)
            for comp in report["effects"]["comparisons"]:
                self.assertEqual(comp["status"], "compared")
                tables = comp["tables"]
                self.assertEqual(tables["n_genes_only_a"], 0)
                self.assertEqual(tables["n_genes_only_b"], 0)
                self.assertTrue(tables["estimate_changes"]["estimates_identical"])
                self.assertAlmostEqual(tables["correlations"]["pearson"], 1.0)
                self.assertAlmostEqual(tables["correlations"]["spearman"], 1.0)
                sig = tables["significance"]
                self.assertTrue(sig["available"])
                self.assertEqual(sig["n_gained_significant"], 0)
                self.assertEqual(sig["n_lost_significant"], 0)
                self.assertEqual(sig["gained_significant_genes"], [])
                self.assertEqual(sig["lost_significant_genes"], [])
            # Timing differences (if any) are reported but not semantic.
            self.assertIn("timings", report["differences"])
            self.assertEqual(report["summary"]["timing_changed"],
                             report["differences"]["timings"]["changed"])
            # The same run IDs can also be resolved via a shared --results root.
            report_by_id = cr.compare_runs(snap["run_id"], out2["manifest"]["run_id"],
                                           results=str(snap["results"]))
            self.assertEqual(report_by_id["status"], "identical")
            self.assertEqual(report_by_id["runs"]["a"]["run_id"], snap["run_id"])
            self.assertEqual(report_by_id["runs"]["b"]["run_id"], out2["manifest"]["run_id"])

    def test_changed_runs_metadata_effects_timings(self):
        with tempfile.TemporaryDirectory() as td:
            base = Path(td)
            snap_a = build_snapshot(
                base, name="a",
                snakemake_times={"modern_de": (100, 110), "de_comparison": (110, 112)},
            )
            changed_deseq = [
                ("g1", "2.1", "0.5", "2.1"),       # lost significant
                ("g2", "1.5", "0.002", "1.5"),     # sign flip, both significant
                ("g3", "1.2", "0.001", "1.2"),     # gained significant
                ("g4", "3.0", "0.0001", "3.0"),    # retained significant
                ("g6", "-2.2", "0.001", "-2.2"),   # new significant gene (only in B)
            ]
            changed_limma = [
                ("g1", "1.9", "0.4"),
                ("g2", "1.3", "0.002"),
                ("g3", "1.1", "0.002"),
                ("g4", "2.8", "0.0002"),
                ("g6", "-2.0", "0.001"),
            ]
            snap_b = build_snapshot(
                base, name="b",
                tables={
                    "de_deseq2_apeglm.tsv": changed_deseq,
                    "de_limma_voom.tsv": changed_limma,
                },
                model_fields={
                    "samples_used": ["s1", "s2", "s4"],
                    "n_samples_used": 3,
                },
                samples_text=(
                    "Sample names\tCondition\tBatch\n"
                    "s1\tcase\tB1\n"
                    "s2\tcase\tB2\n"
                    "s4\tcontrol\tB1\n"
                ),
                config_updates={
                    "resources": {"de_threads": 2, "mem_mb": 16000},
                    "steps": {"qc": False},
                },
                annotation_sha="3" * 64,
                skip_reasons={"wgcna": {"code": "disabled_by_config",
                                        "detail": "changed detail for warnings test (B)"}},
                env_text="name: demo\nchannels:\n  - conda-forge\ndependencies:\n  - python=3.12\n  - r-base=4.6\n",
                snakemake_times={"modern_de": (100, 130), "de_comparison": (130, 131),
                                 "annotation_resources": (90, 95)},
                extra_files={"reports/summary.txt": "new report\n"},
            )
            result = self._compare(snap_a, snap_b)
            report = result["report"]
            self.assertEqual(report["status"], "changed")
            sec = report["summary"]["semantic_sections_changed"]
            for name in ("config", "samples", "inputs", "design", "software",
                         "resources", "artifacts", "warnings", "effects"):
                self.assertTrue(sec[name], name)
            self.assertTrue(report["summary"]["timing_changed"])
            self.assertFalse(report["summary"]["identical"])

            # Config diff has explicit paths.
            cfg_paths = {d["path"] for d in report["differences"]["config"]["resolved_config_diff"]}
            self.assertIn("resolved_config.resources.de_threads", cfg_paths)
            self.assertIn("resolved_config.steps.qc", cfg_paths)

            # Sample composition diff.
            smp = report["differences"]["samples"]["content"]
            self.assertTrue(smp["compared"])
            self.assertIn("Batch", smp["columns"]["added_in_b"])
            self.assertEqual(smp["rows"]["added_in_b"], ["s4"])
            self.assertEqual(smp["rows"]["removed_from_a"], ["s3"])
            cell_cols = {(c["sample_id"], c["column"]) for c in smp["changed_cells"]["cells"]}
            self.assertIn(("s1", "Condition"), cell_cols)
            self.assertIn(("s2", "Condition"), cell_cols)
            self.assertTrue(report["differences"]["samples"]["input"]["changed"])

            # Design / plan / software / resources / artifacts / warnings diffs.
            self.assertTrue(report["differences"]["design"]["analysis_plan"]["changed"])
            self.assertIn("annotation_versions", report["differences"]["software"])
            self.assertTrue(report["differences"]["software"]["annotation_versions"]["changed"])
            self.assertTrue(report["differences"]["software"]["workflow"]["changed"])
            self.assertTrue(report["differences"]["software"]["environment"]["changed"])
            self.assertFalse(report["differences"]["resources"]["config_resources"]["diff"] == [])
            self.assertTrue(report["differences"]["resources"]["plan_resources"]["diff"])
            art = report["differences"]["artifacts"]
            self.assertTrue(art["changed"])
            changed_paths = {c["path"] for c in art["recorded"]["changed"]}
            self.assertIn("models/m1/modern/de_deseq2_apeglm.tsv", changed_paths)
            self.assertIn("reports/summary.txt", {c["path"] for c in art["recorded"]["added_in_b"]})
            self.assertTrue(art["on_disk"]["a"]["ok"])
            self.assertTrue(art["on_disk"]["b"]["ok"])

            # Timings diffs.
            tim = report["differences"]["timings"]
            self.assertTrue(tim["changed"])
            self.assertEqual(tim["snakemake"]["rules"]["modern_de"]["direction"], "slower_in_b")
            self.assertEqual(tim["snakemake"]["rules"]["modern_de"]["job_count_delta"], 0)
            self.assertIn("annotation_resources", tim["snakemake"]["rules_added_in_b"])
            self.assertAlmostEqual(tim["snakemake"]["rules"]["modern_de"]["delta_seconds"], 20.0)

            # Matched effects: correlations, gained/lost, sign flips, gene sets.
            comps = {c["comparison_id"]: c for c in report["effects"]["comparisons"]}
            deseq = comps["m1::deseq2_apeglm"]
            self.assertEqual(deseq["status"], "compared")
            self.assertTrue(deseq["effect_compatibility"]["checks"])
            self.assertTrue(any(w["code"] == "samples_used_changed" for w in deseq["warnings"]))
            tables = deseq["tables"]
            self.assertEqual(tables["n_genes_only_a"], 1)  # g5
            self.assertEqual(tables["n_genes_only_b"], 1)  # g6
            self.assertLess(tables["correlations"]["pearson"], 1.0)
            sig = tables["significance"]
            self.assertEqual(sig["n_gained_significant"], 1)
            self.assertEqual(sig["gained_significant_genes"], ["g3"])
            self.assertEqual(sig["n_lost_significant"], 1)
            self.assertEqual(sig["lost_significant_genes"], ["g1"])
            self.assertIn("g2", sig["both_significant_opposite_direction_genes"])
            self.assertEqual(sig["significant_genes_only_in_a"], [])  # g5 only A, not significant
            self.assertEqual(sig["significant_genes_only_in_b"], ["g6"])
            self.assertEqual(sig["n_significant_a"], 3)  # g1, g2, g4
            self.assertEqual(sig["n_significant_b"], 3)  # g2, g3, g4
            self.assertFalse(tables["estimate_changes"]["estimates_identical"])
            self.assertGreater(tables["sign"]["disagreement"], 0)
            # partial gene set warning is explicit
            self.assertTrue(any(w["code"] == "partial_gene_set" for w in deseq["warnings"]))
            # flat TSV exports include rows
            self.assertTrue(any(r["comparison_id"] == "m1::deseq2_apeglm" and
                                r["category"] == "gained_significant"
                                for r in result["gene_rows"]))
            eff_rows = {r["comparison_id"]: r for r in result["effect_rows"]}
            self.assertEqual(eff_rows["m1::deseq2_apeglm"]["n_gained_significant"], 1)
            metadata_paths = {r["path"] for r in result["metadata_rows"]}
            self.assertIn("resolved_config.resources.de_threads", metadata_paths)

    def test_incompatible_contrast_change_cli_exit_codes(self):
        with tempfile.TemporaryDirectory() as td:
            base = Path(td)
            snap_a = build_snapshot(base, name="a")
            snap_b = build_snapshot(
                base, name="b",
                model_fields={
                    "effect_description": "condition: control vs treat",
                    "contrast": {"factor": "condition", "numerator": "control", "denominator": "treat"},
                    "deseq2_contrast": ["condition", "control", "treat"],
                    "limma_effect": "condition:control_vs_treat",
                },
            )
            out_dir = base / "compare_out"
            proc = subprocess.run(
                [sys.executable, str(RTRANS_PY), "compare",
                 str(snap_a["archive_dir"]), str(snap_b["archive_dir"]),
                 "--out-dir", str(out_dir)],
                capture_output=True, text=True,
            )
            self.assertEqual(proc.returncode, 2, proc.stderr + proc.stdout)
            self.assertIn("Status: incompatible", proc.stdout)
            report = json.loads((out_dir / "compare_report.json").read_text(encoding="utf-8"))
            self.assertEqual(report["status"], "incompatible")
            self.assertTrue(report["incompatibilities"])
            reasons = {r for item in report["incompatibilities"] for r in item["reasons"]}
            self.assertIn("effect_description_changed", reasons)
            self.assertIn("contrast_changed", reasons)
            self.assertIn("limma_effect_changed", reasons)
            for comp in report["effects"]["comparisons"]:
                self.assertEqual(comp["status"], "incompatible")
                self.assertIsNone(comp["tables"])  # no correlations silently computed
            html_text = (out_dir / "compare_report.html").read_text(encoding="utf-8")
            self.assertIn("Incompatible comparisons", html_text)
            self.assertIn("effect_description_changed", html_text)

            # --allow-incompatible returns 0 but keeps the incompatible status.
            out2 = base / "compare_out_allow"
            proc2 = subprocess.run(
                [sys.executable, str(RTRANS_LAUNCHER), "compare",
                 "--results-a", str(snap_a["results"]),
                 "--results-b", str(snap_b["results"]),
                 snap_a["run_id"], snap_b["run_id"],
                 "--out-dir", str(out2), "--allow-incompatible", "--json"],
                capture_output=True, text=True,
            )
            self.assertEqual(proc2.returncode, 0, proc2.stderr + proc2.stdout)
            payload = json.loads(proc2.stdout)
            self.assertEqual(payload["status"], "incompatible")
            self.assertEqual(payload["run_a"], snap_a["run_id"])
            self.assertEqual(payload["run_b"], snap_b["run_id"])
            self.assertTrue((out2 / "compare_manifest.json").is_file())

    def test_incompatible_estimator_change_apeglm_to_mle(self):
        with tempfile.TemporaryDirectory() as td:
            base = Path(td)
            snap_a = build_snapshot(base, name="a")
            snap_b = build_snapshot(
                base, name="b",
                model_fields={
                    "deseq2_output_file": "de_deseq2_mle.tsv",
                    "deseq2_shrinkage": {
                        "requested": "apeglm", "actual": "MLE", "applied": False,
                        "fallback": True,
                        "reason": "apeglm lfcShrink failed: synthetic test fallback",
                        "estimate": "MLE log2FC (unshrunken)",
                        "method_label": "DESeq2 (MLE log2FC; apeglm failed)",
                        "coefficient_sign": 1,
                    },
                    "files": ["de_deseq2_mle.tsv", "de_limma_voom.tsv"],
                },
            )
            report = self._compare(snap_a, snap_b)["report"]
            self.assertEqual(report["status"], "incompatible")
            comps = {c["comparison_id"]: c for c in report["effects"]["comparisons"]}
            self.assertNotIn("m1::deseq2_apeglm", comps)
            # paired unmatched within deseq2 family -> incompatible record
            pair = [c for c in report["effects"]["comparisons"]
                    if c["model_slug"] == "m1" and
                    {c["method_key_a"], c["method_key_b"]} == {"deseq2_apeglm", "deseq2_mle"}]
            self.assertEqual(len(pair), 1)
            self.assertEqual(pair[0]["status"], "incompatible")
            self.assertIn("method_changed_within_family", pair[0]["incompatibility_reasons"])
            self.assertIsNone(pair[0]["tables"])
            # limma is still compatible and compared
            self.assertEqual(comps["m1::limma_voom"]["status"], "compared")
            # The fallback also shows up in warnings/fallbacks diff from run manifests.
            self.assertTrue(report["differences"]["warnings"]["changed"])

    def test_descriptive_two_sample_no_pvalues(self):
        with tempfile.TemporaryDirectory() as td:
            base = Path(td)
            snap_a = build_snapshot(base, name="a", descriptive=True)
            snap_b = build_snapshot(
                base, name="b", descriptive=True,
                tables={"de_log2fc_only.tsv": [
                    ("g1", "2.5"), ("g2", "1.2"), ("g3", "0.1"), ("g4", "3.1"), ("g5", "-2.0"),
                ]},
                samples_text="Sample names\tCondition\ns1\tcontrol\ns2\ttreat\n",
            )
            report = self._compare(snap_a, snap_b)["report"]
            self.assertEqual(report["status"], "changed")
            self.assertEqual(len(report["effects"]["comparisons"]), 1)
            comp = report["effects"]["comparisons"][0]
            self.assertEqual(comp["comparison_id"], "m1::two_sample_log2fc_only")
            self.assertEqual(comp["status"], "compared")
            self.assertFalse(comp["inferential"])
            tables = comp["tables"]
            self.assertFalse(tables["inferential"])
            self.assertTrue(tables["descriptive_two_sample"])
            self.assertTrue(tables["correlations"]["pearson"] is not None)
            self.assertLess(tables["correlations"]["pearson"], 1.0)
            sig = tables["significance"]
            self.assertFalse(sig["available"])
            self.assertIn("no p-values", sig["reason"])
            for key in ("n_significant_a", "n_significant_b", "n_gained_significant",
                        "n_lost_significant", "gained_significant_genes",
                        "lost_significant_genes"):
                self.assertIsNone(sig[key], key)
            desc = sig["descriptive_threshold_only"]
            self.assertIn("NOT statistical significance", desc["definition"])
            self.assertEqual(desc["n_above_lfc_a"], 3)  # A: g1,g2,g4 pass |log2FC|>=1
            self.assertEqual(desc["n_above_lfc_b"], 4)  # B: g1,g2,g4,g5
            self.assertEqual(desc["gained_above_lfc_genes"], ["g5"])
            self.assertEqual(desc["lost_above_lfc_genes"], [])
            self.assertTrue(any("Descriptive two-sample" in n for n in tables["notes"])
                            or any("no p-values" in n for n in tables["notes"]))

    def test_artifact_integrity_mismatch_blocks_and_is_explicit(self):
        with tempfile.TemporaryDirectory() as td:
            base = Path(td)
            snap_a = build_snapshot(base, name="a")
            snap_b = build_snapshot(base, name="b")
            # Corrupt A's results snapshot after its manifest was written:
            # same-size modification of DESeq2 table + removal of limma table.
            deseq_path = snap_a["results"] / "models" / "m1" / "modern" / "de_deseq2_apeglm.tsv"
            text = deseq_path.read_text(encoding="utf-8")
            mutated = text.replace("0.001", "0.009", 1)
            self.assertEqual(len(mutated), len(text))
            deseq_path.write_text(mutated, encoding="utf-8", newline="\n")
            limma_path = snap_a["results"] / "models" / "m1" / "modern" / "de_limma_voom.tsv"
            limma_path.unlink()
            report = self._compare(snap_a, snap_b)["report"]
            self.assertEqual(report["status"], "incompatible")
            disk_a = report["differences"]["artifacts"]["on_disk"]["a"]
            self.assertFalse(disk_a["ok"])
            self.assertGreaterEqual(disk_a["same_size_modified_count"], 1)
            self.assertGreaterEqual(disk_a["missing_count"], 1)
            statuses = {p["path"]: p["status"] for p in disk_a["unverified_paths"]}
            self.assertEqual(statuses["models/m1/modern/de_deseq2_apeglm.tsv"], "same_size_modified")
            self.assertEqual(statuses["models/m1/modern/de_limma_voom.tsv"], "missing")
            # No matched comparison may silently use the modified/missing tables.
            self.assertTrue(report["unavailable_comparisons"])
            for comp in report["effects"]["comparisons"]:
                if comp["scope"] == "model_method":
                    self.assertIn(comp["status"], ("unavailable", "error"))
                    self.assertIsNone(comp["tables"])
            # Same-size-modified artifact must also be reported as streaming hash failure.
            self.assertTrue(any("same_size_modified" in (p.get("status") or "")
                                for p in disk_a["unverified_paths"]))
            # Also explicitly verify metadata diff includes integrity rows.
            paths = [r["path"] for r in self._metadata_for(report)]
            self.assertTrue(any("on_disk.A:" in p for p in paths))

    def _metadata_for(self, report):
        # Rebuild rows through run_comparison would need original specs; call helper directly.
        return cr._build_metadata_rows(report)

    def test_models_added_and_method_only_in_one_side_not_incompatible(self):
        with tempfile.TemporaryDirectory() as td:
            base = Path(td)
            snap_a = build_snapshot(base, name="a")
            snap_b = build_snapshot(
                base, name="b", extra_model=True,
                model_fields={
                    "files": ["de_deseq2_apeglm.tsv"],
                    "usable_note": None,
                },
                skip_reasons={"wgcna": {"code": "disabled_by_config", "detail": "changed detail"}},
                config_updates={"modern_de": {"features": ["deseq2"]}},
            )
            # Remove limma table from B because model manifest no longer declares it.
            # (build_snapshot only writes declared tables; remove stale file if present.)
            report = self._compare(snap_a, snap_b)["report"]
            self.assertEqual(report["status"], "changed")
            self.assertIn("m2", report["differences"]["design"]["models_only_b"])
            comps = {c["comparison_id"]: c for c in report["effects"]["comparisons"]}
            self.assertEqual(comps["m1::limma_voom::only_a"]["status"], "only_in_a")
            self.assertEqual(comps["m1::deseq2_apeglm"]["status"], "compared")
            # only_in one side is not an incompatible comparison or blocking issue
            self.assertEqual(report["effects"]["counts"]["incompatible"], 0)
            self.assertEqual(report["effects"]["counts"]["unavailable_or_error"], 0)
            self.assertTrue(report["differences"]["warnings"]["changed"])
            self.assertIn("analysis_plan.skip_reasons.wgcna.detail",
                          {r["path"] for r in cr._build_metadata_rows(report)})

    def test_run_resolution_variants_and_missing_manifest_errors(self):
        with tempfile.TemporaryDirectory() as td:
            base = Path(td)
            snap_a = build_snapshot(base, name="a")
            snap_b = build_snapshot(base, name="b")
            variants = [
                dict(run_a=str(snap_a["archive_dir"]), run_b=str(snap_b["archive_dir"])),
                dict(run_a=str(snap_a["archive_dir"] / "run_manifest.json"),
                     run_b=str(snap_b["archive_dir"] / "run_manifest.json")),
                dict(run_a=str(snap_a["results"]), run_b=str(snap_b["results"])),
                dict(run_a=snap_a["run_id"], run_b=snap_b["run_id"],
                     results_a=str(snap_a["results"]), results_b=str(snap_b["results"])),
            ]
            for kwargs in variants:
                report = cr.compare_runs(**kwargs)
                self.assertEqual(report["status"], "identical", kwargs)
                self.assertEqual(report["runs"]["a"]["run_id"], snap_a["run_id"])
                self.assertEqual(report["runs"]["b"]["run_id"], snap_b["run_id"])
            # explicit project roots accepted
            report = cr.compare_runs(
                str(snap_a["archive_dir"]), str(snap_b["archive_dir"]),
                project_root_a=str(snap_a["root"]), project_root_b=str(snap_b["root"]),
            )
            self.assertEqual(report["status"], "identical")
            # Archived run without its results snapshot: explicitly missing/unverified,
            # never silently compared against another root.
            missing_root_report = cr.compare_runs(
                str(snap_a["archive_dir"]), str(snap_b["archive_dir"]),
                results_a=str(base / "missing_results_root"),
                results_b=str(snap_b["results"]),
            )
            self.assertEqual(missing_root_report["status"], "incompatible")
            self.assertFalse(missing_root_report["differences"]["artifacts"]["on_disk"]["a"]["ok"])
            self.assertGreater(
                missing_root_report["differences"]["artifacts"]["on_disk"]["a"]["missing_count"], 0
            )
            self.assertTrue(missing_root_report["unavailable_comparisons"])
            # invalid/missing run -> explicit CompareError
            with self.assertRaises(cr.CompareError):
                cr.compare_runs(str(base / "nope"), str(snap_b["archive_dir"]))
            bad_dir = base / "bad_run"
            bad_dir.mkdir()
            (bad_dir / "run_manifest.json").write_text("{not json", encoding="utf-8")
            with self.assertRaises(cr.CompareError):
                cr.resolve_run(str(bad_dir))
            missing_manifest_dir = base / "empty_dir"
            missing_manifest_dir.mkdir()
            with self.assertRaises(cr.CompareError):
                cr.resolve_run(str(missing_manifest_dir))

    def test_cli_exports_overwrite_and_html_offline(self):
        with tempfile.TemporaryDirectory() as td:
            base = Path(td)
            snap_a = build_snapshot(base, name="a")
            snap_b = build_snapshot(base, name="b")
            out = base / "out"
            proc = subprocess.run(
                [sys.executable, str(RTRANS_PY), "compare",
                 str(snap_a["archive_dir"]), str(snap_b["archive_dir"]),
                 "--out-dir", str(out), "--json"],
                capture_output=True, text=True,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            payload = json.loads(proc.stdout)
            self.assertEqual(payload["status"], "identical")
            self.assertTrue(payload["ok"])
            self.assertEqual(payload["files"]["compare_report.json"],
                             (out / "compare_report.json").stat().st_size)
            expected = {"compare_report.json", "compare_report.html", "compare_manifest.json",
                        "metadata_diff.tsv", "effect_comparisons.tsv", "effect_gene_changes.tsv"}
            self.assertEqual({p.name for p in out.iterdir()}, expected)
            manifest = json.loads((out / "compare_manifest.json").read_text(encoding="utf-8"))
            self.assertEqual(manifest["kind"], "rtrans_run_comparison_export")
            self.assertEqual(manifest["status"], "identical")
            self.assertEqual(set(manifest["files"]), expected - {"compare_manifest.json"})
            for name in manifest["files"]:
                path = out / name
                self.assertEqual(manifest["file_sizes"][name], path.stat().st_size)
                self.assertEqual(manifest["file_sha256"][name], sha256_file(path))
            html_text = (out / "compare_report.html").read_text(encoding="utf-8")
            for section in ("Summary and runs", "Config", "Samples", "Design",
                            "Software and environment", "Resources and system parameters",
                            "Timings", "Artifacts and integrity", "Matched effects",
                            "Warnings, fallbacks"):
                self.assertIn(section, html_text)
            self.assertNotIn("http://", html_text)
            self.assertNotIn("https://", html_text)
            self.assertNotIn("<script", html_text)
            self.assertIn("<!DOCTYPE html>", html_text)
            meta_lines = (out / "metadata_diff.tsv").read_text(encoding="utf-8").splitlines()
            self.assertEqual(meta_lines[0].split("\t"),
                             ["section", "path", "change", "value_a", "value_b", "note"])
            self.assertGreater(len(meta_lines), 1)
            eff_lines = (out / "effect_comparisons.tsv").read_text(encoding="utf-8").splitlines()
            self.assertIn("pearson", eff_lines[0].split("\t"))
            gene_lines = (out / "effect_gene_changes.tsv").read_text(encoding="utf-8").splitlines()
            self.assertIn("category", gene_lines[0].split("\t"))
            self.assertGreater(len(gene_lines), 1)

            # Existing non-empty out-dir requires --overwrite.
            proc_again = subprocess.run(
                [sys.executable, str(RTRANS_PY), "compare",
                 str(snap_a["archive_dir"]), str(snap_b["archive_dir"]),
                 "--out-dir", str(out)],
                capture_output=True, text=True,
            )
            self.assertEqual(proc_again.returncode, 1)
            self.assertIn("--overwrite", proc_again.stderr)
            proc_over = subprocess.run(
                [sys.executable, str(RTRANS_LAUNCHER), "compare",
                 str(snap_a["archive_dir"]), str(snap_b["archive_dir"]),
                 "--out-dir", str(out), "--overwrite",
                 "--padj-cutoff", "0.5", "--lfc-cutoff", "0.1"],
                capture_output=True, text=True,
            )
            self.assertEqual(proc_over.returncode, 0, proc_over.stderr + proc_over.stdout)
            report_over = json.loads((out / "compare_report.json").read_text(encoding="utf-8"))
            self.assertEqual(report_over["thresholds"]["padj_cutoff"], 0.5)
            self.assertEqual(report_over["thresholds"]["padj_cutoff_source"], "cli")
            self.assertEqual(report_over["thresholds"]["lfc_cutoff"], 0.1)
            self.assertEqual(report_over["thresholds"]["lfc_cutoff_source"], "cli")
            # default out dir works relative to cwd
            cwd_before = Path.cwd()
            try:
                import os
                os.chdir(base)
                proc_def = subprocess.run(
                    [sys.executable, str(RTRANS_PY), "compare",
                     str(snap_a["archive_dir"]), str(snap_b["archive_dir"])],
                    capture_output=True, text=True,
                )
                self.assertEqual(proc_def.returncode, 0, proc_def.stderr + proc_def.stdout)
                default_out = base / f"compare_{snap_a['run_id']}_vs_{snap_b['run_id']}"
                self.assertTrue((default_out / "compare_report.html").is_file())
            finally:
                os.chdir(cwd_before)

    def test_cli_error_exit_codes_and_usage(self):
        with tempfile.TemporaryDirectory() as td:
            base = Path(td)
            snap = build_snapshot(base, name="a")
            proc = subprocess.run(
                [sys.executable, str(RTRANS_PY), "compare", str(base / "missing"),
                 str(snap["archive_dir"]), "--out-dir", str(base / "out"), "--json"],
                capture_output=True, text=True,
            )
            self.assertEqual(proc.returncode, 1)
            payload = json.loads(proc.stdout)
            self.assertFalse(payload["ok"])
            self.assertIn("not found", payload["error"])
            bad = base / "bad_manifest.json"
            bad.write_text(json.dumps({"schema_version": 1, "kind": "wrong"}), encoding="utf-8")
            proc2 = subprocess.run(
                [sys.executable, str(RTRANS_LAUNCHER), "compare", str(bad),
                 str(snap["archive_dir"]), "--out-dir", str(base / "out2")],
                capture_output=True, text=True,
            )
            self.assertEqual(proc2.returncode, 1)
            self.assertIn("invalid run manifest", proc2.stderr.lower())
            proc3 = subprocess.run(
                [sys.executable, str(RTRANS_PY), "compare", "--bad-option"],
                capture_output=True, text=True,
            )
            self.assertEqual(proc3.returncode, 1)
            proc4 = subprocess.run(
                [sys.executable, str(RTRANS_PY), "nonesuch"],
                capture_output=True, text=True,
            )
            self.assertEqual(proc4.returncode, 1)
            self.assertIn("unknown command", proc4.stderr)
            # CLI syntax errors must not masquerade as incompatible exit code 2.
            self.assertNotEqual(proc3.returncode, 2)

    def test_incompatible_organism_and_method_mode_changes(self):
        with tempfile.TemporaryDirectory() as td:
            base = Path(td)
            snap_a = build_snapshot(base, name="a")
            snap_mouse = build_snapshot(
                base, name="mouse", model_fields={"organism": "mmu"},
            )
            report = self._compare(snap_a, snap_mouse)["report"]
            self.assertEqual(report["status"], "incompatible")
            reasons = {r for item in report["incompatibilities"] for r in item["reasons"]}
            self.assertIn("organism_changed", reasons)
            for comp in report["effects"]["comparisons"]:
                self.assertEqual(comp["status"], "incompatible")
                self.assertIsNone(comp["tables"])

            snap_desc = build_snapshot(base, name="desc", descriptive=True)
            report2 = self._compare(snap_a, snap_desc)["report"]
            self.assertEqual(report2["status"], "incompatible")
            reasons2 = {r for item in report2["incompatibilities"] for r in item["reasons"]}
            self.assertIn("method_mode_changed", reasons2)
            self.assertTrue(any(c["scope"] == "model" for c in report2["effects"]["comparisons"]))
            for comp in report2["effects"]["comparisons"]:
                self.assertIsNone(comp["tables"])

    def test_legacy_de_is_listed_not_compared(self):
        with tempfile.TemporaryDirectory() as td:
            base = Path(td)
            legacy_manifest = {
                "step": "de", "model": "M1", "slug": "m1",
                "files": ["de_results.tsv"], "status": "ok",
            }
            snap_a = build_snapshot(base, name="a", extra_files={
                "models/m1/de/de.manifest.json": json.dumps(legacy_manifest) + "\n",
                "models/m1/de/de_results.tsv": "gene_id\tlogFC\tP.Value\nx\t1\t0.1\n",
            })
            snap_b = build_snapshot(base, name="b")
            report = self._compare(snap_a, snap_b)["report"]
            legacy = report["effects"]["legacy_not_compared"]
            self.assertTrue(any(item["model_slug"] == "m1" and item["run"] == "a" for item in legacy))
            self.assertTrue(all(item["compared"] is False for item in legacy))
            self.assertTrue(any("legacy" in n.lower() for n in report["limitations"]))


    def test_export_limits_truncation_and_streamed_writes(self):
        with tempfile.TemporaryDirectory() as td:
            base = Path(td)
            snap_a = build_snapshot(base, name="a")
            snap_b = build_snapshot(base, name="b")
            result = cr.run_comparison(
                str(snap_a["archive_dir"]), str(snap_b["archive_dir"])
            )
            self.assertGreater(len(result["gene_rows"]), 1)
            self.assertEqual(
                result["report"]["limits"]["html_diff_table_max_rows"],
                cr.DEFAULT_HTML_MAX_ROWS,
            )
            out = base / "out"
            exported = cr.write_comparison_outputs(
                result, out, overwrite=True, html_max_rows=1,
                html_max_gene_list=1, max_gene_rows=1,
            )
            manifest = exported["manifest"]
            self.assertEqual(manifest["limits"]["html_diff_table_max_rows"], 1)
            self.assertEqual(
                manifest["limits"]["effect_gene_rows_total"],
                len(result["gene_rows"]),
            )
            self.assertEqual(manifest["limits"]["effect_gene_rows_written"], 1)
            self.assertEqual(manifest["limits"]["effect_gene_rows_limit"], 1)
            self.assertEqual(manifest["limits"]["tsv_export"], "streamed_rows")
            gene_tsv = (out / "effect_gene_changes.tsv").read_text(
                encoding="utf-8"
            ).splitlines()
            self.assertEqual(len(gene_tsv), 2)  # header + 1 capped row
            trunc = manifest["truncation"]
            self.assertTrue(trunc["any_truncated"])
            self.assertTrue(trunc["effect_gene_changes"]["truncated"])
            self.assertEqual(trunc["effect_gene_changes"]["total_rows"],
                             len(result["gene_rows"]))
            self.assertEqual(trunc["effect_gene_changes"]["rows_written"], 1)
            self.assertEqual(trunc["effect_gene_changes"]["omitted_rows"],
                             len(result["gene_rows"]) - 1)
            self.assertTrue(trunc["html"])
            self.assertTrue(all(item["max_rows"] == 1 for item in trunc["html"]))
            report_json = json.loads(
                (out / "compare_report.json").read_text(encoding="utf-8")
            )
            self.assertEqual(report_json["limits"]["effect_gene_rows_limit"], 1)
            self.assertEqual(report_json["limits"]["effect_gene_rows_truncated"], True)
            self.assertEqual(exported["report"], report_json)
            html_text = (out / "compare_report.html").read_text(encoding="utf-8")
            for needle in (
                'id="html-limits"', "HTML display limits and truncation",
                "limited to the first 1 row(s)", 'id="html-truncation-list"',
                "effect_gene_changes.tsv", "omitted",
            ):
                self.assertIn(needle, html_text)
            self.assertNotIn("http://", html_text)
            self.assertNotIn("https://", html_text)
            # Manifest size/hash records remain accurate after streamed writes.
            for name in manifest["files"]:
                path = out / name
                self.assertEqual(manifest["file_sizes"][name], path.stat().st_size)
                self.assertEqual(manifest["file_sha256"][name], sha256_file(path))

            # CLI flags wire the same caps and explicit manifest fields.
            cli_out = base / "cli_out"
            proc = subprocess.run(
                [sys.executable, str(RTRANS_PY), "compare",
                 str(snap_a["archive_dir"]), str(snap_b["archive_dir"]),
                 "--out-dir", str(cli_out), "--max-gene-rows", "1",
                 "--html-max-rows", "1", "--json"],
                capture_output=True, text=True,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            cli_manifest = json.loads(
                (cli_out / "compare_manifest.json").read_text(encoding="utf-8")
            )
            self.assertEqual(cli_manifest["limits"]["effect_gene_rows_limit"], 1)
            self.assertEqual(cli_manifest["limits"]["html_diff_table_max_rows"], 1)
            self.assertTrue(cli_manifest["truncation"]["effect_gene_changes"]["truncated"])


class CompareHelperTests(unittest.TestCase):
    def test_rtrans_launcher_is_python_with_shebang(self):
        text = RTRANS_LAUNCHER.read_text(encoding="utf-8")
        self.assertTrue(text.startswith("#!/usr/bin/env python3"))
        self.assertIn("rtrans.py", text)

    def test_check_config_still_passes(self):
        proc = subprocess.run(
            [sys.executable, str(CHECK_CONFIG), str(ROOT / "config" / "config.yaml")],
            capture_output=True, text=True,
        )
        self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)


if __name__ == "__main__":
    unittest.main()
