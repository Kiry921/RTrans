#!/usr/bin/env python3
"""Offline report benchmarks for large synthetic studies (issue #53).

Measures generation time, traced peak memory, output sizes, explicit
caps/truncation and a browser-equivalent payload decode/parse load for:

* ``dashboard``   - dashboard.html / dashboard_data.json (inline and split), and
* ``gene_lookup`` - gene_lookup.html / data / TSV (inline chunks and split),
* ``compare``     - rtrans compare JSON/TSV/HTML export (row cap + streaming),
* ``de_excel``    - per-model Excel workbook with explicit caps (if available).

The study is deterministic and synthetic (models x genes x samples); nothing
is fetched from the network and no real measurements are fabricated.  Missing
optional tools (Node.js, Rscript, POSIX resource module) are recorded as
explicit ``unavailable``/``NA`` statuses.

Usage::

    python benchmarks/offline_reports_benchmark.py run \
        --profile smoke --out-dir /tmp/rtrans_offline_bench
    python benchmarks/offline_reports_benchmark.py run \
        --profile scaled --models 24 --genes 500 --samples 6 \
        --split-files --out-dir /tmp/rtrans_offline_bench_scaled

Outputs in ``--out-dir``:
  * ``offline_reports_benchmark.tsv``          - one row per benchmark case,
  * ``offline_reports_benchmark.json``         - full metrics/payload summaries,
  * ``offline_reports_benchmark.manifest.json``- files/file_sizes/status/limits.

Browser-side load is measured as gzip+base64 decode + JSON.parse of the main
payload and every table/gene chunk using Python and (when ``node`` is on PATH)
V8/zlib; the Node simulator uses the same payload bytes as the HTML.
"""
from __future__ import annotations

import argparse
import base64
import csv
import gzip
import json
import os
import random
import re
import shutil
import subprocess
import sys
import tempfile
import time
import tracemalloc
from datetime import datetime, timezone
from pathlib import Path

BENCH_DIR = Path(__file__).resolve().parent
REPO_ROOT = BENCH_DIR.parent
SCRIPTS_DIR = REPO_ROOT / "workflow" / "scripts"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

import compare_runs  # noqa: E402
import dashboard as dashboard_mod  # noqa: E402
import gene_lookup as gene_lookup_mod  # noqa: E402
from analysis_plan import build_analysis_plan, resolve_organism_profile  # noqa: E402

try:
    import resource as _resource
except Exception:  # pragma: no cover - Windows
    _resource = None

try:
    import de_excel as de_excel_mod  # noqa: E402
except Exception:  # pragma: no cover - optional xlsxwriter dependency
    de_excel_mod = None

try:
    import run_manifest as run_manifest_mod  # noqa: E402
except Exception:  # pragma: no cover
    run_manifest_mod = None

BENCH_SCHEMA_VERSION = 1
BENCH_KIND = "rtrans_offline_reports_benchmark"
BENCH_TSV = "offline_reports_benchmark.tsv"
BENCH_JSON = "offline_reports_benchmark.json"
BENCH_MANIFEST = "offline_reports_benchmark.manifest.json"

PROFILES = {
    "smoke": {"models": 4, "genes": 60, "samples": 4},
    "scaled": {"models": 24, "genes": 500, "samples": 6},
}


def _now_iso():
    return datetime.now(timezone.utc).replace(microsecond=0).isoformat()


def _write_text(path, text):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)
    return path


def _write_json(path, payload, *, indent=2):
    return _write_text(path, json.dumps(payload, ensure_ascii=False, indent=indent) + "\n")


def _write_manifest(base_dir, step, model, slug, files, status="ok", **extra):
    base_dir = Path(base_dir)
    base_dir.mkdir(parents=True, exist_ok=True)
    listed = []
    sizes = {}
    for rel, content in (files or {}).items():
        p = base_dir / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        with open(p, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(content)
        listed.append(rel)
        sizes[rel] = p.stat().st_size
    manifest = {
        "step": step,
        "model": model,
        "slug": slug,
        "created": "2026-01-01T00:00:00Z",
        "status": status,
        "files": listed,
        "file_sizes": sizes,
    }
    manifest.update(extra)
    _write_json(base_dir / f"{step}.manifest.json", manifest)
    return manifest


def _peak_rss_mb():
    if _resource is not None:
        try:
            value = float(_resource.getrusage(_resource.RUSAGE_SELF).ru_maxrss)
        except Exception:
            return None
        # Linux reports KiB, macOS bytes.
        if sys.platform == "darwin":
            return round(value / (1024.0 * 1024.0), 3)
        return round(value / 1024.0, 3)
    if os.name == "nt":
        try:
            import ctypes
            from ctypes import wintypes

            class _PMC(ctypes.Structure):
                _fields_ = [
                    ("cb", wintypes.DWORD),
                    ("PageFaultCount", wintypes.DWORD),
                    ("PeakWorkingSetSize", ctypes.c_size_t),
                    ("WorkingSetSize", ctypes.c_size_t),
                    ("QuotaPeakPagedPoolUsage", ctypes.c_size_t),
                    ("QuotaPagedPoolUsage", ctypes.c_size_t),
                    ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t),
                    ("QuotaNonPagedPoolUsage", ctypes.c_size_t),
                    ("PagefileUsage", ctypes.c_size_t),
                    ("PeakPagefileUsage", ctypes.c_size_t),
                ]

            psapi = ctypes.WinDLL("psapi")
            kernel32 = ctypes.WinDLL("kernel32")
            proc = kernel32.GetCurrentProcess()
            pmc = _PMC()
            pmc.cb = ctypes.sizeof(_PMC)
            if psapi.GetProcessMemoryInfo(proc, ctypes.byref(pmc), pmc.cb):
                return round(float(pmc.PeakWorkingSetSize) / (1024.0 * 1024.0), 3)
        except Exception:
            return None
    return None


def _measure(func):
    """Run ``func`` and return (value, metrics) with time/tracemalloc/RSS."""
    rss_before = _peak_rss_mb()
    tracemalloc.start()
    t0 = time.perf_counter()
    error = None
    value = None
    try:
        value = func()
    except Exception as exc:
        error = f"{type(exc).__name__}: {exc}"
    elapsed = time.perf_counter() - t0
    current, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    metrics = {
        "elapsed_s": round(elapsed, 6),
        "peak_tracemalloc_mb": round(peak / (1024.0 * 1024.0), 4),
        "current_traced_mb": round(current / (1024.0 * 1024.0), 4),
        "peak_rss_mb": rss_before,
    }
    if error is not None:
        metrics["error"] = error
    return value, metrics


def _dir_file_sizes(base_dir, rel_paths):
    base = Path(base_dir)
    out = {}
    for rel in rel_paths:
        p = base / rel
        if p.is_file():
            out[str(rel).replace("\\", "/")] = p.stat().st_size
    return out


def _decode_b64_gzip_json(b64_text):
    raw = gzip.decompress(base64.b64decode(str(b64_text).encode("ascii")))
    return json.loads(raw.decode("utf-8"))


def _extract_js_registry_strings(text):
    return [json.loads(m.group(1)) for m in re.finditer(
        r'=\s*("(?:[^"\\]|\\.)*")\s*;', text
    )]


# ---------------------------------------------------------------------------
# Synthetic study generation
# ---------------------------------------------------------------------------
def generate_study(root, *, models=4, genes=60, samples=4, seed=17):
    """Create a deterministic multi-model RTrans results tree."""
    root = Path(root)
    results = root / "results"
    rng = random.Random(seed)
    samples = max(2, int(samples))
    models = max(1, int(models))
    genes = max(2, int(genes))
    sample_names = [f"s{i + 1}" for i in range(samples)]
    condition = ["control" if i % 2 == 0 else "treatment" for i in range(samples)]
    _write_text(
        root / "config" / "samples.tsv",
        "Sample names\tCondition\n" + "".join(
            f"{name}\t{cond}\n" for name, cond in zip(sample_names, condition)
        ),
    )
    cache = root / "resources" / "annotation_cache" / "hsa"
    ann_rows = ["gene_id\tsymbol\tdescription\tbiotype\tentrez\tuniprot\taliases"]
    for g in range(genes):
        gid = f"ENSG{g:011d}"
        ann_rows.append(
            f"{gid}\tSYM{g}\tSynthetic gene {g}\tprotein_coding\t{10000 + g}\t"
            f"P{g:05d}\tALIAS{g}"
        )
    _write_text(cache / "annotation.tsv", "\n".join(ann_rows) + "\n")

    model_entries = []
    model_manifest_paths = {}
    for mi in range(models):
        slug = f"m{mi + 1:02d}"
        name = f"Model {mi + 1:02d}"
        model_entries.append({"name": name, "slug": slug})
        mdir = results / "models" / slug / "modern"
        de_lines = [
            "gene_id\tsymbol\tbaseMean\tlog2FoldChange\tlfcSE\tstat\tpvalue\tpadj\t"
            "log2FoldChange_MLE\tbiotype"
        ]
        vm_lines = ["gene_id\tsymbol\tAveExpr\tlogFC\tt\tpvalue\tpadj\tB"]
        cpm_lines = ["gene_id\t" + "\t".join(sample_names)]
        for g in range(genes):
            gid = f"ENSG{g:011d}"
            effect = ((g % 11) - 5) * 0.45 + ((mi % 3) - 1) * 0.1
            padj = max(1e-9, min(1.0, (g + 1 + mi) / float(genes + models + 1)))
            stat = effect / 0.2
            de_lines.append(
                f"{gid}\tSYM{g}\t{50 + (g % 400)}\t{effect:.4f}\t0.2000\t"
                f"{stat:.3f}\t{padj:.8f}\t{padj:.8f}\t{effect * 0.98:.4f}\tprotein_coding"
            )
            vm_lines.append(
                f"{gid}\tSYM{g}\t{5.0 + (g % 7) * 0.2:.2f}\t{effect * 0.9:.4f}\t"
                f"{stat:.3f}\t{min(1.0, padj * 1.2):.8f}\t{min(1.0, padj * 1.3):.8f}\t1.0"
            )
            cpm_vals = [
                f"{max(0, int(10 + g * 0.7 + si * 5 + rng.random() * 3))}"
                for si in range(samples)
            ]
            cpm_lines.append(gid + "\t" + "\t".join(cpm_vals))
        files = {
            "de_deseq2_apeglm.tsv": "\n".join(de_lines) + "\n",
            "de_limma_voom.tsv": "\n".join(vm_lines) + "\n",
            "cpm_matrix.tsv": "\n".join(cpm_lines) + "\n",
        }
        _write_manifest(
            mdir, "modern_de", name, slug, files,
            organism="hsa",
            method="deseq2/limma",
            features=["deseq2", "limma_voom"],
            deseq2_output_file="de_deseq2_apeglm.tsv",
            deseq2_shrinkage={
                "requested": "apeglm", "actual": "apeglm", "applied": True,
                "fallback": False, "estimate": "apeglm-shrunk log2FC",
                "method_label": "DESeq2 + apeglm", "coefficient_sign": 1,
            },
            contrast={"factor": "Condition", "numerator": "treatment",
                      "denominator": "control"},
            deseq2_contrast=["Condition", "treatment", "control"],
            design_formula="~ Condition",
            design_formula_used="~ Condition",
            design_columns=["(Intercept)", "Condition_treatment"],
            predictors=["Condition"],
            predictor_map=["Condition"],
            reference_levels={"Condition": "control"},
            coefficient="Condition_treatment_vs_control",
            limma_effect="Condition:treatment_vs_control",
            deseq2_coefficient="Condition_treatment_vs_control",
            effect_description="Condition: treatment vs control",
            samples_used=sample_names,
            n_samples_used=samples,
            n_genes_input=genes,
            n_genes_tested=genes,
            gene_sets=[],
            collections=[],
            counts_validation={
                "fractional_counts": {"policy": "reject", "n_affected": 0},
                "merge_separator": ",",
            },
            counts_cache={"status": "hit", "mode": "auto", "reason": None},
            counts_source="counts_data",
        )
        model_manifest_paths[slug] = f"models/{slug}/modern/modern_de.manifest.json"

    cfg = {
        "species": "human",
        "organism": "human",
        "results_dir": "results",
        "samples": "config/samples.tsv",
        "models": model_entries,
        "steps": {
            "prepare": False, "de": False, "heatmaps": False, "indetails": False,
            "kegg_viz": False, "enrichment": {}, "expression_profiles": {},
            "summaries": False, "wgcna": False, "modern_de": True,
            "de_comparison": False, "enrichplot_viz": False, "cross_model": False,
            "annotation_coverage": False, "qc": False, "run_manifest": False,
            "reports": False, "publication": False, "dashboard": True,
            "gene_lookup": True, "de_excel": False,
        },
        "dashboard": {},
    }
    profile = resolve_organism_profile(cfg, REPO_ROOT)
    plan = build_analysis_plan(cfg, root, profile=profile)
    _write_json(root / "config" / "config.yaml", cfg)  # valid YAML subset
    return {
        "root": root,
        "results": results,
        "cfg": cfg,
        "plan": plan,
        "models": model_entries,
        "organism": profile,
        "samples": sample_names,
        "models_manifest_paths": model_manifest_paths,
        "genes": genes,
    }


# ---------------------------------------------------------------------------
# Browser-equivalent load measurement
# ---------------------------------------------------------------------------
_NODE_DECODE_JS = r"""
"use strict";
const fs = require("fs");
const path = require("path");
const zlib = require("zlib");
const htmlPath = process.argv[2];
const kind = process.argv[3];
const base = path.dirname(htmlPath);
const html = fs.readFileSync(htmlPath, "utf8");
function gunzipJson(b64) {
  return JSON.parse(zlib.gunzipSync(Buffer.from(String(b64), "base64")).toString("utf8"));
}
function externalB64(rel) {
  if (!rel) { return ""; }
  const txt = fs.readFileSync(path.join(base, rel), "utf8");
  const m = /=\s*("(?:[^"\\]|\\.)*")\s*;/.exec(txt);
  return m ? JSON.parse(m[1]) : "";
}
const t0 = process.hrtime.bigint();
let main = null;
let chunks = 0;
let rows = 0;
if (kind === "dashboard") {
  const m = /<script type="application\/json" id="rtrans-dashboard-data">([\s\S]*?)<\/script>/.exec(html);
  if (!m) { throw new Error("dashboard main JSON not found"); }
  main = JSON.parse(m[1]);
  const re = /<script type="application\/octet-stream" class="dashboard-table-chunk"[^>]*data-table-chunk="(\d+)"[^>]*>([\s\S]*?)<\/script>/g;
  let cm;
  while ((cm = re.exec(html)) !== null) {
    let text = cm[2].trim();
    if (!text) {
      const em = /data-external="([^"]+)"/.exec(cm[0]);
      if (em) { text = externalB64(em[1]); }
    }
    if (text) {
      const chunk = gunzipJson(text);
      chunks += 1;
      rows += Array.isArray(chunk.rows) ? chunk.rows.length : 0;
    }
  }
} else if (kind === "gene_lookup") {
  const m = /<script([^>]*id="gene-lookup-data"[^>]*)>([\s\S]*?)<\/script>/.exec(html);
  if (!m) { throw new Error("gene lookup main payload not found"); }
  let mainText = m[2].trim();
  if (!mainText) {
    const em = /data-external="([^"]+)"/.exec(m[1]);
    if (em) { mainText = externalB64(em[1]); }
  }
  main = gunzipJson(mainText);
  const re = /<script([^>]*class="gene-lookup-chunk"[^>]*)>([\s\S]*?)<\/script>/g;
  let cm;
  while ((cm = re.exec(html)) !== null) {
    let text = cm[2].trim();
    if (!text) {
      const em = /data-external="([^"]+)"/.exec(cm[1]);
      if (em) { text = externalB64(em[1]); }
    }
    if (text) {
      const chunk = gunzipJson(text);
      chunks += 1;
      rows += Object.keys(chunk.m || {}).length;
    }
  }
}
const elapsedMs = Number(process.hrtime.bigint() - t0) / 1e6;
console.log(JSON.stringify({
  status: "ok",
  engine: "node-v8-zlib",
  elapsed_ms: Math.round(elapsedMs * 1000) / 1000,
  decoded_main_genes: ((main && main.genes) || []).length,
  decoded_main_models: ((main && main.models) || []).length,
  decoded_chunks: chunks,
  decoded_rows_or_models: rows,
  rss_mb: Math.round(process.memoryUsage().rss / 1048576 * 1000) / 1000
}));
"""


def simulate_browser_load_python(html_path, *, kind="dashboard"):
    """Decode the embedded/external payload exactly as the browser JS does."""
    html_path = Path(html_path)
    html = html_path.read_text(encoding="utf-8")

    def run():
        if kind == "dashboard":
            text = html
            m = re.search(
                r'<script type="application/json" id="rtrans-dashboard-data">(.*?)</script>',
                text, re.S,
            )
            if not m:
                raise ValueError("dashboard main JSON missing")
            main = json.loads(m.group(1))
            chunks = 0
            rows = 0
            for cm in re.finditer(
                r'<script type="application/octet-stream" class="dashboard-table-chunk" '
                r'id="dashboard-table-chunk-(\d+)" data-table-chunk="\d+" '
                r'data-encoding="gzip\+base64"(?P<extra>[^>]*)>(?P<body>.*?)</script>',
                text, re.S,
            ):
                body = cm.group("body").strip()
                if not body:
                    em = re.search(r'data-external="([^"]+)"', cm.group("extra"))
                    if em:
                        js = (html_path.parent / em.group(1)).read_text(encoding="utf-8")
                        vals = _extract_js_registry_strings(js)
                        body = vals[0] if vals else ""
                if not body:
                    raise ValueError("empty table chunk")
                chunk = _decode_b64_gzip_json(body)
                chunks += 1
                rows += len(chunk.get("rows") or [])
            return {
                "main_models": len(main.get("models") or []),
                "main_tables": len(main.get("tables") or {}),
                "chunks": chunks, "rows": rows,
            }
        if kind == "gene_lookup":
            m = re.search(
                r'<script([^>]*id="gene-lookup-data"[^>]*)>(.*?)</script>', html, re.S
            )
            if not m:
                raise ValueError("gene lookup main payload missing")
            body = m.group(2).strip()
            if not body:
                em = re.search(r'data-external="([^"]+)"', m.group(1))
                if em:
                    js = (html_path.parent / em.group(1)).read_text(encoding="utf-8")
                    vals = _extract_js_registry_strings(js)
                    body = vals[0] if vals else ""
            if not body:
                raise ValueError("empty gene lookup main payload")
            main = _decode_b64_gzip_json(body)
            chunks = 0
            models = 0
            for cm in re.finditer(
                r'<script([^>]*class="gene-lookup-chunk"[^>]*)>(.*?)</script>', html, re.S
            ):
                cbody = cm.group(2).strip()
                if not cbody:
                    em = re.search(r'data-external="([^"]+)"', cm.group(1))
                    if em:
                        js = (html_path.parent / em.group(1)).read_text(encoding="utf-8")
                        vals = _extract_js_registry_strings(js)
                        cbody = vals[-1] if vals else ""
                if not cbody:
                    raise ValueError("empty gene lookup chunk")
                chunk = _decode_b64_gzip_json(cbody)
                chunks += 1
                models += len(chunk.get("m") or {})
            return {
                "main_genes": len(main.get("genes") or []),
                "main_models": len(main.get("models") or []),
                "chunks": chunks, "rows": models,
            }
        raise ValueError(f"unknown payload kind: {kind}")

    value, metrics = _measure(run)
    if metrics.get("error"):
        return {"status": "error", "engine": "python-gzip-json",
                "error": metrics["error"], **metrics}
    return {"status": "ok", "engine": "python-gzip-json", **metrics, **value}


def simulate_browser_load_node(html_path, *, kind="dashboard"):
    node = shutil.which("node")
    if not node:
        return {"status": "unavailable", "engine": "node-v8-zlib",
                "reason": "node executable not found on PATH"}
    with tempfile.TemporaryDirectory() as td:
        script = Path(td) / "decode_bench.js"
        script.write_text(_NODE_DECODE_JS, encoding="utf-8")
        try:
            proc = subprocess.run(
                [node, str(script), str(html_path), kind],
                capture_output=True, text=True, timeout=120,
            )
        except Exception as exc:
            return {"status": "error", "engine": "node-v8-zlib",
                    "error": f"{type(exc).__name__}: {exc}"}
    if proc.returncode != 0:
        return {"status": "error", "engine": "node-v8-zlib",
                "error": (proc.stderr or proc.stdout).strip()[:500]}
    try:
        out = json.loads(proc.stdout.strip().splitlines()[-1])
        out["status"] = "ok"
        out["engine"] = "node-v8-zlib"
        return out
    except Exception as exc:
        return {"status": "error", "engine": "node-v8-zlib",
                "error": f"cannot parse node output: {exc}: {proc.stdout[:200]}"}


def _browser_metrics(html_path, kind):
    py = simulate_browser_load_python(html_path, kind=kind)
    node = simulate_browser_load_node(html_path, kind=kind)
    return {"python": py, "node": node}


# ---------------------------------------------------------------------------
# Case benchmarks
# ---------------------------------------------------------------------------
def benchmark_dashboard(study, out_dir, *, split_files=False):
    out_dir = Path(out_dir)
    genes = study["genes"]
    max_rows = max(10, min(150, genes // 2))
    options = {
        "max_table_rows": max_rows,
        "max_volcano_points": max(10, max_rows // 3),
        "max_heatmap_genes": 20,
        "max_geneset_heatmap_rows": 10,
    }
    dashboard_dir = out_dir / "dashboard"

    def generate():
        return dashboard_mod.write_dashboard(
            dashboard_dir / dashboard_mod.DASHBOARD_MANIFEST_NAME,
            root=study["root"],
            results_dir="results",
            plan=study["plan"],
            options=options,
            created="2026-01-01T00:00:00Z",
            split_files=split_files,
            chunk_min_chars=1024,
        )

    result, metrics = _measure(generate)
    case = {
        "case": "dashboard",
        "split_files": bool(split_files),
        "status": "error" if metrics.get("error") else "ok",
        **metrics,
        "browser_load": {"python": {"status": "not_run"},
                         "node": {"status": "not_run"}},
    }
    if result is not None:
        manifest = result["manifest"]
        rel_files = manifest["files"]
        sizes = _dir_file_sizes(dashboard_dir, rel_files)
        case["files"] = sizes
        case["output_bytes"] = sum(sizes.values())
        case["output_file_count"] = len(sizes)
        case["payload"] = manifest.get("payload")
        case["limits"] = {
            "options": manifest.get("options"),
            "data_caps": manifest.get("data_caps"),
        }
        case["truncation"] = {
            "any_truncated": bool((manifest.get("truncation") or {}).get("any_truncated")),
            "counts": {
                "tables": (manifest.get("truncation") or {}).get("n_truncated_tables"),
                "volcano": (manifest.get("truncation") or {}).get("n_truncated_volcano"),
                "heatmaps": (manifest.get("truncation") or {}).get("n_truncated_heatmaps"),
            },
            "details": manifest.get("truncation"),
        }
        case["browser_load"] = _browser_metrics(result["html_path"], "dashboard")
    return case


def benchmark_gene_lookup(study, out_dir, *, split_files=False, max_static_rows=20):
    out_dir = Path(out_dir)
    out_abs = out_dir / "gene_lookup"
    models = study["models"]

    def generate():
        return gene_lookup_mod.generate_gene_lookup(
            root=study["root"],
            results_dir=Path(study["root"]) / "results",
            out_dir=out_abs,
            config={"models": models},
            organism=study["organism"],
            models=models,
            max_embedded_expression_values=min(
                500_000, max(0, study["genes"] * len(study["samples"]) * len(models))
            ),
            max_static_table_rows=max_static_rows,
            split_files=split_files,
        )

    result, metrics = _measure(generate)
    case = {
        "case": "gene_lookup",
        "split_files": bool(split_files),
        "status": "error" if metrics.get("error") else "ok",
        **metrics,
        "browser_load": {"python": {"status": "not_run"},
                         "node": {"status": "not_run"}},
    }
    if result is not None:
        manifest, _data = result
        sizes = _dir_file_sizes(out_abs, manifest["files"])
        case["files"] = sizes
        case["output_bytes"] = sum(sizes.values())
        case["output_file_count"] = len(sizes)
        case["payload"] = manifest.get("payload")
        case["limits"] = manifest.get("limits")
        case["truncation"] = manifest.get("truncation")
        case["browser_load"] = _browser_metrics(out_abs / "gene_lookup.html", "gene_lookup")
    return case


def benchmark_compare(study, out_dir, *, max_gene_rows=200, html_max_rows=50):
    """Build a synthetic compare export from two small run snapshots.

    The runs are synthetic but use the real run-manifest/comparison/export
    path; if the environment cannot build run manifests, the error is recorded
    explicitly instead of fabricating metrics.
    """
    if run_manifest_mod is None:
        return {
            "case": "compare", "status": "unavailable",
            "reason": "run_manifest module unavailable",
            "browser_load": {"python": {"status": "not_run"},
                             "node": {"status": "not_run"}},
        }
    out_dir = Path(out_dir)
    work = out_dir / "compare_work"
    snapshots = []
    for label in ("a", "b"):
        root = work / f"run_{label}"
        study_copy = generate_study(
            root, models=max(1, min(2, len(study["models"]))),
            genes=max(10, min(80, study["genes"])), samples=max(2, len(study["samples"])),
            seed=17 + (0 if label == "a" else 1),
        )
        # Minimal environment skeleton expected by run_manifest provenance.
        _write_text(
            root / "workflow" / "envs" / "rtrans.yaml",
            "name: bench\nchannels:\n  - conda-forge\n"
            "dependencies:\n  - python=3.12\n  - r-base=4.5\n",
        )
        _write_text(root / "workflow" / "scripts" / "dummy.R", "dummy <- function() 1\n")
        plan = study_copy["plan"]
        cfg = study_copy["cfg"]
        try:
            out = run_manifest_mod.write_run_manifest(
                root, cfg, results_dir=str(root / "results"), plan=plan,
                config_files=[root / "config" / "config.yaml"],
                mode="new", status="completed",
                output_path=root / "results" / "run_manifest.json",
                options={"collect_r_packages": False},
            )
            snapshots.append({"root": root, "archive_dir": Path(out["archive_dir"]),
                              "run_id": out["manifest"]["run_id"]})
        except Exception as exc:
            return {
                "case": "compare", "status": "error",
                "error": f"cannot build run snapshot {label}: {type(exc).__name__}: {exc}",
                "browser_load": {"python": {"status": "not_run"},
                                 "node": {"status": "not_run"}},
            }

    def generate():
        result = compare_runs.run_comparison(
            str(snapshots[0]["archive_dir"]), str(snapshots[1]["archive_dir"]),
        )
        exported = compare_runs.write_comparison_outputs(
            result, out_dir / "compare",
            overwrite=True, html_max_rows=html_max_rows,
            max_gene_rows=max_gene_rows,
        )
        return result, exported

    value, metrics = _measure(generate)
    case = {
        "case": "compare",
        "split_files": False,
        "status": "error" if metrics.get("error") else "ok",
        **metrics,
        "browser_load": {"python": {"status": "not_applicable_offline_html_static"},
                         "node": {"status": "not_applicable_offline_html_static"}},
    }
    if value is not None:
        result, exported = value
        out = out_dir / "compare"
        manifest = exported["manifest"]
        sizes = _dir_file_sizes(out, manifest["files"] + ["compare_manifest.json"])
        case["files"] = sizes
        case["output_bytes"] = sum(sizes.values())
        case["output_file_count"] = len(sizes)
        case["payload"] = {
            "report_status": result["report"].get("status"),
            "gene_rows_total": len(result.get("gene_rows") or []),
            "html_static": True,
        }
        case["limits"] = manifest.get("limits")
        case["truncation"] = manifest.get("truncation")
    return case


def benchmark_de_excel(study, out_dir):
    if de_excel_mod is None:
        return {
            "case": "de_excel", "status": "unavailable",
            "reason": "de_excel module unavailable (xlsxwriter missing?)",
            "browser_load": {"python": {"status": "not_applicable"},
                             "node": {"status": "not_applicable"}},
        }
    out_dir = Path(out_dir)
    options = de_excel_mod.normalize_options({
        "max_genes": 25,
        "max_models": 1,
        "max_formatted_cells": 200,
    })

    def generate():
        entry = study["models"][0]
        analysis = de_excel_mod.analyze_model(
            entry, Path(study["root"]) / "results", options,
            root=study["root"],
            samples_path=Path(study["root"]) / "config" / "samples.tsv",
        )
        return de_excel_mod.write_model_workbook(
            analysis, options, Path(study["root"]) / "config" / "samples.tsv",
            out_dir / "de_excel", root=study["root"],
        )

    value, metrics = _measure(generate)
    case = {
        "case": "de_excel",
        "split_files": False,
        "status": "error" if metrics.get("error") else "ok",
        **metrics,
        "browser_load": {"python": {"status": "not_applicable_workbook"},
                         "node": {"status": "not_applicable_workbook"}},
    }
    if value is not None:
        manifest = value["manifest"]
        out = out_dir / "de_excel"
        sizes = _dir_file_sizes(out, manifest["files"] + ["de_excel.manifest.json"])
        case["files"] = sizes
        case["output_bytes"] = sum(sizes.values())
        case["output_file_count"] = len(sizes)
        case["payload"] = {"workbook": manifest.get("workbook"),
                           "scope": manifest.get("scope")}
        case["limits"] = manifest.get("limits")
        case["truncation"] = manifest.get("truncation")
    return case


# ---------------------------------------------------------------------------
# Outputs / CLI
# ---------------------------------------------------------------------------
def write_outputs(out_dir, *, profile, settings, cases, issues=None):
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    issues = list(issues or [])
    for case in cases:
        if case.get("status") == "error" and case.get("error"):
            issues.append(f"{case.get('case')}: {case.get('error')}")
    payload = {
        "schema_version": BENCH_SCHEMA_VERSION,
        "kind": BENCH_KIND,
        "generated_at": _now_iso(),
        "profile": profile,
        "settings": settings,
        "environment": {
            "python": sys.version.split()[0],
            "platform": sys.platform,
            "node": shutil.which("node"),
            "resource_module": _resource is not None,
            "xlsxwriter_available": de_excel_mod is not None,
        },
        "cases": cases,
        "issues": issues,
    }
    json_path = out_dir / BENCH_JSON
    _write_json(json_path, payload)

    columns = [
        "case", "status", "split_files", "elapsed_s", "peak_tracemalloc_mb",
        "peak_rss_mb", "output_bytes", "output_file_count",
        "browser_python_elapsed_ms", "browser_python_peak_mb",
        "browser_python_status", "browser_node_status", "browser_node_elapsed_ms",
        "truncated", "limits_summary", "error",
    ]
    tsv_path = out_dir / BENCH_TSV
    with open(tsv_path, "w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(columns)
        for case in cases:
            py = (case.get("browser_load") or {}).get("python") or {}
            node = (case.get("browser_load") or {}).get("node") or {}
            trunc = case.get("truncation") or {}
            any_trunc = trunc.get("any_truncated") if isinstance(trunc, dict) else None
            limits = case.get("limits") if isinstance(case.get("limits"), dict) else {}
            writer.writerow([
                case.get("case"), case.get("status"), case.get("split_files"),
                case.get("elapsed_s"), case.get("peak_tracemalloc_mb"),
                case.get("peak_rss_mb"), case.get("output_bytes"),
                case.get("output_file_count"),
                py.get("elapsed_s") * 1000 if isinstance(py.get("elapsed_s"), (int, float)) else None,
                py.get("peak_tracemalloc_mb"), py.get("status"),
                node.get("status"), node.get("elapsed_ms"),
                any_trunc,
                json.dumps(limits, ensure_ascii=False, sort_keys=True) if limits else None,
                case.get("error"),
            ])
    status = "ok" if not any(c.get("status") == "error" for c in cases) else "partial"
    if not cases:
        status = "empty"
    manifest = {
        "schema_version": BENCH_SCHEMA_VERSION,
        "kind": "rtrans_offline_reports_benchmark_manifest",
        "generated_at": payload["generated_at"],
        "status": status,
        "profile": profile,
        "settings": settings,
        "files": [BENCH_TSV, BENCH_JSON],
        "file_sizes": {
            BENCH_TSV: tsv_path.stat().st_size,
            BENCH_JSON: json_path.stat().st_size,
        },
        "cases": [c.get("case") for c in cases],
        "issues": issues,
    }
    manifest_path = out_dir / BENCH_MANIFEST
    _write_json(manifest_path, manifest)
    return manifest, payload


def run_benchmark(out_dir, *, profile="smoke", models=None, genes=None, samples=None,
                  split_files=False, include_compare=True, include_de_excel=True,
                  seed=17):
    defaults = PROFILES.get(profile, PROFILES["smoke"])
    models = int(models if models is not None else defaults["models"])
    genes = int(genes if genes is not None else defaults["genes"])
    samples = int(samples if samples is not None else defaults["samples"])
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    work_dir = out_dir / "study"
    if work_dir.exists():
        shutil.rmtree(work_dir)
    study = generate_study(work_dir, models=models, genes=genes, samples=samples, seed=seed)
    cases = []
    issues = []
    for split in ([False, True] if split_files else [False]):
        cases.append(benchmark_dashboard(study, out_dir / "dashboard", split_files=split))
        cases.append(benchmark_gene_lookup(study, out_dir / "gene_lookup", split_files=split))
    if include_compare:
        cases.append(benchmark_compare(
            study, out_dir / "compare",
            max_gene_rows=min(200, max(1, genes // 2)),
            html_max_rows=min(50, max(1, genes // 4)),
        ))
    if include_de_excel:
        cases.append(benchmark_de_excel(study, out_dir / "de_excel"))
    settings = {
        "models": models, "genes": genes, "samples": samples,
        "split_files": bool(split_files),
        "include_compare": bool(include_compare),
        "include_de_excel": bool(include_de_excel),
        "seed": seed,
        "recommended_limits": {
            "dashboard_max_table_rows": 3000,
            "dashboard_max_volcano_points": 1500,
            "dashboard_max_heatmap_genes": 40,
            "gene_lookup_max_embedded_expression_values": 500_000,
            "gene_lookup_max_static_table_rows": 500,
            "gene_lookup_embedded_chunk_genes": gene_lookup_mod._EMBEDDED_CHUNK_GENES,
            "compare_html_max_rows": compare_runs.DEFAULT_HTML_MAX_ROWS,
            "de_excel_max_formatted_cells": 35000,
        },
    }
    manifest, payload = write_outputs(
        out_dir, profile=profile, settings=settings, cases=cases, issues=issues
    )
    return manifest, payload


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="command", required=True)
    run_ap = sub.add_parser("run", help="generate synthetic study and run benchmarks")
    run_ap.add_argument("--profile", choices=sorted(PROFILES), default="smoke")
    run_ap.add_argument("--out-dir", required=True)
    run_ap.add_argument("--models", type=int, default=None)
    run_ap.add_argument("--genes", type=int, default=None)
    run_ap.add_argument("--samples", type=int, default=None)
    run_ap.add_argument("--split-files", action="store_true",
                        help="also benchmark split-file/staged payload mode")
    run_ap.add_argument("--no-compare", action="store_true")
    run_ap.add_argument("--no-de-excel", action="store_true")
    run_ap.add_argument("--seed", type=int, default=17)
    args = ap.parse_args(argv)
    manifest, _payload = run_benchmark(
        args.out_dir, profile=args.profile, models=args.models, genes=args.genes,
        samples=args.samples, split_files=args.split_files,
        include_compare=not args.no_compare, include_de_excel=not args.no_de_excel,
        seed=args.seed,
    )
    print(
        f"Wrote {args.out_dir}/{BENCH_JSON}, {BENCH_TSV}, {BENCH_MANIFEST} "
        f"(status={manifest['status']}, cases={len(manifest['cases'])}, "
        f"issues={len(manifest['issues'])})"
    )
    return 0 if manifest["status"] != "failed" else 1


if __name__ == "__main__":
    sys.exit(main())
