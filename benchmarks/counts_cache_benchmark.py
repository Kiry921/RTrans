#!/usr/bin/env python3
"""Benchmark the shared validated raw-counts cache (issue #10).

Compares overlapping models/consumers (many models sharing the same sample
mapping and count files: first consumer misses, subsequent ones hit) with
disjoint models/consumers (each model has its own samples/count files: every
consumer misses and may pay cache write/hash overhead, so direct reads can be
preferable).  Each consumer runs in a fresh R process (like a Snakemake job)
via ``benchmarks/counts_cache_benchmark.R`` and records wall/CPU time,
/proc/self/io byte counters (NA where unavailable), peak RSS (VmHWM on Linux;
NA elsewhere) and a deterministic signature of matrix values/order.

Usage on a machine with R (server/CI)::

    python benchmarks/counts_cache_benchmark.py run \
        --out-dir /tmp/rtrans_counts_bench \
        --consumers 9 --samples 8 --genes 300 --disjoint-samples 2

``generate`` writes the deterministic fixture without running R and is used by
the Python unit tests.  Measurements are never fabricated: missing metrics are
written as ``NA`` and recorded as issues/missing counters in the manifest.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import platform
import random
import shutil
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

BENCHMARKS_DIR = Path(__file__).resolve().parent
REPO_ROOT = BENCHMARKS_DIR.parent
R_HELPER = BENCHMARKS_DIR / "counts_cache_benchmark.R"
SCHEMA_VERSION = 1
KIND = "rtrans_counts_cache_benchmark"
MODES = {"cache": "auto", "direct": "off", "forced": "on"}

RAW_COLUMNS = [
    "scenario", "mode", "cache_mode", "consumer", "status", "cache_published",
    "cache_key", "cache_auto_policy_decision",
    "cache_auto_policy_threshold_bytes", "elapsed_s", "cpu_user_s",
    "cpu_sys_s", "peak_rss_mb", "rchar_bytes", "wchar_bytes", "read_bytes",
    "write_bytes", "input_files", "input_bytes", "cache_bytes", "n_genes",
    "n_samples", "matrix_signature", "hash_algorithm", "matrix_equal", "error",
]
SUMMARY_COLUMNS = [
    "scenario", "mode", "cache_mode", "n_consumers", "n_ok", "n_failed",
    "cache_hits", "cache_misses", "cache_fallbacks", "cache_disabled",
    "cache_bypassed", "published_entries", "elapsed_total_s",
    "cpu_user_total_s", "cpu_sys_total_s", "peak_rss_mb", "rchar_total_bytes",
    "wchar_total_bytes", "read_total_bytes", "write_total_bytes",
    "input_total_bytes", "cache_total_bytes", "n_missing_elapsed",
    "n_missing_memory", "n_missing_io", "all_matrices_equal", "note",
]
COMPARISON_COLUMNS = [
    "scenario", "cache_elapsed_total_s", "direct_elapsed_total_s",
    "elapsed_ratio_cache_vs_direct", "cache_rchar_total_bytes",
    "direct_rchar_total_bytes", "io_read_ratio_cache_vs_direct",
    "cache_peak_rss_mb", "direct_peak_rss_mb", "preferred_by_elapsed",
    "preferred_by_io", "n_cache_hits", "n_direct_reads",
]
TSV_FILES = (
    "counts_cache_benchmark.tsv",
    "counts_cache_summary.tsv",
    "counts_cache_comparison.tsv",
)
MD_FILE = "counts_cache_summary.md"
MANIFEST_FILE = "counts_cache_benchmark.manifest.json"


def _fmt(value):
    if value is None:
        return "NA"
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, float):
        if not math.isfinite(value):
            return "NA"
        return format(value, ".10g")
    return str(value)


def _num(value):
    if value is None or isinstance(value, bool):
        return None
    if isinstance(value, (int, float)):
        v = float(value)
        return v if math.isfinite(v) else None
    s = str(value).strip()
    if not s or s.upper() in ("NA", "N/A", "NAN", "NONE", "NULL", "-"):
        return None
    try:
        v = float(s)
    except ValueError:
        return None
    return v if math.isfinite(v) else None


def _bool(value):
    if isinstance(value, bool):
        return value
    if value is None:
        return None
    s = str(value).strip().lower()
    if s in ("true", "1", "yes", "y"):
        return True
    if s in ("false", "0", "no", "n"):
        return False
    return None


def _write_count_file(path: Path, genes, values):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        for gene, value in zip(genes, values):
            fh.write(f"{gene}\t{int(value)}\n")


def _synthetic_values(sample_name: str, genes, seed: int):
    digest = hashlib.sha256(f"{seed}:{sample_name}".encode("utf-8")).hexdigest()
    rng = random.Random(int(digest[:16], 16))
    return [rng.randint(5, 5000) for _ in genes]


def generate_fixture(out_dir, consumers=3, samples=4, genes=500,
                     disjoint_samples=2, seed=20261218, force=False):
    """Write deterministic overlapping/disjoint count fixtures under out_dir."""
    out = Path(out_dir)
    fixture_dir = out / "fixture"
    if fixture_dir.exists() and not force:
        raise SystemExit(
            f"error: fixture directory exists: {fixture_dir} (use force=True/--force)"
        )
    if fixture_dir.exists():
        shutil.rmtree(fixture_dir)
    fixture_dir.mkdir(parents=True, exist_ok=True)

    consumers = int(consumers)
    samples = int(samples)
    genes = int(genes)
    disjoint_samples = int(disjoint_samples)
    if consumers < 1:
        raise SystemExit("error: consumers must be >= 1")
    if samples < 2:
        raise SystemExit("error: samples must be >= 2")
    if genes < 10:
        raise SystemExit("error: genes must be >= 10")
    if disjoint_samples < 2:
        raise SystemExit("error: disjoint-samples must be >= 2")

    gene_names = [f"BENCH{g:05d}" for g in range(1, genes + 1)]
    fixture = {
        "schema_version": 1,
        "kind": "rtrans_counts_cache_fixture",
        "seed": int(seed),
        "n_genes": genes,
        "consumers": consumers,
        "scenarios": {},
    }

    # Overlapping: all consumers share the exact same samples/count files.
    overlap_dir = fixture_dir / "overlapping"
    overlap_counts = overlap_dir / "counts"
    overlap_counts.mkdir(parents=True, exist_ok=True)
    overlap_samples = [f"ov_{i + 1}" for i in range(samples)]
    for s in overlap_samples:
        _write_count_file(overlap_counts / f"{s}.txt", gene_names,
                          _synthetic_values(s, gene_names, seed))
    overlap_sfile = overlap_dir / "samples.txt"
    overlap_sfile.write_text("\n".join(overlap_samples) + "\n", encoding="utf-8")
    overlap_consumers = []
    for i in range(consumers):
        overlap_consumers.append({
            "consumer": f"overlap_{i + 1:02d}",
            "counts_dir": "counts",
            "counts_suffix": ".txt",
            "counts_table": None,
            "merge_separator": ",",
            "fractional_policy": "reject",
            "samples_file": "samples.txt",
            "samples": list(overlap_samples),
        })
    (overlap_dir / "consumers.json").write_text(
        json.dumps(overlap_consumers, indent=2) + "\n", encoding="utf-8"
    )
    fixture["scenarios"]["overlapping"] = {
        "n_consumers": consumers,
        "n_samples_per_consumer": samples,
        "shared_samples": list(overlap_samples),
        "consumers": overlap_consumers,
    }

    # Disjoint: each consumer has its own disjoint samples and count files.
    disjoint_dir = fixture_dir / "disjoint"
    disjoint_dir.mkdir(parents=True, exist_ok=True)
    disjoint_consumers = []
    for i in range(consumers):
        cname = f"disjoint_{i + 1:02d}"
        c_samples = [f"d{i + 1:02d}_{j + 1}" for j in range(disjoint_samples)]
        c_counts = disjoint_dir / "counts" / cname
        c_counts.mkdir(parents=True, exist_ok=True)
        for s in c_samples:
            _write_count_file(c_counts / f"{s}.txt", gene_names,
                              _synthetic_values(s, gene_names, seed))
        sfile = disjoint_dir / f"{cname}.samples.txt"
        sfile.write_text("\n".join(c_samples) + "\n", encoding="utf-8")
        disjoint_consumers.append({
            "consumer": cname,
            "counts_dir": f"counts/{cname}",
            "counts_suffix": ".txt",
            "counts_table": None,
            "merge_separator": ",",
            "fractional_policy": "reject",
            "samples_file": sfile.name,
            "samples": list(c_samples),
        })
    (disjoint_dir / "consumers.json").write_text(
        json.dumps(disjoint_consumers, indent=2) + "\n", encoding="utf-8"
    )
    fixture["scenarios"]["disjoint"] = {
        "n_consumers": consumers,
        "n_samples_per_consumer": disjoint_samples,
        "consumers": disjoint_consumers,
    }

    (fixture_dir / "fixture.json").write_text(
        json.dumps(fixture, indent=2) + "\n", encoding="utf-8"
    )
    return {"fixture_dir": fixture_dir, "fixture": fixture}


def _load_scenario_consumers(fixture_dir: Path, scenario: str):
    p = fixture_dir / scenario / "consumers.json"
    if not p.is_file():
        raise SystemExit(f"error: fixture consumers file not found: {p}")
    data = json.loads(p.read_text(encoding="utf-8"))
    if not isinstance(data, list):
        raise SystemExit(f"error: fixture consumers must be a list: {p}")
    return data


def run_benchmark(out_dir, consumers=3, samples=4, genes=500,
                  disjoint_samples=2, modes=("cache", "direct"),
                  rscript="Rscript", repo_root=None, seed=20261218,
                  force=True):
    """Generate fixtures, run R helper per consumer/mode and summarize."""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    repo = Path(repo_root).resolve() if repo_root else REPO_ROOT
    for rel in ("workflow/scripts/common.R", "workflow/scripts/count_io.R",
                "workflow/scripts/count_cache.R"):
        if not (repo / rel).is_file():
            raise SystemExit(f"error: repository script not found: {repo / rel}")
    if not R_HELPER.is_file():
        raise SystemExit(f"error: R benchmark helper not found: {R_HELPER}")

    gen = generate_fixture(
        out, consumers=consumers, samples=samples, genes=genes,
        disjoint_samples=disjoint_samples, seed=seed, force=force,
    )
    fixture_dir = Path(gen["fixture_dir"])
    raw_dir = out / "raw"
    if raw_dir.exists():
        shutil.rmtree(raw_dir)
    raw_dir.mkdir(parents=True, exist_ok=True)
    cache_root = out / "cache"
    if cache_root.exists():
        shutil.rmtree(cache_root)
    cache_root.mkdir(parents=True, exist_ok=True)

    modes = [str(m) for m in modes]
    for mode in modes:
        if mode not in MODES:
            raise SystemExit(f"error: unknown benchmark mode {mode!r}; expected {sorted(MODES)}")

    records = []
    issues = []
    commands = []
    for scenario in ("overlapping", "disjoint"):
        entries = _load_scenario_consumers(fixture_dir, scenario)
        cache_dirs = {}
        for mode in modes:
            cache_dir = cache_root / scenario / mode
            if cache_dir.exists():
                shutil.rmtree(cache_dir)
            cache_dirs[mode] = cache_dir
        # Interleave modes per consumer (same consumer index in every mode) so
        # shared-host load drift affects cache/direct/forced modes equally; the
        # per-mode consumer order (and therefore miss -> hit sequence) is kept.
        for entry in entries:
            consumer = str(entry["consumer"])
            for mode in modes:
                cache_mode = MODES[mode]
                cache_dir = cache_dirs[mode]
                raw_path = raw_dir / f"{scenario}_{mode}_{consumer}.json"
                samples_file = fixture_dir / scenario / str(entry["samples_file"])
                counts_dir = fixture_dir / scenario / str(entry["counts_dir"])
                cmd = [
                    str(rscript), str(R_HELPER),
                    "--root", str(repo),
                    "--counts-dir", str(counts_dir),
                    "--counts-suffix", str(entry.get("counts_suffix", ".txt")),
                    "--samples-file", str(samples_file),
                    "--merge-separator", str(entry.get("merge_separator", ",")),
                    "--fractional-policy", str(entry.get("fractional_policy", "reject")),
                    "--cache-dir", str(cache_dir),
                    "--cache-mode", cache_mode,
                    "--out", str(raw_path),
                    "--consumer", consumer,
                    "--context", f"counts_cache_{scenario}",
                ]
                if entry.get("counts_table"):
                    cmd.extend(["--counts-table", str(entry["counts_table"])])
                commands.append(cmd)
                try:
                    proc = subprocess.run(cmd, capture_output=True, text=True)
                except FileNotFoundError as exc:
                    raise SystemExit(
                        f"error: Rscript executable not found ({rscript}): {exc}. "
                        "Run this benchmark on the RTrans server/CI where R and the "
                        "workflow environment are installed; 'generate' works without R."
                    )
                raw = {}
                if raw_path.is_file():
                    try:
                        raw = json.loads(raw_path.read_text(encoding="utf-8"))
                    except Exception as exc:
                        issues.append(f"cannot parse raw result {raw_path.name}: {exc}")
                if not isinstance(raw, dict):
                    raw = {}
                rec = {
                    "scenario": scenario,
                    "mode": mode,
                    "cache_mode": cache_mode,
                    "consumer": consumer,
                    "status": raw.get("status") or "error",
                    "cache_published": raw.get("cache_published"),
                    "cache_key": raw.get("cache_key"),
                    "cache_auto_policy_decision": raw.get(
                        "cache_auto_policy_decision"
                    ),
                    "cache_auto_policy_threshold_bytes": raw.get(
                        "cache_auto_policy_threshold_bytes"
                    ),
                    "elapsed_s": raw.get("elapsed_s"),
                    "cpu_user_s": raw.get("cpu_user_s"),
                    "cpu_sys_s": raw.get("cpu_sys_s"),
                    "peak_rss_mb": raw.get("peak_rss_mb"),
                    "rchar_bytes": raw.get("rchar_bytes"),
                    "wchar_bytes": raw.get("wchar_bytes"),
                    "read_bytes": raw.get("read_bytes"),
                    "write_bytes": raw.get("write_bytes"),
                    "input_files": raw.get("input_files"),
                    "input_bytes": raw.get("input_bytes"),
                    "cache_bytes": raw.get("cache_bytes"),
                    "n_genes": raw.get("n_genes"),
                    "n_samples": raw.get("n_samples"),
                    "matrix_signature": raw.get("matrix_signature"),
                    "hash_algorithm": raw.get("hash_algorithm"),
                    "matrix_equal": None,
                    "error": raw.get("error") or (proc.stderr.strip()[-500:] if proc.returncode != 0 else ""),
                    "_raw": raw,
                }
                if proc.returncode != 0 and rec["status"] != "error":
                    rec["status"] = "error"
                    issues.append(
                        f"{scenario}/{mode}/{consumer}: Rscript exited {proc.returncode}: "
                        f"{proc.stderr.strip()[-300:]}"
                    )
                elif rec["status"] == "error":
                    issues.append(
                        f"{scenario}/{mode}/{consumer}: {rec.get('error') or 'R helper error'}"
                    )
                records.append(rec)

    # Compare matrix signatures across modes for the same scenario/consumer.
    signatures = {}
    for rec in records:
        signatures.setdefault((rec["scenario"], rec["consumer"]), {})[rec["mode"]] = rec.get("matrix_signature")
    for rec in records:
        sig_map = signatures.get((rec["scenario"], rec["consumer"]), {})
        vals = {str(k): v for k, v in sig_map.items() if v}
        if len(vals) >= 2:
            rec["matrix_equal"] = len(set(vals.values())) == 1
            if not rec["matrix_equal"]:
                issues.append(
                    f"{rec['scenario']}/{rec['consumer']}: matrix signatures differ across modes "
                    f"({vals})"
                )
        elif rec.get("matrix_signature"):
            rec["matrix_equal"] = None

    result = summarize_records(records, issues=issues)
    meta = {
        "generated_at": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "host": platform.node(),
        "platform": platform.platform(),
        "python_version": platform.python_version(),
        "r_version": next((r.get("_raw", {}).get("r_version") for r in records
                           if isinstance(r.get("_raw"), dict) and r["_raw"].get("r_version")), None),
        "rscript": str(rscript),
        "repo_root": str(repo),
        "parameters": {
            "consumers": consumers, "samples": samples, "genes": genes,
            "disjoint_samples": disjoint_samples, "seed": seed,
            "modes": modes, "mode_mapping": {m: MODES[m] for m in modes},
        },
        "commands": commands,
    }
    write_outputs(result, out, meta=meta)
    return result


def summarize_records(records, issues=None):
    """Aggregate benchmark records into per-job rows, summary and comparison."""
    issues = list(issues or [])
    raw_rows = []
    for rec in records:
        row = {col: rec.get(col) for col in RAW_COLUMNS}
        row["elapsed_s"] = _num(rec.get("elapsed_s"))
        row["cpu_user_s"] = _num(rec.get("cpu_user_s"))
        row["cpu_sys_s"] = _num(rec.get("cpu_sys_s"))
        row["peak_rss_mb"] = _num(rec.get("peak_rss_mb"))
        for key in ("rchar_bytes", "wchar_bytes", "read_bytes", "write_bytes",
                    "input_files", "input_bytes", "cache_bytes", "n_genes", "n_samples",
                    "cache_auto_policy_threshold_bytes"):
            row[key] = _num(rec.get(key))
        row["cache_published"] = _bool(rec.get("cache_published"))
        row["matrix_equal"] = _bool(rec.get("matrix_equal"))
        row["status"] = rec.get("status") or "missing"
        raw_rows.append(row)
    raw_rows.sort(key=lambda r: (str(r["scenario"]), str(r["mode"]), str(r["consumer"])))

    groups = {}
    for row in raw_rows:
        groups.setdefault((row["scenario"], row["mode"]), []).append(row)

    summary_rows = []
    for (scenario, mode), rows in sorted(groups.items()):
        def vals(key):
            return [r[key] for r in rows if r.get(key) is not None]

        def total(key):
            v = vals(key)
            return sum(v) if v else None

        elapsed = vals("elapsed_s")
        rss = vals("peak_rss_mb")
        missing_elapsed = sum(1 for r in rows if r.get("elapsed_s") is None)
        missing_memory = sum(1 for r in rows if r.get("peak_rss_mb") is None)
        io_keys = ("rchar_bytes", "wchar_bytes", "read_bytes", "write_bytes")
        missing_io = sum(1 for r in rows if all(r.get(k) is None for k in io_keys))
        statuses = [str(r["status"]) for r in rows]
        ok_statuses = {"hit", "miss", "fallback", "disabled", "bypassed"}
        matrix_flags = [r["matrix_equal"] for r in rows if r.get("matrix_equal") is not None]
        all_equal = (
            all(matrix_flags) if matrix_flags and len(matrix_flags) == len(rows) else
            (False if any(flag is False for flag in matrix_flags) else None)
        )
        summary_rows.append({
            "scenario": scenario,
            "mode": mode,
            "cache_mode": rows[0].get("cache_mode"),
            "n_consumers": len(rows),
            "n_ok": sum(1 for s in statuses if s in ok_statuses),
            "n_failed": sum(1 for s in statuses if s not in ok_statuses),
            "cache_hits": statuses.count("hit"),
            "cache_misses": statuses.count("miss"),
            "cache_fallbacks": statuses.count("fallback"),
            "cache_disabled": statuses.count("disabled"),
            "cache_bypassed": statuses.count("bypassed"),
            "published_entries": sum(1 for r in rows if r.get("cache_published") is True),
            "elapsed_total_s": sum(elapsed) if elapsed else None,
            "cpu_user_total_s": total("cpu_user_s"),
            "cpu_sys_total_s": total("cpu_sys_s"),
            "peak_rss_mb": max(rss) if rss else None,
            "rchar_total_bytes": total("rchar_bytes"),
            "wchar_total_bytes": total("wchar_bytes"),
            "read_total_bytes": total("read_bytes"),
            "write_total_bytes": total("write_bytes"),
            "input_total_bytes": total("input_bytes"),
            "cache_total_bytes": total("cache_bytes"),
            "n_missing_elapsed": missing_elapsed,
            "n_missing_memory": missing_memory,
            "n_missing_io": missing_io,
            "all_matrices_equal": all_equal,
            "note": "",
        })

    comp_rows = []
    scenarios = sorted({row["scenario"] for row in summary_rows})
    for scenario in scenarios:
        by_mode = {r["mode"]: r for r in summary_rows if r["scenario"] == scenario}
        cache = by_mode.get("cache") or {}
        direct = by_mode.get("direct") or {}

        def ratio(a, b):
            if a is None or b is None or b <= 0:
                return None
            return a / b

        c_el = cache.get("elapsed_total_s")
        d_el = direct.get("elapsed_total_s")
        c_io = cache.get("rchar_total_bytes")
        d_io = direct.get("rchar_total_bytes")
        pref_el = None
        if c_el is not None and d_el is not None:
            pref_el = "cache" if c_el < d_el else ("direct" if d_el < c_el else "tie")
        pref_io = None
        if c_io is not None and d_io is not None:
            pref_io = "cache" if c_io < d_io else ("direct" if d_io < c_io else "tie")
        comp_rows.append({
            "scenario": scenario,
            "cache_elapsed_total_s": c_el,
            "direct_elapsed_total_s": d_el,
            "elapsed_ratio_cache_vs_direct": ratio(c_el, d_el),
            "cache_rchar_total_bytes": c_io,
            "direct_rchar_total_bytes": d_io,
            "io_read_ratio_cache_vs_direct": ratio(c_io, d_io),
            "cache_peak_rss_mb": cache.get("peak_rss_mb"),
            "direct_peak_rss_mb": direct.get("peak_rss_mb"),
            "preferred_by_elapsed": pref_el,
            "preferred_by_io": pref_io,
            "n_cache_hits": cache.get("cache_hits"),
            "n_direct_reads": direct.get("cache_disabled"),
        })

    return {
        "records": raw_rows,
        "summary": summary_rows,
        "comparison": comp_rows,
        "issues": issues,
    }


def _write_tsv(path: Path, columns, rows):
    with open(path, "w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(columns)
        for row in rows:
            writer.writerow([_fmt(row.get(col)) for col in columns])


def _md_table(columns, rows):
    lines = [
        "| " + " | ".join(columns) + " |",
        "|" + "|".join("---" for _ in columns) + "|",
    ]
    for row in rows:
        lines.append("| " + " | ".join(_fmt(row.get(c)) for c in columns) + " |")
    return "\n".join(lines)


def write_outputs(result, out_dir, meta=None):
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    _write_tsv(out / "counts_cache_benchmark.tsv", RAW_COLUMNS, result["records"])
    _write_tsv(out / "counts_cache_summary.tsv", SUMMARY_COLUMNS, result["summary"])
    _write_tsv(out / "counts_cache_comparison.tsv", COMPARISON_COLUMNS, result["comparison"])

    md_lines = [
        "# RTrans counts cache benchmark (issue #10)",
        "",
        "Synthetic fixture; cache = `counts.cache=auto` (adaptive policy, "
        "issue #59), direct = `counts.cache=off` (direct validated read), "
        "forced = `counts.cache=on` (explicit cache use regardless of size). "
        "Missing metrics are shown as `NA` (for example `/proc/self/io` and "
        "VmHWM are Linux-only).",
        "",
        "## Summary",
        "",
        _md_table(SUMMARY_COLUMNS, result["summary"]),
        "",
        "## Cache vs direct comparison",
        "",
        _md_table(COMPARISON_COLUMNS, result["comparison"]),
        "",
        "## Issues",
        "",
    ]
    if result["issues"]:
        md_lines.extend(f"- {issue}" for issue in result["issues"])
    else:
        md_lines.append("- none")
    md_lines.append("")
    (out / MD_FILE).write_text("\n".join(md_lines), encoding="utf-8", newline="\n")

    records = result["records"]
    statuses = [str(r.get("status") or "") for r in records]
    ok_statuses = {"hit", "miss", "fallback", "disabled", "bypassed"}
    has_error = any(s in ("error", "missing") for s in statuses) or bool(result["issues"])
    if not records:
        status = "empty"
    elif has_error and any(s in ok_statuses for s in statuses):
        status = "partial"
    elif has_error:
        status = "failed"
    else:
        status = "ok"
    files = list(TSV_FILES) + [MD_FILE]
    manifest = {
        "schema_version": SCHEMA_VERSION,
        "kind": KIND,
        "status": status,
        "issues": result["issues"],
        "files": files,
        "file_sizes": {
            name: (out / name).stat().st_size for name in files if (out / name).is_file()
        },
        "comparison": result["comparison"],
        "summary": result["summary"],
        "meta": meta or {},
        "note": (
            "Synthetic relative-scaling microbenchmark; values are measurements from the "
            "current run only. Do not fabricate baseline numbers; record server runs separately."
        ),
    }
    (out / MANIFEST_FILE).write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8", newline="\n",
    )
    return manifest


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)

    gen = sub.add_parser("generate", help="Generate fixtures only (no R required)")
    gen.add_argument("--out-dir", required=True)
    gen.add_argument("--consumers", type=int, default=3)
    gen.add_argument("--samples", type=int, default=4)
    gen.add_argument("--genes", type=int, default=500)
    gen.add_argument("--disjoint-samples", type=int, default=2)
    gen.add_argument("--seed", type=int, default=20261218)
    gen.add_argument("--force", action="store_true")

    run = sub.add_parser("run", help="Generate fixtures, run R helper and summarize")
    run.add_argument("--out-dir", required=True)
    run.add_argument("--consumers", type=int, default=3)
    run.add_argument("--samples", type=int, default=4)
    run.add_argument("--genes", type=int, default=500)
    run.add_argument("--disjoint-samples", type=int, default=2)
    run.add_argument("--seed", type=int, default=20261218)
    run.add_argument("--modes", default="cache,direct",
                     help="Comma-separated modes: cache,direct,forced")
    run.add_argument("--rscript", default="Rscript")
    run.add_argument("--repo-root", default=None)

    args = parser.parse_args(argv)
    if args.command == "generate":
        gen_out = generate_fixture(
            args.out_dir, consumers=args.consumers, samples=args.samples,
            genes=args.genes, disjoint_samples=args.disjoint_samples,
            seed=args.seed, force=args.force,
        )
        print(f"Generated counts cache fixtures: {gen_out['fixture_dir']}")
        return 0
    modes = tuple(m.strip() for m in str(args.modes).split(",") if m.strip())
    result = run_benchmark(
        args.out_dir, consumers=args.consumers, samples=args.samples,
        genes=args.genes, disjoint_samples=args.disjoint_samples,
        modes=modes, rscript=args.rscript, repo_root=args.repo_root,
        seed=args.seed, force=True,
    )
    print(f"Wrote counts cache benchmark outputs to {Path(args.out_dir)}")
    for row in result["summary"]:
        print(
            f"  {row['scenario']}/{row['mode']}: consumers={row['n_consumers']} "
            f"hits={row['cache_hits']} misses={row['cache_misses']} "
            f"fallbacks={row['cache_fallbacks']} elapsed={_fmt(row['elapsed_total_s'])}"
        )
    if result["issues"]:
        print("Issues:", file=sys.stderr)
        for issue in result["issues"]:
            print(f"  - {issue}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
