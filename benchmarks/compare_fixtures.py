#!/usr/bin/env python3
"""Compare benchmark fixture summary outputs across workload profiles (#11).

Reads ``logs/benchmarks/summary/benchmark_by_rule.tsv`` (and the summary
manifest for status) from fixture project directories and writes:

  * ``profiles_summary.tsv`` - one row per fixture profile;
  * ``comparison.tsv``        - per profile + rule metrics;
  * ``comparison.md``         - readable Markdown tables with explicit NAs.

Missing summaries are reported explicitly (status ``missing_summary``) rather
than treated as zero.  Measured values are not invented: run
``benchmarks/run_fixture.py`` on the server first.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path

SUMMARY_DIR_REL = Path("logs") / "benchmarks" / "summary"
BY_RULE_TSV = "benchmark_by_rule.tsv"
MANIFEST_JSON = "benchmark_summary.manifest.json"


def _parse_num(value):
    if value is None:
        return None
    s = str(value).strip()
    if s == "" or s.upper() in ("NA", "N/A", "NAN", "NONE", "NULL", "-"):
        return None
    try:
        v = float(s)
    except ValueError:
        return None
    return v if math.isfinite(v) else None


def _fmt(value):
    if value is None:
        return "NA"
    if isinstance(value, float):
        if not math.isfinite(value):
            return "NA"
        return format(value, ".10g")
    return str(value)


def resolve_summary_dir(path):
    p = Path(path)
    if p.is_file():
        if p.name == BY_RULE_TSV:
            return p.parent
        if p.name == MANIFEST_JSON:
            return p.parent
        return None
    candidates = [p, p / SUMMARY_DIR_REL, p / "summary"]
    for cand in candidates:
        if (cand / BY_RULE_TSV).is_file() or (cand / MANIFEST_JSON).is_file():
            return cand
    return None


def load_project(name, path):
    summary_dir = resolve_summary_dir(path)
    record = {
        "profile": name,
        "project_path": str(path),
        "summary_dir": str(summary_dir) if summary_dir else None,
        "status": "missing_summary",
        "unattributable_job_count": None,
        "excluded_job_count": None,
        "rules": [],
        "note": "",
    }
    if summary_dir is None:
        record["note"] = f"benchmark summary not found under {path}"
        return record
    manifest_path = summary_dir / MANIFEST_JSON
    if manifest_path.is_file():
        try:
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
            record["status"] = str(manifest.get("status", "unknown"))
            if "unattributable_job_count" in manifest:
                record["unattributable_job_count"] = _parse_num(
                    manifest.get("unattributable_job_count")
                )
            if "excluded_job_count" in manifest:
                record["excluded_job_count"] = _parse_num(
                    manifest.get("excluded_job_count")
                )
        except Exception as exc:
            record["status"] = "invalid_manifest"
            record["note"] = f"cannot parse manifest: {exc}"
    else:
        record["status"] = "missing_manifest"
        record["note"] = f"manifest not found: {manifest_path}"

    by_rule = summary_dir / BY_RULE_TSV
    if not by_rule.is_file():
        record["note"] = (record["note"] + "; " if record["note"] else "") + (
            f"benchmark_by_rule.tsv not found: {by_rule}"
        )
        return record
    try:
        with open(by_rule, "r", encoding="utf-8-sig", newline="") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            for row in reader:
                rec = {
                    "rule": row.get("rule", ""),
                    "category": row.get("category", ""),
                    "model_count": _parse_num(row.get("model_count")),
                    "job_count": _parse_num(row.get("job_count")),
                    "elapsed_total_s": _parse_num(row.get("elapsed_total_s")),
                    "elapsed_share_pct": _parse_num(row.get("elapsed_share_pct")),
                    "cpu_total_s": _parse_num(row.get("cpu_total_s")),
                    "peak_rss_mb": _parse_num(row.get("peak_rss_mb")),
                    "peak_uss_mb": _parse_num(row.get("peak_uss_mb")),
                    "peak_pss_mb": _parse_num(row.get("peak_pss_mb")),
                    "io_in_total_bytes": _parse_num(row.get("io_in_total_bytes")),
                    "io_out_total_bytes": _parse_num(row.get("io_out_total_bytes")),
                }
                if rec["rule"]:
                    rec["rule"] = str(rec["rule"])
                    record["rules"].append(rec)
    except Exception as exc:
        record["status"] = "invalid_summary"
        record["note"] = f"cannot parse {by_rule}: {exc}"
    return record


def summarize_profile(project):
    rules = project.get("rules") or []
    elapsed = [r["elapsed_total_s"] for r in rules if r.get("elapsed_total_s") is not None]
    cpu = [r["cpu_total_s"] for r in rules if r.get("cpu_total_s") is not None]
    rss = [r["peak_rss_mb"] for r in rules if r.get("peak_rss_mb") is not None]
    jobs = [r["job_count"] for r in rules if r.get("job_count") is not None]
    top = None
    for r in rules:
        if r.get("elapsed_total_s") is None:
            continue
        if top is None or r["elapsed_total_s"] > top[1]:
            top = (r["rule"], r["elapsed_total_s"])
    status = project.get("status", "unknown")
    if not rules and status in ("ok", "empty"):
        if status == "ok":
            status = "ok (no rule rows)"
    return {
        "profile": project["profile"],
        "status": status,
        "summary_dir": project.get("summary_dir") or "NA",
        "n_rules": len(rules),
        "job_count": int(sum(jobs)) if jobs else (0 if rules else None),
        "elapsed_total_s": sum(elapsed) if elapsed else None,
        "cpu_total_s": sum(cpu) if cpu else None,
        "peak_rss_mb": max(rss) if rss else None,
        "elapsed_top_rule": top[0] if top else None,
        "unattributable_job_count": project.get("unattributable_job_count"),
    }


PROFILE_COLUMNS = [
    "profile", "status", "summary_dir", "n_rules", "job_count",
    "elapsed_total_s", "cpu_total_s", "peak_rss_mb", "elapsed_top_rule",
    "unattributable_job_count",
]
RULE_COLUMNS = [
    "profile", "status", "rule", "category", "model_count", "job_count",
    "elapsed_total_s", "elapsed_share_pct", "cpu_total_s",
    "peak_rss_mb", "peak_uss_mb", "peak_pss_mb",
    "io_in_total_bytes", "io_out_total_bytes",
]


def write_comparison(projects, out_dir):
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    profile_rows = [summarize_profile(p) for p in projects]

    rule_rows = []
    for project in projects:
        rules = project.get("rules") or []
        if not rules:
            rule_rows.append({
                "profile": project["profile"],
                "status": project.get("status", "unknown"),
                "rule": "NA",
                "category": "NA",
                "model_count": None,
                "job_count": None,
                "elapsed_total_s": None,
                "elapsed_share_pct": None,
                "cpu_total_s": None,
                "peak_rss_mb": None,
                "peak_uss_mb": None,
                "peak_pss_mb": None,
                "io_in_total_bytes": None,
                "io_out_total_bytes": None,
            })
            continue
        for r in rules:
            row = dict(r)
            row["profile"] = project["profile"]
            row["status"] = project.get("status", "unknown")
            rule_rows.append(row)

    def write_tsv(path, columns, rows):
        with open(path, "w", encoding="utf-8", newline="") as fh:
            writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
            writer.writerow(columns)
            for row in rows:
                writer.writerow([_fmt(row.get(c)) for c in columns])

    write_tsv(out / "profiles_summary.tsv", PROFILE_COLUMNS, profile_rows)
    write_tsv(out / "comparison.tsv", RULE_COLUMNS, rule_rows)

    profiles = [p["profile"] for p in projects]
    rule_names = sorted({r["rule"] for r in rule_rows if r.get("rule") != "NA"})
    lines = ["# RTrans benchmark fixture comparison", ""]
    lines.append(
        "Generated from fixture summary outputs. `NA` means the metric was not "
        "measured/available; missing profiles are listed with their status "
        "(never treated as zero)."
    )
    lines.extend(["", "## Profile totals", ""])
    headers = ["profile", "status", "n_rules", "job_count", "elapsed_total_s",
               "cpu_total_s", "peak_rss_mb", "elapsed_top_rule",
               "unattributable_job_count"]
    lines.append("| " + " | ".join(headers) + " |")
    lines.append("| " + " | ".join("---" for _ in headers) + " |")
    for row in profile_rows:
        lines.append("| " + " | ".join(_fmt(row.get(h)) for h in headers) + " |")

    lines.extend(["", "## Elapsed time by rule (seconds)", ""])
    header2 = ["rule"] + profiles
    lines.append("| " + " | ".join(header2) + " |")
    lines.append("| " + " | ".join("---" for _ in header2) + " |")
    lookup = {}
    for row in rule_rows:
        lookup[(row["profile"], row["rule"])] = row
    if not rule_names:
        lines.append("| NA | " + " | ".join("NA" for _ in profiles) + " |")
    for rule in rule_names:
        vals = []
        for profile in profiles:
            row = lookup.get((profile, rule))
            vals.append(_fmt(row.get("elapsed_total_s")) if row else "NA")
        lines.append("| " + " | ".join([rule] + vals) + " |")
    lines.append("")
    (out / "comparison.md").write_text("\n".join(lines), encoding="utf-8", newline="\n")
    return {
        "profiles": profile_rows,
        "rules": rule_rows,
        "out_dir": str(out),
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--project", action="append", required=True,
        metavar="NAME=PATH",
        help="Fixture profile and project directory (or its summary directory); repeatable",
    )
    parser.add_argument(
        "--out-dir", default="benchmark_comparison",
        help="Output directory for comparison.tsv/comparison.md (default: benchmark_comparison)",
    )
    args = parser.parse_args(argv)
    projects = []
    for spec in args.project:
        if "=" in spec:
            name, path = spec.split("=", 1)
        else:
            path = spec
            name = Path(spec).name
        if not str(name).strip():
            parser.error(f"empty profile name in --project {spec!r}")
        projects.append(load_project(str(name).strip(), path))
    result = write_comparison(projects, args.out_dir)
    print(f"Wrote comparison for {len(result['profiles'])} profile(s): {result['out_dir']}")
    for row in result["profiles"]:
        print(
            f"  {row['profile']}: status={row['status']} elapsed_total_s={_fmt(row['elapsed_total_s'])} "
            f"peak_rss_mb={_fmt(row['peak_rss_mb'])}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
