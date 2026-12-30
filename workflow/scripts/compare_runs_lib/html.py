"""Standalone offline HTML rendering for comparison reports."""

from __future__ import annotations

import html
import json

from .constants import (
    DEFAULT_HTML_GENE_LIST_ROWS,
    DEFAULT_HTML_MAX_ROWS,
    DEFAULT_HTML_PROBLEM_ROWS,
    LEGACY_COMPARE_NOTE,
)


def _h(value) -> str:
    if value is None:
        return "NA"
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, (dict, list)):
        return json.dumps(value, ensure_ascii=False, sort_keys=True, default=str)
    return str(value)


def _e(value) -> str:
    return html.escape(_h(value), quote=True)


def _diff_table_html(
    rows: list,
    *,
    total_count: int | None = None,
    full_file: str = "",
    max_rows: int = DEFAULT_HTML_MAX_ROWS,
    headers=("path", "change", "a", "b", "note"),
    truncation_log: list | None = None,
    table_label: str | None = None,
) -> str:
    if not rows:
        return '<p class="muted">No differences.</p>'
    shown = rows[:max_rows]
    parts = ["<table><thead><tr>"]
    for h in headers:
        parts.append(f"<th>{html.escape(h)}</th>")
    parts.append("</tr></thead><tbody>")
    for row in shown:
        change = str(row.get("change") or row.get("status") or "")
        cls = "diff-changed"
        if "added" in change:
            cls = "diff-added"
        elif "removed" in change or "missing" in change or "integrity" in change:
            cls = "diff-removed"
        elif "same" == change or change == "unchanged":
            cls = "diff-same"
        parts.append(
            f'<tr class="{cls}"><td>{_e(row.get("path"))}</td>'
            f"<td>{_e(change)}</td><td>{_e(row.get('a'))}</td>"
            f"<td>{_e(row.get('b'))}</td><td>{_e(row.get('note', ''))}</td></tr>"
        )
    parts.append("</tbody></table>")
    total = total_count if total_count is not None else len(rows)
    if total > len(shown):
        if truncation_log is not None:
            truncation_log.append(
                {
                    "kind": "html_table",
                    "table": table_label or full_file or "table",
                    "total_rows": int(total),
                    "shown_rows": len(shown),
                    "omitted_rows": int(total) - len(shown),
                    "max_rows": int(max_rows),
                    "full_file": full_file or None,
                }
            )
        parts.append(
            f'<p class="note">Showing first {len(shown)} of {total} row(s); full data in '
            f"<code>{html.escape(full_file or 'compare_report.json')}</code>.</p>"
        )
    return "".join(parts)


def _kv_table_html(rows: list, headers=("field", "run A", "run B")) -> str:
    parts = [
        "<table><thead><tr>"
        + "".join(f"<th>{html.escape(h)}</th>" for h in headers)
        + "</tr></thead><tbody>"
    ]
    for row in rows:
        parts.append("<tr>" + "".join(f"<td>{_e(v)}</td>" for v in row) + "</tr>")
    parts.append("</tbody></table>")
    return "".join(parts)


def _diff_records_to_rows(records: list, path_prefix: str = "") -> list:
    rows = []
    for d in records:
        path = d.get("path", "")
        if path_prefix:
            path = f"{path_prefix}.{path}" if not path.startswith(path_prefix) else path
        rows.append(
            {"path": path, "change": d.get("change"), "a": d.get("a"), "b": d.get("b"), "note": ""}
        )
    return rows


def _render_effect_details(
    c: dict, *, truncation_log: list | None = None, max_gene_list: int = DEFAULT_HTML_GENE_LIST_ROWS
) -> str:
    tables = c.get("tables") or {}
    if c["status"] != "compared" or not tables:
        return ""
    corr = tables.get("correlations") or {}
    sign = tables.get("sign") or {}
    est = tables.get("estimate_changes") or {}
    sig = tables.get("significance") or {}
    rows = [
        ("status", c["status"], "compatible", c.get("compatible")),
        ("n_genes_a", tables.get("n_genes_a"), "n_genes_b", tables.get("n_genes_b")),
        (
            "n_shared_genes",
            tables.get("n_shared_genes"),
            "n_genes_only_a",
            tables.get("n_genes_only_a"),
        ),
        (
            "n_genes_only_b",
            tables.get("n_genes_only_b"),
            "n_shared_finite_log2fc",
            tables.get("n_shared_finite_log2fc"),
        ),
        ("pearson", corr.get("pearson"), "pearson_status", corr.get("pearson_status")),
        ("pearson_reason", corr.get("pearson_reason"), "spearman", corr.get("spearman")),
        (
            "spearman_status",
            corr.get("spearman_status"),
            "spearman_reason",
            corr.get("spearman_reason"),
        ),
        ("sign_agreement", sign.get("agreement"), "sign_disagreement", sign.get("disagreement")),
        (
            "sign_zero",
            sign.get("zero"),
            "sign_disagreement_thresholded",
            sign.get("disagreement_thresholded"),
        ),
        ("n_lfc_changed", est.get("n_lfc_changed"), "n_padj_changed", est.get("n_padj_changed")),
        (
            "max_abs_lfc_diff",
            est.get("max_abs_lfc_diff"),
            "max_abs_padj_diff",
            est.get("max_abs_padj_diff"),
        ),
        (
            "estimates_identical",
            est.get("estimates_identical"),
            "inferential",
            tables.get("inferential"),
        ),
        ("significance_available", sig.get("available"), "significance_reason", sig.get("reason")),
        (
            "n_significant_a",
            sig.get("n_significant_a"),
            "n_significant_b",
            sig.get("n_significant_b"),
        ),
        (
            "n_gained_significant",
            sig.get("n_gained_significant"),
            "n_lost_significant",
            sig.get("n_lost_significant"),
        ),
    ]
    parts = ["<details><summary>Matched-effect details</summary>"]
    parts.append(
        "<table><thead><tr><th>metric</th><th>value</th><th>metric</th><th>value</th></tr></thead><tbody>"
    )
    for a, b, c2, d in rows:
        parts.append(f"<tr><td>{_e(a)}</td><td>{_e(b)}</td><td>{_e(c2)}</td><td>{_e(d)}</td></tr>")
    parts.append("</tbody></table>")
    desc = sig.get("descriptive_threshold_only")
    if isinstance(desc, dict):
        parts.append(
            "<h4>Descriptive two-sample threshold-only counts (not statistical significance)</h4>"
        )
        parts.append(
            _kv_table_html(
                [
                    ("definition", desc.get("definition"), ""),
                    ("n_above_lfc_a", desc.get("n_above_lfc_a"), ""),
                    ("n_above_lfc_b", desc.get("n_above_lfc_b"), ""),
                    ("n_gained_above_lfc", desc.get("n_gained_above_lfc"), ""),
                    ("n_lost_above_lfc", desc.get("n_lost_above_lfc"), ""),
                ]
            )
        )
    if sig.get("available"):
        for label, key in (
            ("Gained significant genes", "gained_significant_genes"),
            ("Lost significant genes", "lost_significant_genes"),
            ("Both significant opposite direction", "both_significant_opposite_direction_genes"),
        ):
            genes = sig.get(key) or []
            if genes:
                shown = genes[:max_gene_list]
                extra = (
                    f" (showing first {len(shown)} of {len(genes)}; full list in compare_report.json)"
                    if len(genes) > len(shown)
                    else ""
                )
                if len(genes) > len(shown) and truncation_log is not None:
                    truncation_log.append(
                        {
                            "kind": "html_gene_list",
                            "table": f"Matched effects: {c.get('comparison_id')} · {label}",
                            "total_rows": len(genes),
                            "shown_rows": len(shown),
                            "omitted_rows": len(genes) - len(shown),
                            "max_rows": int(max_gene_list),
                            "full_file": "compare_report.json",
                        }
                    )
                parts.append(
                    f"<p><strong>{html.escape(label)}:</strong> "
                    + ", ".join(html.escape(g) for g in shown)
                    + html.escape(extra)
                    + "</p>"
                )
    if tables.get("notes"):
        parts.append(
            "<ul>" + "".join(f"<li>{html.escape(str(n))}</li>" for n in tables["notes"]) + "</ul>"
        )
    parts.append("</details>")
    return "".join(parts)


def render_html(
    report: dict,
    *,
    max_rows: int = DEFAULT_HTML_MAX_ROWS,
    max_gene_list: int = DEFAULT_HTML_GENE_LIST_ROWS,
    max_problem_rows: int = DEFAULT_HTML_PROBLEM_ROWS,
    truncation_log: list | None = None,
) -> str:
    r = report
    truncations = truncation_log if truncation_log is not None else []

    def diff_table(rows, **kwargs):
        kwargs.setdefault("max_rows", max_rows)
        kwargs.setdefault("truncation_log", truncations)
        return _diff_table_html(rows, **kwargs)

    run_a, run_b = r["runs"]["a"], r["runs"]["b"]
    status = r["status"]
    status_cls = {
        "identical": "badge-identical",
        "changed": "badge-changed",
        "incompatible": "badge-incompatible",
    }.get(status, "badge-incompatible")
    diffs = r["differences"]
    effects = r["effects"]
    parts = []
    parts.append("""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>RTrans run comparison</title>
<style>
body { font-family: system-ui, -apple-system, Segoe UI, Roboto, sans-serif; margin: 24px; color: #1f2328; background: #ffffff; line-height: 1.45; }
h1 { font-size: 1.6rem; margin: 0 0 8px; }
h2 { font-size: 1.25rem; margin-top: 28px; border-bottom: 1px solid #d0d7de; padding-bottom: 4px; }
h3 { font-size: 1.05rem; margin-top: 18px; }
h4 { font-size: 0.95rem; margin: 12px 0 4px; }
code { background: #f6f8fa; padding: 1px 4px; border-radius: 4px; }
table { border-collapse: collapse; width: 100%; margin: 8px 0 12px; font-size: 0.86rem; }
th, td { border: 1px solid #d0d7de; padding: 4px 6px; text-align: left; vertical-align: top; word-break: break-word; }
th { background: #f6f8fa; }
tr.diff-added td:first-child { border-left: 4px solid #1a7f37; }
tr.diff-removed td:first-child { border-left: 4px solid #cf222e; }
tr.diff-changed td:first-child { border-left: 4px solid #bf8700; }
tr.diff-same { color: #57606a; }
.badge { display: inline-block; padding: 2px 10px; border-radius: 12px; font-weight: 600; color: #fff; }
.badge-identical { background: #1a7f37; }
.badge-changed { background: #9a6700; }
.badge-incompatible { background: #cf222e; }
.muted { color: #57606a; }
.note { color: #57606a; font-size: 0.85rem; }
.cards { display: flex; gap: 12px; flex-wrap: wrap; margin: 12px 0; }
.card { border: 1px solid #d0d7de; border-radius: 8px; padding: 10px 14px; min-width: 160px; }
.card .label { font-size: 0.78rem; color: #57606a; text-transform: uppercase; }
.card .value { font-size: 1.15rem; font-weight: 600; }
.incompat { border-left: 4px solid #cf222e; padding-left: 10px; }
details { margin: 4px 0 10px; }
summary { cursor: pointer; font-weight: 600; }
ul { margin: 4px 0 10px 20px; }
</style>
</head>
<body>
<main>
""")
    parts.append("<h1>RTrans run comparison</h1>")
    parts.append(
        f'<p>Status: <span class="badge {status_cls}">{html.escape(status)}</span> '
        f"&middot; generated {html.escape(str(r.get('generated_at')))} "
        f"&middot; schema {html.escape(str(r.get('schema_version')))}</p>"
    )
    parts.append('<div class="cards">')
    summary = r["summary"]
    for label, value in (
        ("Status", status),
        ("Compared effects", summary["effect_comparisons"]["compared"]),
        ("Incompatible comparisons", summary["effect_comparisons"]["incompatible"]),
        ("Unavailable/error comparisons", summary["effect_comparisons"]["unavailable_or_error"]),
        ("Gained significant (inferential)", summary["gained_significant_total"]),
        ("Lost significant (inferential)", summary["lost_significant_total"]),
        ("Timing changed", summary["timing_changed"]),
    ):
        parts.append(
            f'<div class="card"><div class="label">{html.escape(label)}</div>'
            f'<div class="value">{_e(value)}</div></div>'
        )
    parts.append("</div>")

    parts.append('<h2 id="summary">Summary and runs</h2>')
    parts.append(
        _kv_table_html(
            [
                ("run_id", run_a.get("run_id"), run_b.get("run_id")),
                ("manifest_path", run_a.get("manifest_path"), run_b.get("manifest_path")),
                ("results_root (artifacts)", run_a.get("results_root"), run_b.get("results_root")),
                ("project_root (samples)", run_a.get("project_root"), run_b.get("project_root")),
                ("status", run_a.get("status"), run_b.get("status")),
                ("mode", run_a.get("mode"), run_b.get("mode")),
                ("created_at", run_a.get("created_at"), run_b.get("created_at")),
                ("completed_at", run_a.get("completed_at"), run_b.get("completed_at")),
                (
                    "experiment_fingerprint",
                    run_a.get("experiment_fingerprint"),
                    run_b.get("experiment_fingerprint"),
                ),
                ("git sha", run_a.get("git_sha"), run_b.get("git_sha")),
                ("git branch", run_a.get("git_branch"), run_b.get("git_branch")),
                ("git dirty", run_a.get("git_dirty"), run_b.get("git_dirty")),
                (
                    "artifact_integrity_ok",
                    run_a.get("artifact_integrity_ok"),
                    run_b.get("artifact_integrity_ok"),
                ),
            ]
        )
    )
    parts.append(
        '<p class="note">Timing differences are observational and do not by themselves '
        "change the identical/changed status. Status <code>incompatible</code> also covers "
        "unavailable/error matched-effect comparisons, on-disk artifact integrity failures "
        "and manifest consistency failures.</p>"
    )

    parts.append(
        '<h2 id="incompatibilities">Incompatibilities, unavailable comparisons and blocking issues</h2>'
    )
    if r["incompatibilities"]:
        parts.append('<div class="incompat"><h3>Incompatible comparisons</h3><ul>')
        for item in r["incompatibilities"]:
            parts.append(
                f"<li><code>{_e(item['comparison_id'])}</code>: "
                f"{_e(', '.join(item['reasons']))} &mdash; {_e(item.get('detail'))}</li>"
            )
        parts.append("</ul></div>")
    else:
        parts.append('<p class="muted">No incompatible matched-effect comparisons.</p>')
    if r["unavailable_comparisons"]:
        parts.append("<h3>Unavailable/error comparisons</h3><ul>")
        for item in r["unavailable_comparisons"]:
            parts.append(
                f"<li><code>{_e(item['comparison_id'])}</code> ({_e(item['status'])}): "
                f"{_e(', '.join(item['reasons']))} &mdash; {_e(item.get('detail'))}</li>"
            )
        parts.append("</ul>")
    else:
        parts.append('<p class="muted">No unavailable/error matched-effect comparisons.</p>')
    for side_key in ("a", "b"):
        disk = diffs["artifacts"]["on_disk"][side_key]
        if not disk["ok"]:
            parts.append(
                f"<h3>Artifact integrity problems in run {side_key.upper()}</h3>"
                f"<p>{disk['checked'] - disk['unchanged']} of {disk['checked']} recorded artifact(s) "
                f"failed on-disk verification (results root: <code>{_e(disk['results_root'])}</code>). "
                "Only artifacts listed in the run manifest and matching recorded size/SHA-256 are used.</p>"
            )
            rows = [
                {
                    "path": item["path"],
                    "change": "integrity_" + str(item["status"]),
                    "a": item.get("recorded_size"),
                    "b": item.get("actual_size"),
                    "note": f"recorded_sha256={item.get('recorded_sha256')}",
                }
                for item in disk["unverified_paths"]
            ]
            parts.append(diff_table(rows, full_file="metadata_diff.tsv"))
    if r.get("manifest_consistency_issues"):
        parts.append("<h3>Manifest consistency issues</h3><ul>")
        for issue in r["manifest_consistency_issues"]:
            parts.append(f"<li>{_e(issue)}</li>")
        parts.append("</ul>")

    thresholds = r["thresholds"]
    parts.append('<h2 id="thresholds">Explicit thresholds and definitions</h2>')
    parts.append(
        _kv_table_html(
            [
                (
                    "padj_cutoff",
                    thresholds.get("padj_cutoff"),
                    f"source={thresholds.get('padj_cutoff_source')}",
                ),
                (
                    "lfc_cutoff",
                    thresholds.get("lfc_cutoff"),
                    f"source={thresholds.get('lfc_cutoff_source')}",
                ),
                ("significant_definition", thresholds.get("significant_definition"), ""),
                (
                    "descriptive_threshold_only_definition",
                    thresholds.get("descriptive_threshold_only_definition"),
                    "",
                ),
                (
                    "min_shared_finite_genes_for_correlation",
                    thresholds.get("min_shared_finite_genes_for_correlation"),
                    "",
                ),
                ("correlation_methods", ", ".join(thresholds.get("correlation_methods") or []), ""),
            ],
            headers=("field", "value", "note"),
        )
    )
    if thresholds.get("notes"):
        parts.append(
            "<ul>"
            + "".join(f"<li>{html.escape(str(n))}</li>" for n in thresholds["notes"])
            + "</ul>"
        )

    # Config
    cfg = diffs["config"]
    parts.append('<h2 id="config">Config</h2>')
    parts.append(
        _kv_table_html(
            [
                (
                    "resolved_config_sha256",
                    cfg["resolved_config_sha256"]["a"],
                    cfg["resolved_config_sha256"]["b"],
                ),
                (
                    "resolved_config_content_sha256",
                    cfg["resolved_config_content_sha256"]["a"],
                    cfg["resolved_config_content_sha256"]["b"],
                ),
            ]
        )
    )
    parts.append("<h3>resolved_config differences</h3>")
    parts.append(
        diff_table(
            _diff_records_to_rows(cfg["resolved_config_diff"]), full_file="metadata_diff.tsv"
        )
    )
    parts.append("<h3>config_sources differences</h3>")
    src_rows = [
        {"path": e.get("path"), "change": "added", "a": None, "b": e, "note": ""}
        for e in cfg["config_sources"]["added"]
    ]
    src_rows += [
        {"path": e.get("path"), "change": "removed", "a": e, "b": None, "note": ""}
        for e in cfg["config_sources"]["removed"]
    ]
    for item in cfg["config_sources"]["changed_entries"]:
        for d in item["diff"]:
            src_rows.append(
                {
                    "path": f"{item['path']}.{d['path']}",
                    "change": d["change"],
                    "a": d.get("a"),
                    "b": d.get("b"),
                    "note": "",
                }
            )
    parts.append(diff_table(src_rows, full_file="metadata_diff.tsv"))

    # Samples
    smp = diffs["samples"]
    parts.append('<h2 id="samples">Samples</h2>')
    input_rows = []
    for entry in smp["input"]["added"]:
        input_rows.append(
            {
                "path": f"{entry.get('role')}:{entry.get('path')}",
                "change": "added",
                "a": None,
                "b": entry,
                "note": "",
            }
        )
    for entry in smp["input"]["removed"]:
        input_rows.append(
            {
                "path": f"{entry.get('role')}:{entry.get('path')}",
                "change": "removed",
                "a": entry,
                "b": None,
                "note": "",
            }
        )
    for item in smp["input"]["changed"]:
        for cf in item["changed_fields"]:
            input_rows.append(
                {
                    "path": f"{item['role']}:{item['path']}.{cf['field']}",
                    "change": "changed",
                    "a": cf.get("a"),
                    "b": cf.get("b"),
                    "note": "",
                }
            )
    parts.append("<h3>Sample input snapshot differences</h3>")
    parts.append(diff_table(input_rows, full_file="metadata_diff.tsv"))
    content = smp["content"]
    parts.append("<h3>Sample table composition</h3>")
    parts.append(
        _kv_table_html(
            [
                ("source", content.get("source_a"), content.get("source_b")),
                ("status", content.get("status_a"), content.get("status_b")),
                ("rows (samples)", content.get("row_count_a"), content.get("row_count_b")),
                (
                    "columns (excl. sample id)",
                    content.get("column_count_a"),
                    content.get("column_count_b"),
                ),
                (
                    "sample_id_column",
                    content.get("sample_id_column_a"),
                    content.get("sample_id_column_b"),
                ),
            ]
        )
    )
    if content["compared"]:
        parts.append(
            _kv_table_html(
                [
                    (
                        "columns added in B",
                        ", ".join(content["columns"]["added_in_b"]) or "none",
                        "",
                    ),
                    (
                        "columns removed from A",
                        ", ".join(content["columns"]["removed_from_a"]) or "none",
                        "",
                    ),
                    (
                        "sample rows added in B",
                        ", ".join(content["rows"]["added_in_b"]) or "none",
                        "",
                    ),
                    (
                        "sample rows removed from A",
                        ", ".join(content["rows"]["removed_from_a"]) or "none",
                        "",
                    ),
                    ("common sample rows", content["rows"]["common_count"], ""),
                    ("changed cells", content["changed_cells"]["count"], ""),
                ],
                headers=("item", "value", ""),
            )
        )
        cell_rows = [
            {
                "path": f"{c['sample_id']}.{c['column']}",
                "change": "changed",
                "a": c.get("a"),
                "b": c.get("b"),
                "note": "",
            }
            for c in content["changed_cells"]["cells"]
        ]
        parts.append(
            diff_table(
                cell_rows,
                total_count=content["changed_cells"]["count"],
                full_file="metadata_diff.tsv",
            )
        )
    else:
        parts.append(
            f'<p class="muted">Sample table content not compared: {_e(content.get("reason"))}</p>'
        )

    # Inputs
    inp = diffs["inputs"]
    parts.append('<h2 id="inputs">Input files</h2>')
    input_rows = []
    for entry in inp["added"]:
        input_rows.append(
            {
                "path": f"{entry.get('role')}:{entry.get('path')}",
                "change": "added",
                "a": None,
                "b": entry,
                "note": "",
            }
        )
    for entry in inp["removed"]:
        input_rows.append(
            {
                "path": f"{entry.get('role')}:{entry.get('path')}",
                "change": "removed",
                "a": entry,
                "b": None,
                "note": "",
            }
        )
    for item in inp["changed"]:
        for cf in item["changed_fields"]:
            input_rows.append(
                {
                    "path": f"{item['role']}:{item['path']}.{cf['field']}",
                    "change": "changed",
                    "a": cf.get("a"),
                    "b": cf.get("b"),
                    "note": "",
                }
            )
    parts.append(diff_table(input_rows, full_file="metadata_diff.tsv"))
    if inp.get("missing_a") or inp.get("missing_b"):
        parts.append(
            _kv_table_html(
                [
                    ("missing inputs A", inp.get("missing_a"), ""),
                    ("missing inputs B", inp.get("missing_b"), ""),
                ]
            )
        )

    # Design
    dsg = diffs["design"]
    parts.append('<h2 id="design">Design</h2>')
    if dsg["models_only_a"] or dsg["models_only_b"]:
        parts.append(
            _kv_table_html(
                [
                    ("models only in A", ", ".join(dsg["models_only_a"]) or "none", ""),
                    ("models only in B", ", ".join(dsg["models_only_b"]) or "none", ""),
                ]
            )
        )
    model_rows = []
    for slug, m in sorted(dsg["models"].items()):
        changed_count = len(m["changed_fields"])
        status = (
            "only A"
            if not m["present_b"]
            else "only B"
            if not m["present_a"]
            else "identical"
            if m["identical"]
            else "changed"
        )
        model_rows.append(
            {
                "path": slug,
                "change": status,
                "a": f"pool={m['manifest_status_a']}; methods={','.join(m['available_methods_a']) or '-'}",
                "b": f"pool={m['manifest_status_b']}; methods={','.join(m['available_methods_b']) or '-'}",
                "note": (
                    f"{changed_count} changed field(s); methods only A={m['methods_only_a']}; "
                    f"methods only B={m['methods_only_b']}"
                ),
            }
        )
    parts.append("<h3>Model manifests</h3>")
    if model_rows:
        parts.append(diff_table(model_rows, full_file="metadata_diff.tsv"))
    else:
        parts.append('<p class="muted">No models resolved.</p>')
    all_model_rows = []
    for slug, m in sorted(dsg["models"].items()):
        for d in m["changed_fields"]:
            all_model_rows.append(
                {
                    "path": f"{slug}.{d['path']}",
                    "change": d["change"],
                    "a": d.get("a"),
                    "b": d.get("b"),
                    "note": "",
                }
            )
    parts.append("<h3>Changed model manifest fields</h3>")
    parts.append(diff_table(all_model_rows, full_file="metadata_diff.tsv"))
    plan = dsg["analysis_plan"]
    parts.append("<h3>Analysis plan</h3>")
    plan_rows = [
        {
            "path": "analysis_plan.sha256",
            "change": "same" if plan["sha256"]["equal"] else "changed",
            "a": plan["sha256"]["a"],
            "b": plan["sha256"]["b"],
            "note": "",
        },
        {
            "path": "analysis_plan.schema_version",
            "change": "same" if plan["schema_version"]["equal"] else "changed",
            "a": plan["schema_version"]["a"],
            "b": plan["schema_version"]["b"],
            "note": "",
        },
    ]
    for step in plan["enabled_steps"]["added_in_b"]:
        plan_rows.append(
            {"path": f"enabled_steps[{step}]", "change": "added", "a": None, "b": step, "note": ""}
        )
    for step in plan["enabled_steps"]["removed_from_a"]:
        plan_rows.append(
            {
                "path": f"enabled_steps[{step}]",
                "change": "removed",
                "a": step,
                "b": None,
                "note": "",
            }
        )
    for d in (
        plan["skip_reasons_diff"]
        + plan["model_manifests_diff"]
        + plan["top_manifests_diff"]
        + plan["reports_diff"]
    ):
        plan_rows.append(
            {"path": d["path"], "change": d["change"], "a": d.get("a"), "b": d.get("b"), "note": ""}
        )
    parts.append(diff_table(plan_rows, full_file="metadata_diff.tsv"))
    legacy = effects.get("legacy_not_compared") or []
    if legacy:
        parts.append("<h3>Legacy de/ manifests (explicitly not compared)</h3>")
        parts.append(
            diff_table(
                [
                    {
                        "path": f"{item.get('model_slug')} ({item.get('run', '').upper()})",
                        "change": "info",
                        "a": item.get("on_disk_status"),
                        "b": item.get("recorded_in_run_manifest"),
                        "note": item.get("reason"),
                    }
                    for item in legacy
                ],
                full_file="compare_report.json",
            )
        )

    # Software
    sw = diffs["software"]
    parts.append('<h2 id="software">Software and environment</h2>')
    parts.append("<h3>Git</h3>")
    parts.append(
        diff_table(_diff_records_to_rows(sw["git"]["diff"]), full_file="metadata_diff.tsv")
    )
    parts.append("<h3>Environment lock</h3>")
    parts.append(
        diff_table(
            _diff_records_to_rows(sw["environment"]["lock"]["diff"]), full_file="metadata_diff.tsv"
        )
    )
    parts.append("<h3>Runtime</h3>")
    parts.append(
        diff_table(
            _diff_records_to_rows(sw["environment"]["runtime"]["diff"]),
            full_file="metadata_diff.tsv",
        )
    )
    parts.append("<h3>Package versions</h3>")
    parts.append(
        diff_table(
            _diff_records_to_rows(sw["environment"]["packages"]["diff"]),
            full_file="metadata_diff.tsv",
        )
    )
    parts.append("<h3>Workflow code</h3>")
    wf_rows = [
        {
            "path": "workflow_code_sha256",
            "change": "same" if sw["workflow"]["sha256"]["equal"] else "changed",
            "a": sw["workflow"]["sha256"]["a"],
            "b": sw["workflow"]["sha256"]["b"],
            "note": "",
        }
    ]
    for entry in sw["workflow"]["files"]["added_in_b"]:
        wf_rows.append(
            {"path": entry.get("path"), "change": "added", "a": None, "b": entry, "note": ""}
        )
    for entry in sw["workflow"]["files"]["removed_from_a"]:
        wf_rows.append(
            {"path": entry.get("path"), "change": "removed", "a": entry, "b": None, "note": ""}
        )
    for item in sw["workflow"]["files"]["changed"]:
        wf_rows.append(
            {"path": item["path"], "change": "changed", "a": item["a"], "b": item["b"], "note": ""}
        )
    parts.append(diff_table(wf_rows, full_file="metadata_diff.tsv"))
    parts.append("<h3>Annotation and resource versions</h3>")
    parts.append(
        diff_table(
            _diff_records_to_rows(sw["annotation_versions"]["diff"]), full_file="metadata_diff.tsv"
        )
    )
    parts.append("<h3>Experiment fingerprint</h3>")
    fp_rows = [
        {
            "path": "experiment_fingerprint",
            "change": "same" if sw["experiment_fingerprint"]["equal"] else "changed",
            "a": sw["experiment_fingerprint"]["a"],
            "b": sw["experiment_fingerprint"]["b"],
            "note": "",
        }
    ]
    fp_rows += _diff_records_to_rows(sw["experiment_fingerprint"]["components_diff"])
    parts.append(diff_table(fp_rows, full_file="metadata_diff.tsv"))

    # Resources
    res = diffs["resources"]
    parts.append('<h2 id="resources">Resources and system parameters</h2>')
    parts.append("<h3>Config resources</h3>")
    parts.append(
        diff_table(
            _diff_records_to_rows(res["config_resources"]["diff"]), full_file="metadata_diff.tsv"
        )
    )
    parts.append("<h3>System parameters</h3>")
    parts.append(
        diff_table(
            _diff_records_to_rows(res["system_parameters"]["diff"]), full_file="metadata_diff.tsv"
        )
    )
    parts.append("<h3>Analysis plan resources snapshot</h3>")
    snap_rows = [
        ("status", res["plan_snapshot"]["a"]["status"], res["plan_snapshot"]["b"]["status"]),
        ("path", res["plan_snapshot"]["a"]["path"], res["plan_snapshot"]["b"]["path"]),
        (
            "sha256_matches_manifest",
            res["plan_snapshot"]["a"]["sha256_matches"],
            res["plan_snapshot"]["b"]["sha256_matches"],
        ),
        ("reason", res["plan_snapshot"]["a"]["reason"], res["plan_snapshot"]["b"]["reason"]),
    ]
    parts.append(_kv_table_html([(a, b, c) for a, b, c in snap_rows]))
    if res["plan_resources"]["comparison_status"] != "compared":
        parts.append(
            f'<p class="muted">Plan resources not compared: '
            f"{_e(res['plan_resources'].get('reason'))}</p>"
        )
    parts.append(
        diff_table(
            _diff_records_to_rows(res["plan_resources"]["diff"]), full_file="metadata_diff.tsv"
        )
    )
    parts.append("<h3>WikiPathways and profile sources</h3>")
    parts.append(
        diff_table(
            _diff_records_to_rows(res["wikipathways"]["diff"])
            + _diff_records_to_rows(res["profile_sources"]["diff"]),
            full_file="metadata_diff.tsv",
        )
    )

    # Timings
    tim = diffs["timings"]
    parts.append('<h2 id="timings">Timings</h2>')
    ts = tim["timestamps"]
    el = ts["elapsed"]
    parts.append(
        _kv_table_html(
            [
                ("started_at", ts["a"]["started_at"], ts["b"]["started_at"]),
                ("completed_at", ts["a"]["completed_at"], ts["b"]["completed_at"]),
                ("elapsed_seconds", el.get("a"), el.get("b")),
                ("elapsed delta_seconds (B-A)", el.get("delta_seconds"), ""),
                ("elapsed faster", el.get("faster"), ""),
                ("elapsed ratio_b_over_a", el.get("ratio_b_over_a"), ""),
                (
                    "manifest_generation_seconds",
                    tim["manifest_generation"].get("a"),
                    tim["manifest_generation"].get("b"),
                ),
                (
                    "manifest_generation delta_seconds",
                    tim["manifest_generation"].get("delta_seconds"),
                    "",
                ),
                (
                    "snakemake available",
                    tim["snakemake"]["available_a"],
                    tim["snakemake"]["available_b"],
                ),
                ("snakemake reason", tim["snakemake"]["reason_a"], tim["snakemake"]["reason_b"]),
                (
                    "snakemake rule total_seconds",
                    tim["snakemake"]["total_seconds"].get("a"),
                    tim["snakemake"]["total_seconds"].get("b"),
                ),
            ]
        )
    )
    rule_rows = []
    for rule, entry in sorted(tim["snakemake"]["rules"].items()):
        rule_rows.append(
            {
                "path": rule,
                "change": entry.get("direction"),
                "a": f"{entry.get('total_seconds_a')} s; jobs={entry.get('job_count_a')}",
                "b": f"{entry.get('total_seconds_b')} s; jobs={entry.get('job_count_b')}",
                "note": f"delta={entry.get('delta_seconds')} s; ratio_b_over_a={entry.get('ratio_b_over_a')}",
            }
        )
    parts.append("<h3>Snakemake per-rule timings</h3>")
    if rule_rows:
        parts.append(diff_table(rule_rows, full_file="metadata_diff.tsv"))
    else:
        parts.append('<p class="muted">No Snakemake rule timings recorded on either side.</p>')
    parts.append(f'<p class="note">{html.escape(tim.get("note", ""))}</p>')

    # Artifacts
    art = diffs["artifacts"]
    parts.append('<h2 id="artifacts">Artifacts and integrity</h2>')
    disk_rows = []
    for side_key in ("a", "b"):
        d = art["on_disk"][side_key]
        disk_rows.append(
            {
                "path": f"run {side_key.upper()} on-disk integrity",
                "change": "ok" if d["ok"] else "failed",
                "a": f"checked={d['checked']}; unchanged={d['unchanged']}",
                "b": f"missing={d['missing_count']}; size_changed={d['size_changed_count']}; "
                f"same_size_modified={d['same_size_modified_count']}",
                "note": f"results_root={d['results_root']}",
            }
        )
    parts.append(diff_table(disk_rows, full_file="metadata_diff.tsv"))
    for side_key in ("a", "b"):
        d = art["on_disk"][side_key]
        if d["problems"]:
            shown_problems = d["problems"][:max_problem_rows]
            if len(d["problems"]) > len(shown_problems):
                truncations.append(
                    {
                        "kind": "html_problem_list",
                        "table": f"Run {side_key.upper()} integrity problems",
                        "total_rows": len(d["problems"]),
                        "shown_rows": len(shown_problems),
                        "omitted_rows": len(d["problems"]) - len(shown_problems),
                        "max_rows": int(max_problem_rows),
                        "full_file": "compare_report.json",
                    }
                )
            parts.append(
                f'<p class="note">Run {side_key.upper()} integrity problems:</p><ul>'
                + "".join(f"<li>{html.escape(str(p))}</li>" for p in shown_problems)
                + (
                    "<li>... (truncated; full list in compare_report.json)</li>"
                    if len(d["problems"]) > len(shown_problems)
                    else ""
                )
                + "</ul>"
            )
    rec_rows = []
    for entry in art["recorded"]["added_in_b"]:
        rec_rows.append(
            {
                "path": entry["path"],
                "change": "added",
                "a": None,
                "b": f"size={entry.get('size')} sha256={entry.get('sha256')}",
                "note": "",
            }
        )
    for entry in art["recorded"]["removed_from_a"]:
        rec_rows.append(
            {
                "path": entry["path"],
                "change": "removed",
                "a": f"size={entry.get('size')} sha256={entry.get('sha256')}",
                "b": None,
                "note": "",
            }
        )
    for item in art["recorded"]["changed"]:
        rec_rows.append(
            {
                "path": item["path"],
                "change": "changed",
                "a": item["a"],
                "b": item["b"],
                "note": item["change_kind"],
            }
        )
    parts.append("<h3>Recorded artifact differences</h3>")
    parts.append(diff_table(rec_rows, full_file="metadata_diff.tsv"))

    # Warnings
    wn = diffs["warnings"]
    parts.append('<h2 id="warnings">Warnings, fallbacks, skipped steps and validation</h2>')
    w_rows = []
    for item in wn["warnings"]["added"]:
        w_rows.append(
            {
                "path": f"warning:{item['entry'].get('code')}",
                "change": "added",
                "a": None,
                "b": item["entry"],
                "note": f"count={item['count']}",
            }
        )
    for item in wn["warnings"]["removed"]:
        w_rows.append(
            {
                "path": f"warning:{item['entry'].get('code')}",
                "change": "removed",
                "a": item["entry"],
                "b": None,
                "note": f"count={item['count']}",
            }
        )
    for item in wn["warnings_by_code"]["diff"]:
        w_rows.append(
            {
                "path": f"warnings_by_code[{item['key']}]",
                "change": "changed",
                "a": item.get("a"),
                "b": item.get("b"),
                "note": "",
            }
        )
    for item in wn["fallbacks"]["added"]:
        w_rows.append(
            {
                "path": f"fallback:{item['entry'].get('code')}",
                "change": "added",
                "a": None,
                "b": item["entry"],
                "note": f"count={item['count']}",
            }
        )
    for item in wn["fallbacks"]["removed"]:
        w_rows.append(
            {
                "path": f"fallback:{item['entry'].get('code')}",
                "change": "removed",
                "a": item["entry"],
                "b": None,
                "note": f"count={item['count']}",
            }
        )
    w_rows += _diff_records_to_rows(wn["skip_reasons"]["diff"])
    w_rows += _diff_records_to_rows(wn["validation"]["diff"])
    parts.append(diff_table(w_rows, full_file="metadata_diff.tsv"))

    # Effects
    parts.append('<h2 id="effects">Matched effects</h2>')
    if effects["comparisons"]:
        eff_rows = []
        for c in effects["comparisons"]:
            tables = c.get("tables") or {}
            corr = tables.get("correlations") or {}
            sig = tables.get("significance") or {}
            eff_rows.append(
                {
                    "path": c["comparison_id"],
                    "change": c["status"],
                    "a": f"{c.get('method_key_a')} / {c.get('table_a')}",
                    "b": f"{c.get('method_key_b')} / {c.get('table_b')}",
                    "note": (
                        f"compatible={_h(c.get('compatible'))}; "
                        f"shared={_h(tables.get('n_shared_genes'))}; "
                        f"pearson={_h(corr.get('pearson'))}; spearman={_h(corr.get('spearman'))}; "
                        f"gained_sig={_h(sig.get('n_gained_significant'))}; "
                        f"lost_sig={_h(sig.get('n_lost_significant'))}; "
                        f"reasons={','.join(c.get('incompatibility_reasons') or c.get('unavailable_reasons') or []) or '-'}; "
                        f"{c.get('detail') or ''}"
                    ),
                }
            )
        parts.append(
            diff_table(
                eff_rows,
                full_file="effect_comparisons.tsv",
                headers=("comparison", "status", "run A", "run B", "summary"),
            )
        )
        parts.append("<h3>Per-comparison details</h3>")
        for c in effects["comparisons"]:
            parts.append(
                f"<h4>{_e(c['comparison_id'])} — {_e(c['status'])}</h4><p>{_e(c.get('detail'))}</p>"
            )
            compat = c.get("effect_compatibility") or {}
            if compat.get("checks"):
                parts.append("<p><strong>Compatibility checks:</strong></p>")
                parts.append(
                    diff_table(
                        [
                            {
                                "path": chk["field"],
                                "change": "equal"
                                if chk["equal"]
                                else ("incompatible" if chk["blocking"] else "warning"),
                                "a": chk.get("a"),
                                "b": chk.get("b"),
                                "note": chk.get("detail") or chk.get("reason_code"),
                            }
                            for chk in compat["checks"]
                        ],
                        headers=("field", "result", "run A", "run B", "note"),
                    )
                )
            if c.get("warnings"):
                parts.append(
                    "<ul>"
                    + "".join(
                        f"<li><strong>{_e(w.get('code'))}:</strong> {_e(w.get('detail'))}</li>"
                        for w in c["warnings"]
                    )
                    + "</ul>"
                )
            details = _render_effect_details(
                c, truncation_log=truncations, max_gene_list=max_gene_list
            )
            if details:
                parts.append(details)
    else:
        parts.append(
            '<p class="muted">No matched-effect comparisons were possible '
            "(no shared models/methods).</p>"
        )
    if effects.get("legacy_not_compared"):
        parts.append(f'<p class="note">{html.escape(LEGACY_COMPARE_NOTE)}</p>')

    # Explicit HTML display limits / truncation (visible, not silent).
    parts.append('<h2 id="html-limits">HTML display limits and truncation</h2>')
    parts.append(
        f'<p class="note" id="html-limits-note">HTML tables are limited to the first '
        f"{int(max_rows)} row(s) per table; significant-gene lists to the first "
        f"{int(max_gene_list)} gene(s); integrity problem lists to the first "
        f"{int(max_problem_rows)} item(s). Full data remain in compare_report.json "
        f"and the TSV exports.</p>"
    )
    if truncations:
        parts.append('<ul id="html-truncation-list">')
        for item in truncations:
            parts.append(
                f"<li><strong>{_e(item.get('table'))}</strong>: shown "
                f"{_e(item.get('shown_rows'))} of {_e(item.get('total_rows'))} "
                f"(omitted {_e(item.get('omitted_rows'))}, limit "
                f"{_e(item.get('max_rows'))}; full: "
                f"<code>{_e(item.get('full_file') or 'compare_report.json')}</code>)</li>"
            )
        parts.append("</ul>")
    else:
        parts.append(
            '<p class="muted" id="html-truncation-none">No HTML tables/lists were truncated.</p>'
        )

    # Notes / files
    parts.append('<h2 id="notes">Limitations and notes</h2><ul>')
    for note in r.get("limitations", []) + effects.get("notes", []):
        parts.append(f"<li>{html.escape(str(note))}</li>")
    parts.append("</ul>")
    parts.append('<h2 id="files">Output files</h2><ul>')
    for name in r.get("files", []):
        parts.append(f"<li><code>{html.escape(str(name))}</code></li>")
    parts.append("</ul>")
    parts.append("</main></body></html>\n")
    return "".join(parts)
