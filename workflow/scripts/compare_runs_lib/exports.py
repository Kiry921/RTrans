"""TSV row builders and export writers for comparison reports."""

from __future__ import annotations

from pathlib import Path

from rtrans_core.hashing import sha256_file

from report_redaction import RedactionContext, normalize_redaction_config

from .constants import (
    COMPARE_EXPORT_MANIFEST_KIND,
    DEFAULT_HTML_GENE_LIST_ROWS,
    DEFAULT_HTML_MAX_ROWS,
    DEFAULT_HTML_PROBLEM_ROWS,
)
from .errors import CompareError
from .html import render_html
from .serialization import (
    _json_equal,
    _write_json_stream_atomic,
    _write_text_atomic,
    _write_tsv_stream_atomic,
)


METADATA_COLUMNS = ["section", "path", "change", "value_a", "value_b", "note"]


def _build_metadata_rows(report: dict) -> list:
    rows = []

    def add(section, path, change, a=None, b=None, note=""):
        rows.append(
            {
                "section": section,
                "path": str(path),
                "change": change,
                "value_a": a,
                "value_b": b,
                "note": note,
            }
        )

    diffs = report["differences"]
    cfg = diffs["config"]
    for d in cfg["resolved_config_diff"]:
        add("config", d["path"], d["change"], d.get("a"), d.get("b"))
    if not cfg["resolved_config_sha256"]["equal"]:
        add(
            "config",
            "resolved_config_sha256",
            "changed",
            cfg["resolved_config_sha256"]["a"],
            cfg["resolved_config_sha256"]["b"],
        )
    if not cfg["resolved_config_content_sha256"]["equal"]:
        add(
            "config",
            "resolved_config_content_sha256",
            "changed",
            cfg["resolved_config_content_sha256"]["a"],
            cfg["resolved_config_content_sha256"]["b"],
        )
    for entry in cfg["config_sources"]["added"]:
        add("config", f"config_sources[{entry.get('path')}]", "added", None, entry)
    for entry in cfg["config_sources"]["removed"]:
        add("config", f"config_sources[{entry.get('path')}]", "removed", entry, None)
    for item in cfg["config_sources"]["changed_entries"]:
        add("config", f"config_sources[{item['path']}]", "changed", item["a"], item["b"])

    def add_input_rows(section, diff):
        for entry in diff.get("added", []):
            add(section, f"{entry.get('role')}:{entry.get('path')}", "added", None, entry)
        for entry in diff.get("removed", []):
            add(section, f"{entry.get('role')}:{entry.get('path')}", "removed", entry, None)
        for item in diff.get("changed", []):
            base = f"{item.get('role')}:{item.get('path')}"
            for cf in item.get("changed_fields", []):
                add(section, f"{base}.{cf['field']}", "changed", cf.get("a"), cf.get("b"))

    samples = diffs["samples"]
    add_input_rows("samples", samples["input"])
    content = samples["content"]
    if content["compared"]:
        for col in content["columns"]["added_in_b"]:
            add("samples", f"columns[{col}]", "added", None, col)
        for col in content["columns"]["removed_from_a"]:
            add("samples", f"columns[{col}]", "removed", col, None)
        for sid in content["rows"]["added_in_b"]:
            add("samples", f"rows[{sid}]", "added", None, sid)
        for sid in content["rows"]["removed_from_a"]:
            add("samples", f"rows[{sid}]", "removed", sid, None)
        for cell in content["changed_cells"]["cells"]:
            add(
                "samples",
                f"cells[{cell['sample_id']}.{cell['column']}]",
                "changed",
                cell.get("a"),
                cell.get("b"),
            )
    else:
        add(
            "samples",
            "content",
            "unavailable",
            content.get("status_a"),
            content.get("status_b"),
            content.get("reason") or "",
        )

    add_input_rows("inputs", diffs["inputs"])

    design = diffs["design"]
    for slug, model in sorted(design["models"].items()):
        if not model["present_a"]:
            add("design", f"models[{slug}]", "added", None, slug)
            continue
        if not model["present_b"]:
            add("design", f"models[{slug}]", "removed", slug, None)
            continue
        if not _json_equal(model["manifest_status_a"], model["manifest_status_b"]):
            add(
                "design",
                f"models[{slug}].manifest_status",
                "changed",
                model["manifest_status_a"],
                model["manifest_status_b"],
                f"A: {model.get('manifest_reason_a')}; B: {model.get('manifest_reason_b')}",
            )
        for d in model["changed_fields"]:
            add("design", f"models[{slug}].{d['path']}", d["change"], d.get("a"), d.get("b"))
        for key in model["methods_only_a"]:
            add("design", f"models[{slug}].methods[{key}]", "removed", key, None)
        for key in model["methods_only_b"]:
            add("design", f"models[{slug}].methods[{key}]", "added", None, key)
        for side_key in ("a", "b"):
            legacy = model.get(f"legacy_de_{side_key}")
            if legacy and legacy.get("present"):
                add(
                    "design",
                    f"models[{slug}].legacy_de_{side_key}.present",
                    "info",
                    legacy.get("compared"),
                    legacy.get("on_disk_status"),
                    legacy.get("reason", ""),
                )
    plan = design["analysis_plan"]
    if not plan["sha256"]["equal"]:
        add("design", "analysis_plan.sha256", "changed", plan["sha256"]["a"], plan["sha256"]["b"])
    if not plan["schema_version"]["equal"]:
        add(
            "design",
            "analysis_plan.schema_version",
            "changed",
            plan["schema_version"]["a"],
            plan["schema_version"]["b"],
        )
    for step in plan["enabled_steps"]["added_in_b"]:
        add("design", f"analysis_plan.enabled_steps[{step}]", "added", None, step)
    for step in plan["enabled_steps"]["removed_from_a"]:
        add("design", f"analysis_plan.enabled_steps[{step}]", "removed", step, None)
    for d in (
        plan["skip_reasons_diff"]
        + plan["model_manifests_diff"]
        + plan["top_manifests_diff"]
        + plan["reports_diff"]
    ):
        add("design", d["path"], d["change"], d.get("a"), d.get("b"))

    software = diffs["software"]
    for d in software["git"]["diff"]:
        add("software", d["path"], d["change"], d.get("a"), d.get("b"))
    for d in software["environment"]["lock"]["diff"]:
        add("software", d["path"], d["change"], d.get("a"), d.get("b"))
    for d in software["environment"]["runtime"]["diff"]:
        add("software", d["path"], d["change"], d.get("a"), d.get("b"))
    for d in software["environment"]["packages"]["diff"]:
        add("software", d["path"], d["change"], d.get("a"), d.get("b"))
    for entry in software["workflow"]["files"]["added_in_b"]:
        add("software", f"workflow.files[{entry.get('path')}]", "added", None, entry)
    for entry in software["workflow"]["files"]["removed_from_a"]:
        add("software", f"workflow.files[{entry.get('path')}]", "removed", entry, None)
    for item in software["workflow"]["files"]["changed"]:
        add("software", f"workflow.files[{item['path']}]", "changed", item["a"], item["b"])
    if not software["workflow"]["sha256"]["equal"]:
        add(
            "software",
            "workflow.sha256",
            "changed",
            software["workflow"]["sha256"]["a"],
            software["workflow"]["sha256"]["b"],
        )
    for d in software["annotation_versions"]["diff"]:
        add("software", d["path"], d["change"], d.get("a"), d.get("b"))
    if not software["experiment_fingerprint"]["equal"]:
        add(
            "software",
            "experiment_fingerprint",
            "changed",
            software["experiment_fingerprint"]["a"],
            software["experiment_fingerprint"]["b"],
        )
    for d in software["experiment_fingerprint"]["components_diff"]:
        add("software", d["path"], d["change"], d.get("a"), d.get("b"))

    res = diffs["resources"]
    for d in res["config_resources"]["diff"]:
        add("resources", d["path"], d["change"], d.get("a"), d.get("b"))
    for d in res["system_parameters"]["diff"]:
        add("resources", d["path"], d["change"], d.get("a"), d.get("b"))
    for d in res["plan_resources"]["diff"]:
        add("resources", d["path"], d["change"], d.get("a"), d.get("b"))
    if res["plan_resources"]["comparison_status"] != "compared":
        add(
            "resources",
            "plan_resources",
            "unavailable",
            res["plan_snapshot"]["a"]["status"],
            res["plan_snapshot"]["b"]["status"],
            res["plan_resources"].get("reason") or "",
        )
    for d in res["wikipathways"]["diff"]:
        add("resources", d["path"], d["change"], d.get("a"), d.get("b"))
    for d in res["profile_sources"]["diff"]:
        add("resources", d["path"], d["change"], d.get("a"), d.get("b"))

    art = diffs["artifacts"]
    for entry in art["recorded"]["added_in_b"]:
        add("artifacts", entry["path"], "added", None, entry)
    for entry in art["recorded"]["removed_from_a"]:
        add("artifacts", entry["path"], "removed", entry, None)
    for item in art["recorded"]["changed"]:
        add("artifacts", item["path"], "changed", item["a"], item["b"], item["change_kind"])
    for side_key in ("a", "b"):
        disk = art["on_disk"][side_key]
        if not disk["ok"]:
            for item in disk["unverified_paths"]:
                add(
                    "artifacts",
                    f"on_disk.{side_key.upper()}:{item['path']}",
                    "integrity_" + str(item["status"]),
                    item.get("recorded_size"),
                    item.get("actual_size"),
                    f"recorded_sha256={item.get('recorded_sha256')}",
                )

    warn = diffs["warnings"]
    for item in warn["warnings"]["added"]:
        entry = item["entry"]
        add(
            "warnings",
            f"warnings[{entry.get('code')}]",
            "added",
            None,
            entry,
            f"count={item['count']}",
        )
    for item in warn["warnings"]["removed"]:
        entry = item["entry"]
        add(
            "warnings",
            f"warnings[{entry.get('code')}]",
            "removed",
            entry,
            None,
            f"count={item['count']}",
        )
    for item in warn["warnings_by_code"]["diff"]:
        add("warnings", f"warnings_by_code[{item['key']}]", "changed", item.get("a"), item.get("b"))
    for item in warn["fallbacks"]["added"]:
        entry = item["entry"]
        add(
            "warnings",
            f"fallbacks[{entry.get('code')}]",
            "added",
            None,
            entry,
            f"count={item['count']}",
        )
    for item in warn["fallbacks"]["removed"]:
        entry = item["entry"]
        add(
            "warnings",
            f"fallbacks[{entry.get('code')}]",
            "removed",
            entry,
            None,
            f"count={item['count']}",
        )
    for d in warn["skip_reasons"]["diff"] + warn["validation"]["diff"]:
        add("warnings", d["path"], d["change"], d.get("a"), d.get("b"))

    tim = diffs["timings"]
    ts = tim["timestamps"]
    add(
        "timings",
        "timestamps.started_at",
        "changed" if ts["a"]["started_at"] != ts["b"]["started_at"] else "same",
        ts["a"]["started_at"],
        ts["b"]["started_at"],
        tim["note"],
    )
    add(
        "timings",
        "timestamps.completed_at",
        "changed" if ts["a"]["completed_at"] != ts["b"]["completed_at"] else "same",
        ts["a"]["completed_at"],
        ts["b"]["completed_at"],
        "",
    )
    el = ts["elapsed"]
    add(
        "timings",
        "timestamps.elapsed_seconds",
        "changed" if el.get("delta_seconds") not in (0, 0.0, None) else "same",
        el.get("a"),
        el.get("b"),
        f"delta_seconds={el.get('delta_seconds')}; faster={el.get('faster')}; ratio_b_over_a={el.get('ratio_b_over_a')}",
    )
    mg = tim["manifest_generation"]
    add(
        "timings",
        "manifest_generation_seconds",
        "changed" if mg.get("delta_seconds") not in (0, 0.0, None) else "same",
        mg.get("a"),
        mg.get("b"),
        f"delta_seconds={mg.get('delta_seconds')}; faster={mg.get('faster')}",
    )
    sm = tim["snakemake"]
    for rule in sm["rules_added_in_b"]:
        add("timings", f"snakemake.rules[{rule}]", "added", None, sm["rules"][rule])
    for rule in sm["rules_removed_from_a"]:
        add("timings", f"snakemake.rules[{rule}]", "removed", sm["rules"][rule], None)
    for rule in sm["rules_changed"]:
        e = sm["rules"][rule]
        add(
            "timings",
            f"snakemake.rules[{rule}]",
            "changed",
            e.get("total_seconds_a"),
            e.get("total_seconds_b"),
            f"direction={e.get('direction')}; delta_seconds={e.get('delta_seconds')}; "
            f"job_count_delta={e.get('job_count_delta')}",
        )
    return rows


EFFECT_COLUMNS = [
    "comparison_id",
    "scope",
    "model_slug",
    "method_key_a",
    "method_key_b",
    "status",
    "compatible",
    "incompatibility_reasons",
    "unavailable_reasons",
    "warnings",
    "n_genes_a",
    "n_genes_b",
    "n_shared_genes",
    "n_genes_only_a",
    "n_genes_only_b",
    "n_shared_finite_log2fc",
    "pearson",
    "pearson_status",
    "spearman",
    "spearman_status",
    "sign_agreement",
    "sign_disagreement",
    "sign_disagreement_thresholded",
    "n_lfc_changed",
    "n_padj_changed",
    "estimates_identical",
    "significance_available",
    "n_significant_a",
    "n_significant_b",
    "n_gained_significant",
    "n_lost_significant",
    "descriptive_n_above_lfc_a",
    "descriptive_n_above_lfc_b",
    "descriptive_n_gained_above_lfc",
    "descriptive_n_lost_above_lfc",
    "detail",
]


def _build_effect_rows(report: dict) -> list:
    rows = []
    for c in report["effects"]["comparisons"]:
        tables = c.get("tables") or {}
        corr = tables.get("correlations") or {}
        sign = tables.get("sign") or {}
        est = tables.get("estimate_changes") or {}
        sig = tables.get("significance") or {}
        desc = sig.get("descriptive_threshold_only") or {}
        rows.append(
            {
                "comparison_id": c["comparison_id"],
                "scope": c["scope"],
                "model_slug": c["model_slug"],
                "method_key_a": c.get("method_key_a"),
                "method_key_b": c.get("method_key_b"),
                "status": c["status"],
                "compatible": c.get("compatible"),
                "incompatibility_reasons": ";".join(c.get("incompatibility_reasons") or []),
                "unavailable_reasons": ";".join(c.get("unavailable_reasons") or []),
                "warnings": ";".join(w.get("code") or "" for w in (c.get("warnings") or [])),
                "n_genes_a": tables.get("n_genes_a"),
                "n_genes_b": tables.get("n_genes_b"),
                "n_shared_genes": tables.get("n_shared_genes"),
                "n_genes_only_a": tables.get("n_genes_only_a"),
                "n_genes_only_b": tables.get("n_genes_only_b"),
                "n_shared_finite_log2fc": tables.get("n_shared_finite_log2fc"),
                "pearson": corr.get("pearson"),
                "pearson_status": corr.get("pearson_status"),
                "spearman": corr.get("spearman"),
                "spearman_status": corr.get("spearman_status"),
                "sign_agreement": sign.get("agreement"),
                "sign_disagreement": sign.get("disagreement"),
                "sign_disagreement_thresholded": sign.get("disagreement_thresholded"),
                "n_lfc_changed": est.get("n_lfc_changed"),
                "n_padj_changed": est.get("n_padj_changed"),
                "estimates_identical": est.get("estimates_identical"),
                "significance_available": sig.get("available"),
                "n_significant_a": sig.get("n_significant_a"),
                "n_significant_b": sig.get("n_significant_b"),
                "n_gained_significant": sig.get("n_gained_significant"),
                "n_lost_significant": sig.get("n_lost_significant"),
                "descriptive_n_above_lfc_a": desc.get("n_above_lfc_a"),
                "descriptive_n_above_lfc_b": desc.get("n_above_lfc_b"),
                "descriptive_n_gained_above_lfc": desc.get("n_gained_above_lfc"),
                "descriptive_n_lost_above_lfc": desc.get("n_lost_above_lfc"),
                "detail": c.get("detail"),
            }
        )
    return rows


GENE_COLUMNS = [
    "comparison_id",
    "model_slug",
    "method_key_a",
    "method_key_b",
    "gene_id",
    "presence",
    "category",
    "lfc_a",
    "lfc_b",
    "lfc_diff",
    "padj_a",
    "padj_b",
    "sig_a",
    "sig_b",
    "threshold_hit_a",
    "threshold_hit_b",
    "opposite_sign",
]


def _build_gene_rows(meta_rows: list) -> list:
    return [{col: row.get(col) for col in GENE_COLUMNS} for row in meta_rows]


def _redact_compare_report(report, ctx):
    """Redact sample/clinical fields in a comparison report (returns copy)."""
    if not ctx.enabled:
        return report
    out = ctx.redact_obj(report)
    diffs = out.get("differences") if isinstance(out, dict) else None
    samples = (diffs or {}).get("samples") if isinstance(diffs, dict) else None
    content = (samples or {}).get("content") if isinstance(samples, dict) else None
    if isinstance(content, dict):
        for key in (
            "added_samples",
            "removed_samples",
            "common_samples",
            "sample_ids_a",
            "sample_ids_b",
            "only_in_a",
            "only_in_b",
        ):
            val = content.get(key)
            if isinstance(val, list):
                content[key] = [
                    ctx.redact_column_value(v, "Sample names") if isinstance(v, str) else v
                    for v in val
                ]
        cc = content.get("changed_cells")
        if isinstance(cc, dict) and isinstance(cc.get("cells"), list):
            for cell in cc["cells"]:
                if not isinstance(cell, dict):
                    continue
                col = cell.get("column")
                if col is None:
                    continue
                if ctx.column_mode(col) is not None:
                    cell["a"] = ctx.redact_column_value(cell.get("a"), col)
                    cell["b"] = ctx.redact_column_value(cell.get("b"), col)
                else:
                    if isinstance(cell.get("a"), str):
                        cell["a"] = ctx.redact_free_text_scalar(cell["a"])
                    if isinstance(cell.get("b"), str):
                        cell["b"] = ctx.redact_free_text_scalar(cell["b"])
    return out


def write_comparison_outputs(
    result: dict,
    out_dir,
    *,
    overwrite: bool = False,
    html_max_rows: int = DEFAULT_HTML_MAX_ROWS,
    html_max_gene_list: int = DEFAULT_HTML_GENE_LIST_ROWS,
    html_max_problem_rows: int = DEFAULT_HTML_PROBLEM_ROWS,
    max_gene_rows: int | None = None,
    redaction: dict | None = None,
    redact: bool = False,
    share: bool = False,
) -> dict:
    """Write JSON/TSV/HTML/manifest exports to out_dir and return file info.

    TSV rows and JSON are streamed/copied shallowly to avoid duplicating huge
    tables in memory.  ``max_gene_rows`` optionally caps
    ``effect_gene_changes.tsv``; every cap/truncation is recorded explicitly in
    the manifest, report limits and visible HTML notes.
    """
    report = result["report"]
    policy = normalize_redaction_config(redaction or {}, share=share, redact=redact)
    redaction_ctx = RedactionContext(policy)
    out = Path(out_dir).expanduser()
    if not out.is_absolute():
        out = Path.cwd() / out
    if out.exists():
        if not out.is_dir():
            raise CompareError(f"output path exists and is not a directory: {out}")
        if any(out.iterdir()) and not overwrite:
            raise CompareError(
                f"output directory {out} is not empty; pass --overwrite to overwrite comparison files"
            )
    out.mkdir(parents=True, exist_ok=True)
    if max_gene_rows is not None and int(max_gene_rows) < 0:
        raise CompareError("max_gene_rows must be >= 0 or None")

    if redaction_ctx.enabled:
        report = _redact_compare_report(report, redaction_ctx)
        metadata_rows = redaction_ctx.redact_obj(_build_metadata_rows(report))
        effect_rows = redaction_ctx.redact_obj(_build_effect_rows(report))
        gene_rows_source = redaction_ctx.redact_obj(result.get("gene_rows") or [])
    else:
        metadata_rows = result["metadata_rows"]
        effect_rows = result["effect_rows"]
        gene_rows_source = result.get("gene_rows") or []
    gene_total = len(gene_rows_source)
    gene_limit = None if max_gene_rows is None else int(max_gene_rows)
    gene_written = gene_total if gene_limit is None else min(gene_total, gene_limit)
    gene_truncated = gene_written < gene_total

    def _gene_iter():
        if gene_limit is None:
            yield from gene_rows_source
        else:
            for idx in range(gene_written):
                yield gene_rows_source[idx]

    _write_tsv_stream_atomic(out / "metadata_diff.tsv", METADATA_COLUMNS, metadata_rows)
    _write_tsv_stream_atomic(out / "effect_comparisons.tsv", EFFECT_COLUMNS, effect_rows)
    _write_tsv_stream_atomic(out / "effect_gene_changes.tsv", GENE_COLUMNS, _gene_iter())

    export_report = dict(report)
    export_limits = dict(report.get("limits") or {})
    if redaction_ctx.enabled:
        export_report["redaction"] = redaction_ctx.metadata()
    export_limits.update(
        {
            "html_diff_table_max_rows": int(html_max_rows),
            "html_gene_list_max_rows": int(html_max_gene_list),
            "html_problem_rows": int(html_max_problem_rows),
            "effect_gene_rows_total": int(gene_total),
            "effect_gene_rows_written": int(gene_written),
            "effect_gene_rows_limit": gene_limit,
            "effect_gene_rows_truncated": bool(gene_truncated),
            "report_json": "full",
            "tsv_export": "streamed_rows",
        }
    )
    export_report["limits"] = export_limits
    export_report["export"] = {
        "directory": str(out),
        "format": "rtrans-compare-v1",
        "notes": "Full machine-readable report; TSV tables contain flat metadata/effect/gene rows "
        "(effect_gene_changes.tsv is row-capped only when explicitly requested).",
    }
    html_truncations = []
    if gene_truncated:
        assert gene_limit is not None
        html_truncations.append(
            {
                "kind": "tsv_row_cap",
                "table": "effect_gene_changes.tsv",
                "total_rows": int(gene_total),
                "shown_rows": int(gene_written),
                "omitted_rows": int(gene_total - gene_written),
                "max_rows": int(gene_limit),
                "full_file": "source DE tables",
            }
        )
    if redaction_ctx.enabled:
        export_report["redaction"] = redaction_ctx.metadata()
    html_text = render_html(
        export_report,
        max_rows=html_max_rows,
        max_gene_list=html_max_gene_list,
        max_problem_rows=html_max_problem_rows,
        truncation_log=html_truncations,
    )
    if redaction_ctx.enabled:
        html_text = redaction_ctx.redact_html(html_text)
        export_report["redaction"] = redaction_ctx.metadata()
    _write_json_stream_atomic(out / "compare_report.json", export_report)
    _write_text_atomic(out / "compare_report.html", html_text)

    listed = [
        "compare_report.json",
        "metadata_diff.tsv",
        "effect_comparisons.tsv",
        "effect_gene_changes.tsv",
        "compare_report.html",
    ]
    file_sizes = {}
    file_sha = {}
    for name in listed:
        path = out / name
        file_sizes[name] = path.stat().st_size
        file_sha[name] = sha256_file(path)
    gene_truncation = {
        "file": "effect_gene_changes.tsv",
        "total_rows": int(gene_total),
        "rows_written": int(gene_written),
        "omitted_rows": int(gene_total - gene_written),
        "max_rows": gene_limit,
        "truncated": bool(gene_truncated),
    }
    manifest = {
        "schema_version": 1,
        "kind": COMPARE_EXPORT_MANIFEST_KIND,
        "generated_at": report.get("generated_at"),
        "status": report.get("status"),
        "runs": {
            "a": {
                "run_id": report["runs"]["a"].get("run_id"),
                "manifest_path": report["runs"]["a"].get("manifest_path"),
                "experiment_fingerprint": report["runs"]["a"].get("experiment_fingerprint"),
            },
            "b": {
                "run_id": report["runs"]["b"].get("run_id"),
                "manifest_path": report["runs"]["b"].get("manifest_path"),
                "experiment_fingerprint": report["runs"]["b"].get("experiment_fingerprint"),
            },
        },
        "thresholds": report.get("thresholds"),
        "summary": report.get("summary"),
        "files": listed,
        "file_sizes": file_sizes,
        "file_sha256": file_sha,
        "redaction": redaction_ctx.metadata(),
        "limits": {
            "html_diff_table_max_rows": int(html_max_rows),
            "html_gene_list_max_rows": int(html_max_gene_list),
            "html_problem_rows": int(html_max_problem_rows),
            "effect_gene_rows_total": int(gene_total),
            "effect_gene_rows_written": int(gene_written),
            "effect_gene_rows_limit": gene_limit,
            "report_json": "full",
            "tsv_export": "streamed_rows",
        },
        "truncation": {
            "effect_gene_changes": gene_truncation,
            "html": html_truncations,
            "any_truncated": bool(gene_truncated or html_truncations),
        },
        "manifest_generator": "workflow/scripts/compare_runs.py",
    }
    _write_json_stream_atomic(out / "compare_manifest.json", manifest)
    return {
        "out_dir": str(out),
        "files": {
            **file_sizes,
            "compare_manifest.json": (out / "compare_manifest.json").stat().st_size,
        },
        "manifest": manifest,
        "report": export_report,
    }
