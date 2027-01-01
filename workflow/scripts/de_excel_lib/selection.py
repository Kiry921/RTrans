"""Custom gene selection and ordering for de_excel (issue #86)."""

from __future__ import annotations

import csv
import hashlib
import io
from pathlib import Path

from .constants import GENE_SELECTION_POLICY, MAX_REPORTED_CAPPED_IDS


class GeneSelectionError(ValueError):
    """Raised for invalid/ambiguous gene selection configuration or files."""


def _trim(value):
    if value is None:
        return ""
    return str(value).strip().strip('"')


def resolve_selection_path(raw, root=None):
    p = Path(str(raw).strip())
    if not p.is_absolute():
        base = Path(root) if root is not None else Path.cwd()
        p = base / p
    return p


def _parse_order_file(raw, root=None):
    path = resolve_selection_path(raw, root)
    if not path.exists():
        raise GeneSelectionError(f"`de_excel.gene_order_file` not found: {path}")
    if not path.is_file():
        raise GeneSelectionError(f"`de_excel.gene_order_file` is not a file: {path}")
    data = path.read_bytes()
    sha = hashlib.sha256(data).hexdigest()
    suffix = path.suffix.lower()
    if suffix == ".csv":
        delimiter = ","
        fmt = "csv"
    elif suffix in (".tsv", ".tab", ".txt", ""):
        delimiter = "\t"
        fmt = "tsv"
    else:
        raise GeneSelectionError(
            f"`de_excel.gene_order_file` format not supported for {path.name}: "
            "expected TSV (.tsv/.tab/.txt) or CSV (.csv)"
        )
    try:
        text = data.decode("utf-8-sig")
    except UnicodeDecodeError as exc:
        raise GeneSelectionError(
            f"`de_excel.gene_order_file` is not valid UTF-8: {path}: {exc}"
        ) from exc
    warnings = []
    try:
        raw_rows = [list(r) for r in csv.reader(io.StringIO(text), delimiter=delimiter)]
    except csv.Error as exc:
        raise GeneSelectionError(
            f"`de_excel.gene_order_file` cannot be parsed as {fmt.upper()}: {path}: {exc}"
        ) from exc
    if not raw_rows:
        raise GeneSelectionError(f"`de_excel.gene_order_file` is empty: {path}")
    header = [_trim(h) for h in raw_rows[0]]
    if not header or all(not h for h in header):
        raise GeneSelectionError(f"`de_excel.gene_order_file` has an empty header: {path}")
    if len(set(header)) != len(header):
        raise GeneSelectionError(
            f"`de_excel.gene_order_file` has duplicate column names: {path}: {header}"
        )
    if "gene_id" not in header:
        raise GeneSelectionError(
            f"`de_excel.gene_order_file` must contain an explicit `gene_id` column: "
            f"{path} (got columns: {', '.join(header) or '<none>'})"
        )
    known = {"gene_id", "action", "order"}
    extra = [h for h in header if h not in known]
    if extra:
        warnings.append(
            {
                "code": "gene_order_file_extra_columns",
                "severity": "info",
                "message": (
                    f"gene_order_file {path.name}: ignored unsupported column(s): "
                    + ", ".join(extra)
                ),
                "details": {"path": str(path), "extra_columns": extra},
            }
        )
    gi = header.index("gene_id")
    ai = header.index("action") if "action" in header else None
    oi = header.index("order") if "order" in header else None
    rows = []
    seen_genes = {}
    seen_orders = {}
    data_row_index = 0
    for raw_index, raw in enumerate(raw_rows[1:], start=2):
        if not raw or all(_trim(c) == "" for c in raw):
            continue
        data_row_index += 1
        if len(raw) > len(header) and any(_trim(c) != "" for c in raw[len(header) :]):
            raise GeneSelectionError(
                f"`de_excel.gene_order_file` row {raw_index} has more fields than "
                f"the header ({len(raw)} > {len(header)}): {path.name}"
            )
        row = list(raw) + [""] * max(0, len(header) - len(raw))
        gid = _trim(row[gi])
        if not gid:
            raise GeneSelectionError(
                f"`de_excel.gene_order_file` empty gene_id at row {raw_index}: {path.name}"
            )
        if gid in seen_genes:
            raise GeneSelectionError(
                f"`de_excel.gene_order_file` duplicate gene_id {gid!r} at rows "
                f"{seen_genes[gid]} and {raw_index}: {path.name}"
            )
        seen_genes[gid] = raw_index
        if ai is not None:
            action_raw = _trim(row[ai]).lower()
            if action_raw not in ("include", "exclude"):
                raise GeneSelectionError(
                    f"`de_excel.gene_order_file` invalid action {row[ai]!r} for "
                    f"gene_id {gid!r} at row {raw_index} (expected include/exclude): "
                    f"{path.name}"
                )
            action = action_raw
        else:
            action = "include"
        if oi is not None:
            order_raw = _trim(row[oi])
            if not order_raw:
                raise GeneSelectionError(
                    f"`de_excel.gene_order_file` empty order for gene_id {gid!r} "
                    f"at row {raw_index}: {path.name}"
                )
            try:
                order_val = int(order_raw)
            except ValueError as exc:
                raise GeneSelectionError(
                    f"`de_excel.gene_order_file` order must be a positive integer "
                    f"for gene_id {gid!r} at row {raw_index}, got {order_raw!r}: {path.name}"
                ) from exc
            if order_val < 1 or str(order_val) != order_raw:
                raise GeneSelectionError(
                    f"`de_excel.gene_order_file` order must be a positive integer "
                    f"for gene_id {gid!r} at row {raw_index}, got {order_raw!r}: {path.name}"
                )
            if order_val in seen_orders:
                raise GeneSelectionError(
                    f"`de_excel.gene_order_file` duplicate order value {order_val} "
                    f"for gene_id {gid!r} at row {raw_index} (already used by "
                    f"{seen_orders[order_val]!r}): {path.name}"
                )
            seen_orders[order_val] = gid
        else:
            order_val = data_row_index
        rows.append(
            {
                "gene_id": gid,
                "action": action,
                "order": order_val,
                "row": raw_index,
            }
        )
    if not rows:
        raise GeneSelectionError(f"`de_excel.gene_order_file` has no data rows: {path}")
    file_include = [r["gene_id"] for r in rows if r["action"] == "include"]
    file_exclude = [r["gene_id"] for r in rows if r["action"] == "exclude"]
    return {
        "configured_path": str(raw),
        "path": str(path),
        "sha256": sha,
        "size_bytes": len(data),
        "format": fmt,
        "columns": header,
        "extra_columns": extra,
        "n_rows": len(rows),
        "n_include": len(file_include),
        "n_exclude": len(file_exclude),
        "rows": rows,
        "warnings": warnings,
    }


def load_gene_selection(options, root=None):
    """Load/normalize gene selection options and optional order file.

    Raises :class:`GeneSelectionError` (ValueError) on invalid configuration,
    duplicate gene IDs, include/exclude conflicts or malformed selection files.
    """
    options = options or {}
    include_cfg = list(options.get("include_genes") or [])
    exclude_cfg = list(options.get("exclude_genes") or [])
    for key, values in (("include_genes", include_cfg), ("exclude_genes", exclude_cfg)):
        seen = set()
        for item in values:
            if not isinstance(item, str) or not item.strip():
                raise GeneSelectionError(
                    f"`de_excel.{key}` entries must be non-empty gene ID strings"
                )
            if item.strip() in seen:
                raise GeneSelectionError(
                    f"`de_excel.{key}` contains duplicate gene ID {item.strip()!r}"
                )
            seen.add(item.strip())
    overlap = sorted(set(include_cfg) & set(exclude_cfg))
    if overlap:
        raise GeneSelectionError(
            "`de_excel.include_genes` and `de_excel.exclude_genes` conflict for "
            f"gene ID(s): {', '.join(overlap)}"
        )
    order_raw = options.get("gene_order_file")
    order_file = None
    warnings = []
    file_include = []
    file_exclude = []
    if order_raw is not None:
        if not isinstance(order_raw, str) or not order_raw.strip():
            raise GeneSelectionError(
                "`de_excel.gene_order_file` must be a non-empty string or null"
            )
        order_raw = order_raw.strip()
        order_file = _parse_order_file(order_raw, root=root)
        warnings.extend(order_file["warnings"])
        ordered_rows = sorted(order_file["rows"], key=lambda r: (r["order"], r["row"]))
        for row in ordered_rows:
            if row["action"] == "include":
                file_include.append(row["gene_id"])
            else:
                file_exclude.append(row["gene_id"])
    file_include_set = set(file_include)
    file_exclude_set = set(file_exclude)
    include_order = []
    seen_include = set()
    for gid in file_include + [g.strip() for g in include_cfg]:
        if gid in seen_include:
            if gid in file_include_set and gid in set(g.strip() for g in include_cfg):
                raise GeneSelectionError(
                    f"gene_id {gid!r} is included more than once "
                    "(include_genes and gene_order_file)"
                )
            raise GeneSelectionError(f"duplicate included gene_id {gid!r}")
        seen_include.add(gid)
        include_order.append(gid)
    exclude_order = []
    seen_exclude = set()
    cfg_exclude_set = set(g.strip() for g in exclude_cfg)
    for gid in file_exclude + [g.strip() for g in exclude_cfg]:
        if gid in seen_exclude:
            if gid in file_exclude_set and gid in cfg_exclude_set:
                raise GeneSelectionError(
                    f"gene_id {gid!r} is excluded more than once "
                    "(exclude_genes and gene_order_file)"
                )
            raise GeneSelectionError(f"duplicate excluded gene_id {gid!r}")
        seen_exclude.add(gid)
        exclude_order.append(gid)
    conflict = sorted(seen_include & seen_exclude)
    if conflict:
        raise GeneSelectionError(
            "gene_id(s) included and excluded simultaneously: " + ", ".join(conflict)
        )
    custom_order = bool(include_order)
    rank = {gid: index + 1 for index, gid in enumerate(include_order)} if custom_order else {}
    configured = bool(include_order or exclude_order)
    return {
        "configured": configured,
        "policy": GENE_SELECTION_POLICY,
        "include_genes": list(include_cfg),
        "exclude_genes": list(exclude_cfg),
        "include_ids": include_order,
        "exclude_ids": exclude_order,
        "include_set": set(include_order),
        "exclude_set": set(exclude_order),
        "restrict_to_include": bool(include_order),
        "custom_order": custom_order,
        "order_rank": rank,
        "order_file": order_file,
        "warnings": warnings,
    }


def selection_allows(selection, gene_id):
    if not selection or not selection.get("configured"):
        return True
    if selection["restrict_to_include"] and gene_id not in selection["include_set"]:
        return False
    return gene_id not in selection["exclude_set"]


def selection_filter_rows(selection, rows, gene_getter=None):
    """Filter and optionally custom-order rows using a configured selection."""
    if gene_getter is None:
        gene_getter = lambda r: r.get("_gene_id")  # noqa: E731
    if not selection or not selection.get("configured"):
        return list(rows)
    kept = [r for r in rows if selection_allows(selection, gene_getter(r))]
    if not selection.get("custom_order"):
        return kept
    rank = selection["order_rank"]
    indexed = list(enumerate(kept))
    indexed.sort(key=lambda pair: (rank.get(gene_getter(pair[1]), 10**9), pair[0]))
    return [row for _idx, row in indexed]


def selection_select_genes(selection, genes):
    """Filter gene IDs and apply configured order (stable for unranked genes)."""
    if not selection or not selection.get("configured"):
        return list(genes)
    kept = [g for g in genes if selection_allows(selection, g)]
    if not selection.get("custom_order"):
        return kept
    rank = selection["order_rank"]
    indexed = list(enumerate(kept))
    indexed.sort(key=lambda pair: (rank.get(pair[1], 10**9), pair[0]))
    return [g for _idx, g in indexed]


def selection_select_items(selection, items, key="gene_id"):
    """Filter ordered mapping items (e.g. ranked gene dicts) by selection."""
    if not selection or not selection.get("configured"):
        return list(items)
    kept = [item for item in items if selection_allows(selection, item.get(key))]
    if not selection.get("custom_order"):
        return kept
    rank = selection["order_rank"]
    indexed = list(enumerate(kept))
    indexed.sort(key=lambda pair: (rank.get(pair[1].get(key), 10**9), pair[0]))
    return [item for _idx, item in indexed]


def selection_files_provenance(selection):
    """Return manifest provenance entries for selection files (with hashes)."""
    info = (selection or {}).get("order_file")
    if not info:
        return []
    return [
        {
            "role": "gene_order_file",
            "configured_path": info.get("configured_path"),
            "path": info.get("path"),
            "format": info.get("format"),
            "sha256": info.get("sha256"),
            "size_bytes": info.get("size_bytes"),
            "n_rows": info.get("n_rows"),
            "n_include": info.get("n_include"),
            "n_exclude": info.get("n_exclude"),
            "columns": list(info.get("columns") or []),
            "extra_columns": list(info.get("extra_columns") or []),
        }
    ]


def build_selection_report(
    selection,
    *,
    available_genes,
    capped_by_sheet=None,
    extra_warnings=None,
):
    """Build the manifest gene_selection block and derived warning entries."""
    selection = selection or load_gene_selection({})
    available = set(available_genes or [])
    include_ids = list(selection.get("include_ids") or [])
    exclude_ids = list(selection.get("exclude_ids") or [])
    exclude_set = set(exclude_ids)
    unmatched_include = [g for g in include_ids if g not in available]
    unmatched_exclude = [g for g in exclude_ids if g not in available]
    excluded_present = [g for g in exclude_ids if g in available]
    if selection.get("restrict_to_include"):
        selected_available = [g for g in include_ids if g in available and g not in exclude_set]
    else:
        selected_available = [g for g in sorted(available) if g not in exclude_set]
    capped_by_sheet = capped_by_sheet or {}
    capped_flat = []
    seen_capped = set()
    for sheet in sorted(capped_by_sheet):
        for gid in capped_by_sheet[sheet] or []:
            if gid not in seen_capped:
                seen_capped.add(gid)
                capped_flat.append(gid)
    capped_total = len(capped_flat)
    capped_reported = capped_flat[:MAX_REPORTED_CAPPED_IDS]
    warnings = list(selection.get("warnings") or [])
    if extra_warnings:
        warnings.extend(extra_warnings)
    warning_codes = [w.get("code") for w in warnings if isinstance(w, dict)]
    generated = []
    if selection.get("configured"):
        if unmatched_include:
            msg = (
                "custom gene selection: include gene ID(s) not found in this workbook's "
                "DE/expression data: " + ", ".join(unmatched_include)
            )
            w = {
                "code": "gene_selection_unmatched",
                "severity": "warning",
                "message": msg,
                "details": {"unmatched_include_ids": unmatched_include},
            }
            generated.append(w)
            warning_codes.append(w["code"])
        if unmatched_exclude:
            msg = (
                "custom gene selection: exclude gene ID(s) not found in this workbook's "
                "DE/expression data: " + ", ".join(unmatched_exclude)
            )
            w = {
                "code": "gene_selection_unmatched_exclude",
                "severity": "info",
                "message": msg,
                "details": {"unmatched_exclude_ids": unmatched_exclude},
            }
            generated.append(w)
            warning_codes.append(w["code"])
        if not selected_available:
            msg = (
                "custom gene selection matched no genes in this workbook's DE/expression "
                "data (gene-level sheets contain no selected rows)"
            )
            w = {
                "code": "gene_selection_no_matches",
                "severity": "warning",
                "message": msg,
                "details": {"available_genes": len(available)},
            }
            generated.append(w)
            warning_codes.append(w["code"])
        if capped_total:
            msg = (
                "custom gene selection: "
                f"{capped_total} selected/available gene row(s) were capped by "
                "max_genes or list limits (see capped_by_sheet)"
            )
            w = {
                "code": "gene_selection_capped",
                "severity": "info",
                "message": msg,
                "details": {"n_capped_ids": capped_total},
            }
            generated.append(w)
            warning_codes.append(w["code"])
    order_prov = selection_files_provenance(selection)
    report = {
        "configured": bool(selection.get("configured")),
        "policy": selection.get("policy") or GENE_SELECTION_POLICY,
        "include_genes": list(selection.get("include_genes") or []),
        "exclude_genes": list(selection.get("exclude_genes") or []),
        "order_file": order_prov[0] if order_prov else None,
        "restrict_to_include": bool(selection.get("restrict_to_include")),
        "custom_order": bool(selection.get("custom_order")),
        "configured_include_ids": include_ids,
        "configured_exclude_ids": exclude_ids,
        "applied": {
            "n_available_genes": len(available),
            "n_configured_include": len(include_ids),
            "n_configured_exclude": len(exclude_ids),
            "n_selected_available": len(selected_available),
            "n_excluded_present": len(excluded_present),
            "n_unmatched_include": len(unmatched_include),
            "n_unmatched_exclude": len(unmatched_exclude),
            "n_capped_ids": capped_total,
        },
        "selected_available_ids": selected_available[:MAX_REPORTED_CAPPED_IDS],
        "selected_available_truncated": len(selected_available) > MAX_REPORTED_CAPPED_IDS,
        "unmatched_ids": unmatched_include,
        "unmatched_include_ids": unmatched_include,
        "unmatched_exclude_ids": unmatched_exclude,
        "excluded_ids": excluded_present,
        "capped_ids": capped_reported,
        "capped_by_sheet": {
            sheet: list(ids or [])[:MAX_REPORTED_CAPPED_IDS]
            for sheet, ids in sorted(capped_by_sheet.items())
        },
        "capped_ids_truncated": capped_total > len(capped_reported),
        "warning_codes": warning_codes,
    }
    return report, generated, warnings + generated
