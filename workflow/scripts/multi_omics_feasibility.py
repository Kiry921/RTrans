#!/usr/bin/env python3
"""Feasibility validator for multi-omics sample alignment (issue #26).

This is a **scoping artifact**, not a multi-omics integration engine.  It
validates a small matched/unmatched fixture (or an identically structured user
directory) and produces an explicit alignment/missing-data/feature-mapping
report:

* canonical sample registry (``samples.tsv``): unique IDs, aliases, subject/
  timepoint/condition/batch metadata;
* assay metadata (``assay_metadata.tsv``) and per-assay sample sheets;
* explicit matched vs unmatched samples (alias resolution is logged; subject/
  timepoint similarity never silently matches samples);
* feature mappings (``mapped``/``ambiguous``/``unmapped``) with versions,
  candidates and target coverage;
* missing data: explicit ``NA`` is preserved and masked (no imputation and no
  zero-fill);
* provenance (``provenance.json``): source run IDs, per-assay software/
  parameters and normalized-newline SHA-256 checksums.

Design decisions and limitations are documented in
``docs/feasibility/multi_omics.md``; the fixture is described in
``tests/fixtures/multi_omics/README.md``.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import sys
from pathlib import Path

SCHEMA_VERSION = 1
KIND = "rtrans_multi_omics_feasibility"

PROVENANCE_KIND = "rtrans_multi_omics_provenance"
MAX_MASK_ENTRIES = 10000

DIAGNOSTIC_CATALOG: dict[str, dict[str, str]] = {
    "MULTIOMICS_DUPLICATE_SAMPLE_ID": {
        "severity": "error",
        "description": (
            "Duplicate sample_id in the canonical registry, duplicate assay "
            "sample ID in an assay sample sheet, or duplicated matrix sample "
            "column."
        ),
    },
    "MULTIOMICS_ALIAS_COLLISION": {
        "severity": "error",
        "description": (
            "A registered sample alias collides with another sample_id, another "
            "alias, or is empty; alias resolution is never ambiguous."
        ),
    },
    "MULTIOMICS_MISSING_SAMPLE_METADATA": {
        "severity": "error",
        "description": (
            "Required sample/assay metadata field is empty or uses 'NA' where "
            "an explicit value is required (subject, timepoint, condition, "
            "batch, platform, units, processing, ...)."
        ),
    },
    "MULTIOMICS_INVALID_ASSAY_METADATA": {
        "severity": "error",
        "description": (
            "assay_metadata.tsv is malformed: missing required columns, "
            "duplicate assay_id, or no unique reference assay (sample_sheet = "
            "samples.tsv)."
        ),
    },
    "MULTIOMICS_MISSING_ASSAY_FILE": {
        "severity": "error",
        "description": (
            "A matrix or sample-sheet file declared in assay_metadata.tsv is "
            "missing or unreadable; no silent fallback to another assay."
        ),
    },
    "MULTIOMICS_SINGLE_ASSAY": {
        "severity": "error",
        "description": (
            "Fewer than two assays are declared; multi-omics integration "
            "requires at least one additional assay."
        ),
    },
    "MULTIOMICS_INVALID_TABLE": {
        "severity": "error",
        "description": (
            "Malformed TSV table: missing/duplicate columns, ragged rows, "
            "empty or duplicate feature IDs."
        ),
    },
    "MULTIOMICS_DUPLICATE_ASSAY_SAMPLE": {
        "severity": "error",
        "description": (
            "An assay sample sheet contains an empty or duplicate "
            "assay_sample_id."
        ),
    },
    "MULTIOMICS_UNRESOLVED_SAMPLE_ID": {
        "severity": "error",
        "description": (
            "An assay sample references an rna_sample_id that is neither a "
            "canonical sample_id nor a registered alias (and is not explicit "
            "'NA'); unresolved samples are never silently matched by subject."
        ),
    },
    "MULTIOMICS_SAMPLE_METADATA_CONFLICT": {
        "severity": "error",
        "description": (
            "Matched assay sample metadata (subject_id, timepoint or condition) "
            "disagrees with the canonical sample registry."
        ),
    },
    "MULTIOMICS_DUPLICATE_SAMPLE_MAPPING": {
        "severity": "error",
        "description": (
            "Two assay samples in the same assay map to the same canonical "
            "sample (identity conflict; one-to-many mapping is not resolved "
            "silently)."
        ),
    },
    "MULTIOMICS_MATRIX_SAMPLE_MISMATCH": {
        "severity": "error",
        "description": (
            "Matrix sample columns do not match the expected sample IDs "
            "(canonical registry for the reference assay, assay_sample_id for "
            "additional assays); missing/extra columns are explicit errors."
        ),
    },
    "MULTIOMICS_INVALID_VALUE": {
        "severity": "error",
        "description": (
            "Matrix cell is empty or non-numeric/non-finite.  Only explicit "
            "'NA' is accepted as missing; values are never zero-filled or "
            "imputed."
        ),
    },
    "MULTIOMICS_NO_MATCHED_SAMPLES": {
        "severity": "error",
        "description": (
            "An assay has zero samples matched to the canonical registry; "
            "integration for that assay is unsupported without explicit "
            "matching."
        ),
    },
    "MULTIOMICS_MISSING_FEATURE_MAPPING": {
        "severity": "error",
        "description": (
            "Feature mapping file is missing/not declared for an additional "
            "assay, or a matrix feature has no mapping row; features are not "
            "silently dropped."
        ),
    },
    "MULTIOMICS_DUPLICATE_FEATURE_MAPPING": {
        "severity": "error",
        "description": "A feature has more than one mapping row.",
    },
    "MULTIOMICS_INVALID_FEATURE_MAPPING": {
        "severity": "error",
        "description": (
            "Feature mapping row is invalid: unknown status, missing version "
            "or feature type, mapped row without target, non-mapped row with a "
            "target, or target type different from the reference feature type."
        ),
    },
    "MULTIOMICS_NO_MAPPED_FEATURES": {
        "severity": "error",
        "description": (
            "No additional-assay feature maps to a feature present in the "
            "reference assay matrix; cross-assay feature linkage is empty."
        ),
    },
    "MULTIOMICS_SAMPLE_ALIAS_RESOLVED": {
        "severity": "info",
        "description": (
            "An assay rna_sample_id was resolved to a canonical sample_id via "
            "a registered alias; the resolution is recorded in the report."
        ),
    },
    "MULTIOMICS_UNMATCHED_ASSAY_SAMPLE": {
        "severity": "warning",
        "description": (
            "An assay sample has explicit 'NA' rna_sample_id and is retained as "
            "unmatched with explicit status (not silently dropped)."
        ),
    },
    "MULTIOMICS_SAMPLE_WITHOUT_ASSAY": {
        "severity": "warning",
        "description": (
            "A canonical sample has no sample in an additional assay; an "
            "explicit missing-assay mask is recorded."
        ),
    },
    "MULTIOMICS_MISSING_VALUES_PRESERVED": {
        "severity": "info",
        "description": (
            "Explicit 'NA' matrix cells were preserved and listed in the "
            "missing-data mask; no imputation and no zero-fill were applied."
        ),
    },
    "MULTIOMICS_AMBIGUOUS_FEATURE_MAPPING": {
        "severity": "warning",
        "description": (
            "A feature is marked ambiguous (one-to-many mapping); candidates "
            "are recorded and the feature is excluded from the linked set "
            "without silently choosing a target."
        ),
    },
    "MULTIOMICS_UNMAPPED_FEATURE": {
        "severity": "warning",
        "description": (
            "A feature is marked unmapped; it stays in its assay matrix with "
            "explicit status and is excluded from the linked feature set."
        ),
    },
    "MULTIOMICS_TARGET_FEATURE_ABSENT": {
        "severity": "warning",
        "description": (
            "A mapped feature targets a reference feature that is absent from "
            "the reference matrix; it is excluded from linked pairs explicitly."
        ),
    },
    "MULTIOMICS_EXTRA_FEATURE_MAPPING": {
        "severity": "warning",
        "description": (
            "A feature mapping row references a feature_id absent from the "
            "assay matrix; retained in provenance/report as extra mapping."
        ),
    },
    "MULTIOMICS_BATCH_CONDITION_CONFOUNDING": {
        "severity": "warning",
        "description": (
            "Within an assay every condition is observed in exactly one batch, "
            "so condition and batch are confounded; adjustment requires a "
            "design that separates them."
        ),
    },
    "MULTIOMICS_MISSING_PROVENANCE": {
        "severity": "error",
        "description": (
            "provenance.json is missing or cannot be parsed as JSON; "
            "reproducibility requirements are not met."
        ),
    },
    "MULTIOMICS_PROVENANCE_INCOMPLETE": {
        "severity": "error",
        "description": (
            "provenance.json lacks required fields (schema_version/kind, "
            "rna_run.run_id, per-assay entry with source_run_id/software and "
            "matching metadata) or contains invalid paths/duplicates."
        ),
    },
    "MULTIOMICS_PROVENANCE_MISSING_CHECKSUM": {
        "severity": "error",
        "description": (
            "A required data file (samples.tsv, assay_metadata.tsv, assay "
            "matrix/sample sheet/mapping) is not listed with a checksum in "
            "provenance.json files."
        ),
    },
    "MULTIOMICS_PROVENANCE_MISSING_FILE": {
        "severity": "error",
        "description": (
            "A file listed in provenance.json files does not exist on disk."
        ),
    },
    "MULTIOMICS_PROVENANCE_CHECKSUM_MISMATCH": {
        "severity": "error",
        "description": (
            "A file listed in provenance.json does not match its recorded "
            "normalized-newline SHA-256 checksum."
        ),
    },
}


def _diagnostic(diags: list, code: str, message: str, **details) -> dict:
    if code not in DIAGNOSTIC_CATALOG:  # pragma: no cover - programming guard
        raise KeyError(f"unknown multi-omics diagnostic code: {code}")
    entry = {
        "code": code,
        "severity": DIAGNOSTIC_CATALOG[code]["severity"],
        "message": message,
    }
    if details:
        entry["details"] = details
    diags.append(entry)
    return entry


def file_sha256_normalized(path) -> str:
    """SHA-256 of text content with CRLF/CR normalized to LF.

    Matches ``file_sha256(..., normalize_newlines=True)`` in
    ``workflow/scripts/config_validation.py`` so checksums are identical on
    Windows (core.autocrlf=true) and Linux checkouts.
    """
    data = Path(path).read_bytes().replace(b"\r\n", b"\n").replace(b"\r", b"\n")
    return hashlib.sha256(data).hexdigest()


def _is_na(token: str) -> bool:
    return token.strip() == "NA"


def _read_tsv(path: Path):
    if not path.is_file():
        raise FileNotFoundError(str(path))
    with open(path, "r", encoding="utf-8-sig", newline="") as fh:
        rows = [row for row in csv.reader(fh, delimiter="\t")
                if any(cell.strip() for cell in row)]
    if not rows:
        raise ValueError(f"{path.name} is empty")
    header = [cell.strip() for cell in rows[0]]
    if any(not h for h in header):
        raise ValueError(f"{path.name} has an empty column name")
    if len(set(header)) != len(header):
        raise ValueError(f"{path.name} has duplicate column names")
    data = []
    for line_no, row in enumerate(rows[1:], start=2):
        if len(row) != len(header):
            raise ValueError(
                f"{path.name}:{line_no} has {len(row)} columns, "
                f"expected {len(header)}"
            )
        data.append({h: c.strip() for h, c in zip(header, row)})
    return header, data


def _require_columns(header, required, table, diags, code) -> bool:
    missing = [c for c in required if c not in header]
    if missing:
        _diagnostic(
            diags, code,
            f"{table} is missing required column(s): {', '.join(missing)}",
            table=table, missing_columns=missing,
        )
        return False
    return True


def _safe_rel_path(value: str):
    if not isinstance(value, str) or not value.strip():
        return None
    p = Path(value)
    if p.is_absolute() or ".." in p.parts:
        return None
    return p.as_posix()


def _parse_samples_registry(path: Path, diags):
    """Parse canonical samples.tsv; return (sample_ids, registry, alias_map)."""
    sample_ids: list[str] = []
    registry: dict[str, dict] = {}
    alias_map: dict[str, str] = {}
    if not path.is_file():
        _diagnostic(
            diags, "MULTIOMICS_MISSING_SAMPLE_METADATA",
            "Canonical sample registry samples.tsv is missing.",
            table="samples.tsv",
        )
        return sample_ids, registry, alias_map
    try:
        header, rows = _read_tsv(path)
    except (OSError, ValueError, UnicodeDecodeError) as exc:
        _diagnostic(
            diags, "MULTIOMICS_INVALID_TABLE",
            f"Cannot read samples.tsv: {exc}", table="samples.tsv",
        )
        return sample_ids, registry, alias_map
    required = ["sample_id", "subject_id", "timepoint", "condition", "batch"]
    if not _require_columns(header, required, "samples.tsv", diags,
                            code="MULTIOMICS_INVALID_TABLE"):
        return sample_ids, registry, alias_map
    raw_aliases: list[tuple[str, list[str]]] = []
    for row in rows:
        sid = row.get("sample_id", "")
        if not sid or _is_na(sid):
            _diagnostic(
                diags, "MULTIOMICS_MISSING_SAMPLE_METADATA",
                "samples.tsv has an empty/NA sample_id.", table="samples.tsv",
            )
            continue
        if sid in registry:
            _diagnostic(
                diags, "MULTIOMICS_DUPLICATE_SAMPLE_ID",
                f"Duplicate sample_id in samples.tsv: {sid}",
                sample_id=sid,
            )
            continue
        missing_fields = []
        for col in ("subject_id", "timepoint", "condition", "batch"):
            val = row.get(col, "")
            if not val or _is_na(val):
                missing_fields.append(col)
        if missing_fields:
            _diagnostic(
                diags, "MULTIOMICS_MISSING_SAMPLE_METADATA",
                f"Samples {sid} lacks required metadata: "
                f"{', '.join(missing_fields)}.",
                sample_id=sid, fields=missing_fields,
            )
        aliases_raw = row.get("aliases", "")
        aliases = []
        if aliases_raw and not _is_na(aliases_raw):
            aliases = [a.strip() for a in aliases_raw.split("|") if a.strip()]
            if any(_is_na(a) for a in aliases):
                _diagnostic(
                    diags, "MULTIOMICS_ALIAS_COLLISION",
                    f"Sample {sid} lists an 'NA' alias token.",
                    sample_id=sid,
                )
                aliases = [a for a in aliases if not _is_na(a)]
        registry[sid] = {
            "sample_id": sid,
            "subject_id": row.get("subject_id", ""),
            "timepoint": row.get("timepoint", ""),
            "condition": row.get("condition", ""),
            "batch": row.get("batch", ""),
            "aliases": aliases,
        }
        sample_ids.append(sid)
        if aliases:
            raw_aliases.append((sid, aliases))

    # Alias uniqueness against all sample_ids and all aliases, including aliases
    # declared later in the file (two-pass check avoids order dependence).
    all_sample_ids = set(registry)
    alias_owner: dict[str, str] = {}
    for sid, aliases in raw_aliases:
        for alias in aliases:
            if alias in all_sample_ids:
                _diagnostic(
                    diags, "MULTIOMICS_ALIAS_COLLISION",
                    f"Alias {alias!r} of sample {sid} collides with a sample_id.",
                    sample_id=sid, alias=alias,
                )
                continue
            if alias in alias_owner:
                _diagnostic(
                    diags, "MULTIOMICS_ALIAS_COLLISION",
                    f"Alias {alias!r} is registered for both "
                    f"{alias_owner[alias]} and {sid}.",
                    alias=alias, owners=[alias_owner[alias], sid],
                )
                continue
            if alias in alias_map:
                continue
            alias_owner[alias] = sid
            alias_map[alias] = sid
    return sample_ids, registry, alias_map


def _parse_assay_metadata(path: Path, diags):
    assays: list[dict] = []
    if not path.is_file():
        _diagnostic(
            diags, "MULTIOMICS_INVALID_ASSAY_METADATA",
            "assay_metadata.tsv is missing.",
            table="assay_metadata.tsv",
        )
        return assays
    try:
        header, rows = _read_tsv(path)
    except (OSError, ValueError, UnicodeDecodeError) as exc:
        _diagnostic(
            diags, "MULTIOMICS_INVALID_ASSAY_METADATA",
            f"Cannot read assay_metadata.tsv: {exc}",
            table="assay_metadata.tsv",
        )
        return assays
    required = ["assay_id", "assay_type", "platform", "feature_type", "units",
                "processing", "batch_variable", "matrix_file", "sample_sheet",
                "mapping_file"]
    if not _require_columns(header, required, "assay_metadata.tsv", diags,
                            code="MULTIOMICS_INVALID_ASSAY_METADATA"):
        return assays
    seen = set()
    for row in rows:
        aid = row.get("assay_id", "")
        if not aid or _is_na(aid):
            _diagnostic(
                diags, "MULTIOMICS_INVALID_ASSAY_METADATA",
                "assay_metadata.tsv has an empty/NA assay_id.",
            )
            continue
        if aid in seen:
            _diagnostic(
                diags, "MULTIOMICS_INVALID_ASSAY_METADATA",
                f"Duplicate assay_id in assay_metadata.tsv: {aid}",
                assay_id=aid,
            )
            continue
        seen.add(aid)
        missing_fields = []
        for col in ("assay_type", "platform", "feature_type", "units",
                    "processing", "batch_variable", "matrix_file", "sample_sheet"):
            val = row.get(col, "")
            if not val or _is_na(val):
                missing_fields.append(col)
        if missing_fields:
            _diagnostic(
                diags, "MULTIOMICS_MISSING_SAMPLE_METADATA",
                f"Assay {aid} lacks required metadata: "
                f"{', '.join(missing_fields)}.",
                assay_id=aid, fields=missing_fields,
            )
        mapping_file = row.get("mapping_file", "")
        if mapping_file == "":
            mapping_file = "NA"
        assays.append({
            "assay_id": aid,
            "assay_type": row.get("assay_type", ""),
            "platform": row.get("platform", ""),
            "feature_type": row.get("feature_type", ""),
            "units": row.get("units", ""),
            "processing": row.get("processing", ""),
            "batch_variable": row.get("batch_variable", ""),
            "matrix_file": row.get("matrix_file", ""),
            "sample_sheet": row.get("sample_sheet", ""),
            "mapping_file": mapping_file,
        })
    reference_rows = [a for a in assays
                      if Path(a["sample_sheet"]).name == "samples.tsv"]
    if len(reference_rows) != 1:
        _diagnostic(
            diags, "MULTIOMICS_INVALID_ASSAY_METADATA",
            "assay_metadata.tsv must declare exactly one reference assay whose "
            "sample_sheet is samples.tsv; found "
            f"{len(reference_rows)}.",
            reference_candidates=[a["assay_id"] for a in reference_rows],
        )
    if len(assays) < 2:
        _diagnostic(
            diags, "MULTIOMICS_SINGLE_ASSAY",
            f"At least two assays (reference + one additional) are required; "
            f"found {len(assays)}.",
            n_assays=len(assays),
        )
    return assays


def _parse_assay_sample_sheet(base: Path, assay: dict, sample_ids, registry,
                              alias_map, diags):
    """Parse one additional assay sample sheet.

    Returns a state dict with ordered assay sample IDs and per-sample mapping
    resolution/matched/unmatched info.
    """
    aid = assay["assay_id"]
    sheet_rel = assay["sample_sheet"]
    state = {
        "assay": aid,
        "sample_sheet": sheet_rel,
        "expected_columns": [],
        "matched": [],
        "unmatched": [],
        "unresolved": [],
        "alias_resolutions": [],
        "conflicts": [],
        "sheet_rows": [],
        "metadata_by_assay_sample": {},
    }
    path = base / sheet_rel
    if not path.is_file():
        _diagnostic(
            diags, "MULTIOMICS_MISSING_ASSAY_FILE",
            f"Sample sheet for assay {aid} is missing: {sheet_rel}",
            assay_id=aid, file=sheet_rel,
        )
        return state
    try:
        header, rows = _read_tsv(path)
    except (OSError, ValueError, UnicodeDecodeError) as exc:
        _diagnostic(
            diags, "MULTIOMICS_INVALID_TABLE",
            f"Cannot read sample sheet {sheet_rel} for assay {aid}: {exc}",
            assay_id=aid, table=sheet_rel,
        )
        return state
    required = ["assay_sample_id", "rna_sample_id", "subject_id", "timepoint",
                "condition", "batch"]
    if not _require_columns(header, required, sheet_rel, diags,
                            code="MULTIOMICS_INVALID_TABLE"):
        return state
    seen_assay_samples: dict[str, str] = {}
    matched_by_canonical: dict[str, str] = {}
    for row in rows:
        asid = row.get("assay_sample_id", "")
        if not asid or _is_na(asid):
            _diagnostic(
                diags, "MULTIOMICS_DUPLICATE_ASSAY_SAMPLE",
                f"Sample sheet {sheet_rel} has an empty/NA assay_sample_id.",
                assay_id=aid, table=sheet_rel,
            )
            continue
        if asid in seen_assay_samples:
            _diagnostic(
                diags, "MULTIOMICS_DUPLICATE_ASSAY_SAMPLE",
                f"Duplicate assay_sample_id in {sheet_rel}: {asid}",
                assay_id=aid, assay_sample_id=asid,
            )
            continue
        seen_assay_samples[asid] = aid
        state["expected_columns"].append(asid)
        missing_fields = []
        for col in ("subject_id", "timepoint", "condition", "batch"):
            val = row.get(col, "")
            if not val or _is_na(val):
                missing_fields.append(col)
        if missing_fields:
            _diagnostic(
                diags, "MULTIOMICS_MISSING_SAMPLE_METADATA",
                f"Assay sample {aid}:{asid} lacks required metadata: "
                f"{', '.join(missing_fields)}.",
                assay_id=aid, assay_sample_id=asid, fields=missing_fields,
            )
        raw_rna = row.get("rna_sample_id", "")
        meta = {
            "assay": aid,
            "assay_sample_id": asid,
            "subject_id": row.get("subject_id", ""),
            "timepoint": row.get("timepoint", ""),
            "condition": row.get("condition", ""),
            "batch": row.get("batch", ""),
        }
        state["sheet_rows"].append(meta)
        state["metadata_by_assay_sample"][asid] = meta
        if raw_rna == "":
            _diagnostic(
                diags, "MULTIOMICS_MISSING_SAMPLE_METADATA",
                f"Assay sample {aid}:{asid} has an empty rna_sample_id; use "
                "explicit 'NA' for an unmatched sample.",
                assay_id=aid, assay_sample_id=asid,
            )
            state["unresolved"].append({
                "assay_sample_id": asid,
                "input_rna_sample_id": "",
                "reason": "empty_rna_sample_id",
            })
            continue
        if _is_na(raw_rna):
            record = dict(meta)
            record["reason"] = "explicit_NA_rna_sample_id"
            state["unmatched"].append(record)
            continue
        resolved = None
        via_alias = False
        if raw_rna in registry:
            resolved = raw_rna
        elif raw_rna in alias_map:
            resolved = alias_map[raw_rna]
            via_alias = True
        if resolved is None:
            _diagnostic(
                diags, "MULTIOMICS_UNRESOLVED_SAMPLE_ID",
                f"Assay sample {aid}:{asid} references unknown rna_sample_id "
                f"{raw_rna!r}; no implicit matching by subject/timepoint.",
                assay_id=aid, assay_sample_id=asid, rna_sample_id=raw_rna,
            )
            state["unresolved"].append({
                "assay_sample_id": asid,
                "input_rna_sample_id": raw_rna,
                "reason": "not_in_canonical_registry_or_aliases",
            })
            continue
        if via_alias:
            _diagnostic(
                diags, "MULTIOMICS_SAMPLE_ALIAS_RESOLVED",
                f"Assay sample {aid}:{asid} rna_sample_id {raw_rna!r} resolved "
                f"via registered alias to {resolved!r}.",
                assay_id=aid, assay_sample_id=asid, input=raw_rna,
                canonical_sample_id=resolved,
            )
            state["alias_resolutions"].append({
                "assay": aid, "assay_sample_id": asid,
                "input_rna_sample_id": raw_rna,
                "canonical_sample_id": resolved,
            })
        if resolved in matched_by_canonical:
            _diagnostic(
                diags, "MULTIOMICS_DUPLICATE_SAMPLE_MAPPING",
                f"Assay {aid}: samples {matched_by_canonical[resolved]!r} and "
                f"{asid!r} both map to canonical sample {resolved!r}.",
                assay_id=aid, canonical_sample_id=resolved,
                assay_sample_ids=[matched_by_canonical[resolved], asid],
            )
            state["unresolved"].append({
                "assay_sample_id": asid,
                "input_rna_sample_id": raw_rna,
                "canonical_sample_id": resolved,
                "reason": "duplicate_mapping_to_canonical_sample",
            })
            continue
        matched_by_canonical[resolved] = asid
        canonical = registry[resolved]
        conflict_fields = {}
        for field in ("subject_id", "timepoint", "condition"):
            if meta[field] != canonical[field]:
                conflict_fields[field] = {
                    "assay_value": meta[field],
                    "canonical_value": canonical[field],
                }
        if conflict_fields:
            _diagnostic(
                diags, "MULTIOMICS_SAMPLE_METADATA_CONFLICT",
                f"Assay sample {aid}:{asid} -> {resolved} conflicts with "
                f"canonical metadata: {sorted(conflict_fields)}.",
                assay_id=aid, assay_sample_id=asid,
                canonical_sample_id=resolved, conflicts=conflict_fields,
            )
            state["conflicts"].append({
                "assay_sample_id": asid,
                "canonical_sample_id": resolved,
                "conflicts": conflict_fields,
            })
            # Still record the identity match for the alignment report, with
            # canonical metadata, because the error already blocks acceptance.
        record = {
            "canonical_sample_id": resolved,
            "assay_sample_id": asid,
            "subject_id": canonical["subject_id"],
            "timepoint": canonical["timepoint"],
            "condition": canonical["condition"],
            "resolved_via_alias": via_alias,
            "input_rna_sample_id": raw_rna,
        }
        state["matched"].append(record)
    return state


def _parse_matrix(base: Path, assay: dict, expected_columns, diags):
    """Parse one assay matrix strictly.  Returns dict or None."""
    aid = assay["assay_id"]
    rel = assay["matrix_file"]
    path = base / rel
    if not path.is_file():
        _diagnostic(
            diags, "MULTIOMICS_MISSING_ASSAY_FILE",
            f"Matrix for assay {aid} is missing: {rel}",
            assay_id=aid, file=rel,
        )
        return None
    try:
        header, rows = _read_tsv(path)
    except (OSError, ValueError, UnicodeDecodeError) as exc:
        _diagnostic(
            diags, "MULTIOMICS_INVALID_TABLE",
            f"Cannot read matrix {rel} for assay {aid}: {exc}",
            assay_id=aid, table=rel,
        )
        return None
    if not header or header[0] != "feature_id":
        _diagnostic(
            diags, "MULTIOMICS_INVALID_TABLE",
            f"Matrix {rel} must have 'feature_id' as its first column; got "
            f"{header[:1]!r}.",
            assay_id=aid, table=rel,
        )
        return None
    sample_columns = header[1:]
    dup_cols = sorted({c for c in sample_columns if sample_columns.count(c) > 1})
    if dup_cols:
        _diagnostic(
            diags, "MULTIOMICS_DUPLICATE_SAMPLE_ID",
            f"Matrix {rel} has duplicated sample column(s): "
            f"{', '.join(dup_cols)}.",
            assay_id=aid, table=rel, duplicated=dup_cols,
        )
    if expected_columns is not None:
        missing = [c for c in expected_columns if c not in sample_columns]
        extra = [c for c in sample_columns if c not in set(expected_columns)]
        if missing or extra:
            _diagnostic(
                diags, "MULTIOMICS_MATRIX_SAMPLE_MISMATCH",
                f"Matrix {rel} sample columns do not match the sample sheet "
                f"(missing={missing}, extra={extra}).",
                assay_id=aid, table=rel, missing=missing, extra=extra,
            )
    values: dict[str, dict[str, float | None]] = {}
    feature_order: list[str] = []
    mask_entries: list[dict] = []
    missing_count = 0
    invalid_count = 0
    invalid_examples: list[dict] = []
    for row in rows:
        fid = row.get("feature_id", "")
        if not fid or _is_na(fid) or fid in values:
            _diagnostic(
                diags, "MULTIOMICS_INVALID_TABLE",
                f"Matrix {rel} has an empty/NA/duplicate feature_id: {fid!r}",
                assay_id=aid, table=rel, feature_id=fid,
            )
            continue
        feature_order.append(fid)
        row_vals: dict[str, float | None] = {}
        for sid in sample_columns:
            raw = row.get(sid, "")
            if raw == "NA":
                row_vals[sid] = None
                missing_count += 1
                if len(mask_entries) < MAX_MASK_ENTRIES:
                    mask_entries.append({
                        "assay": aid,
                        "feature_id": fid,
                        "sample_id": sid,
                        "status": "NA_preserved",
                    })
                continue
            if raw == "":
                invalid_count += 1
                if len(invalid_examples) < 10:
                    invalid_examples.append({"feature_id": fid, "sample": sid,
                                             "value": raw, "reason": "empty"})
                continue
            try:
                val = float(raw)
            except ValueError:
                invalid_count += 1
                if len(invalid_examples) < 10:
                    invalid_examples.append({"feature_id": fid, "sample": sid,
                                             "value": raw, "reason": "non_numeric"})
                continue
            if not math.isfinite(val):
                invalid_count += 1
                if len(invalid_examples) < 10:
                    invalid_examples.append({"feature_id": fid, "sample": sid,
                                             "value": raw, "reason": "non_finite"})
                continue
            row_vals[sid] = val
        values[fid] = row_vals
    if invalid_count:
        _diagnostic(
            diags, "MULTIOMICS_INVALID_VALUE",
            f"Matrix {rel}: {invalid_count} invalid/empty/non-finite cell(s); "
            "only explicit 'NA' is accepted as missing and is never zero-filled.",
            assay_id=aid, table=rel, n_values=invalid_count,
            examples=invalid_examples,
        )
    n_cells = len(feature_order) * len(sample_columns)
    return {
        "assay_id": aid,
        "file": rel,
        "feature_order": feature_order,
        "feature_ids": set(feature_order),
        "sample_columns": sample_columns,
        "values": values,
        "n_features": len(feature_order),
        "n_samples": len(sample_columns),
        "n_cells": n_cells,
        "n_missing": missing_count,
        "mask_entries": mask_entries,
        "mask_truncated": missing_count > len(mask_entries),
    }


def _parse_feature_mapping(base: Path, assay: dict, matrix, reference_feature_ids,
                           reference_feature_type, diags):
    aid = assay["assay_id"]
    rel = assay["mapping_file"]
    mapping = {
        "assay": aid,
        "mapping_file": rel,
        "mapping_version": None,
        "mapped": [],
        "ambiguous": [],
        "unmapped": [],
        "absent_targets": [],
        "linked_pairs": [],
        "n_mapped": 0,
        "n_ambiguous": 0,
        "n_unmapped": 0,
        "n_linked": 0,
    }
    if not rel or _is_na(rel):
        _diagnostic(
            diags, "MULTIOMICS_MISSING_FEATURE_MAPPING",
            f"Assay {aid} does not declare a feature mapping file (mapping_file="
            "NA); its features cannot be linked to the reference assay.",
            assay_id=aid,
        )
        return mapping
    path = base / rel
    if not path.is_file():
        _diagnostic(
            diags, "MULTIOMICS_MISSING_FEATURE_MAPPING",
            f"Feature mapping file for assay {aid} is missing: {rel}",
            assay_id=aid, file=rel,
        )
        return mapping
    try:
        header, rows = _read_tsv(path)
    except (OSError, ValueError, UnicodeDecodeError) as exc:
        _diagnostic(
            diags, "MULTIOMICS_INVALID_TABLE",
            f"Cannot read mapping file {rel} for assay {aid}: {exc}",
            assay_id=aid, table=rel,
        )
        return mapping
    required = ["feature_id", "source_feature_type", "target_feature_type",
                "target_feature_id", "mapping_status", "mapping_version"]
    if not _require_columns(header, required, rel, diags,
                            code="MULTIOMICS_INVALID_FEATURE_MAPPING"):
        return mapping
    seen: dict[str, dict] = {}
    for row in rows:
        fid = row.get("feature_id", "")
        if not fid or _is_na(fid):
            _diagnostic(
                diags, "MULTIOMICS_INVALID_FEATURE_MAPPING",
                f"Mapping file {rel} has an empty/NA feature_id.",
                assay_id=aid, table=rel,
            )
            continue
        if fid in seen:
            _diagnostic(
                diags, "MULTIOMICS_DUPLICATE_FEATURE_MAPPING",
                f"Mapping file {rel} has duplicate feature_id: {fid}",
                assay_id=aid, feature_id=fid,
            )
            continue
        source_type = row.get("source_feature_type", "")
        target_type = row.get("target_feature_type", "")
        target_id = row.get("target_feature_id", "")
        status = row.get("mapping_status", "")
        version = row.get("mapping_version", "")
        candidates_raw = row.get("candidate_target_ids", "")
        note = row.get("note", "")
        row_errors = []
        if not source_type or _is_na(source_type):
            row_errors.append("missing source_feature_type")
        if not target_type or _is_na(target_type):
            row_errors.append("missing target_feature_type")
        elif reference_feature_type and target_type != reference_feature_type:
            row_errors.append(
                f"target_feature_type {target_type!r} != reference feature_type "
                f"{reference_feature_type!r}"
            )
        if not version or _is_na(version):
            row_errors.append("missing mapping_version")
        if status not in {"mapped", "unmapped", "ambiguous"}:
            row_errors.append(f"unknown mapping_status {status!r}")
        if status == "mapped":
            if not target_id or _is_na(target_id):
                row_errors.append("mapped row has empty target_feature_id")
        elif status in {"unmapped", "ambiguous"}:
            if target_id and not _is_na(target_id):
                row_errors.append(
                    f"{status} row must not declare target_feature_id"
                )
        if row_errors:
            _diagnostic(
                diags, "MULTIOMICS_INVALID_FEATURE_MAPPING",
                f"Mapping file {rel}, feature {fid}: {'; '.join(row_errors)}.",
                assay_id=aid, feature_id=fid, errors=row_errors,
            )
            continue
        candidates: list[str] = []
        if candidates_raw and not _is_na(candidates_raw):
            candidates = [c.strip() for c in candidates_raw.split("|") if c.strip()]
        record = {
            "feature_id": fid,
            "source_feature_type": source_type,
            "target_feature_type": target_type,
            "target_feature_id": None if _is_na(target_id) or not target_id else target_id,
            "mapping_status": status,
            "mapping_version": version,
            "candidate_target_ids": candidates,
            "note": "" if _is_na(note) else note,
        }
        seen[fid] = record
        if mapping["mapping_version"] is None:
            mapping["mapping_version"] = version
        elif mapping["mapping_version"] != version:
            _diagnostic(
                diags, "MULTIOMICS_INVALID_FEATURE_MAPPING",
                f"Mapping file {rel} mixes mapping_version values "
                f"{mapping['mapping_version']!r} and {version!r}; a single "
                "declared mapping version is required per mapping file.",
                assay_id=aid, feature_id=fid,
                versions=[mapping["mapping_version"], version],
            )

    matrix_features = matrix["feature_ids"] if matrix is not None else None
    if matrix_features is not None:
        missing_rows = sorted(matrix_features - set(seen))
        if missing_rows:
            _diagnostic(
                diags, "MULTIOMICS_MISSING_FEATURE_MAPPING",
                f"Mapping file {rel} lacks rows for {len(missing_rows)} matrix "
                f"feature(s): {', '.join(missing_rows[:10])}",
                assay_id=aid, missing_features=missing_rows[:10],
                n_missing=len(missing_rows),
            )
        extra_rows = sorted(set(seen) - matrix_features)
        if extra_rows:
            _diagnostic(
                diags, "MULTIOMICS_EXTRA_FEATURE_MAPPING",
                f"Mapping file {rel} lists {len(extra_rows)} feature(s) absent "
                f"from the assay matrix: {', '.join(extra_rows[:10])}",
                assay_id=aid, extra_features=extra_rows[:10],
                n_extra=len(extra_rows),
            )

    for fid in (matrix["feature_order"] if matrix is not None else list(seen)):
        record = seen.get(fid)
        if record is None:
            continue
        status = record["mapping_status"]
        if status == "mapped":
            mapping["mapped"].append({
                "feature_id": fid,
                "target_feature_id": record["target_feature_id"],
                "mapping_version": record["mapping_version"],
            })
            mapping["n_mapped"] += 1
            if reference_feature_ids is not None:
                if record["target_feature_id"] in reference_feature_ids:
                    mapping["linked_pairs"].append({
                        "source_feature_id": fid,
                        "target_feature_id": record["target_feature_id"],
                        "mapping_version": record["mapping_version"],
                    })
                    mapping["n_linked"] += 1
                else:
                    _diagnostic(
                        diags, "MULTIOMICS_TARGET_FEATURE_ABSENT",
                        f"Assay {aid} feature {fid} maps to "
                        f"{record['target_feature_id']!r}, which is absent from "
                        "the reference assay matrix; excluded from linked pairs.",
                        assay_id=aid, feature_id=fid,
                        target_feature_id=record["target_feature_id"],
                    )
                    mapping["absent_targets"].append({
                        "feature_id": fid,
                        "target_feature_id": record["target_feature_id"],
                    })
        elif status == "ambiguous":
            mapping["ambiguous"].append({
                "feature_id": fid,
                "candidate_target_ids": record["candidate_target_ids"],
                "mapping_version": record["mapping_version"],
                "note": record["note"],
            })
            mapping["n_ambiguous"] += 1
            _diagnostic(
                diags, "MULTIOMICS_AMBIGUOUS_FEATURE_MAPPING",
                f"Assay {aid} feature {fid} has ambiguous mapping "
                f"(candidates: {', '.join(record['candidate_target_ids']) or 'none'}); "
                "no target is chosen silently.",
                assay_id=aid, feature_id=fid,
                candidates=record["candidate_target_ids"],
            )
        else:
            mapping["unmapped"].append({
                "feature_id": fid,
                "mapping_version": record["mapping_version"],
                "note": record["note"],
            })
            mapping["n_unmapped"] += 1
            _diagnostic(
                diags, "MULTIOMICS_UNMAPPED_FEATURE",
                f"Assay {aid} feature {fid} is unmapped; kept in the matrix with "
                "explicit status and excluded from linked pairs.",
                assay_id=aid, feature_id=fid,
            )
    return mapping


def _validate_provenance(base: Path, assays, diags, verify_checksums: bool):
    path = base / "provenance.json"
    summary = {
        "present": False,
        "provenance_id": None,
        "rna_run_id": None,
        "checksums_verified": bool(verify_checksums),
        "files": {},
        "n_listed_files": 0,
        "n_missing_required_checksums": 0,
    }
    if not path.is_file():
        _diagnostic(
            diags, "MULTIOMICS_MISSING_PROVENANCE",
            "provenance.json is missing; sample/feature provenance and "
            "checksums cannot be verified.",
        )
        return summary
    try:
        payload = json.loads(path.read_text(encoding="utf-8-sig"))
    except (OSError, ValueError, UnicodeDecodeError) as exc:
        _diagnostic(
            diags, "MULTIOMICS_MISSING_PROVENANCE",
            f"provenance.json cannot be parsed: {exc}",
        )
        return summary
    if not isinstance(payload, dict):
        _diagnostic(
            diags, "MULTIOMICS_PROVENANCE_INCOMPLETE",
            "provenance.json must be a JSON object.",
        )
        return summary
    summary["present"] = True

    def incomplete(message, **details):
        _diagnostic(diags, "MULTIOMICS_PROVENANCE_INCOMPLETE", message, **details)

    if payload.get("schema_version") != 1:
        incomplete(
            "provenance.json schema_version must be 1; got "
            f"{payload.get('schema_version')!r}."
        )
    if payload.get("kind") != PROVENANCE_KIND:
        incomplete(
            f"provenance.json kind must be {PROVENANCE_KIND!r}; got "
            f"{payload.get('kind')!r}."
        )
    pid = payload.get("provenance_id")
    if not isinstance(pid, str) or not pid.strip():
        incomplete("provenance.json provenance_id must be a non-empty string.")
    summary["provenance_id"] = pid if isinstance(pid, str) else None
    rna_run = payload.get("rna_run")
    if not isinstance(rna_run, dict) or not isinstance(rna_run.get("run_id"), str) \
            or not rna_run.get("run_id", "").strip():
        incomplete("provenance.json rna_run must be an object with run_id.")
        run_id = None
    else:
        run_id = rna_run["run_id"]
        if not rna_run.get("pipeline"):
            incomplete("provenance.json rna_run.pipeline is required.")
    summary["rna_run_id"] = run_id

    # ---- per-assay provenance entries --------------------------------------
    prov_assays = payload.get("assays")
    prov_by_id: dict[str, dict] = {}
    if not isinstance(prov_assays, list) or not prov_assays:
        incomplete("provenance.json assays must be a non-empty list.")
        prov_assays = []
    for entry in prov_assays:
        if not isinstance(entry, dict):
            incomplete("provenance.json assays entries must be objects.")
            continue
        aid = entry.get("assay_id")
        if not isinstance(aid, str) or not aid.strip():
            incomplete("provenance.json assays entry has no assay_id.")
            continue
        if aid in prov_by_id:
            incomplete(f"provenance.json has duplicate assays entry for {aid}.")
            continue
        prov_by_id[aid] = entry
        missing = []
        if not isinstance(entry.get("source_run_id"), str) \
                or not entry.get("source_run_id", "").strip():
            missing.append("source_run_id")
        if not isinstance(entry.get("software"), dict) or not entry.get("software"):
            missing.append("software")
        for key in ("matrix_file", "sample_sheet"):
            if not isinstance(entry.get(key), str) or not entry.get(key, "").strip():
                missing.append(key)
        if missing:
            incomplete(
                f"provenance.json assays entry for {aid} lacks required "
                f"field(s): {', '.join(missing)}.",
                assay_id=aid, fields=missing,
            )
    metadata_by_id = {a["assay_id"]: a for a in assays}
    for aid, entry in prov_by_id.items():
        if aid not in metadata_by_id:
            incomplete(
                f"provenance.json assays entry {aid!r} has no matching row in "
                "assay_metadata.tsv.",
                assay_id=aid,
            )
    for aid, meta in metadata_by_id.items():
        entry = prov_by_id.get(aid)
        if entry is None:
            incomplete(
                f"provenance.json has no assays entry for metadata assay {aid!r}.",
                assay_id=aid,
            )
            continue
        for field in ("assay_type", "platform"):
            if entry.get(field) != meta.get(field):
                incomplete(
                    f"provenance.json assay {aid} {field} "
                    f"{entry.get(field)!r} differs from assay_metadata.tsv "
                    f"{meta.get(field)!r}.",
                    assay_id=aid, field=field,
                )
        if entry.get("matrix_file") != meta.get("matrix_file"):
            incomplete(
                f"provenance.json assay {aid} matrix_file differs from "
                "assay_metadata.tsv.",
                assay_id=aid, field="matrix_file",
            )
        if entry.get("sample_sheet") != meta.get("sample_sheet"):
            incomplete(
                f"provenance.json assay {aid} sample_sheet differs from "
                "assay_metadata.tsv.",
                assay_id=aid, field="sample_sheet",
            )
        expected_map = None if meta.get("mapping_file") in (None, "", "NA") \
            else meta.get("mapping_file")
        prov_map = entry.get("mapping_file")
        if prov_map in ("", "NA"):
            prov_map = None
        if prov_map != expected_map:
            incomplete(
                f"provenance.json assay {aid} mapping_file differs from "
                "assay_metadata.tsv.",
                assay_id=aid, field="mapping_file",
            )

    # ---- file checksums ----------------------------------------------------
    files_payload = payload.get("files")
    files_map: dict[str, str] = {}
    if not isinstance(files_payload, list) or not files_payload:
        incomplete("provenance.json files must be a non-empty list of "
                   "{path, sha256} objects.")
        files_payload = []
    for entry in files_payload:
        if not isinstance(entry, dict):
            incomplete("provenance.json files entries must be objects.")
            continue
        rel = _safe_rel_path(entry.get("path"))
        digest = entry.get("sha256")
        if rel is None:
            incomplete(
                "provenance.json files entry has an invalid/unsafe path: "
                f"{entry.get('path')!r}."
            )
            continue
        if not isinstance(digest, str) or len(digest) != 64 \
                or any(c not in "0123456789abcdefABCDEF" for c in digest):
            incomplete(
                f"provenance.json files entry {rel!r} has an invalid sha256.",
                path=rel,
            )
            continue
        if rel in files_map:
            incomplete(f"provenance.json lists file {rel!r} more than once.",
                       path=rel)
            continue
        files_map[rel] = digest.lower()
    summary["n_listed_files"] = len(files_map)

    required_paths = ["samples.tsv", "assay_metadata.tsv"]
    for aid, meta in metadata_by_id.items():
        for field in ("matrix_file", "sample_sheet", "mapping_file"):
            value = meta.get(field)
            if value in (None, "", "NA"):
                continue
            rel = _safe_rel_path(value)
            if rel is not None and rel not in required_paths:
                required_paths.append(rel)
    missing_checksum = [rel for rel in required_paths if rel not in files_map]
    summary["n_missing_required_checksums"] = len(missing_checksum)
    if missing_checksum:
        _diagnostic(
            diags, "MULTIOMICS_PROVENANCE_MISSING_CHECKSUM",
            "Required data file(s) not listed with a checksum in provenance.json "
            f"files: {', '.join(missing_checksum)}",
            missing=missing_checksum,
        )
    for rel, expected_digest in sorted(files_map.items()):
        target = base / rel
        if not target.is_file():
            _diagnostic(
                diags, "MULTIOMICS_PROVENANCE_MISSING_FILE",
                f"File listed in provenance.json does not exist: {rel}",
                path=rel,
            )
            continue
        actual = file_sha256_normalized(target)
        summary["files"][rel] = actual
        if verify_checksums and actual != expected_digest:
            _diagnostic(
                diags, "MULTIOMICS_PROVENANCE_CHECKSUM_MISMATCH",
                f"Checksum mismatch for {rel}: expected {expected_digest}, "
                f"got {actual} (normalized-newline SHA-256).",
                path=rel, expected=expected_digest, actual=actual,
            )
    return summary


def _condition_batch_confounding(records: list[dict], assay_id: str, diags):
    pairs = [(r.get("condition", ""), r.get("batch", "")) for r in records
             if r.get("condition") and r.get("batch")
             and not _is_na(r.get("condition", ""))
             and not _is_na(r.get("batch", ""))]
    conditions = sorted({c for c, _ in pairs})
    batches = sorted({b for _, b in pairs})
    if len(conditions) < 2 or len(batches) < 2:
        return
    cond_batches: dict[str, set[str]] = {}
    for c, b in pairs:
        cond_batches.setdefault(c, set()).add(b)
    if all(len(bs) == 1 for bs in cond_batches.values()):
        _diagnostic(
            diags, "MULTIOMICS_BATCH_CONDITION_CONFOUNDING",
            f"Assay {assay_id}: condition and batch are confounded (every "
            "condition occurs in a single batch); condition effects cannot be "
            "separated from batch without a design that breaks confounding.",
            assay_id=assay_id,
            condition_batches={c: sorted(bs) for c, bs in cond_batches.items()},
        )


def validate_multi_omics(input_dir, *, verify_checksums: bool = True) -> dict:
    """Validate a multi-omics feasibility directory and return a JSON report."""
    base = Path(input_dir)
    diags: list[dict] = []

    sample_ids, registry, alias_map = _parse_samples_registry(
        base / "samples.tsv", diags
    )
    assays = _parse_assay_metadata(base / "assay_metadata.tsv", diags)
    reference_assays = [a for a in assays
                        if Path(a["sample_sheet"]).name == "samples.tsv"]
    reference_assay = reference_assays[0] if len(reference_assays) == 1 else None
    reference_id = reference_assay["assay_id"] if reference_assay else None
    reference_feature_type = reference_assay["feature_type"] if reference_assay else None

    # Sample state for the reference assay comes from the canonical registry.
    sample_states: dict[str, dict] = {}
    if reference_assay is not None:
        ref_state = {
            "assay": reference_id,
            "sample_sheet": reference_assay["sample_sheet"],
            "expected_columns": list(sample_ids),
            "matched": [],
            "unmatched": [],
            "unresolved": [],
            "alias_resolutions": [],
            "conflicts": [],
            "sheet_rows": [
                {
                    "assay": reference_id,
                    "assay_sample_id": sid,
                    "subject_id": registry[sid]["subject_id"],
                    "timepoint": registry[sid]["timepoint"],
                    "condition": registry[sid]["condition"],
                    "batch": registry[sid]["batch"],
                }
                for sid in sample_ids
            ],
            "is_reference": True,
        }
        sample_states[reference_id] = ref_state
    for assay in assays:
        if assay is reference_assay:
            continue
        sample_states[assay["assay_id"]] = _parse_assay_sample_sheet(
            base, assay, sample_ids, registry, alias_map, diags
        )

    # Parse every assay matrix (reference first conceptually, order preserved in
    # report).  Column expectations: canonical sample_ids for reference,
    # assay_sample_id list for additional assays.
    matrices: dict[str, dict] = {}
    for assay in assays:
        aid = assay["assay_id"]
        state = sample_states.get(aid)
        expected_cols = state["expected_columns"] if state is not None else None
        if expected_cols == [] and state is not None and not state.get("is_reference"):
            # Sample sheet missing/unreadable: tested presence above; do not
            # compare columns against an empty list (avoids misleading mismatch).
            expected_cols = None
        matrices[aid] = _parse_matrix(base, assay, expected_cols, diags)
    reference_matrix = matrices.get(reference_id) if reference_id else None
    reference_feature_ids = reference_matrix["feature_ids"] if reference_matrix else None

    # Feature mappings for every additional assay.
    feature_alignment: dict[str, dict] = {}
    mapping_by_assay_id: dict[str, dict] = {}
    if reference_id is not None:
        for assay in assays:
            if assay["assay_id"] == reference_id:
                continue
            aid = assay["assay_id"]
            mapping = _parse_feature_mapping(
                base, assay, matrices.get(aid), reference_feature_ids,
                reference_feature_type, diags,
            )
            feature_alignment[aid] = mapping
            mapping_by_assay_id[aid] = mapping

    # ---- Sample alignment + missing-assay masks ----------------------------
    sample_alignment: dict = {
        "reference_assay": reference_id,
        "reference_samples": list(sample_ids),
        "assays": {},
        "missing_assay_masks": {},
        "matched_count_total": 0,
    }
    all_matched: list[dict] = []
    for assay in assays:
        aid = assay["assay_id"]
        state = sample_states.get(aid)
        if state is None:
            continue
        if aid == reference_id:
            sample_alignment["assays"][aid] = {
                "role": "reference",
                "sample_sheet": state["sample_sheet"],
                "n_assay_samples": len(sample_ids),
                "n_matched": len(sample_ids),
                "sample_ids": list(sample_ids),
            }
            continue
        matched_ids = {m["canonical_sample_id"] for m in state["matched"]}
        samples_without_assay = [sid for sid in sample_ids
                                 if sid not in matched_ids]
        assay_entry = {
            "role": "additional",
            "sample_sheet": state["sample_sheet"],
            "n_assay_samples": len(state["expected_columns"]),
            "n_matched": len(state["matched"]),
            "matched": state["matched"],
            "unmatched_assay_samples": state["unmatched"],
            "unresolved_assay_samples": state["unresolved"],
            "samples_without_assay": samples_without_assay,
            "alias_resolutions": state["alias_resolutions"],
            "metadata_conflicts": state["conflicts"],
            "n_unmatched": len(state["unmatched"]),
            "n_unresolved": len(state["unresolved"]),
            "n_samples_without_assay": len(samples_without_assay),
        }
        sample_alignment["assays"][aid] = assay_entry
        sample_alignment["matched_count_total"] += len(state["matched"])
        for m in state["matched"]:
            all_matched.append({
                "assay": aid,
                "assay_sample_id": m["assay_sample_id"],
                "canonical_sample_id": m["canonical_sample_id"],
                "subject_id": m["subject_id"],
                "timepoint": m["timepoint"],
                "condition": m["condition"],
                "resolved_via_alias": m["resolved_via_alias"],
            })
        if state["unmatched"]:
            _diagnostic(
                diags, "MULTIOMICS_UNMATCHED_ASSAY_SAMPLE",
                f"Assay {aid}: {len(state['unmatched'])} sample(s) have explicit "
                "'NA' rna_sample_id and are retained as unmatched: "
                f"{', '.join(u['assay_sample_id'] for u in state['unmatched'][:10])}.",
                assay_id=aid,
                assay_sample_ids=[u["assay_sample_id"] for u in state["unmatched"]],
            )
        if samples_without_assay:
            _diagnostic(
                diags, "MULTIOMICS_SAMPLE_WITHOUT_ASSAY",
                f"Assay {aid}: {len(samples_without_assay)} canonical sample(s) "
                f"have no assay sample: {', '.join(samples_without_assay[:10])}.",
                assay_id=aid, sample_ids=samples_without_assay,
            )
            for sid in samples_without_assay:
                sample_alignment["missing_assay_masks"].setdefault(sid, []).append(aid)
        if not state["matched"]:
            _diagnostic(
                diags, "MULTIOMICS_NO_MATCHED_SAMPLES",
                f"Assay {aid} has zero samples matched to the canonical sample "
                "registry; cross-assay integration is unsupported for it.",
                assay_id=aid,
            )
        _condition_batch_confounding(state["sheet_rows"], aid, diags)

    if reference_id is not None and not any(
        aid != reference_id for aid in matrices
    ):
        pass  # single-assay already reported in metadata parsing
    if reference_id is not None:
        _condition_batch_confounding(
            sample_states[reference_id]["sheet_rows"], reference_id, diags
        )

    # Overall feature linkage check (at least one linked pair across assays).
    if feature_alignment:
        n_linked_total = sum(m["n_linked"] for m in feature_alignment.values())
        if n_linked_total == 0 and reference_feature_ids is not None:
            _diagnostic(
                diags, "MULTIOMICS_NO_MAPPED_FEATURES",
                "No additional-assay feature maps to a feature present in the "
                "reference assay matrix; cross-assay feature linkage is empty.",
            )
    else:
        n_linked_total = 0

    # ---- Missing-data masks (explicit NA only; no imputation/zero-fill) ----
    matrix_summaries: dict[str, dict] = {}
    missing_masks: list[dict] = []
    missing_by_assay: dict[str, int] = {}
    total_cells = 0
    total_missing = 0
    masks_truncated = False
    for assay in assays:
        aid = assay["assay_id"]
        matrix = matrices.get(aid)
        if matrix is None:
            matrix_summaries[aid] = {
                "present": False,
                "matrix_file": assay["matrix_file"],
                "n_features": 0,
                "n_samples": 0,
                "n_cells": 0,
                "n_missing": 0,
            }
            continue
        matrix_summaries[aid] = {
            "present": True,
            "matrix_file": matrix["file"],
            "n_features": matrix["n_features"],
            "n_samples": matrix["n_samples"],
            "n_cells": matrix["n_cells"],
            "n_missing": matrix["n_missing"],
        }
        total_cells += matrix["n_cells"]
        total_missing += matrix["n_missing"]
        missing_by_assay[aid] = matrix["n_missing"]
        missing_masks.extend(matrix["mask_entries"])
        masks_truncated = masks_truncated or matrix["mask_truncated"]
    if total_missing:
        _diagnostic(
            diags, "MULTIOMICS_MISSING_VALUES_PRESERVED",
            f"{total_missing} explicit 'NA' cell(s) across {total_cells} matrix "
            "cells were preserved in the missing-data mask; no imputation and no "
            "zero-fill were applied.",
            by_assay=missing_by_assay,
        )

    # ---- Provenance ---------------------------------------------------------
    provenance = _validate_provenance(base, assays, diags, verify_checksums)

    errors = [d for d in diags if d["severity"] == "error"]
    warnings = [d for d in diags if d["severity"] == "warning"]
    status = "error" if errors else ("warnings" if warnings else "ok")
    return {
        "schema_version": SCHEMA_VERSION,
        "kind": KIND,
        "status": status,
        "diagnostics": diags,
        "summary": {
            "n_errors": len(errors),
            "n_warnings": len(warnings),
            "n_infos": len(diags) - len(errors) - len(warnings),
            "reference_assay": reference_id,
            "n_assays": len(assays),
            "n_canonical_samples": len(sample_ids),
            "n_matched_samples_total": sample_alignment["matched_count_total"],
            "n_linked_features_total": n_linked_total,
            "n_missing_values": total_missing,
        },
        "canonical_samples": [
            {
                "sample_id": sid,
                "subject_id": registry[sid]["subject_id"],
                "timepoint": registry[sid]["timepoint"],
                "condition": registry[sid]["condition"],
                "batch": registry[sid]["batch"],
                "aliases": registry[sid]["aliases"],
            }
            for sid in sample_ids
        ],
        "assays": [
            {
                "assay_id": a["assay_id"],
                "assay_type": a["assay_type"],
                "platform": a["platform"],
                "feature_type": a["feature_type"],
                "units": a["units"],
                "processing": a["processing"],
                "batch_variable": a["batch_variable"],
                "matrix_file": a["matrix_file"],
                "sample_sheet": a["sample_sheet"],
                "mapping_file": a["mapping_file"],
                "role": "reference" if a["assay_id"] == reference_id else "additional",
                "matrix": matrix_summaries.get(a["assay_id"]),
            }
            for a in assays
        ],
        "sample_alignment": sample_alignment,
        "matched_samples": all_matched,
        "feature_alignment": {
            "reference_assay": reference_id,
            "reference_feature_type": reference_feature_type,
            "reference_features": (
                sorted(reference_feature_ids) if reference_feature_ids is not None else None
            ),
            "assays": feature_alignment,
        },
        "missing_data": {
            "missing_value_token": "NA",
            "imputation": "none",
            "zero_fill": "none",
            "n_cells_total": total_cells,
            "n_missing": total_missing,
            "by_assay": missing_by_assay,
            "masks": missing_masks,
            "masks_truncated": masks_truncated,
        },
        "provenance": provenance,
        "policy": {
            "sample_matching": (
                "explicit rna_sample_id: canonical sample_id, registered alias, "
                "or explicit NA; no implicit subject/timepoint matching"
            ),
            "missing_values": "explicit NA preserved; no imputation/zero-fill",
            "feature_mapping": (
                "mapped requires one target present in the reference matrix; "
                "ambiguous/unmapped keep candidates/status and are excluded "
                "from linked pairs; no silent target choice"
            ),
            "provenance_checksum": (
                "SHA-256 of text content after CRLF/CR -> LF normalization"
            ),
        },
    }


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        description="Validate a multi-omics matched/unmatched feasibility "
                    "example (issue #26 scoping artifact; not an integrator)."
    )
    parser.add_argument(
        "--input-dir",
        default=str(Path(__file__).resolve().parents[2] / "tests" / "fixtures" / "multi_omics"),
        help="Directory with samples.tsv, assay_metadata.tsv, matrices, sample "
             "sheets, feature mappings and provenance.json (default: repo fixture).",
    )
    parser.add_argument("--report", help="Optional path to write the JSON report.")
    parser.add_argument("--no-checksum-verify", action="store_true",
                        help="Skip SHA-256 comparison (structure checks still run).")
    parser.add_argument("--list-diagnostics", action="store_true",
                        help="Print the diagnostic catalog as JSON and exit.")
    args = parser.parse_args(argv)

    if args.list_diagnostics:
        print(json.dumps(DIAGNOSTIC_CATALOG, indent=2, ensure_ascii=False))
        return 0

    report = validate_multi_omics(
        args.input_dir, verify_checksums=not args.no_checksum_verify
    )
    text = json.dumps(report, indent=2, ensure_ascii=False)
    if args.report:
        out = Path(args.report)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(text + "\n", encoding="utf-8", newline="\n")
    print(text)
    return 1 if report["status"] == "error" else 0


if __name__ == "__main__":
    sys.exit(main())
