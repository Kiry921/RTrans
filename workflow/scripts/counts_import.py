"""Optional featureCounts -> RTrans validated counts contract importer (issue #47).

This module is a standalone, opt-in adapter: it imports existing gene-level
featureCounts results (a combined featureCounts matrix or a directory of
per-sample featureCounts tables), validates sample-name mapping, gene
identifier/annotation compatibility and count values, and emits the validated
per-sample counts layout consumed by RTrans (``workflow/scripts/count_io.R``).

Design constraints:

* raw-read processing (alignment, BAM generation, featureCounts itself) stays
  external and is never run by RTrans;
* the adapter is not wired into the Snakefile / ``snakemake all`` and adds no
  dependencies (Python standard library + the repository's pure-Python
  ``rtrans_core`` helpers only);
* validation fails loudly: no silent zero-fill, no guessing of sample/column
  mappings, no automatic stripping/aliasing of gene identifiers and no
  automatic overwrite of a non-empty output directory;
* fractional counts follow the same contract as ``count_io.R``: rejected by
  default (``--fractional-policy reject``), or explicitly rounded to the
  nearest integer with ``--fractional-policy round`` and the affected
  count/values recorded in the import manifest.

The CLI wrapper is ``bin/rtrans-import-counts.py``; documentation lives in
``docs/import_counts.md``.
"""

from __future__ import annotations

import hashlib
import os
import platform
import re
import shutil
import tempfile
from collections.abc import Callable
from dataclasses import dataclass, field
from datetime import datetime
from pathlib import Path
from typing import Any

from rtrans_core.hashing import sha256_bytes, sha256_file
from rtrans_core.io import atomic_write_json, atomic_write_text, write_tsv
from rtrans_core.numbers import is_missing_token, parse_finite_number
from rtrans_core.paths import safe_relative_path
from rtrans_core.tables import read_strict_tsv
from rtrans_core.text import html_escape
from rtrans_core.time import utc_now_iso

IMPORT_MANIFEST_FILENAME = "import_manifest.json"
IMPORT_SCHEMA_VERSION = 1
IMPORT_KIND = "rtrans_counts_import"
IMPORT_TOOL_NAME = "rtrans-import-counts"
IMPORT_TOOL_VERSION = "1.0.0"

IMPORT_SUPPORTED_FORMATS = ("featurecounts-matrix", "featurecounts-tables")
FRACTIONAL_POLICIES = ("reject", "round")
FRACTIONAL_TOLERANCE = 1e-8
DEFAULT_COUNTS_SUFFIX = ".txt"
UNMAPPED_ANNOTATION_FILENAME = "unmapped_annotation_genes.tsv"
SAMPLES_OUTPUT_FILENAME = "samples.tsv"
COUNTS_DIRNAME = "counts"

FEATURECOUNTS_ANNOTATION_COLUMNS = ("Chr", "Start", "End", "Strand", "Length")

_FEATURECOUNTS_PROGRAM_RE = re.compile(
    r"^#\s*Program:(?P<program>[^;]+);\s*Command:(?P<command>.*)$"
)
_INT_TOKEN_RE = re.compile(r"^[+-]?\d+$")
_FORBIDDEN_SAMPLE_CHARS = frozenset('/\\:*?"<>|')


class CountsImportError(ValueError):
    """Explicit validation/import error (never a silent fallback)."""


@dataclass
class ImportOptions:
    """Inputs/options for :func:`import_counts`."""

    source_format: str
    counts_path: Path
    samples_path: Path
    annotation_path: Path
    out_dir: Path
    sample_column: str = "Sample names"
    source_column: str | None = None
    annotation_gene_column: str = "gene_id"
    fractional_policy: str = "reject"
    suffix: str = DEFAULT_COUNTS_SUFFIX
    require_all_annotation_genes: bool = False
    allow_extra_count_files: bool = False
    report_path: Path | None = None


@dataclass
class _SampleRecord:
    name: str
    source: str
    metadata: dict[str, str]


@dataclass
class _FeatureCountsTable:
    path: Path
    comment_lines: list[str]
    featurecounts_metadata: dict[str, Any]
    count_columns: list[str]
    gene_ids: list[str]
    columns: list[list[int]]


@dataclass
class _FractionalTracker:
    policy: str
    n_values: int = 0
    n_affected: int = 0
    examples: list[dict[str, Any]] = field(default_factory=list)

    def observe_fractional(self, gene_id: str, sample: str, value: float, rounded: int) -> None:
        self.n_affected += 1
        if len(self.examples) < 10:
            self.examples.append(
                {
                    "gene_id": gene_id,
                    "sample": sample,
                    "value": value,
                    "rounded": rounded,
                }
            )

    def as_manifest(self) -> dict[str, Any]:
        if self.n_affected == 0:
            action = "none"
        elif self.policy == "round":
            action = "rounded"
        else:
            action = "rejected"
        return {
            "policy": self.policy,
            "n_values": self.n_values,
            "n_affected": self.n_affected,
            "action": action,
            "tolerance": FRACTIONAL_TOLERANCE,
            "examples": list(self.examples),
        }


def _examples(items: list[str], limit: int = 5) -> str:
    shown = ", ".join(str(item) for item in items[:limit])
    if len(items) > limit:
        shown += f", ... ({len(items)} total)"
    return shown


def _file_entry(path: Path, role: str, **extra: Any) -> dict[str, Any]:
    entry: dict[str, Any] = {
        "role": role,
        "path": path.as_posix(),
        "bytes": path.stat().st_size,
        "sha256": sha256_file(path),
    }
    entry.update(extra)
    return entry


def _normalize_options(
    options: ImportOptions,
) -> tuple[str, str, str, str, str, str]:
    source_format = str(options.source_format).strip()
    if source_format not in IMPORT_SUPPORTED_FORMATS:
        raise CountsImportError(
            f"unsupported --format {options.source_format!r}; expected one of "
            f"{list(IMPORT_SUPPORTED_FORMATS)}"
        )
    policy = str(options.fractional_policy).strip().lower()
    if policy not in FRACTIONAL_POLICIES:
        raise CountsImportError(
            f"unsupported fractional policy {options.fractional_policy!r}; expected "
            "'reject' (default) or 'round'"
        )
    sample_column = str(options.sample_column).strip()
    if not sample_column:
        raise CountsImportError("--sample-column must be a non-empty column name")
    annotation_gene_column = str(options.annotation_gene_column).strip()
    if not annotation_gene_column:
        raise CountsImportError("--annotation-gene-column must be a non-empty column name")
    suffix = str(options.suffix)
    if (
        not suffix
        or any(ch in suffix for ch in "/\\")
        or any(ord(ch) < 32 or ord(ch) == 127 for ch in suffix)
    ):
        raise CountsImportError(
            f"invalid counts suffix {options.suffix!r}: must be non-empty and contain no "
            "path separators or control characters"
        )
    raw_source_column = options.source_column
    if raw_source_column is None or not str(raw_source_column).strip():
        source_column = "count_column" if source_format == "featurecounts-matrix" else "File names"
    else:
        source_column = str(raw_source_column).strip()
    if source_column == sample_column:
        raise CountsImportError(
            f"--source-column and --sample-column must be different columns (both "
            f"{sample_column!r})"
        )
    return source_format, policy, sample_column, source_column, annotation_gene_column, suffix


def _validate_input_paths(
    source_format: str, counts_path: Path, samples_path: Path, annotation_path: Path
) -> None:
    if source_format == "featurecounts-matrix":
        if not counts_path.exists():
            raise CountsImportError(f"featureCounts matrix not found: {counts_path.as_posix()}")
        if not counts_path.is_file():
            raise CountsImportError(
                f"--counts must be a featureCounts matrix file for --format "
                f"featurecounts-matrix, got: {counts_path.as_posix()}"
            )
    else:
        if not counts_path.exists():
            raise CountsImportError(
                f"featureCounts tables directory not found: {counts_path.as_posix()}"
            )
        if not counts_path.is_dir():
            raise CountsImportError(
                f"--counts must be a directory of per-sample featureCounts tables for "
                f"--format featurecounts-tables, got: {counts_path.as_posix()}"
            )
    for label, path in (("samples mapping", samples_path), ("annotation table", annotation_path)):
        if not path.exists():
            raise CountsImportError(f"{label} not found: {path.as_posix()}")
        if not path.is_file():
            raise CountsImportError(f"{label} is not a file: {path.as_posix()}")


def _validate_out_dir_available(out_dir: Path) -> None:
    if out_dir.exists():
        if not out_dir.is_dir():
            raise CountsImportError(
                f"output path exists and is not a directory: {out_dir.as_posix()}"
            )
        existing = sorted(p.relative_to(out_dir).as_posix() for p in out_dir.rglob("*"))
        if existing:
            raise CountsImportError(
                f"output directory is not empty: {out_dir.as_posix()} "
                f"(e.g. {_examples(existing, 3)}); refusing to overwrite existing files. "
                "Remove it or choose a new --out-dir."
            )


def _validate_sample_name(name: str, mapping_path: Path) -> None:
    if is_missing_token(name):
        raise CountsImportError(
            f"samples mapping {mapping_path.as_posix()} contains an empty or missing sample name"
        )
    if name in (".", "..") or name.endswith("."):
        raise CountsImportError(
            f"invalid sample name {name!r} in {mapping_path.as_posix()}: unsafe as a file name"
        )
    for char in name:
        if ord(char) < 32 or ord(char) == 127 or char in _FORBIDDEN_SAMPLE_CHARS:
            raise CountsImportError(
                f"invalid sample name {name!r} in {mapping_path.as_posix()}: contains "
                f"unsupported character {char!r} for output file names"
            )


def _read_samples_mapping(
    path: Path, sample_column: str, source_column: str
) -> tuple[list[_SampleRecord], list[str]]:
    try:
        header, rows = read_strict_tsv(path)
    except FileNotFoundError as exc:
        raise CountsImportError(f"samples mapping not found: {path.as_posix()}") from exc
    except Exception as exc:
        raise CountsImportError(f"cannot read samples mapping {path.as_posix()}: {exc}") from exc
    missing = [col for col in (sample_column, source_column) if col not in header]
    if missing:
        raise CountsImportError(
            f"samples mapping {path.as_posix()} is missing required column(s): "
            f"{', '.join(missing)}; header columns: {header}"
        )
    if not rows:
        raise CountsImportError(f"samples mapping {path.as_posix()} contains no sample rows")
    metadata_columns = [h for h in header if h not in (sample_column, source_column)]
    if "Sample names" in metadata_columns:
        raise CountsImportError(
            f"samples mapping {path.as_posix()} contains a metadata column 'Sample names' "
            "which conflicts with the normalized samples.tsv header; rename the input "
            "--sample-column to 'Sample names'"
        )
    samples: list[_SampleRecord] = []
    seen_names: dict[str, int] = {}
    seen_casefold: dict[str, str] = {}
    for record_no, row in enumerate(rows, start=1):
        name = row[sample_column].strip()
        source = row[source_column].strip()
        if is_missing_token(name):
            raise CountsImportError(
                f"samples mapping {path.as_posix()}: data row {record_no} has an empty or "
                f"missing sample name in column {sample_column!r}"
            )
        _validate_sample_name(name, path)
        if name in seen_names:
            raise CountsImportError(
                f"samples mapping {path.as_posix()}: duplicate sample name {name!r} "
                f"(rows/data entries {seen_names[name]} and {record_no})"
            )
        folded = name.casefold()
        if folded in seen_casefold and seen_casefold[folded] != name:
            raise CountsImportError(
                f"samples mapping {path.as_posix()}: sample names {seen_casefold[folded]!r} "
                f"and {name!r} differ only by case; output count files would collide on "
                "case-insensitive filesystems"
            )
        seen_names[name] = record_no
        seen_casefold[folded] = name
        if is_missing_token(source):
            raise CountsImportError(
                f"samples mapping {path.as_posix()}: sample {name!r} has an empty or missing "
                f"source in column {source_column!r}"
            )
        metadata = {col: row[col] for col in metadata_columns}
        samples.append(_SampleRecord(name=name, source=source, metadata=metadata))
    return samples, metadata_columns


def _parse_featurecounts_metadata(comment_lines: list[str]) -> dict[str, Any]:
    metadata: dict[str, Any] = {
        "detected_from_comment": False,
        "program": None,
        "tool_name": None,
        "tool_version": None,
        "command": None,
        "comment_lines": list(comment_lines),
    }
    for line in comment_lines:
        match = _FEATURECOUNTS_PROGRAM_RE.match(line.strip())
        if not match:
            continue
        program = match.group("program").strip()
        parts = program.split()
        tool_name = parts[0] if parts else None
        tool_version = None
        if len(parts) > 1:
            tool_version = parts[1]
            if tool_version[:1] in ("v", "V") and tool_version[1:2].isdigit():
                tool_version = tool_version[1:]
        metadata.update(
            {
                "detected_from_comment": True,
                "program": program,
                "tool_name": tool_name,
                "tool_version": tool_version,
                "command": match.group("command").strip(),
            }
        )
        break
    return metadata


def _summarize_featurecounts(metadatas: list[dict[str, Any]]) -> dict[str, Any]:
    detected = [m for m in metadatas if m.get("detected_from_comment")]
    names = sorted({str(m["tool_name"]) for m in detected if m.get("tool_name")})
    versions = sorted({str(m["tool_version"]) for m in detected if m.get("tool_version")})
    return {
        "tool_name": names[0] if len(names) == 1 else None,
        "tool_version": versions[0] if len(versions) == 1 else None,
        "versions_observed": versions,
        "names_observed": names,
        "detected_in_files": len(detected),
        "total_count_files": len(metadatas),
        "source": "header_comment" if detected else "not_available",
    }


def _parse_count_value(
    token: str,
    *,
    path_label: str,
    line_no: int,
    gene_id: str,
    sample: str,
    tracker: _FractionalTracker,
) -> int:
    if is_missing_token(token):
        raise CountsImportError(
            f"{path_label}:{line_no}: missing/NA count value {token!r} for gene "
            f"{gene_id!r}, sample {sample!r}; missing values are never zero-filled"
        )
    if _INT_TOKEN_RE.match(token):
        value_int = int(token)
        if value_int < 0:
            raise CountsImportError(
                f"{path_label}:{line_no}: negative count value {value_int} for gene "
                f"{gene_id!r}, sample {sample!r}"
            )
        tracker.n_values += 1
        return value_int
    value_float = parse_finite_number(token)
    if value_float is None:
        raise CountsImportError(
            f"{path_label}:{line_no}: non-numeric or non-finite count value {token!r} for "
            f"gene {gene_id!r}, sample {sample!r}"
        )
    if value_float < 0:
        raise CountsImportError(
            f"{path_label}:{line_no}: negative count value {token!r} for gene "
            f"{gene_id!r}, sample {sample!r}"
        )
    rounded = int(round(value_float))
    tracker.n_values += 1
    if abs(value_float - rounded) > FRACTIONAL_TOLERANCE:
        tracker.observe_fractional(gene_id, sample, value_float, rounded)
    return rounded


def _parse_featurecounts_table(
    path: Path,
    tracker: _FractionalTracker,
    *,
    column_labeler: Callable[[list[str]], list[str]],
) -> _FeatureCountsTable:
    if not path.is_file():
        raise CountsImportError(f"featureCounts table not found: {path.as_posix()}")
    path_label = path.as_posix()
    comment_lines: list[str] = []
    header: list[str] | None = None
    header_line_no = 0
    count_indices: list[int] = []
    count_columns: list[str] = []
    column_labels: list[str] = []
    gene_ids: list[str] = []
    seen_genes: set[str] = set()
    columns: list[list[int]] = []

    try:
        fh = open(path, "r", encoding="utf-8-sig", newline="")
    except OSError as exc:
        raise CountsImportError(f"cannot open featureCounts table {path_label}: {exc}") from exc
    with fh:
        for line_no, raw_line in enumerate(fh, start=1):
            line = raw_line.rstrip("\r\n")
            if header is None:
                if not line.strip():
                    continue
                if line.lstrip().startswith("#"):
                    comment_lines.append(line.strip())
                    continue
                header_line_no = line_no
                header = [cell.strip() for cell in line.split("\t")]
                if len(header) < 2 or any(not cell for cell in header):
                    raise CountsImportError(
                        f"{path_label}:{line_no}: featureCounts header must contain at least "
                        "two non-empty tab-separated column names (Geneid + count columns); "
                        f"got {header}"
                    )
                duplicates = sorted({cell for cell in header if header.count(cell) > 1})
                if duplicates:
                    raise CountsImportError(
                        f"{path_label}:{line_no}: duplicate column name(s) in featureCounts "
                        f"header: {_examples(duplicates)}"
                    )
                if header[0] != "Geneid":
                    raise CountsImportError(
                        f"{path_label}:{line_no}: missing required first column 'Geneid' in "
                        f"featureCounts table; got {header[0]!r}"
                    )
                metadata_columns = list(FEATURECOUNTS_ANNOTATION_COLUMNS)
                if header[1:6] == metadata_columns:
                    first_count_index = 6
                else:
                    present_metadata = [c for c in metadata_columns if c in header[1:]]
                    if present_metadata:
                        raise CountsImportError(
                            f"{path_label}:{line_no}: unrecognized featureCounts annotation "
                            "columns: expected prefix Geneid, Chr, Start, End, Strand, Length "
                            "or Geneid followed directly by count columns; found "
                            f"{present_metadata} in header {header}"
                        )
                    first_count_index = 1
                if len(header) <= first_count_index:
                    raise CountsImportError(
                        f"{path_label}:{line_no}: featureCounts table has no sample count "
                        f"columns after {header[:first_count_index]}"
                    )
                count_indices = list(range(first_count_index, len(header)))
                count_columns = header[first_count_index:]
                column_labels = list(column_labeler(count_columns))
                if len(column_labels) != len(count_columns):
                    raise CountsImportError(
                        f"internal error: column label mapping returned "
                        f"{len(column_labels)} labels for {len(count_columns)} count columns"
                    )
                columns = [[] for _ in count_columns]
                continue
            if not line.strip():
                continue
            fields = line.split("\t")
            if len(fields) != len(header):
                raise CountsImportError(
                    f"{path_label}:{line_no}: expected {len(header)} tab-separated columns, "
                    f"got {len(fields)}"
                )
            gene_id = fields[0].strip()
            if is_missing_token(gene_id):
                raise CountsImportError(
                    f"{path_label}:{line_no}: empty or missing gene ID in featureCounts "
                    "table (missing values are never zero-filled)"
                )
            if gene_id in seen_genes:
                raise CountsImportError(
                    f"{path_label}:{line_no}: duplicate gene ID {gene_id!r} in featureCounts table"
                )
            seen_genes.add(gene_id)
            gene_ids.append(gene_id)
            for col_pos, field_index in enumerate(count_indices):
                value = _parse_count_value(
                    fields[field_index].strip(),
                    path_label=path_label,
                    line_no=line_no,
                    gene_id=gene_id,
                    sample=column_labels[col_pos],
                    tracker=tracker,
                )
                columns[col_pos].append(value)

    if header is None:
        raise CountsImportError(
            f"{path_label}: no featureCounts header found (file is empty or contains only "
            "comment lines)"
        )
    if not gene_ids:
        raise CountsImportError(
            f"{path_label}:{header_line_no}: featureCounts table contains no gene rows"
        )
    return _FeatureCountsTable(
        path=path,
        comment_lines=comment_lines,
        featurecounts_metadata=_parse_featurecounts_metadata(comment_lines),
        count_columns=count_columns,
        gene_ids=gene_ids,
        columns=columns,
    )


def _resolve_table_files(
    counts_dir: Path,
    samples: list[_SampleRecord],
    source_column: str,
    allow_extra_count_files: bool,
) -> tuple[list[tuple[_SampleRecord, str, Path]], list[str]]:
    resolved: list[tuple[_SampleRecord, str, Path]] = []
    seen_rel: dict[str, str] = {}
    for sample in samples:
        try:
            rel = safe_relative_path(sample.source, strip_leading_dot=True)
        except ValueError as exc:
            raise CountsImportError(
                f"samples mapping: sample {sample.name!r} has invalid {source_column!r} "
                f"path {sample.source!r}: {exc}"
            ) from exc
        assert rel is not None
        if rel in seen_rel:
            raise CountsImportError(
                f"samples mapping: {source_column!r} path {rel!r} is mapped to multiple "
                f"samples: {seen_rel[rel]!r} and {sample.name!r}"
            )
        seen_rel[rel] = sample.name
        file_path = counts_dir / rel
        if not file_path.is_file():
            raise CountsImportError(
                f"samples mapping: count file for sample {sample.name!r} not found: "
                f"{file_path.as_posix()} (resolved from {source_column!r}={sample.source!r} "
                f"under {counts_dir.as_posix()})"
            )
        resolved.append((sample, rel, file_path))

    all_files = sorted(
        (p for p in counts_dir.rglob("*") if p.is_file()),
        key=lambda p: p.relative_to(counts_dir).as_posix(),
    )
    mapped_resolved = {file_path.resolve() for _, _, file_path in resolved}
    extra = [
        p.relative_to(counts_dir).as_posix()
        for p in all_files
        if p.resolve() not in mapped_resolved
    ]
    if extra and not allow_extra_count_files:
        raise CountsImportError(
            f"counts directory {counts_dir.as_posix()} contains {len(extra)} file(s) not "
            f"referenced by the samples mapping ({source_column!r}): {_examples(extra)}. "
            "Map every count table explicitly or pass --allow-extra-count-files to ignore "
            "them (recorded in the manifest)."
        )
    return resolved, (extra if allow_extra_count_files else [])


def _read_annotation(path: Path, gene_column: str) -> tuple[list[str], dict[str, dict[str, str]]]:
    try:
        header, rows = read_strict_tsv(path)
    except FileNotFoundError as exc:
        raise CountsImportError(f"annotation table not found: {path.as_posix()}") from exc
    except Exception as exc:
        raise CountsImportError(f"cannot read annotation table {path.as_posix()}: {exc}") from exc
    if gene_column not in header:
        raise CountsImportError(
            f"annotation table {path.as_posix()} is missing required gene ID column "
            f"{gene_column!r}; header columns: {header}"
        )
    gene_rows: dict[str, dict[str, str]] = {}
    for record_no, row in enumerate(rows, start=1):
        gene_id = row[gene_column].strip()
        if is_missing_token(gene_id):
            raise CountsImportError(
                f"annotation table {path.as_posix()}: data row {record_no} has an empty or "
                f"missing gene ID in column {gene_column!r}"
            )
        if gene_id in gene_rows:
            raise CountsImportError(
                f"annotation table {path.as_posix()}: duplicate gene ID {gene_id!r}"
            )
        gene_rows[gene_id] = row
    if not gene_rows:
        raise CountsImportError(f"annotation table {path.as_posix()} contains no gene rows")
    return header, gene_rows


def _fractional_reject_message(tracker: _FractionalTracker) -> str:
    example_text = ", ".join(
        f"{e['gene_id']}/{e['sample']}={format(e['value'], '.12g')}" for e in tracker.examples
    )
    return (
        f"Non-integer (fractional) count values: {tracker.n_affected} of "
        f"{tracker.n_values} values; policy='reject' (default). Refusing to round "
        f"silently; affected values: {example_text}"
        + (
            f" ... ({tracker.n_affected} total)"
            if tracker.n_affected > len(tracker.examples)
            else ""
        )
        + ". Provide integer raw counts or pass --fractional-policy round explicitly to "
        "round them to the nearest integer (the number and examples of rounded values are "
        "recorded in the manifest, matching the RTrans counts contract)."
    )


def _genes_digest(gene_ids: list[str]) -> str:
    return sha256_bytes(("\n".join(gene_ids) + "\n").encode("utf-8"))


def _version_suffix_diagnostic(
    unknown_count_genes: list[str], annotation_rows: dict[str, dict[str, str]]
) -> str:
    """Describe version-suffix mismatches without ever remapping identifiers.

    Count/annotation identifiers must match exactly.  When an identifier only
    differs by a trailing ``.<digits>`` version suffix from an annotation ID,
    the error message names the pairs explicitly so users can remap versions
    upstream instead of guessing why every ID failed.
    """
    pairs: list[str] = []
    for gene_id in unknown_count_genes:
        base = re.sub(r"\.\d+$", "", gene_id)
        if base != gene_id and base in annotation_rows:
            pairs.append(f"{gene_id} -> {base}")
    if not pairs:
        return ""
    return (
        " Version-suffix diagnostic (no automatic version stripping is performed): "
        f"{_examples(pairs, 5)} match annotation ID(s) only after removing a "
        "trailing .<digits> version suffix. Make count and annotation ID versions "
        "identical explicitly or remap them upstream before import."
    )


def _write_count_file(path: Path, gene_ids: list[str], counts: list[int]) -> tuple[str, int]:
    path.parent.mkdir(parents=True, exist_ok=True)
    digest = hashlib.sha256()
    size = 0
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        for gene_id, count in zip(gene_ids, counts):
            line = f"{gene_id}\t{int(count)}\n"
            data = line.encode("utf-8")
            fh.write(line)
            digest.update(data)
            size += len(data)
    return digest.hexdigest(), size


def _render_report_html(manifest: dict[str, Any]) -> str:
    esc = html_escape
    validation = manifest["validation"]
    counts = manifest["counts"]
    source = manifest["source"]
    fc = source.get("featurecounts", {})
    lines = [
        "<!DOCTYPE html>",
        '<html lang="en">',
        "<head>",
        '<meta charset="utf-8">',
        "<title>RTrans counts import report</title>",
        "<style>",
        "body{font-family:sans-serif;margin:2em;line-height:1.4}",
        "table{border-collapse:collapse;margin:1em 0}",
        "th,td{border:1px solid #ccc;padding:4px 8px;text-align:left;vertical-align:top}",
        "code{background:#f5f5f5;padding:1px 3px}",
        "</style>",
        "</head>",
        "<body>",
        "<h1>RTrans counts import report</h1>",
        (
            f"<p>Generated at <code>{esc(manifest['created_at'])}</code> by "
            f"<code>{esc(manifest['tool']['name'])}</code> "
            f"v{esc(manifest['tool']['version'])} (issue #47 optional adapter; "
            "raw-read processing is external).</p>"
        ),
        "<h2>Summary</h2>",
        "<ul>",
        f"<li>Source format: <code>{esc(source['format'])}</code></li>",
        (
            f"<li>Input counts: <code>{esc(source['counts_input'])}</code> "
            f"(featureCounts tool: {esc(fc.get('tool_name') or 'not detected')}, "
            f"version: {esc(fc.get('tool_version') or 'not available')})</li>"
        ),
        f"<li>Genes: {counts['n_genes']}; samples: {counts['n_samples']}; "
        f"total counts: {counts['total_counts']}</li>",
        (
            f"<li>Fractional policy: <code>{esc(validation['fractional_counts']['policy'])}"
            f"</code>; affected values: {validation['fractional_counts']['n_affected']} "
            f"(action: {esc(validation['fractional_counts']['action'])})</li>"
        ),
        (
            f"<li>Annotation genes without counts: "
            f"{manifest['annotation']['n_annotation_genes_without_counts']}</li>"
        ),
        "</ul>",
        "<h2>Inputs</h2>",
        "<table><thead><tr><th>Role</th><th>Path</th><th>Bytes</th><th>SHA-256</th></tr></thead><tbody>",
    ]
    for entry in manifest["inputs"]:
        role = entry["role"]
        if entry.get("sample"):
            role += f" ({entry['sample']})"
        lines.append(
            f"<tr><td>{esc(role)}</td><td><code>{esc(entry['path'])}</code></td>"
            f"<td>{entry['bytes']}</td><td><code>{esc(entry['sha256'])}</code></td></tr>"
        )
    lines.extend(
        [
            "</tbody></table>",
            "<h2>Samples</h2>",
            "<table><thead><tr><th>Sample</th><th>Source</th><th>Output file</th>"
            "<th>Genes</th><th>Library size</th><th>SHA-256</th></tr></thead><tbody>",
        ]
    )
    for sample in manifest["samples"]:
        lines.append(
            f"<tr><td>{esc(sample['sample'])}</td><td><code>{esc(sample['source'])}</code></td>"
            f"<td><code>{esc(sample['output_file'])}</code></td><td>{sample['n_genes']}</td>"
            f"<td>{sample['library_size']}</td><td><code>{esc(sample['sha256'])}</code></td></tr>"
        )
    lines.extend(["</tbody></table>", "<h2>Validation checks</h2>", "<ul>"])
    for check in validation["checks"]:
        lines.append(
            f"<li><strong>{esc(check['name'])}</strong>: {esc(check['status'])}"
            f" — {esc(check.get('detail', ''))}</li>"
        )
    lines.append("</ul>")
    warnings = validation.get("warnings") or []
    lines.append("<h2>Warnings</h2>")
    if warnings:
        lines.append("<ul>")
        for warning in warnings:
            lines.append(f"<li><code>{esc(warning['code'])}</code>: {esc(warning['message'])}</li>")
        lines.append("</ul>")
    else:
        lines.append("<p>None.</p>")
    cfg = manifest["rtrans_config"]
    lines.extend(
        [
            "<h2>RTrans configuration reference</h2>",
            "<pre><code>",
            esc(
                "samples: {}\ncounts:\n  dir: {}\n  suffix: {}\n  table: null".format(
                    cfg["samples"], cfg["counts"]["dir"], cfg["counts"]["suffix"]
                )
            ),
            "</code></pre>",
            "</body>",
            "</html>",
            "",
        ]
    )
    return "\n".join(lines)


def _resolve_report_target(
    out_dir: Path, report_path: Path | None
) -> tuple[str | None, Path | None]:
    """Return (relative path inside out_dir or None, external target or None)."""
    if report_path is None:
        return None, None
    if report_path.is_absolute():
        resolved = report_path.resolve()
        try:
            rel = resolved.relative_to(out_dir.resolve()).as_posix()
        except ValueError:
            return None, report_path
        return rel, None
    try:
        safe_rel = safe_relative_path(report_path.as_posix(), strip_leading_dot=True)
    except ValueError as exc:
        raise CountsImportError(f"invalid --report path {report_path.as_posix()!r}: {exc}") from exc
    assert safe_rel is not None
    return safe_rel, None


def import_counts(options: ImportOptions, *, now: datetime | None = None) -> dict[str, Any]:
    """Validate and import featureCounts outputs into the RTrans counts contract.

    Writes ``counts/<sample><suffix>``, ``samples.tsv``, optional
    ``unmapped_annotation_genes.tsv``, optional HTML report and
    ``import_manifest.json`` under ``options.out_dir``.  Returns the manifest
    dictionary.  Raises :class:`CountsImportError` on any validation error
    without writing/overwriting output files.
    """
    source_format, policy, sample_column, source_column, annotation_column, suffix = (
        _normalize_options(options)
    )
    counts_path = Path(options.counts_path)
    samples_path = Path(options.samples_path)
    annotation_path = Path(options.annotation_path)
    out_dir = Path(options.out_dir)
    report_path = Path(options.report_path) if options.report_path is not None else None

    _validate_input_paths(source_format, counts_path, samples_path, annotation_path)
    _validate_out_dir_available(out_dir)
    report_rel, report_external = _resolve_report_target(out_dir, report_path)

    created_at = utc_now_iso(now)
    samples, metadata_columns = _read_samples_mapping(samples_path, sample_column, source_column)
    annotation_header, annotation_rows = _read_annotation(annotation_path, annotation_column)

    tracker = _FractionalTracker(policy=policy)
    checks: list[dict[str, str]] = [
        {
            "name": "samples_mapping_columns",
            "status": "passed",
            "detail": (
                f"{len(samples)} samples; required columns present: "
                f"{sample_column!r}, {source_column!r}"
            ),
        },
        {
            "name": "sample_names_unique",
            "status": "passed",
            "detail": "non-empty unique sample names; safe output file names",
        },
        {
            "name": "annotation_table",
            "status": "passed",
            "detail": (
                f"{len(annotation_rows)} genes; gene ID column {annotation_column!r}; "
                "unique non-empty IDs"
            ),
        },
    ]

    inputs: list[dict[str, Any]] = [
        _file_entry(samples_path, "samples_mapping"),
        _file_entry(annotation_path, "annotation"),
    ]
    fc_metadatas: list[dict[str, Any]] = []
    ignored_extra_files: list[str] = []

    if source_format == "featurecounts-matrix":
        source_to_sample: dict[str, str] = {}
        for sample in samples:
            if sample.source in source_to_sample:
                raise CountsImportError(
                    f"samples mapping: {source_column!r} value {sample.source!r} is mapped "
                    f"to multiple samples: {source_to_sample[sample.source]!r} and "
                    f"{sample.name!r}"
                )
            source_to_sample[sample.source] = sample.name

        def label_matrix_columns(count_columns: list[str]) -> list[str]:
            missing_sources = [s.source for s in samples if s.source not in count_columns]
            if missing_sources:
                raise CountsImportError(
                    f"samples mapping references {source_column!r} value(s) not present in "
                    f"featureCounts matrix {counts_path.as_posix()}: "
                    f"{_examples(missing_sources)}; available matrix count columns: "
                    f"{_examples(count_columns)}"
                )
            unmapped_columns = [
                column for column in count_columns if column not in source_to_sample
            ]
            if unmapped_columns:
                raise CountsImportError(
                    f"featureCounts matrix {counts_path.as_posix()} contains count column(s) "
                    f"not mapped in samples mapping ({source_column!r}): "
                    f"{_examples(unmapped_columns)}; map every count column exactly once "
                    "(no silent sample dropping)"
                )
            return [source_to_sample[column] for column in count_columns]

        table = _parse_featurecounts_table(
            counts_path, tracker, column_labeler=label_matrix_columns
        )
        col_index = {column: i for i, column in enumerate(table.count_columns)}
        gene_ids = table.gene_ids
        sample_columns = [table.columns[col_index[s.source]] for s in samples]
        fc_metadatas = [table.featurecounts_metadata]
        inputs.append(
            _file_entry(
                counts_path,
                "counts_matrix",
                featurecounts=table.featurecounts_metadata,
            )
        )
        checks.append(
            {
                "name": "sample_source_mapping",
                "status": "passed",
                "detail": (
                    f"all {len(table.count_columns)} matrix count columns mapped "
                    f"one-to-one to {len(samples)} samples"
                ),
            }
        )
        checks.append(
            {
                "name": "counts_table_structure",
                "status": "passed",
                "detail": (
                    f"featureCounts matrix with {len(gene_ids)} genes and "
                    f"{len(table.count_columns)} count columns"
                ),
            }
        )
    else:
        resolved_tables, ignored_extra_files = _resolve_table_files(
            counts_path,
            samples,
            source_column,
            bool(options.allow_extra_count_files),
        )
        reference_gene_ids: list[str] | None = None
        reference_path: Path | None = None
        sample_columns = []
        for sample, rel, file_path in resolved_tables:

            def single_column_labeler(
                count_columns: list[str],
                *,
                sample_name: str = sample.name,
                table_path: Path = file_path,
            ) -> list[str]:
                if len(count_columns) != 1:
                    raise CountsImportError(
                        f"per-sample featureCounts table {table_path.as_posix()} for sample "
                        f"{sample_name!r} must contain exactly one sample count column after "
                        f"annotation columns (found {len(count_columns)}: "
                        f"{_examples(count_columns)}); combined multi-sample featureCounts "
                        "matrices must use --format featurecounts-matrix"
                    )
                return [sample_name]

            table = _parse_featurecounts_table(
                file_path, tracker, column_labeler=single_column_labeler
            )
            if reference_gene_ids is None:
                reference_gene_ids = table.gene_ids
                reference_path = file_path
            elif table.gene_ids != reference_gene_ids:
                ref_set = set(reference_gene_ids)
                cur_set = set(table.gene_ids)
                if ref_set == cur_set:
                    detail = "same gene set but different gene order"
                else:
                    missing = [g for g in reference_gene_ids if g not in cur_set]
                    extra = [g for g in table.gene_ids if g not in ref_set]
                    detail = (
                        f"{len(missing)} missing (e.g. {_examples(missing, 3)}) and "
                        f"{len(extra)} extra (e.g. {_examples(extra, 3)}) gene IDs"
                    )
                raise CountsImportError(
                    "per-sample featureCounts tables must have identical gene IDs in "
                    f"identical order: {file_path.as_posix()} differs from "
                    f"{reference_path.as_posix() if reference_path else '?'} ({detail}); "
                    "genes are never dropped, reordered or zero-filled silently"
                )
            sample_columns.append(table.columns[0])
            fc_metadatas.append(table.featurecounts_metadata)
            inputs.append(
                _file_entry(
                    file_path,
                    "count_table",
                    sample=sample.name,
                    source=rel,
                    featurecounts=table.featurecounts_metadata,
                )
            )
        assert reference_gene_ids is not None
        gene_ids = reference_gene_ids
        checks.append(
            {
                "name": "sample_source_mapping",
                "status": "passed",
                "detail": (
                    f"{len(resolved_tables)} per-sample featureCounts tables mapped "
                    "one-to-one to samples"
                ),
            }
        )
        checks.append(
            {
                "name": "gene_set_consistency",
                "status": "passed",
                "detail": (
                    f"all {len(resolved_tables)} tables share identical gene IDs/order "
                    f"({len(gene_ids)} genes)"
                ),
            }
        )
        checks.append(
            {
                "name": "counts_table_structure",
                "status": "passed",
                "detail": (
                    f"{len(resolved_tables)} per-sample featureCounts tables with "
                    f"{len(gene_ids)} genes each"
                ),
            }
        )

    checks.append(
        {
            "name": "count_values_valid",
            "status": "passed",
            "detail": (f"{tracker.n_values} count values parsed as finite non-negative numbers"),
        }
    )
    if policy == "reject" and tracker.n_affected > 0:
        raise CountsImportError(_fractional_reject_message(tracker))
    checks.append(
        {
            "name": "fractional_counts_policy",
            "status": "passed",
            "detail": (
                f"policy={policy!r}; {tracker.n_affected} fractional value(s) "
                + ("rounded explicitly" if tracker.n_affected else "observed")
            ),
        }
    )

    count_gene_set = set(gene_ids)
    unknown_count_genes = [g for g in gene_ids if g not in annotation_rows]
    if unknown_count_genes:
        raise CountsImportError(
            f"annotation compatibility failed: {len(unknown_count_genes)} count gene ID(s) "
            f"are not present in annotation table {annotation_path.as_posix()} "
            f"(column {annotation_column!r}): {_examples(unknown_count_genes, 10)}. Count and "
            "annotation identifiers must use the exact same ID space/version; IDs are never "
            "stripped, aliased or remapped automatically."
            + _version_suffix_diagnostic(unknown_count_genes, annotation_rows)
        )
    annotation_only = sorted(g for g in annotation_rows if g not in count_gene_set)
    if annotation_only and options.require_all_annotation_genes:
        raise CountsImportError(
            f"annotation compatibility failed: {len(annotation_only)} annotation gene ID(s) "
            f"have no counts in the imported data: {_examples(annotation_only, 10)}; "
            "--require-all-annotation-genes requires complete gene coverage (omit the flag "
            "to record them explicitly as unmapped instead)"
        )
    checks.append(
        {
            "name": "annotation_id_compatibility",
            "status": "passed",
            "detail": (
                f"all {len(gene_ids)} count gene IDs are present in annotation "
                f"({len(annotation_only)} annotation gene(s) without counts)"
            ),
        }
    )

    warnings: list[dict[str, Any]] = []
    if annotation_only:
        warnings.append(
            {
                "code": "annotation_genes_without_counts",
                "message": (
                    f"{len(annotation_only)} annotation gene ID(s) have no counts: "
                    f"{_examples(annotation_only, 5)}; full list written to "
                    f"{UNMAPPED_ANNOTATION_FILENAME}"
                ),
                "count": len(annotation_only),
            }
        )
    if ignored_extra_files:
        warnings.append(
            {
                "code": "extra_count_files_ignored",
                "message": (
                    f"{len(ignored_extra_files)} unreferenced file(s) in counts directory "
                    f"ignored via --allow-extra-count-files: {_examples(ignored_extra_files)}"
                ),
                "count": len(ignored_extra_files),
            }
        )
    if tracker.n_affected > 0 and policy == "round":
        warnings.append(
            {
                "code": "fractional_counts_rounded",
                "message": (
                    f"{tracker.n_affected} fractional count value(s) were explicitly rounded "
                    "to the nearest integer under --fractional-policy round; examples: "
                    + ", ".join(
                        f"{e['gene_id']}/{e['sample']}={format(e['value'], '.12g')}->{e['rounded']}"
                        for e in tracker.examples
                    )
                ),
                "count": tracker.n_affected,
            }
        )

    sample_entries: list[dict[str, Any]] = []
    total_counts = 0
    zero_values = 0
    for sample, counts in zip(samples, sample_columns):
        if len(counts) != len(gene_ids):
            raise CountsImportError(
                f"internal error: sample {sample.name!r} has {len(counts)} count values "
                f"for {len(gene_ids)} genes"
            )
        sample_total = int(sum(counts))
        total_counts += sample_total
        zero_values += sum(1 for value in counts if value == 0)
        sample_entries.append(
            {
                "sample": sample.name,
                "source": sample.source,
                "output_file": f"{COUNTS_DIRNAME}/{sample.name}{suffix}",
                "n_genes": len(gene_ids),
                "library_size": sample_total,
                "sha256": None,
                "bytes": None,
            }
        )

    out_dir_resolved = out_dir.resolve()
    out_parent = out_dir_resolved.parent
    out_parent.mkdir(parents=True, exist_ok=True)
    tmp_dir = Path(tempfile.mkdtemp(prefix=f".{out_dir_resolved.name}.tmp-", dir=str(out_parent)))
    try:
        counts_tmp = tmp_dir / COUNTS_DIRNAME
        counts_tmp.mkdir()
        output_files: list[dict[str, Any]] = []
        for sample_entry, counts in zip(sample_entries, sample_columns):
            rel_output = sample_entry["output_file"]
            target = tmp_dir / rel_output
            sha, size = _write_count_file(target, gene_ids, counts)
            sample_entry["sha256"] = sha
            sample_entry["bytes"] = size
            output_files.append({"path": rel_output, "sha256": sha, "bytes": size})

        samples_tmp = tmp_dir / SAMPLES_OUTPUT_FILENAME
        output_columns = ["Sample names"] + metadata_columns
        rows_out = [
            [sample.name] + [sample.metadata[col] for col in metadata_columns] for sample in samples
        ]
        write_tsv(samples_tmp, output_columns, rows_out)
        samples_sha = sha256_file(samples_tmp)
        samples_size = samples_tmp.stat().st_size
        output_files.append(
            {"path": SAMPLES_OUTPUT_FILENAME, "sha256": samples_sha, "bytes": samples_size}
        )

        unmapped_block: dict[str, Any] = {
            "count": len(annotation_only),
            "examples": annotation_only[:20],
            "file": None,
            "sha256": None,
            "bytes": None,
            "meaning": "annotation gene_id entries with no counts in the imported dataset",
        }
        if annotation_only:
            sidecar_tmp = tmp_dir / UNMAPPED_ANNOTATION_FILENAME
            side_header = ["gene_id"]
            if "gene_name" in annotation_header:
                side_header.append("gene_name")
            side_rows = []
            for gene_id in annotation_only:
                row = {"gene_id": gene_id}
                if "gene_name" in side_header:
                    row["gene_name"] = annotation_rows[gene_id].get("gene_name", "")
                side_rows.append(row)
            write_tsv(sidecar_tmp, side_header, side_rows)
            side_sha = sha256_file(sidecar_tmp)
            side_size = sidecar_tmp.stat().st_size
            unmapped_block.update(
                {
                    "file": UNMAPPED_ANNOTATION_FILENAME,
                    "sha256": side_sha,
                    "bytes": side_size,
                }
            )
            output_files.append(
                {
                    "path": UNMAPPED_ANNOTATION_FILENAME,
                    "sha256": side_sha,
                    "bytes": side_size,
                }
            )

        fc_summary = _summarize_featurecounts(fc_metadatas)
        manifest: dict[str, Any] = {
            "schema_version": IMPORT_SCHEMA_VERSION,
            "kind": IMPORT_KIND,
            "status": "ok",
            "created_at": created_at,
            "tool": {
                "name": IMPORT_TOOL_NAME,
                "version": IMPORT_TOOL_VERSION,
                "python": platform.python_version(),
            },
            "source": {
                "format": source_format,
                "counts_input": counts_path.as_posix(),
                "featurecounts": fc_summary,
            },
            "parameters": {
                "format": source_format,
                "sample_column": sample_column,
                "source_column": source_column,
                "annotation_gene_column": annotation_column,
                "fractional_policy": policy,
                "fractional_tolerance": FRACTIONAL_TOLERANCE,
                "suffix": suffix,
                "require_all_annotation_genes": bool(options.require_all_annotation_genes),
                "allow_extra_count_files": bool(options.allow_extra_count_files),
            },
            "inputs": inputs,
            "annotation": {
                "path": annotation_path.as_posix(),
                "gene_id_column": annotation_column,
                "columns": annotation_header,
                "n_genes": len(annotation_rows),
                "n_count_genes": len(gene_ids),
                "n_count_genes_unknown_in_annotation": 0,
                "n_annotation_genes_without_counts": len(annotation_only),
                "unmapped_annotation_genes": unmapped_block,
            },
            "samples": sample_entries,
            "counts": {
                "n_genes": len(gene_ids),
                "n_samples": len(samples),
                "total_counts": total_counts,
                "zero_count_values": zero_values,
                "genes_sha256": _genes_digest(gene_ids),
                "layout": (
                    "per-sample TSV files counts/<sample><suffix> with two tab-separated "
                    "columns (gene_id, integer count) and no header"
                ),
            },
            "validation": {
                "fractional_counts": tracker.as_manifest(),
                "ignored_count_files": ignored_extra_files,
                "warnings": warnings,
                "errors": [],
                "checks": sorted(checks, key=lambda c: c["name"]),
            },
            "outputs": {
                "counts_dir": COUNTS_DIRNAME,
                "counts_suffix": suffix,
                "samples_tsv": {
                    "path": SAMPLES_OUTPUT_FILENAME,
                    "sha256": samples_sha,
                    "bytes": samples_size,
                },
                "unmapped_annotation_genes": unmapped_block if annotation_only else None,
                "report": None,
                "manifest": IMPORT_MANIFEST_FILENAME,
                "files": output_files,
            },
            "rtrans_config": {
                "samples": SAMPLES_OUTPUT_FILENAME,
                "counts": {
                    "dir": COUNTS_DIRNAME,
                    "suffix": suffix,
                    "table": None,
                },
                "note": (
                    "Paths are relative to the import output directory; merge your metadata "
                    "columns into samples.tsv/config as needed."
                ),
            },
        }

        report_sha = None
        report_bytes = None
        report_manifest_path = None
        if report_rel is not None or report_external is not None:
            if report_rel is not None:
                report_manifest_path = report_rel
            elif report_path is not None:
                report_manifest_path = report_path.as_posix()
            report_text = _render_report_html(manifest)
            report_sha = sha256_bytes(report_text.encode("utf-8"))
            report_bytes = len(report_text.encode("utf-8"))
            manifest["outputs"]["report"] = {
                "path": report_manifest_path,
                "sha256": report_sha,
                "bytes": report_bytes,
            }
            if report_rel is not None:
                report_tmp = tmp_dir / report_rel
                report_tmp.parent.mkdir(parents=True, exist_ok=True)
                atomic_write_text(report_tmp, report_text)
                output_files.append(
                    {
                        "path": report_rel,
                        "sha256": report_sha,
                        "bytes": report_bytes,
                    }
                )
            else:
                assert report_external is not None
                atomic_write_text(report_external, report_text)
            manifest["outputs"]["files"] = output_files

        atomic_write_json(
            tmp_dir / IMPORT_MANIFEST_FILENAME,
            manifest,
            indent=2,
            sort_keys=True,
            ensure_ascii=False,
        )

        if out_dir_resolved.exists():
            try:
                out_dir_resolved.rmdir()
            except OSError as exc:
                raise CountsImportError(
                    f"output directory became non-empty while importing: "
                    f"{out_dir_resolved.as_posix()}: {exc}"
                ) from exc
        try:
            os.replace(tmp_dir, out_dir_resolved)
        except OSError as exc:
            raise CountsImportError(
                f"cannot publish import outputs to {out_dir_resolved.as_posix()}: {exc}"
            ) from exc
    except Exception:
        shutil.rmtree(tmp_dir, ignore_errors=True)
        raise

    return manifest


__all__ = [
    "COUNTS_DIRNAME",
    "DEFAULT_COUNTS_SUFFIX",
    "FRACTIONAL_POLICIES",
    "FRACTIONAL_TOLERANCE",
    "IMPORT_KIND",
    "IMPORT_MANIFEST_FILENAME",
    "IMPORT_SCHEMA_VERSION",
    "IMPORT_SUPPORTED_FORMATS",
    "IMPORT_TOOL_NAME",
    "IMPORT_TOOL_VERSION",
    "SAMPLES_OUTPUT_FILENAME",
    "UNMAPPED_ANNOTATION_FILENAME",
    "CountsImportError",
    "ImportOptions",
    "import_counts",
]
