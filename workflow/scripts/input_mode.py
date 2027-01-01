"""Explicit mRNA / miRNA input mode resolution, detection and labels (issue #91).

RTrans is a gene-centric expression pipeline.  Small-RNA inputs (mature
miRNAs, pre-miRNAs, pri-miRNAs) can still be analysed through the
organism-independent modern DE stack, but mRNA-only annotation, GO/pathway
gene sets, orthology and gene-centric labels must not be fabricated or
silently assumed.  This module is the single source of truth for:

* the canonical configuration contract:
  ``input_type: mrna|mirna`` (explicit) and ``mirna_mode: auto|true|false``
  (George-compatible alias), plus ``mirna_detection`` thresholds/patterns
  and ``mirna_annotation`` (miRBase-style table / target genes / direct
  annotation);
* deterministic feature-ID detection (configurable regex patterns and
  proportion thresholds), never triggered by a missing organism annotation;
* identifier classification that keeps mature, precursor (pre-miRNA) and
  primary (pri-miRNA) identifiers distinct without collapsing or relabelling
  them;
* validation helpers for miRBase-style annotation tables and optional
  target/direct annotation inputs;
* manifest/plan metadata (mode, source, detection reason/thresholds,
  annotation source, skipped mRNA-only resources) and locale-aware labels
  (``gene -> miRNA``).

The default configuration (both keys absent) keeps historical mRNA behaviour
for gene/transcript feature IDs.  Automatic detection is deterministic and
auditable: it inspects the configured count-matrix feature IDs only and
records fraction/threshold/reason.  For ``species: other`` (the unresolved
custom profile) automatic detection warns and requires an explicit mode when
the observed miRNA fraction falls in the ambiguous band.
"""
from __future__ import annotations

import csv
import glob
import hashlib
import os
import re
from pathlib import Path

INPUT_TYPES = ("mrna", "mirna")
MIRNA_MODE_AUTO = "auto"
DEFAULT_THRESHOLD = 0.70
DEFAULT_AMBIGUOUS_MIN_FRACTION = 0.10
DEFAULT_MINIMUM_FEATURES = 1
DEFAULT_THRESHOLD_AUTO = DEFAULT_THRESHOLD
DEFAULT_SHA256_RE = re.compile(r"^[0-9a-f]{64}$")

# Pattern classes are evaluated in this precedence order so that pri-/pre-
# identifiers are never misclassified as mature miRNAs.
CLASS_ORDER = ("primary", "precursor", "mature")
CLASS_DISPLAY = {
    "mature": "mature miRNA",
    "precursor": "pre-miRNA (precursor)",
    "primary": "pri-miRNA (primary transcript)",
    "other": "unclassified",
}

DEFAULT_PATTERNS = {
    # pri-miRNA: pri-miR-21, hsa-pri-mir-21
    "primary": [
        r"^(?:[a-z]{2,5}-)?pri-(?:miR|mir|let)-[0-9]+[A-Za-z0-9*-]*(?:-[A-Za-z0-9*]+)*$",
    ],
    # pre-miRNA / precursor stem-loop: hsa-mir-21, hsa-pre-mir-21, pre-miR-21
    # (lowercase `mir` / explicit `pre-`); `mir` without pre- is miRBase
    # precursor naming.
    "precursor": [
        r"^(?:[a-z]{2,5}-)?(?:pre-mi(?:R|r)|mir)-[0-9]+[A-Za-z0-9*-]*(?:-[A-Za-z0-9*]+)*$",
    ],
    # mature miRNA: hsa-miR-21, hsa-miR-21-5p, mmu-miR-29b-3p, hsa-let-7a-5p, mir-21? no
    "mature": [
        r"^(?:[a-z]{2,5}-)?(?:miR|let)-[0-9]+[A-Za-z0-9*-]*(?:-[A-Za-z0-9*]+)*$",
    ],
}

ANNOTATION_FORMATS = ("mirbase_tsv", "custom_tsv")
TARGET_DIRECTIONS = ("gene_to_mirna",)
VALID_ID_TYPES = {
    "mature": "mature",
    "mature_mirna": "mature",
    "mature mirna": "mature",
    "mirna": "mature",
    "precursor": "precursor",
    "pre_mirna": "precursor",
    "pre-mirna": "precursor",
    "premirna": "precursor",
    "pre-miRNA": "precursor",
    "pre-mirna (precursor)": "precursor",
    "primary": "primary",
    "pri_mirna": "primary",
    "pri-mirna": "primary",
    "primirna": "primary",
    "pri-mirna (primary transcript)": "primary",
    "other": "other",
    "unclassified": "other",
    "unknown": "other",
}

_FEATURE_ID_CACHE: dict[tuple, list[str]] = {}
_PATTERN_CACHE: dict[tuple, list[tuple[str, re.Pattern]]] = {}


def _as_posix_rel(path, root):
    p = Path(path)
    root = Path(root)
    try:
        return p.resolve().relative_to(root.resolve()).as_posix()
    except Exception:
        return p.as_posix().replace("\\", "/")


def _resolve_path(root, value):
    p = Path(str(value))
    if not p.is_absolute():
        p = Path(root) / p
    return p


def _is_url(value):
    return isinstance(value, str) and re.match(r"^https?://", value.strip(), re.I) is not None


# ---------------------------------------------------------------------------
# Labels
# ---------------------------------------------------------------------------
def labels_for_mode(mode, locale="en"):
    """Return feature labels for a resolved input mode (locale-aware).

    ``feature_transition`` is the literal ``gene -> miRNA`` convention
    required for reports/HTML/dashboard/overview in miRNA mode (Russian
    locale: ``ген -> miRNA``).
    """
    loc = str(locale or "en").strip().lower().split("-")[0].split("_")[0]
    is_mirna = str(mode).lower() == "mirna"
    if is_mirna:
        if loc == "ru":
            return {
                "feature": "miRNA",
                "feature_plural": "miRNA",
                "feature_title": "miRNA",
                "feature_id": "miRNA ID",
                "feature_transition": "ген -> miRNA",
                "target_relation": "ген -> miRNA",
                "direct_annotation": "прямая аннотация miRNA",
                "target_gene_enrichment": "обогащение целевых генов (ген -> miRNA)",
            }
        return {
            "feature": "miRNA",
            "feature_plural": "miRNAs",
            "feature_title": "miRNA",
            "feature_id": "miRNA ID",
            "feature_transition": "gene -> miRNA",
            "target_relation": "gene -> miRNA",
            "direct_annotation": "direct miRNA annotation",
            "target_gene_enrichment": "target-gene enrichment (gene -> miRNA)",
        }
    if loc == "ru":
        return {
            "feature": "ген",
            "feature_plural": "гены",
            "feature_title": "Ген",
            "feature_id": "gene_id",
            "feature_transition": "gene",
            "target_relation": "gene -> gene",
            "direct_annotation": "direct gene annotation",
            "target_gene_enrichment": "gene-set enrichment",
        }
    return {
        "feature": "gene",
        "feature_plural": "genes",
        "feature_title": "Gene",
        "feature_id": "gene_id",
        "feature_transition": "gene",
        "target_relation": "gene -> gene",
        "direct_annotation": "direct gene annotation",
        "target_gene_enrichment": "gene-set enrichment",
    }


# ---------------------------------------------------------------------------
# Pattern configuration / classifier
# ---------------------------------------------------------------------------
def _normalize_patterns(raw):
    """Normalize configured patterns into ``{class: [regex strings]}``.

    Accepted forms: mapping class -> regex/string/list, or a flat list of
    regex strings (treated as mature miRNA patterns).  An empty/absent
    configuration uses :data:`DEFAULT_PATTERNS`.
    """
    if raw is None:
        return {k: list(v) for k, v in DEFAULT_PATTERNS.items()}
    if isinstance(raw, str):
        raw = [raw]
    if isinstance(raw, list):
        return {"mature": [str(x) for x in raw]}
    if not isinstance(raw, dict):
        raise ValueError("mirna_detection.patterns must be a list or mapping of regex lists")
    out = {}
    for cls, value in raw.items():
        if str(cls) not in CLASS_ORDER:
            raise ValueError(
                f"unknown mirna_detection.patterns class {cls!r}; "
                f"expected one of: {', '.join(CLASS_ORDER)}"
            )
        if value is None:
            continue
        if isinstance(value, str):
            value = [value]
        if not isinstance(value, list):
            raise ValueError(
                f"mirna_detection.patterns.{cls} must be a regex string or list of strings"
            )
        out[str(cls)] = [str(x) for x in value]
    if not out:
        raise ValueError("mirna_detection.patterns must contain at least one regex")
    return out


def _compile_patterns(pattern_map):
    key = tuple(
        (cls, tuple(pattern_map.get(cls) or [])) for cls in CLASS_ORDER
    )
    cached = _PATTERN_CACHE.get(key)
    if cached is not None:
        return cached
    compiled = []
    for cls in CLASS_ORDER:
        for label in pattern_map.get(cls) or []:
            try:
                rx = re.compile(label)
            except re.error as exc:
                raise ValueError(
                    f"invalid miRNA ID regex for class {cls!r}: {label!r} ({exc})"
                ) from exc
            compiled.append((cls, rx))
    _PATTERN_CACHE[key] = compiled
    return compiled


def _detection_config(cfg):
    raw = cfg.get("mirna_detection") if isinstance(cfg, dict) else None
    raw = raw if isinstance(raw, dict) else {}
    threshold = raw.get("threshold", DEFAULT_THRESHOLD)
    ambiguous_min = raw.get("ambiguous_min_fraction", DEFAULT_AMBIGUOUS_MIN_FRACTION)
    min_features = raw.get("minimum_features", DEFAULT_MINIMUM_FEATURES)
    pattern_map = _normalize_patterns(raw.get("patterns"))
    return {
        "threshold": threshold,
        "ambiguous_min_fraction": ambiguous_min,
        "minimum_features": min_features,
        "patterns": pattern_map,
        "configured": bool(raw),
    }


def _validate_detection_options(cfg):
    errors = []
    try:
        det = _detection_config(cfg)
    except ValueError as exc:
        return [str(exc)], None
    raw = cfg.get("mirna_detection") if isinstance(cfg, dict) else None
    if raw is not None and not isinstance(raw, dict):
        return ["`mirna_detection` must be a mapping"], None
    raw = raw if isinstance(raw, dict) else {}
    allowed = {
        "threshold", "ambiguous_min_fraction", "minimum_features", "patterns",
    }
    for key in raw:
        if key not in allowed:
            errors.append(f"unknown `mirna_detection` configuration key: {key!r}")
    threshold = raw.get("threshold", DEFAULT_THRESHOLD)
    if (
        isinstance(threshold, bool)
        or not isinstance(threshold, (int, float))
        or not (0 < float(threshold) <= 1)
    ):
        errors.append("`mirna_detection.threshold` must be a number in (0, 1]")
    amb = raw.get("ambiguous_min_fraction", DEFAULT_AMBIGUOUS_MIN_FRACTION)
    if (
        isinstance(amb, bool)
        or not isinstance(amb, (int, float))
        or not (0 <= float(amb) <= 1)
    ):
        errors.append(
            "`mirna_detection.ambiguous_min_fraction` must be a number in [0, 1]"
        )
    elif not errors and float(amb) > float(threshold):
        errors.append(
            "`mirna_detection.ambiguous_min_fraction` must not exceed "
            "`mirna_detection.threshold`"
        )
    min_features = raw.get("minimum_features", DEFAULT_MINIMUM_FEATURES)
    if (
        isinstance(min_features, bool)
        or not isinstance(min_features, int)
        or min_features < 1
    ):
        errors.append("`mirna_detection.minimum_features` must be an integer >= 1")
    if "patterns" in raw:
        try:
            pattern_map = _normalize_patterns(raw.get("patterns"))
            _compile_patterns(pattern_map)
        except ValueError as exc:
            errors.append(f"`mirna_detection.patterns`: {exc}")
    return errors, det


def classify_mirna_id(feature_id, compiled):
    """Return the miRNA identifier class for ``feature_id`` (or ``None``).

    Classes are ``primary`` (pri-miRNA), ``precursor`` (pre-miRNA) and
    ``mature``.  The original identifier is never normalized or collapsed.
    """
    text = str(feature_id).strip()
    for cls, rx in compiled:
        if rx.match(text):
            return cls
    return None


def summarize_feature_classes(feature_ids, patterns=None, *, max_examples=5):
    """Deterministically classify feature IDs and return counts + fractions."""
    pattern_map = _normalize_patterns(patterns)
    compiled = _compile_patterns(pattern_map)
    ids = [str(x) for x in feature_ids if str(x).strip()]
    counts = {cls: 0 for cls in CLASS_ORDER}
    examples = {cls: [] for cls in CLASS_ORDER}
    unmatched = 0
    for fid in ids:
        cls = classify_mirna_id(fid, compiled)
        if cls is None:
            unmatched += 1
            continue
        counts[cls] += 1
        if len(examples[cls]) < max_examples:
            examples[cls].append(fid)
    total = len(ids)
    n_mirna = sum(counts.values())
    return {
        "n_features": total,
        "n_mirna_features": n_mirna,
        "n_unmatched_features": unmatched,
        "mirna_fraction": (n_mirna / total) if total else 0.0,
        "identifier_classes": counts,
        "identifier_class_examples": examples,
        "patterns": pattern_map,
    }


# ---------------------------------------------------------------------------
# Count feature ID extraction
# ---------------------------------------------------------------------------
def _parse_first_field(line):
    if "\t" in line:
        return line.split("\t", 1)[0]
    if "," in line:
        return next(csv.reader([line]))[0]
    parts = line.split()
    return parts[0] if parts else ""


def _looks_like_header(line):
    if "\t" in line:
        fields = [f.strip().strip('"') for f in line.split("\t")]
    elif "," in line:
        fields = [f.strip().strip('"') for f in next(csv.reader([line]))]
    else:
        fields = line.split()
    if len(fields) < 2:
        return False
    try:
        float(fields[1])
        return False
    except (TypeError, ValueError):
        return True


def read_feature_ids_from_file(path):
    """Read feature IDs (first column) from a counts TSV/CSV file."""
    path = Path(path)
    ids = []
    with open(path, "r", encoding="utf-8", newline="") as fh:
        for raw_line in fh:
            line = raw_line.rstrip("\r\n")
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            if not ids and _looks_like_header(line):
                continue
            fid = _parse_first_field(line).strip().strip('"')
            if fid:
                ids.append(fid)
    return ids


def resolve_count_feature_source(cfg, root):
    counts = cfg.get("counts") if isinstance(cfg, dict) else None
    counts = counts if isinstance(counts, dict) else {}
    if counts.get("table"):
        p = _resolve_path(root, counts.get("table"))
        return p, [p]
    cdir = _resolve_path(root, counts.get("dir", "counts_data"))
    suffix = str(counts.get("suffix", ".txt"))
    pattern = os.path.join(str(cdir), "*" + suffix)
    files = sorted(Path(p) for p in glob.glob(pattern))
    if not files:
        return None, []
    return files[0], files


def read_count_feature_ids(cfg, root):
    """Return ``(feature_ids, source_path, source_files)`` for detection.

    Uses the first existing configured count file (sorted deterministic order
    when using ``counts.dir``).  Results are cached by path/mtime/size so plan
    and validation checks stay cheap.
    """
    source, files = resolve_count_feature_source(cfg, root)
    if source is None or not source.exists() or not source.is_file():
        raise FileNotFoundError(
            f"count input unavailable for input-mode detection "
            f"(counts.dir={cfg.get('counts', {}).get('dir') if isinstance(cfg.get('counts'), dict) else None!r}, "
            f"counts.table={cfg.get('counts', {}).get('table') if isinstance(cfg.get('counts'), dict) else None!r})"
        )
    stat = source.stat()
    key = (str(source.resolve()), stat.st_mtime_ns, stat.st_size)
    ids = _FEATURE_ID_CACHE.get(key)
    if ids is None:
        ids = read_feature_ids_from_file(source)
        _FEATURE_ID_CACHE[key] = ids
    return ids, source, files


# ---------------------------------------------------------------------------
# miRNA annotation configuration validation / normalization
# ---------------------------------------------------------------------------
def _validate_sha256_value(value, label, errors):
    if value is None or value == "":
        return None
    if not isinstance(value, str) or not DEFAULT_SHA256_RE.match(value.strip().lower()):
        errors.append(f"`{label}` must be a 64-character hex SHA-256 string")
        return None
    return value.strip().lower()


def _normalize_table_ref(value, label, errors, root):
    """Normalize a table reference (string path/url or mapping)."""
    if value is None:
        errors.append(f"`{label}` is required when mirna_annotation is configured")
        return None
    if isinstance(value, str):
        s = value.strip()
        if not s:
            errors.append(f"`{label}` must be a non-empty path or URL")
            return None
        return {"path": None if _is_url(s) else s, "url": s if _is_url(s) else None,
                "sha256": None, "release": None}
    if not isinstance(value, dict):
        errors.append(
            f"`{label}` must be a path/URL string or a mapping with path/url"
        )
        return None
    allowed = {"path", "url", "sha256", "release"}
    for key in value:
        if key not in allowed:
            errors.append(f"unknown `{label}` configuration key: {key!r}")
    path = value.get("path")
    url = value.get("url")
    if path is not None and (not isinstance(path, str) or not path.strip()):
        errors.append(f"`{label}.path` must be a non-empty string")
        path = None
    if url is not None and (not isinstance(url, str) or not url.strip()):
        errors.append(f"`{label}.url` must be a non-empty URL string")
        url = None
    if path and url:
        errors.append(f"`{label}`: use either `path` or `url`, not both")
    if not path and not url:
        errors.append(f"`{label}`: mapping must define `path` or `url`")
    if path and _is_url(path):
        errors.append(f"`{label}.path` must be a local path (use `url` for URLs)")
    if url and not _is_url(url):
        errors.append(f"`{label}.url` must be an http(s) URL")
    sha = _validate_sha256_value(value.get("sha256"), f"{label}.sha256", errors)
    release = value.get("release")
    if release is not None and (not isinstance(release, (str, int)) or not str(release).strip()):
        errors.append(f"`{label}.release` must be a non-empty string or integer")
        release = None
    return {
        "path": str(path).strip() if path else None,
        "url": str(url).strip() if url else None,
        "sha256": sha,
        "release": None if release is None else str(release).strip(),
    }


def _read_tsv_header_and_rows(path, limit_rows=None):
    with open(path, "r", encoding="utf-8", newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        header = None
        rows = []
        for row in reader:
            if not row or all(not str(c).strip() for c in row):
                continue
            if header is None:
                header = [str(c).strip() for c in row]
                continue
            rows.append(row)
            if limit_rows is not None and len(rows) >= limit_rows:
                break
    return header, rows


def _sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def _source_metadata(ref, kind, root, label, errors, warnings):
    meta = {
        "configured": bool(ref),
        "kind": kind,
        "path": None,
        "url": None,
        "exists": None,
        "sha256_pin": None,
        "sha256_observed": None,
        "sha256_verified": None,
        "release": None,
    }
    if not ref:
        return meta
    meta["sha256_pin"] = ref.get("sha256")
    meta["release"] = ref.get("release")
    if ref.get("url"):
        meta["url"] = ref["url"]
        return meta
    if ref.get("path"):
        abs_path = _resolve_path(root, ref["path"])
        meta["path"] = _as_posix_rel(abs_path, root)
        meta["exists"] = abs_path.is_file()
        if not meta["exists"]:
            errors.append(f"`{label}`: input file not found: {meta['path']}")
            return meta
        meta["sha256_observed"] = _sha256_file(abs_path)
        if meta["sha256_pin"]:
            if meta["sha256_observed"] != meta["sha256_pin"]:
                errors.append(
                    f"`{label}.sha256` checksum mismatch: pinned "
                    f"{meta['sha256_pin']} but observed {meta['sha256_observed']}"
                )
                meta["sha256_verified"] = False
            else:
                meta["sha256_verified"] = True
        else:
            meta["sha256_verified"] = None
    return meta


def _normalize_id_type(value):
    key = str(value).strip().lower().replace(" ", "_")
    return VALID_ID_TYPES.get(key)


def resolve_mirna_annotation_config(cfg, root, patterns=None):
    """Validate and normalize ``mirna_annotation`` configuration.

    Returns a dictionary with ``errors``, ``warnings`` and a normalized
    ``info`` payload suitable for analysis plans/manifests/reports.  Preserves
    mature vs pre-miRNA vs pri-miRNA identifiers as separate classes and never
    collapses identifiers.
    """
    errors: list[str] = []
    warnings: list[str] = []
    cfg = cfg if isinstance(cfg, dict) else {}
    raw = cfg.get("mirna_annotation")
    info = {
        "configured": False,
        "status": "not_configured",
        "format": None,
        "id_column": None,
        "type_column": None,
        "symbol_column": None,
        "sequence_column": None,
        "table": None,
        "n_rows": 0,
        "n_unique_ids": 0,
        "n_duplicate_ids": 0,
        "identifier_classes": {},
        "target_genes": {
            "configured": False,
            "status": "not_configured",
            "direction": "gene_to_mirna",
            "label": "gene -> miRNA",
            "path": None,
            "url": None,
            "n_rows": 0,
            "n_genes": 0,
            "n_mirnas": 0,
        },
        "direct_annotation": {
            "configured": False,
            "status": "not_configured",
            "path": None,
            "url": None,
            "n_rows": 0,
        },
        "enrichment_policy": {
            "direct_mirna_go_enrichment": "not_applicable",
            "target_gene_enrichment": "not_computed",
            "target_relation_label": "gene -> miRNA",
            "note": (
                "miRNA mode never treats miRNA target genes as direct miRNA GO "
                "annotation; target-gene enrichment/network inference is out of "
                "scope unless explicitly configured and labeled gene -> miRNA"
            ),
        },
    }
    if raw is None:
        return {"errors": errors, "warnings": warnings, "info": info}
    info["configured"] = True
    if not isinstance(raw, dict):
        errors.append("`mirna_annotation` must be a mapping")
        info["status"] = "invalid"
        return {"errors": errors, "warnings": warnings, "info": info}
    allowed = {
        "format", "table", "id_column", "type_column", "symbol_column",
        "sequence_column", "target_genes", "direct_annotation",
    }
    for key in raw:
        if key not in allowed:
            errors.append(f"unknown `mirna_annotation` configuration key: {key!r}")
    fmt = str(raw.get("format", "mirbase_tsv") or "mirbase_tsv").strip().lower()
    if fmt not in ANNOTATION_FORMATS:
        errors.append(
            f"`mirna_annotation.format` must be one of: {', '.join(ANNOTATION_FORMATS)} "
            f"(got {raw.get('format')!r})"
        )
    info["format"] = fmt
    id_col = raw.get("id_column", "mirna_id")
    if not isinstance(id_col, str) or not id_col.strip():
        errors.append("`mirna_annotation.id_column` must be a non-empty string")
        id_col = "mirna_id"
    info["id_column"] = id_col.strip()
    for key in ("type_column", "symbol_column", "sequence_column"):
        val = raw.get(key)
        if val is not None and (not isinstance(val, str) or not val.strip()):
            errors.append(f"`mirna_annotation.{key}` must be a non-empty string or null")
            val = None
        info[key] = val.strip() if isinstance(val, str) else None

    table_ref = _normalize_table_ref(raw.get("table"), "mirna_annotation.table", errors, root)
    table_meta = _source_metadata(
        table_ref, "mirna_annotation_table", root,
        "mirna_annotation.table", errors, warnings,
    )
    if table_meta.get("exists") and id_col.strip():
        abs_path = _resolve_path(root, table_ref["path"])
        try:
            header, rows = _read_tsv_header_and_rows(abs_path)
        except Exception as exc:  # pragma: no cover - defensive
            errors.append(f"`mirna_annotation.table`: cannot read table: {exc}")
            header, rows = None, []
        if header is not None:
            table_meta["columns"] = list(header)
            if info["id_column"] not in header:
                errors.append(
                    f"`mirna_annotation.table`: required ID column "
                    f"{info['id_column']!r} not found in header {header!r}"
                )
            type_col = info["type_column"]
            if not type_col:
                for cand in ("mirna_type", "type", "id_type", "molecule_type"):
                    if cand in header:
                        type_col = cand
                        info["type_column"] = cand
                        break
            if type_col and type_col not in header:
                errors.append(
                    f"`mirna_annotation.table`: type_column {type_col!r} not found "
                    f"in header {header!r}"
                )
            for key in ("symbol_column", "sequence_column"):
                col = info.get(key)
                if col and col not in header:
                    errors.append(
                        f"`mirna_annotation.table`: {key} {col!r} not found in header {header!r}"
                    )
            pattern_map = _normalize_patterns(patterns)
            compiled = _compile_patterns(pattern_map)
            idx_id = header.index(info["id_column"]) if info["id_column"] in header else None
            idx_type = header.index(type_col) if type_col and type_col in header else None
            seen = {}
            classes = {}
            duplicate_ids = []
            if idx_id is not None:
                for row_no, row in enumerate(rows, start=2):
                    mid = str(row[idx_id]).strip() if idx_id < len(row) else ""
                    if not mid:
                        errors.append(
                            f"`mirna_annotation.table`: empty ID at row {row_no}"
                        )
                        continue
                    cls = None
                    if idx_type is not None and idx_type < len(row):
                        raw_type = str(row[idx_type]).strip()
                        if raw_type:
                            cls = _normalize_id_type(raw_type)
                            if cls is None:
                                errors.append(
                                    f"`mirna_annotation.table`: unknown identifier type "
                                    f"{raw_type!r} at row {row_no}; expected mature/precursor/primary"
                                )
                    if cls is None:
                        cls = classify_mirna_id(mid, compiled) or "other"
                    if mid in seen:
                        duplicate_ids.append(mid)
                        if seen[mid] != cls:
                            errors.append(
                                f"`mirna_annotation.table`: identifier {mid!r} appears with "
                                f"conflicting types ({seen[mid]} vs {cls}); pre-miRNA/mature "
                                "identifiers must remain separate"
                            )
                        continue
                    seen[mid] = cls
                    classes[cls] = classes.get(cls, 0) + 1
            info["n_rows"] = len(rows)
            info["n_unique_ids"] = len(seen)
            info["n_duplicate_ids"] = len(duplicate_ids)
            info["identifier_classes"] = classes
            if duplicate_ids:
                warnings.append(
                    "mirna_annotation.table contains duplicate identifier rows: "
                    + ", ".join(sorted(set(duplicate_ids))[:10])
                )
    info["table"] = table_meta

    # Optional target-gene mapping (gene -> miRNA); target prediction is out of scope.
    tg_raw = raw.get("target_genes")
    if tg_raw is not None:
        if isinstance(tg_raw, str):
            tg_raw = {"path": tg_raw}
        if not isinstance(tg_raw, dict):
            errors.append("`mirna_annotation.target_genes` must be a path/URL or mapping")
        else:
            allowed_tg = {
                "path", "url", "sha256", "release", "gene_column", "mirna_column",
                "direction",
            }
            for key in tg_raw:
                if key not in allowed_tg:
                    errors.append(
                        f"unknown `mirna_annotation.target_genes` configuration key: {key!r}"
                    )
            ref_val = tg_raw.get("path")
            if ref_val is None and tg_raw.get("url") is None:
                errors.append(
                    "`mirna_annotation.target_genes` must define `path` or `url`"
                )
                ref = None
            else:
                ref = _normalize_table_ref(
                    {k: tg_raw.get(k) for k in ("path", "url", "sha256", "release") if k in tg_raw},
                    "mirna_annotation.target_genes", errors, root,
                )
            direction = str(tg_raw.get("direction", "gene_to_mirna") or "").strip().lower()
            if direction not in TARGET_DIRECTIONS:
                errors.append(
                    "`mirna_annotation.target_genes.direction` must be 'gene_to_mirna' "
                    "(mapping rows are target gene -> miRNA; label 'gene -> miRNA')"
                )
            gene_col = str(tg_raw.get("gene_column", "gene") or "gene").strip()
            mirna_col = str(tg_raw.get("mirna_column", "mirna") or "mirna").strip()
            tg_meta = _source_metadata(
                ref, "mirna_target_genes", root,
                "mirna_annotation.target_genes", errors, warnings,
            )
            tg_meta.update({
                "configured": True,
                "direction": "gene_to_mirna",
                "label": "gene -> miRNA",
                "gene_column": gene_col,
                "mirna_column": mirna_col,
                "status": "configured",
                "n_rows": 0,
                "n_genes": 0,
                "n_mirnas": 0,
            })
            if tg_meta.get("exists"):
                abs_path = _resolve_path(root, ref["path"])
                try:
                    header, rows = _read_tsv_header_and_rows(abs_path)
                except Exception as exc:  # pragma: no cover - defensive
                    errors.append(f"`mirna_annotation.target_genes`: cannot read table: {exc}")
                    header, rows = None, []
                if header is not None:
                    tg_meta["columns"] = list(header)
                    for col_name, label in ((gene_col, "gene_column"), (mirna_col, "mirna_column")):
                        if col_name not in header:
                            errors.append(
                                f"`mirna_annotation.target_genes`: {label} {col_name!r} "
                                f"not found in header {header!r}"
                            )
                    if gene_col in header and mirna_col in header:
                        gi, mi = header.index(gene_col), header.index(mirna_col)
                        genes, mirnas, n_rows = set(), set(), 0
                        for row_no, row in enumerate(rows, start=2):
                            g = str(row[gi]).strip() if gi < len(row) else ""
                            m = str(row[mi]).strip() if mi < len(row) else ""
                            if not g or not m:
                                errors.append(
                                    f"`mirna_annotation.target_genes`: empty gene/miRNA at row {row_no}"
                                )
                                continue
                            n_rows += 1
                            genes.add(g)
                            mirnas.add(m)
                        tg_meta["n_rows"] = n_rows
                        tg_meta["n_genes"] = len(genes)
                        tg_meta["n_mirnas"] = len(mirnas)
                        tg_meta["status"] = "configured"
            info["target_genes"] = tg_meta
            info["enrichment_policy"]["target_gene_enrichment"] = (
                "not_computed_out_of_scope_target_table_configured"
            )
            info["enrichment_policy"]["note"] = (
                "target_genes maps target gene -> miRNA (label 'gene -> miRNA'); "
                "target-gene enrichment is NOT direct miRNA GO enrichment and is "
                "not computed by RTrans (target prediction/network inference is out of scope)"
            )

    # Optional direct miRNA annotation (e.g. miRNA -> term); never mixed with target genes.
    da_raw = raw.get("direct_annotation")
    if da_raw is not None:
        if isinstance(da_raw, str):
            da_raw = {"path": da_raw}
        if not isinstance(da_raw, dict):
            errors.append("`mirna_annotation.direct_annotation` must be a path/URL or mapping")
        else:
            allowed_da = {
                "path", "url", "sha256", "release", "mirna_column", "term_column",
                "term_name_column",
            }
            for key in da_raw:
                if key not in allowed_da:
                    errors.append(
                        f"unknown `mirna_annotation.direct_annotation` configuration key: {key!r}"
                    )
            if da_raw.get("path") is None and da_raw.get("url") is None:
                errors.append(
                    "`mirna_annotation.direct_annotation` must define `path` or `url`"
                )
                ref = None
            else:
                ref = _normalize_table_ref(
                    {k: da_raw.get(k) for k in ("path", "url", "sha256", "release") if k in da_raw},
                    "mirna_annotation.direct_annotation", errors, root,
                )
            mirna_col = str(da_raw.get("mirna_column", "mirna_id") or "mirna_id").strip()
            term_col = str(da_raw.get("term_column", "term_id") or "term_id").strip()
            term_name_col = da_raw.get("term_name_column")
            if term_name_col is not None and (
                not isinstance(term_name_col, str) or not term_name_col.strip()
            ):
                errors.append(
                    "`mirna_annotation.direct_annotation.term_name_column` must be a "
                    "non-empty string or null"
                )
                term_name_col = None
            da_meta = _source_metadata(
                ref, "mirna_direct_annotation", root,
                "mirna_annotation.direct_annotation", errors, warnings,
            )
            da_meta.update({
                "configured": True,
                "mirna_column": mirna_col,
                "term_column": term_col,
                "term_name_column": term_name_col.strip() if term_name_col else None,
                "status": "configured_not_evaluated",
                "n_rows": 0,
            })
            if da_meta.get("exists"):
                abs_path = _resolve_path(root, ref["path"])
                try:
                    header, rows = _read_tsv_header_and_rows(abs_path)
                except Exception as exc:  # pragma: no cover - defensive
                    errors.append(
                        f"`mirna_annotation.direct_annotation`: cannot read table: {exc}"
                    )
                    header, rows = None, []
                if header is not None:
                    da_meta["columns"] = list(header)
                    for col_name, label in ((mirna_col, "mirna_column"), (term_col, "term_column")):
                        if col_name not in header:
                            errors.append(
                                f"`mirna_annotation.direct_annotation`: {label} {col_name!r} "
                                f"not found in header {header!r}"
                            )
                    if mirna_col in header and term_col in header:
                        mi, ti = header.index(mirna_col), header.index(term_col)
                        n_rows = 0
                        for row_no, row in enumerate(rows, start=2):
                            m = str(row[mi]).strip() if mi < len(row) else ""
                            t = str(row[ti]).strip() if ti < len(row) else ""
                            if not m or not t:
                                errors.append(
                                    f"`mirna_annotation.direct_annotation`: empty miRNA/term at row {row_no}"
                                )
                                continue
                            n_rows += 1
                        da_meta["n_rows"] = n_rows
            info["direct_annotation"] = da_meta
            info["enrichment_policy"]["direct_mirna_go_enrichment"] = (
                "configured_not_evaluated"
            )

    info["status"] = "invalid" if errors else "configured"
    return {"errors": errors, "warnings": warnings, "info": info}


# ---------------------------------------------------------------------------
# Input-mode resolution
# ---------------------------------------------------------------------------
def _parse_mirna_mode_value(value):
    """Return 'auto', 'true', 'false' or raise ValueError."""
    if value is None:
        return None
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, str):
        s = value.strip().lower()
        if s in ("auto", "true", "false"):
            return s
    raise ValueError(
        "`mirna_mode` must be 'auto' (string), true or false "
        f"(got {value!r}; use true/false booleans or auto)"
    )


def _parse_input_type_value(value):
    if value is None:
        return None
    if isinstance(value, str) and value.strip().lower() in INPUT_TYPES:
        return value.strip().lower()
    raise ValueError(
        "`input_type` must be 'mrna' or 'mirna' "
        f"(got {value!r}); omit it to use mirna_mode auto detection"
    )


def configured_mode_request(cfg):
    """Parse explicit mode keys and detect conflicts.

    Returns ``(request, errors)`` where ``request`` is
    ``{"input_type":..., "mirna_mode":..., "mode": "auto"|"mrna"|"mirna",
    "explicit": bool, "reason": str}``.
    """
    cfg = cfg if isinstance(cfg, dict) else {}
    errors = []
    try:
        input_type = _parse_input_type_value(cfg.get("input_type"))
    except ValueError as exc:
        errors.append(str(exc))
        input_type = None
    try:
        mirna_mode = _parse_mirna_mode_value(cfg.get("mirna_mode"))
    except ValueError as exc:
        errors.append(str(exc))
        mirna_mode = None
    mode_from_type = input_type
    mode_from_alias = None
    if mirna_mode == "true":
        mode_from_alias = "mirna"
    elif mirna_mode == "false":
        mode_from_alias = "mrna"
    if mode_from_type and mode_from_alias and mode_from_type != mode_from_alias:
        errors.append(
            "conflicting input mode configuration: "
            f"`input_type: {mode_from_type}` conflicts with `mirna_mode: {mirna_mode}`; "
            "use a single explicit mode (e.g. input_type: mirna or mirna_mode: true)"
        )
        return {
            "input_type": input_type,
            "mirna_mode": mirna_mode,
            "mode": None,
            "explicit": True,
            "reason": "conflicting input_type/mirna_mode",
        }, errors
    explicit_mode = mode_from_type or mode_from_alias
    if explicit_mode:
        reason = (
            f"explicit input_type={input_type}"
            if mode_from_type
            else f"explicit mirna_mode={mirna_mode}"
        )
        return {
            "input_type": input_type,
            "mirna_mode": mirna_mode,
            "mode": explicit_mode,
            "explicit": True,
            "reason": reason,
        }, errors
    return {
        "input_type": input_type,
        "mirna_mode": mirna_mode,
        "mode": "auto",
        "explicit": False,
        "reason": (
            f"mirna_mode={mirna_mode}"
            if mirna_mode == "auto"
            else "default auto detection (input_type/mirna_mode omitted)"
        ),
    }, errors


def is_unsupported_profile(profile):
    """Return True for the unresolved/custom (`species: other`) profile."""
    if not isinstance(profile, dict):
        return False
    if profile.get("unresolved"):
        return True
    key = str(profile.get("profile_key") or "").strip().lower()
    code = str(profile.get("code") or "").strip().lower()
    kingdom = str(profile.get("kingdom") or "").strip().lower()
    return key in ("custom", "other", "unknown") or code in ("custom", "other", "unknown") or kingdom == "custom"


def resolve_input_mode(cfg, root, profile=None, *, locale="en", include_annotation=True):
    """Resolve the effective input mode with deterministic audit metadata.

    Returns a dictionary with ``mode`` (mrna/mirna), ``source`` (explicit/auto),
    ``detection`` (reason, thresholds, fraction, classes, warnings/errors),
    ``annotation`` (miRNA annotation info) and ``labels``.
    """
    cfg = cfg if isinstance(cfg, dict) else {}
    request, errors = configured_mode_request(cfg)
    det_errors, det = _validate_detection_options(cfg)
    errors = list(errors) + list(det_errors)
    warnings = []
    unsupported = is_unsupported_profile(profile)

    if include_annotation:
        ann_res = resolve_mirna_annotation_config(cfg, root, patterns=det.get("patterns") if det else None)
        errors.extend(ann_res["errors"])
        warnings.extend(ann_res["warnings"])
        annotation = ann_res["info"]
    else:
        annotation = {"configured": False, "status": "not_configured"}

    configured = {
        "input_type": cfg.get("input_type"),
        "mirna_mode": cfg.get("mirna_mode"),
        "auto_requested": bool(not request.get("explicit")),
    }
    detection = {
        "status": "explicit",
        "method": "feature_id_pattern_fraction",
        "threshold": float(det["threshold"]) if det else DEFAULT_THRESHOLD,
        "ambiguous_min_fraction": (
            float(det["ambiguous_min_fraction"])
            if det else DEFAULT_AMBIGUOUS_MIN_FRACTION
        ),
        "minimum_features": int(det["minimum_features"]) if det else DEFAULT_MINIMUM_FEATURES,
        "patterns": det["patterns"] if det else _normalize_patterns(None),
        "n_features": None,
        "n_mirna_features": None,
        "mirna_fraction": None,
        "identifier_classes": {cls: 0 for cls in CLASS_ORDER},
        "identifier_class_examples": {cls: [] for cls in CLASS_ORDER},
        "feature_source": None,
        "feature_source_files": [],
        "unsupported_organism": unsupported,
        "ambiguous": False,
        "reason": "",
        "warnings": [],
        "errors": [],
    }

    if request.get("explicit") and request.get("mode") in INPUT_TYPES:
        mode = request["mode"]
        source = "explicit"
        detection["status"] = "explicit"
        detection["reason"] = request["reason"]
    else:
        source = "auto"
        mode = "mrna"
        try:
            ids, source_path, files = read_count_feature_ids(cfg, root)
        except Exception as exc:
            detection["status"] = "unavailable"
            detection["reason"] = (
                f"auto detection unavailable: {exc}; defaulting to mRNA "
                "(set input_type: mrna|mirna explicitly to remove ambiguity)"
            )
            ids, source_path, files = None, None, []
        if ids is not None:
            detection["feature_source"] = _as_posix_rel(source_path, root)
            detection["feature_source_files"] = [_as_posix_rel(p, root) for p in files]
            summary = summarize_feature_classes(ids, detection["patterns"])
            detection.update({
                "n_features": summary["n_features"],
                "n_mirna_features": summary["n_mirna_features"],
                "n_unmatched_features": summary["n_unmatched_features"],
                "mirna_fraction": summary["mirna_fraction"],
                "identifier_classes": summary["identifier_classes"],
                "identifier_class_examples": summary["identifier_class_examples"],
            })
            threshold = detection["threshold"]
            amb_min = detection["ambiguous_min_fraction"]
            min_features = detection["minimum_features"]
            fraction = summary["mirna_fraction"]
            n_features = summary["n_features"]
            if n_features < min_features:
                detection["status"] = "unavailable"
                detection["reason"] = (
                    f"auto detection inconclusive: {n_features} feature ID(s) < "
                    f"minimum_features={min_features}; defaulting to mRNA"
                )
            elif fraction >= threshold:
                mode = "mirna"
                detection["status"] = "detected"
                detection["reason"] = (
                    f"auto-detected miRNA: {summary['n_mirna_features']}/{n_features} "
                    f"feature IDs ({fraction:.4f}) match configured miRNA patterns "
                    f">= threshold {threshold:.4f} (classes: "
                    + ", ".join(
                        f"{cls}={summary['identifier_classes'][cls]}"
                        for cls in CLASS_ORDER
                    )
                    + ")"
                )
            elif unsupported and fraction >= amb_min:
                detection["status"] = "ambiguous"
                detection["ambiguous"] = True
                msg = (
                    f"ambiguous input mode for unsupported/custom organism profile: "
                    f"{summary['n_mirna_features']}/{n_features} feature IDs "
                    f"({fraction:.4f}) match miRNA patterns, in the ambiguous band "
                    f"[{amb_min:.4f}, {threshold:.4f}); set `input_type: mrna|mirna` "
                    "or `mirna_mode: true|false` explicitly (no silent switch)"
                )
                detection["errors"].append({"code": "input_mode_ambiguous", "message": msg})
                errors.append(msg)
                detection["reason"] = msg
            else:
                mode = "mrna"
                detection["status"] = "detected"
                detection["reason"] = (
                    f"auto-detected mRNA: {summary['n_mirna_features']}/{n_features} "
                    f"feature IDs ({fraction:.4f}) match configured miRNA patterns "
                    f"< threshold {threshold:.4f}"
                )
            if unsupported:
                if mode == "mirna" and detection["status"] == "detected":
                    msg = (
                        "unsupported/custom organism profile (`species: other`): "
                        "auto-detected miRNA mode from feature ID patterns; set "
                        "`input_type: mirna` explicitly for reproducibility and review "
                        "annotation handling"
                    )
                    detection["warnings"].append(
                        {"code": "input_mode_unsupported_organism_auto", "message": msg}
                    )
                    warnings.append(msg)
                elif mode == "mrna" and detection["status"] == "detected":
                    msg = (
                        "unsupported/custom organism profile (`species: other`): "
                        "auto detection found no decisive miRNA majority "
                        f"(fraction {fraction:.4f} < {threshold:.4f}); resolved mRNA. "
                        "Set `input_type: mrna` explicitly to document this choice"
                    )
                    detection["warnings"].append(
                        {"code": "input_mode_unsupported_organism_auto", "message": msg}
                    )
                    warnings.append(msg)
        else:
            if unsupported:
                msg = (
                    "unsupported/custom organism profile (`species: other`): input mode "
                    "auto detection unavailable; set `input_type: mrna|mirna` explicitly"
                )
                detection["warnings"].append(
                    {"code": "input_mode_unsupported_organism_auto", "message": msg}
                )
                warnings.append(msg)

    if mode == "mirna":
        ann_policy = annotation.get("enrichment_policy") if isinstance(annotation, dict) else None
        if annotation.get("configured") and annotation.get("status") == "configured":
            if not (annotation.get("target_genes") or {}).get("configured"):
                annotation["enrichment_policy"]["target_gene_enrichment"] = (
                    "not_configured_out_of_scope"
                )
            if not (annotation.get("direct_annotation") or {}).get("configured"):
                annotation["enrichment_policy"]["direct_mirna_go_enrichment"] = (
                    "unavailable_no_direct_mirna_annotation"
                )
        else:
            if isinstance(annotation, dict):
                annotation.setdefault("enrichment_policy", {})
                annotation["enrichment_policy"].update({
                    "direct_mirna_go_enrichment": "unavailable_no_annotation",
                    "target_gene_enrichment": "not_computed_out_of_scope",
                })
        if ann_policy is not None and ann_policy.get("target_relation_label"):
            annotation["enrichment_policy"]["target_relation_label"] = ann_policy.get(
                "target_relation_label", "gene -> miRNA"
            )
    labels = labels_for_mode(mode, locale)
    detection["warnings"] = list(detection.get("warnings") or [])
    detection["errors"] = list(detection.get("errors") or [])
    return {
        "mode": mode,
        "source": source,
        "configured": configured,
        "detection": detection,
        "annotation": annotation,
        "labels": labels,
        "warnings": warnings,
        "errors": errors,
    }


def input_mode_metadata(result, *, compact=False):
    """Build deterministic plan/manifest metadata from a resolution result."""
    detection = result.get("detection") or {}
    annotation = result.get("annotation") or {}
    base = {
        "mode": result.get("mode"),
        "source": result.get("source"),
        "configured": result.get("configured") or {},
        "labels": result.get("labels") or labels_for_mode(result.get("mode")),
        "detection": {
            "status": detection.get("status"),
            "method": detection.get("method"),
            "threshold": detection.get("threshold"),
            "ambiguous_min_fraction": detection.get("ambiguous_min_fraction"),
            "minimum_features": detection.get("minimum_features"),
            "n_features": detection.get("n_features"),
            "n_mirna_features": detection.get("n_mirna_features"),
            "mirna_fraction": detection.get("mirna_fraction"),
            "identifier_classes": detection.get("identifier_classes") or {},
            "feature_source": detection.get("feature_source"),
            "unsupported_organism": bool(detection.get("unsupported_organism")),
            "ambiguous": bool(detection.get("ambiguous")),
            "reason": detection.get("reason"),
        },
    }
    if compact:
        base["annotation"] = {
            "configured": bool(annotation.get("configured")),
            "status": annotation.get("status"),
            "table_path": (annotation.get("table") or {}).get("path"),
            "table_url": (annotation.get("table") or {}).get("url"),
            "target_genes_configured": bool(
                (annotation.get("target_genes") or {}).get("configured")
            ),
            "direct_annotation_configured": bool(
                (annotation.get("direct_annotation") or {}).get("configured")
            ),
            "enrichment_policy": annotation.get("enrichment_policy") or {},
        }
    else:
        base["detection"]["patterns"] = detection.get("patterns")
        base["detection"]["identifier_class_examples"] = (
            detection.get("identifier_class_examples") or {}
        )
        base["detection"]["feature_source_files"] = detection.get("feature_source_files") or []
        base["detection"]["warnings"] = list(detection.get("warnings") or [])
        base["detection"]["errors"] = list(detection.get("errors") or [])
        base["annotation"] = annotation
    base["warnings"] = list(result.get("warnings") or [])
    return base


def mirna_annotation_local_inputs(cfg, root):
    """Local files declared by ``mirna_annotation`` (deduplicated, URLs skipped)."""
    out = []
    seen = set()
    root = Path(root)
    raw = cfg.get("mirna_annotation") if isinstance(cfg, dict) else None
    if not isinstance(raw, dict):
        return out

    def _add(value):
        if isinstance(value, dict):
            value = value.get("path")
        if not isinstance(value, str):
            return
        s = value.strip()
        if not s or _is_url(s):
            return
        p = _resolve_path(root, s)
        key = str(p)
        if key not in seen:
            seen.add(key)
            out.append(p)

    _add(raw.get("table"))
    for key in ("target_genes", "direct_annotation"):
        entry = raw.get(key)
        if isinstance(entry, dict):
            _add(entry)
        elif isinstance(entry, str):
            _add(entry)
    return out


__all__ = [
    "ANNOTATION_FORMATS",
    "CLASS_ORDER",
    "DEFAULT_AMBIGUOUS_MIN_FRACTION",
    "DEFAULT_MINIMUM_FEATURES",
    "DEFAULT_PATTERNS",
    "DEFAULT_THRESHOLD",
    "INPUT_TYPES",
    "classify_mirna_id",
    "configured_mode_request",
    "input_mode_metadata",
    "is_unsupported_profile",
    "labels_for_mode",
    "mirna_annotation_local_inputs",
    "read_count_feature_ids",
    "resolve_input_mode",
    "resolve_mirna_annotation_config",
    "summarize_feature_classes",
]
