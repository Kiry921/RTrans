#!/usr/bin/env python3
"""External gene-family sources and normalized family membership tables.

The ``gene_families`` step resolves external gene-family resources for the
active organism profile, caches raw downloads under
``resources/annotation_cache/<code>/families/`` and writes manifest-declared
normalized outputs under ``results/gene_families/``:

  * ``gene_families.tsv`` -- long membership table with columns
    ``family_id, family_name, family_source, family_source_version, gene_id,
    gene_symbol``;
  * ``family_index.tsv`` -- one row per family;
  * ``gene_families.manifest.json`` -- provenance (URL/archive, release,
    fetch date, SHA-256, tool version, mapping counts), statuses and warnings.

Providers (all pure Python stdlib):
  * ``hgnc_gene_groups`` -- HGNC complete set gene_group/gene_group_id;
  * ``ensembl_paralogues`` -- Ensembl BioMart within-species paralogues grouped
    into connected components (main/plants/fungi/metazoa divisions);
  * ``eggnog_og`` / ``pfam`` -- AmaranthusGDB eggNOG-mapper archive columns;
  * ``mapman_bin`` -- MapMan bins from the annotation cache (when available);
  * ``custom_table`` -- user TSV/GMT with family_id/family_name/gene_id(s);
  * ``import_orthogroups`` -- OrthoFinder wide table, long family/gene TSV or
    eggNOG-mapper annotation TSV.

Reports consume only the manifest-declared result tables and never access the
network.  Missing sources, unmapped members and release mismatches are explicit
statuses/warnings; nothing is fabricated or zero-filled.
"""

from __future__ import annotations

import argparse
import base64
import csv
import gzip
import hashlib
import io
import json
import os
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

import gene_family_db as gfdb

GENE_FAMILIES_SCHEMA_VERSION = 1
TOOL_VERSION = "rtrans-gene-families/1"
DEFAULT_TIMEOUT = 120.0

HGNC_URL = "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"

SHARED_DB_SOURCE = "shared_orthofinder_db"
SHARED_DB_DIAMOND_SOURCE = "shared_orthofinder_db_diamond"
DIAMOND_SELF_SOURCE = "diamond_self_clusters"

KNOWN_SOURCES = (
    "hgnc_gene_groups",
    "ensembl_paralogues",
    "eggnog_og",
    "pfam",
    "mapman_bin",
    "custom_table",
    "import_orthogroups",
    SHARED_DB_SOURCE,
    SHARED_DB_DIAMOND_SOURCE,
    DIAMOND_SELF_SOURCE,
)

_DIAMOND_DEFAULTS = {
    "executable": "diamond",
    "threads": 4,
    "evalue": 1e-5,
    "max_targets": 25,
    "pident": 30.0,
    "query_cover": 0.5,
    "subject_cover": 0.5,
    "bitscore_ratio": 0.8,
    "mode": "sensitive",
    "extra_args": [],
}

_FALLBACK_DEFAULTS: dict[str, object] = {
    "enabled": True,
    "threads": None,
    "evalue": 1e-5,
    "max_targets": 25,
    "pident": 30.0,
    "query_cover": 0.5,
    "subject_cover": 0.5,
    "mode": "sensitive",
    "mcl_executable": "mcl",
    "mcl_inflation": 1.5,
    "min_cluster_size": 2,
    "extra_args": [],
}

FAMILY_COLUMNS = [
    "family_id",
    "family_name",
    "family_source",
    "family_source_version",
    "gene_id",
    "gene_symbol",
]
FAMILY_INDEX_COLUMNS = [
    "family_source",
    "family_id",
    "family_name",
    "family_source_version",
    "n_genes",
]

_ALLOWED_OPTIONS = {
    "sources",
    "custom_table",
    "import_orthogroups",
    "shared_db",
    "query_fasta",
    "ensembl_release",
    "refresh",
    "timeout",
    "min_family_size",
}

_ENSEMBL_DIVISIONS = {
    "main": {
        "host": "https://www.ensembl.org",
        "mart": "ENSEMBL_MART_ENSEMBL",
        "vschema": "default",
    },
    "plants": {
        "host": "https://plants.ensembl.org",
        "mart": "plants_mart",
        "vschema": "plants_mart",
    },
    "fungi": {
        "host": "https://fungi.ensembl.org",
        "mart": "fungi_mart",
        "vschema": "fungi_mart",
    },
    "metazoa": {
        "host": "https://metazoa.ensembl.org",
        "mart": "metazoa_mart",
        "vschema": "metazoa_mart",
    },
}

# organism directory / profile key -> BioMart dataset + attribute prefix.
ENSEMBL_SPECS = {
    "homo_sapiens": {"division": "main", "dataset": "hsapiens_gene_ensembl", "prefix": "hsapiens"},
    "human": {"division": "main", "dataset": "hsapiens_gene_ensembl", "prefix": "hsapiens"},
    "mus_musculus": {
        "division": "main",
        "dataset": "mmusculus_gene_ensembl",
        "prefix": "mmusculus",
    },
    "mouse": {"division": "main", "dataset": "mmusculus_gene_ensembl", "prefix": "mmusculus"},
    "rattus_norvegicus": {
        "division": "main",
        "dataset": "rnorvegicus_gene_ensembl",
        "prefix": "rnorvegicus",
    },
    "rat": {"division": "main", "dataset": "rnorvegicus_gene_ensembl", "prefix": "rnorvegicus"},
    "pan_troglodytes": {
        "division": "main",
        "dataset": "ptroglodytes_gene_ensembl",
        "prefix": "ptroglodytes",
    },
    "chimp": {"division": "main", "dataset": "ptroglodytes_gene_ensembl", "prefix": "ptroglodytes"},
    "danio_rerio": {"division": "main", "dataset": "drerio_gene_ensembl", "prefix": "drerio"},
    "zebrafish": {"division": "main", "dataset": "drerio_gene_ensembl", "prefix": "drerio"},
    "drosophila_melanogaster": {
        "division": "metazoa",
        "dataset": "dmelanogaster_eg_gene",
        "prefix": "dmelanogaster_eg",
    },
    "fly": {
        "division": "metazoa",
        "dataset": "dmelanogaster_eg_gene",
        "prefix": "dmelanogaster_eg",
    },
    "caenorhabditis_elegans": {
        "division": "metazoa",
        "dataset": "celegans_eg_gene",
        "prefix": "celegans_eg",
    },
    "worm": {"division": "metazoa", "dataset": "celegans_eg_gene", "prefix": "celegans_eg"},
    "arabidopsis_thaliana": {
        "division": "plants",
        "dataset": "athaliana_eg_gene",
        "prefix": "athaliana_eg",
    },
    "arabidopsis": {"division": "plants", "dataset": "athaliana_eg_gene", "prefix": "athaliana_eg"},
    "medicago_truncatula": {
        "division": "plants",
        "dataset": "mtruncatula_eg_gene",
        "prefix": "mtruncatula_eg",
    },
    "medicago": {
        "division": "plants",
        "dataset": "mtruncatula_eg_gene",
        "prefix": "mtruncatula_eg",
    },
    "aspergillus_fumigatus": {
        "division": "fungi",
        "dataset": "afumigatus_eg_gene",
        "prefix": "afumigatus_eg",
    },
    "aspergillus": {
        "division": "fungi",
        "dataset": "afumigatus_eg_gene",
        "prefix": "afumigatus_eg",
    },
    "neurospora_crassa": {
        "division": "fungi",
        "dataset": "ncrassa_eg_gene",
        "prefix": "ncrassa_eg",
    },
    "neurospora": {"division": "fungi", "dataset": "ncrassa_eg_gene", "prefix": "ncrassa_eg"},
    "candida_albicans": {
        "division": "fungi",
        "dataset": "calbicans_eg_gene",
        "prefix": "calbicans_eg",
    },
    "candida": {"division": "fungi", "dataset": "calbicans_eg_gene", "prefix": "calbicans_eg"},
    "saccharomyces_cerevisiae": {
        "division": "fungi",
        "dataset": "scerevisiae_eg_gene",
        "prefix": "scerevisiae_eg",
    },
    "yeast": {"division": "fungi", "dataset": "scerevisiae_eg_gene", "prefix": "scerevisiae_eg"},
}


# ---------------------------------------------------------------------------
# Basic helpers
# ---------------------------------------------------------------------------
def _now_iso(moment=None):
    if moment is None:
        moment = datetime.now(timezone.utc)
    elif isinstance(moment, str):
        return moment
    return moment.replace(microsecond=0).isoformat()


def _clean(value):
    if value is None:
        return ""
    return " ".join(str(value).replace("\t", " ").replace("\r", " ").replace("\n", " ").split())


def _as_bool(value, default=False):
    if value is None:
        return default
    if isinstance(value, bool):
        return value
    if isinstance(value, (int, float)):
        return bool(value)
    if isinstance(value, str):
        low = value.strip().casefold()
        if low in ("1", "true", "yes", "on"):
            return True
        if low in ("0", "false", "no", "off", ""):
            return False
    return default


def _as_float(value, default, minimum=None):
    try:
        out = float(value)
    except (TypeError, ValueError):
        return default
    if not (out == out) or out in (float("inf"), float("-inf")):
        return default
    if minimum is not None and out < minimum:
        return default
    return out


def _as_int(value, default, minimum=None):
    if isinstance(value, bool) or value is None:
        return default
    try:
        out = int(value)
    except (TypeError, ValueError):
        return default
    if minimum is not None and out < minimum:
        return default
    return out


def _display_path(root, path):
    try:
        return Path(path).resolve().relative_to(Path(root).resolve()).as_posix()
    except Exception:
        return str(path).replace("\\", "/")


def _resolve_path(root, value):
    p = Path(str(value))
    if not p.is_absolute():
        p = Path(root) / p
    return p


def _safe_read_json(path):
    try:
        return json.loads(Path(path).read_text(encoding="utf-8"))
    except Exception:
        return None


def _atomic_write_text(path, text):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(prefix=path.name + ".", suffix=".tmp", dir=str(path.parent))
    try:
        with os.fdopen(fd, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(text)
        os.replace(tmp, path)
    finally:
        if os.path.exists(tmp):
            try:
                os.unlink(tmp)
            except OSError:
                pass


def _atomic_write_json(path, payload):
    _atomic_write_text(
        path, json.dumps(payload, ensure_ascii=False, indent=2, sort_keys=False) + "\n"
    )


def _write_tsv(path, columns, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(prefix=path.name + ".", suffix=".tmp", dir=str(path.parent))
    try:
        with os.fdopen(fd, "w", encoding="utf-8", newline="") as fh:
            writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
            writer.writerow(columns)
            for row in rows:
                writer.writerow(
                    [
                        ""
                        if row.get(c) is None
                        else str(row.get(c))
                        .replace("\t", " ")
                        .replace("\n", " ")
                        .replace("\r", " ")
                        for c in columns
                    ]
                )
        os.replace(tmp, path)
    finally:
        if os.path.exists(tmp):
            try:
                os.unlink(tmp)
            except OSError:
                pass


def _clean_output_dir(out_dir):
    out_dir = Path(out_dir)
    if not out_dir.exists():
        return
    for child in out_dir.iterdir():
        if child.name == ".gitkeep":
            continue
        if child.is_dir():
            shutil.rmtree(child)
        else:
            child.unlink()


def _sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while True:
            chunk = fh.read(1 << 20)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def _sha256_bytes(data):
    return hashlib.sha256(data).hexdigest()


def _fingerprint(payload):
    raw = json.dumps(payload, ensure_ascii=False, sort_keys=True, separators=(",", ":")).encode(
        "utf-8"
    )
    return hashlib.sha256(raw).hexdigest()[:16]


def _strip_version_safe(value):
    s = str(value or "").strip()
    m = re.match(r"^(.*)\.\d+$", s)
    if not m:
        return s
    base = m.group(1)
    if not re.search(r"\d", base):
        return s
    return base


# ---------------------------------------------------------------------------
# Annotation index / ID mapping
# ---------------------------------------------------------------------------
class AnnotationIndex:
    """Map external identifiers (Ensembl/symbol/Entrez) to stable gene_id."""

    def __init__(self):
        self.entries = {}
        self.source_file = None
        self.status = "unavailable"
        self.reason = "annotation cache not loaded"
        self.duplicate_gene_ids = 0
        self._exact = {}
        self._stripped = {}
        self._symbol = {}
        self._entrez = {}

    def add(self, gene_id, symbol=None, entrez=None):
        gid = _clean(gene_id)
        if not gid:
            return
        if gid in self.entries:
            self.duplicate_gene_ids += 1
            return
        self.entries[gid] = {
            "gene_id": gid,
            "symbol": _clean(symbol) or None,
            "entrez": _clean(entrez) or None,
        }
        self._exact[gid] = gid
        stripped = _strip_version_safe(gid)
        if stripped != gid:
            self._stripped.setdefault(stripped, [])
            if gid not in self._stripped[stripped]:
                self._stripped[stripped].append(gid)
        sym = _clean(symbol)
        if sym:
            self._symbol.setdefault(sym.casefold(), [])
            if gid not in self._symbol[sym.casefold()]:
                self._symbol[sym.casefold()].append(gid)
        ent = _clean(entrez)
        if ent:
            self._entrez.setdefault(ent, [])
            if gid not in self._entrez[ent]:
                self._entrez[ent].append(gid)

    def finalize(self):
        for key, values in list(self._stripped.items()):
            self._stripped[key] = sorted(set(values))
        for key, values in list(self._symbol.items()):
            self._symbol[key] = sorted(set(values))
        for key, values in list(self._entrez.items()):
            self._entrez[key] = sorted(set(values))
        if self.entries:
            self.status = "ok"
            self.reason = None
        return self

    def symbol_for(self, gid):
        rec = self.entries.get(gid)
        return rec.get("symbol") if rec else None

    def _direct(self, raw):
        s = _clean(raw)
        if not s:
            return []
        if s in self._exact:
            return [self._exact[s]]
        stripped = _strip_version_safe(s)
        if stripped in self._exact:
            return [self._exact[stripped]]
        if stripped in self._stripped:
            vals = self._stripped[stripped]
            if len(vals) == 1:
                return list(vals)
        return []

    def resolve(self, raw):
        """Return candidate gene_ids for an identifier (unambiguous only)."""
        s = _clean(raw)
        if not s:
            return []
        direct = self._direct(s)
        if direct:
            return direct
        if s in self._entrez:
            return list(self._entrez[s])
        vals = self._symbol.get(s.casefold())
        if vals:
            return list(vals)
        stripped = _strip_version_safe(s)
        if stripped != s:
            if stripped in self._entrez:
                return list(self._entrez[stripped])
            vals = self._symbol.get(stripped.casefold())
            if vals:
                return list(vals)
        return []

    def resolve_first(self, candidates):
        for raw in candidates:
            found = self.resolve(raw)
            if found:
                return found
        return []


def load_annotation_index(root, organism):
    idx = AnnotationIndex()
    code = _clean((organism or {}).get("code")).lower()
    if not code:
        idx.reason = "organism code is missing"
        return idx
    rel = f"resources/annotation_cache/{code}/annotation.tsv"
    path = Path(root) / rel
    idx.source_file = rel.replace("\\", "/")
    if not path.is_file():
        idx.reason = f"annotation cache file not found: {rel}"
        return idx
    try:
        with open(path, "r", encoding="utf-8-sig", errors="replace", newline="") as fh:
            reader = csv.reader(fh, delimiter="\t")
            try:
                header = next(reader)
            except StopIteration:
                idx.reason = f"empty annotation table: {rel}"
                return idx
            cols = {str(h).strip().casefold(): i for i, h in enumerate(header)}

            def find_col(*names):
                for n in names:
                    if n in cols:
                        return cols[n]
                return None

            ci = find_col("gene_id", "ensembl_gene_id", "gene")
            if ci is None:
                idx.reason = f"annotation table {rel} has no gene_id column"
                return idx
            si = find_col("symbol", "gene_symbol", "external_gene_name", "gene_name")
            ei = find_col("entrez", "entrezgene_id", "entrez_id", "entrezid")
            for row in reader:
                if not row:
                    continue
                gid = row[ci] if ci < len(row) else ""
                sym = row[si] if si is not None and si < len(row) else None
                ent = row[ei] if ei is not None and ei < len(row) else None
                idx.add(gid, sym, ent)
    except Exception as exc:
        idx.reason = f"cannot read annotation table {rel}: {exc}"
        return idx
    idx.finalize()
    if not idx.entries:
        idx.status = "empty"
        idx.reason = f"annotation table {rel} has no non-empty gene_id rows"
    return idx


def _map_identifier(annotation, raw):
    """Return (gene_id, reason) where reason is None/ambiguous/unmapped."""
    found = annotation.resolve(raw)
    if len(found) == 1:
        return found[0], None
    if len(found) > 1:
        return None, "ambiguous"
    return None, "unmapped"


# ---------------------------------------------------------------------------
# Network/cache helpers
# ---------------------------------------------------------------------------
def _http_download(url, dest, timeout=DEFAULT_TIMEOUT):
    """Download ``url`` to ``dest`` atomically (stdlib urllib)."""
    dest = Path(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_name(dest.name + ".part")
    req = urllib.request.Request(
        url,
        headers={"User-Agent": f"RTrans {TOOL_VERSION}", "Accept": "*/*"},
    )
    with urllib.request.urlopen(req, timeout=timeout) as resp, open(tmp, "wb") as out:
        status = getattr(resp, "status", None) or resp.getcode()
        headers = {k: v for k, v in resp.headers.items()}
        final_url = resp.geturl()
        while True:
            chunk = resp.read(1 << 16)
            if not chunk:
                break
            out.write(chunk)
    os.replace(tmp, dest)
    return {
        "http_status": status,
        "final_url": final_url,
        "last_modified": headers.get("Last-Modified") or headers.get("last-modified"),
        "etag": headers.get("ETag") or headers.get("etag"),
        "content_type": headers.get("Content-Type") or headers.get("content-type"),
    }


def _cache_meta_path(cache_dir, source):
    return Path(cache_dir) / f"{source}.meta.json"


def _cache_reusable(raw_path, meta, fingerprint, refresh):
    if refresh or not raw_path.is_file() or not isinstance(meta, dict):
        return False
    if fingerprint and meta.get("fingerprint") != fingerprint:
        return False
    recorded = meta.get("sha256")
    if recorded and _sha256_file(raw_path) != recorded:
        return False
    return True


def _cached_url(ctx, source, dest_name, url, fingerprint, extra=None):
    cache_dir = ctx["cache_dir"]
    raw_path = cache_dir / dest_name
    meta_path = _cache_meta_path(cache_dir, source)
    old = _safe_read_json(meta_path)
    if _cache_reusable(raw_path, old, fingerprint, ctx["refresh"]):
        meta = dict(old)
        meta["cache_hit"] = True
        return raw_path, meta
    info = _http_download(url, raw_path, timeout=ctx["timeout"])
    if not raw_path.is_file():
        raise RuntimeError(f"download did not create file: {url}")
    sha = _sha256_file(raw_path)
    meta = {
        "source": source,
        "source_type": "url",
        "source_url": url,
        "final_url": info.get("final_url") or url,
        "fetched_at": ctx["created"],
        "sha256": sha,
        "bytes": raw_path.stat().st_size,
        "fingerprint": fingerprint,
        "tool_version": TOOL_VERSION,
    }
    for key in ("last_modified", "etag", "http_status", "content_type"):
        if info.get(key) is not None:
            meta[key] = info[key]
    if extra:
        meta.update(extra)
    _atomic_write_json(meta_path, meta)
    meta["cache_hit"] = False
    return raw_path, meta


def _cached_local_or_url(ctx, source, dest_name, value, extra=None):
    """Cache a local file or URL; reuse cached copy offline if needed."""
    value_s = _clean(value)
    if not value_s:
        raise ValueError("empty path/URL")
    warnings = []
    cache_dir = ctx["cache_dir"]
    raw_path = cache_dir / dest_name
    meta_path = _cache_meta_path(cache_dir, source)
    old = _safe_read_json(meta_path)
    if re.match(r"^https?://", value_s, flags=re.I):
        fp = _fingerprint({"source": source, "url": value_s})
        path, meta = _cached_url(ctx, source, dest_name, value_s, fp, extra=extra)
        return path, meta, warnings
    local = _resolve_path(ctx["root"], value_s)
    if local.is_file():
        sha = _sha256_file(local)
        fp = _fingerprint({"source": source, "local": value_s})
        meta = {
            "source": source,
            "source_type": "local",
            "source_file": value_s,
            "source_url": None,
            "fetched_at": ctx["created"],
            "sha256": sha,
            "bytes": local.stat().st_size,
            "fingerprint": fp,
            "tool_version": TOOL_VERSION,
            "cache_hit": False,
        }
        if extra:
            meta.update(extra)
        reuse = (
            not ctx["refresh"]
            and raw_path.is_file()
            and isinstance(old, dict)
            and old.get("sha256") == sha
        )
        if not reuse:
            raw_path.parent.mkdir(parents=True, exist_ok=True)
            tmp = raw_path.with_name(raw_path.name + ".part")
            shutil.copyfile(local, tmp)
            os.replace(tmp, raw_path)
        else:
            meta["cache_hit"] = True
        _atomic_write_json(meta_path, meta)
        return raw_path, meta, warnings
    if raw_path.is_file() and isinstance(old, dict) and old.get("sha256") == _sha256_file(raw_path):
        meta = dict(old)
        meta["cache_hit"] = True
        warnings.append(
            f"local input {value_s!r} is missing; using cached copy from {meta_path.name}"
        )
        return raw_path, meta, warnings
    raise FileNotFoundError(f"local family source file not found: {value_s}")


# ---------------------------------------------------------------------------
# Parsing helpers
# ---------------------------------------------------------------------------
def _parse_header_tsv(first_line):
    return [str(h).strip().lstrip("\ufeff") for h in first_line.rstrip("\r\n").split("\t")]


def _find_header_index(header, aliases):
    low = {str(h).strip().casefold(): i for i, h in enumerate(header)}
    for a in aliases:
        if a.casefold() in low:
            return low[a.casefold()]
    return None


def _split_cell_list(value):
    if value is None:
        return []
    s = str(value).strip()
    if not s or s in ("-", "NA", "N/A", "NA_character_", "None"):
        return []
    if "," in s or ";" in s:
        parts = re.split(r"[,;]+", s)
    elif "|" in s and " " not in s:
        parts = s.split("|")
    else:
        parts = [s]
    return [p.strip() for p in parts if p and p.strip()]


# ---------------------------------------------------------------------------
# Providers
# ---------------------------------------------------------------------------
def _source_result(
    source,
    status,
    detail,
    version=None,
    url=None,
    sha=None,
    fetched_at=None,
    rows=None,
    unmapped=0,
    ambiguous=0,
    warnings=None,
    extra=None,
):
    return {
        "source": source,
        "status": status,
        "status_detail": detail,
        "source_version": version,
        "source_url": url,
        "sha256": sha,
        "fetched_at": fetched_at,
        "n_unmapped_members": int(unmapped),
        "n_ambiguous_members": int(ambiguous),
        "warnings": list(warnings or []),
        "extra": dict(extra or {}),
        "rows": list(rows or []),
    }


def _provider_hgnc(ctx):
    source = "hgnc_gene_groups"
    fp = _fingerprint({"source": source, "url": HGNC_URL})
    raw, meta = _cached_url(ctx, source, "hgnc_gene_groups_raw.tsv", HGNC_URL, fp)
    version = "sha256:" + meta["sha256"][:12]
    rows = []
    unmapped = 0
    ambiguous = 0
    warnings = []
    n_rows = 0
    with open(raw, "r", encoding="utf-8-sig", errors="replace", newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        try:
            header = next(reader)
        except StopIteration:
            raise ValueError("HGNC table is empty")
        ci = {str(h).strip().casefold(): i for i, h in enumerate(header)}
        c_sym = ci.get("symbol")
        c_group = ci.get("gene_group")
        c_gid = ci.get("gene_group_id")
        c_ens = ci.get("ensembl_gene_id")
        c_ent = ci.get("entrez_id")
        if c_group is None or c_gid is None:
            raise ValueError("HGNC table lacks gene_group/gene_group_id columns")
        for row in reader:
            if not row:
                continue
            n_rows += 1

            def cell(idx):
                return row[idx] if idx is not None and idx < len(row) else ""

            groups = [g.strip() for g in cell(c_group).split("|")]
            gids = [g.strip() for g in cell(c_gid).split("|")]
            pairs = []
            for g, gid in zip(groups, gids):
                if gid:
                    pairs.append((gid, g or gid))
            if not pairs:
                continue
            candidates = []
            for val in cell(c_ens).split("|"):
                if val.strip():
                    candidates.append(val.strip())
            if cell(c_sym).strip():
                candidates.append(cell(c_sym).strip())
            if cell(c_ent).strip():
                candidates.append(cell(c_ent).strip())
            found = ctx["annotation"].resolve_first(candidates)
            if len(found) == 1:
                gid = found[0]
                sym = ctx["annotation"].symbol_for(gid) or _clean(cell(c_sym)) or None
                for fam_id, fam_name in pairs:
                    rows.append(
                        {
                            "family_id": fam_id,
                            "family_name": fam_name,
                            "family_source": source,
                            "family_source_version": version,
                            "gene_id": gid,
                            "gene_symbol": sym,
                        }
                    )
            elif len(found) > 1:
                ambiguous += 1
            else:
                unmapped += 1
    return _source_result(
        source,
        "ok",
        f"parsed {n_rows} HGNC rows",
        version=version,
        url=meta.get("source_url"),
        sha=meta.get("sha256"),
        fetched_at=meta.get("fetched_at"),
        rows=rows,
        unmapped=unmapped,
        ambiguous=ambiguous,
        warnings=warnings,
        extra={
            "cache_hit": meta.get("cache_hit"),
            "last_modified": meta.get("last_modified"),
            "n_source_rows": n_rows,
            "raw_file": raw.name,
            "note": "HGNC complete set gene_group/gene_group_id (pipe-separated multi-membership)",
        },
    )


def _ensembl_spec(organism):
    ens = (organism or {}).get("ensembl") or {}
    if not isinstance(ens, dict):
        ens = {}
    dir_ = _clean(ens.get("dir")).casefold()
    key = _clean((organism or {}).get("profile_key")).casefold()
    for k in (dir_, key):
        if k and k in ENSEMBL_SPECS:
            return ENSEMBL_SPECS[k]
    return None


def _parse_registry_xml(text, mart_name):
    for match in re.finditer(r"<MartURLLocation\b([^>]*)/?>", text):
        attrs = dict(re.findall(r"(\w+)=\"([^\"]*)\"", match.group(1)))
        if attrs.get("name") == mart_name:
            display = attrs.get("displayName") or ""
            m = re.search(r"(\d+)\s*$", display)
            release = int(m.group(1)) if m else None
            return {
                "mart_database": attrs.get("database"),
                "mart_display_name": display,
                "release": release,
                "host": attrs.get("host"),
            }
    return {}


def _union_find_components(edges):
    parent = {}

    def find(x):
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            if ra < rb:
                parent[rb] = ra
            else:
                parent[ra] = rb

    for a, b in edges:
        if a and b:
            union(a, b)
    comps = {}
    for node in parent:
        comps.setdefault(find(node), []).append(node)
    return list(comps.values())


def _provider_ensembl_paralogues(ctx):
    source = "ensembl_paralogues"
    org = ctx["organism"]
    spec = _ensembl_spec(org)
    if spec is None:
        return _source_result(
            source,
            "unavailable",
            "no Ensembl BioMart dataset mapping for organism "
            f"{org.get('profile_key') or org.get('code') or '?'} (configure custom_table/import_orthogroups instead)",
        )
    division = spec["division"]
    div = _ENSEMBL_DIVISIONS[division]
    host = div["host"]
    mart = div["mart"]
    vschema = div["vschema"]
    dataset = spec["dataset"]
    prefix = spec["prefix"]
    registry_url = f"{host}/biomart/martservice?type=registry"
    reg_fp = _fingerprint({"source": f"ensembl_registry_{division}", "url": registry_url})
    reg_raw, reg_meta = _cached_url(
        ctx,
        f"ensembl_registry_{division}",
        f"ensembl_registry_{division}.xml",
        registry_url,
        reg_fp,
    )
    warnings = []
    try:
        reg_info = _parse_registry_xml(reg_raw.read_text(encoding="utf-8", errors="replace"), mart)
    except Exception:
        reg_info = {}
    if not reg_info:
        warnings.append(f"could not resolve release metadata from {registry_url}")
    release = reg_info.get("release")
    requested = ctx["options"].get("ensembl_release")
    if requested is not None and release is not None and int(requested) != int(release):
        return _source_result(
            source,
            "error",
            f"requested Ensembl release {requested} does not match BioMart release {release} "
            f"for {dataset} on {host}",
            version=f"Ensembl BioMart {reg_info.get('mart_database') or mart}",
            url=registry_url,
            extra={"requested_release": requested, "detected_release": release},
        )
    if requested is not None and release is None:
        warnings.append(
            f"ensembl_release={requested!r} could not be verified against BioMart registry"
        )
    attrib_paralog = f"{prefix}_paralog_ensembl_gene"
    attrib_type = f"{prefix}_paralog_orthology_type"
    xml = (
        '<?xml version="1.0" encoding="UTF-8"?>\n<!DOCTYPE Query>\n'
        f'<Query virtualSchemaName="{vschema}" formatter="TSV" header="1" uniqueRows="1" '
        'count="" datasetConfigVersion="0.6">\n'
        f'<Dataset name="{dataset}" interface="default">\n'
        '<Attribute name="ensembl_gene_id"/>\n'
        f'<Attribute name="{attrib_paralog}"/>\n'
        f'<Attribute name="{attrib_type}"/>\n'
        "</Dataset>\n</Query>\n"
    )
    query_url = f"{host}/biomart/martservice?query=" + urllib.parse.quote(xml, safe="")
    q_fp = _fingerprint(
        {
            "source": source,
            "host": host,
            "dataset": dataset,
            "vschema": vschema,
            "prefix": prefix,
            "release": requested,
        }
    )
    raw, meta = _cached_url(
        ctx,
        source,
        "ensembl_paralogues_raw.tsv",
        query_url,
        q_fp,
        extra={
            "mart_host": host,
            "mart_database": reg_info.get("mart_database"),
            "mart_display_name": reg_info.get("mart_display_name"),
            "release": release,
            "division": division,
            "dataset": dataset,
            "vschema": vschema,
            "attributes": ["ensembl_gene_id", attrib_paralog, attrib_type],
        },
    )
    version = f"Ensembl BioMart {reg_info.get('mart_database') or mart}" + (
        f" release {release}" if release is not None else ""
    )
    edges = []
    n_rows = 0
    with open(raw, "r", encoding="utf-8-sig", errors="replace", newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        try:
            header = next(reader)
        except StopIteration:
            raise ValueError("Ensembl BioMart response is empty")
        first = "\t".join(header)
        if (
            first.startswith("Query ERROR")
            or "Problem retrieving" in first
            or "BioMart::Exception" in first
        ):
            raise ValueError(first)
        for row in reader:
            if not row or len(row) < 2:
                continue
            n_rows += 1
            q = _clean(row[0])
            p = _clean(row[1])
            if q and p and q != p:
                edges.append((q, p))
    if n_rows == 0:
        warnings.append("Ensembl BioMart query returned no rows")
    components = _union_find_components(edges)
    rows = []
    unmapped = 0
    ambiguous = 0
    n_components = 0
    for comp in components:
        if len(comp) < 2:
            continue
        mapped = {}
        for raw_id in sorted(comp):
            gid, reason = _map_identifier(ctx["annotation"], raw_id)
            if gid:
                mapped[gid] = True
            elif reason == "ambiguous":
                ambiguous += 1
            else:
                unmapped += 1
        gene_ids = sorted(mapped)
        if len(gene_ids) < ctx["options"]["min_family_size"]:
            continue
        n_components += 1
        anchor = gene_ids[0]
        fam_id = anchor
        fam_name = f"Paralogue group {anchor}"
        for gid in gene_ids:
            rows.append(
                {
                    "family_id": fam_id,
                    "family_name": fam_name,
                    "family_source": source,
                    "family_source_version": version,
                    "gene_id": gid,
                    "gene_symbol": ctx["annotation"].symbol_for(gid),
                }
            )
    return _source_result(
        source,
        "ok",
        f"parsed {n_rows} paralogue rows into {n_components} family group(s)",
        version=version,
        url=f"{host}/biomart/martservice",
        sha=meta.get("sha256"),
        fetched_at=meta.get("fetched_at"),
        rows=rows,
        unmapped=unmapped,
        ambiguous=ambiguous,
        warnings=warnings,
        extra={
            "cache_hit": meta.get("cache_hit"),
            "division": division,
            "host": host,
            "mart_database": reg_info.get("mart_database"),
            "mart_display_name": reg_info.get("mart_display_name"),
            "release": release,
            "dataset": dataset,
            "vschema": vschema,
            "attributes": ["ensembl_gene_id", attrib_paralog, attrib_type],
            "n_raw_edges": len(edges),
            "n_source_rows": n_rows,
            "raw_file": raw.name,
            "note": (
                "Within-species paralogue pairs from Ensembl BioMart were grouped "
                "into connected components; family_id/family_name use the smallest "
                "mapped member gene_id as a deterministic generated label."
            ),
        },
    )


def _amaranth_archive(ctx):
    org = ctx["organism"]
    fs = org.get("functional_source") or {}
    if not isinstance(fs, dict) or str(fs.get("type", "")).casefold() != "amaranth_gdb_v3":
        return None, "no AmaranthusGDB eggNOG-mapper archive configured for this organism"
    ens = org.get("ensembl") or {}
    fname = _clean(ens.get("filename")) or "Ahypochondriacus_v3.tar.gz"
    archive = Path(ctx["root"]) / "resources" / "annotation_cache" / "_raw" / fname
    if not archive.is_file():
        return (
            None,
            f"AmaranthusGDB archive not found in annotation cache: resources/annotation_cache/_raw/{fname}",
        )
    return {"archive": archive, "fs": fs, "ens": ens, "filename": fname}, None


def _parse_eggnog_stream(text_fh, annotation, source, version, which):
    """Parse eggNOG-mapper annotation TSV -> rows + counters."""
    rows = []
    unmapped = 0
    ambiguous = 0
    n_rows = 0
    header = None
    cols = None
    for line in text_fh:
        if not line.strip():
            continue
        if line.startswith("##"):
            continue
        if header is None:
            raw = line.rstrip("\r\n")
            if raw.startswith("#query"):
                raw = "query" + raw[len("#query") :]
            elif raw.startswith("#"):
                # Generic single-'#' comment line before the header.
                continue
            header = _parse_header_tsv(raw)
            cols = {h.casefold(): i for i, h in enumerate(header)}
            if "query" not in cols:
                raise ValueError("eggNOG-mapper table has no query column")
            need = "eggnog_ogs" if which == "eggnog_og" else "pfams"
            if need not in cols:
                raise ValueError(f"eggNOG-mapper table has no {need} column")
            continue
        parts = next(csv.reader([line.rstrip("\r\n")], delimiter="\t"), [])
        if not parts or cols is None:
            continue
        n_rows += 1

        def cell(name):
            idx = cols.get(name)
            return parts[idx] if idx is not None and idx < len(parts) else ""

        query = cell("query")
        if not query:
            continue
        gid, reason = _map_identifier(annotation, query)
        if gid is None:
            if reason == "ambiguous":
                ambiguous += 1
            else:
                unmapped += 1
            continue
        sym = annotation.symbol_for(gid)
        if which == "eggnog_og":
            raw = cell("eggnog_ogs")
            if not raw or raw.strip() in ("-", "NA"):
                continue
            parsed = []
            for token in raw.split(","):
                token = token.strip()
                if not token:
                    continue
                head = token.split("|", 1)[0]
                og, _, taxid = head.partition("@")
                og = og.strip()
                if not og:
                    continue
                parsed.append((og, taxid.strip()))
            if not parsed:
                continue
            non_root = [p for p in parsed if p[1] and p[1] != "1"]
            chosen = (non_root[-1] if non_root else parsed[-1])[0]
            rows.append(
                {
                    "family_id": chosen,
                    "family_name": chosen,
                    "family_source": source,
                    "family_source_version": version,
                    "gene_id": gid,
                    "gene_symbol": sym,
                }
            )
        else:
            raw = cell("pfams")
            if not raw or raw.strip() in ("-", "NA"):
                continue
            for pf in re.split(r"[,;\s]+", raw.strip()):
                pf = pf.strip()
                if not pf or pf in ("-", "NA"):
                    continue
                rows.append(
                    {
                        "family_id": pf,
                        "family_name": pf,
                        "family_source": source,
                        "family_source_version": version,
                        "gene_id": gid,
                        "gene_symbol": sym,
                    }
                )
    return rows, unmapped, ambiguous, n_rows


def _provider_amaranth_cache_source(ctx, which):
    source = "eggnog_og" if which == "eggnog_og" else "pfam"
    info, reason = _amaranth_archive(ctx)
    if info is None:
        return _source_result(source, "unavailable", reason or "no archive")
    archive = info["archive"]
    fs = info["fs"]
    ens = info["ens"]
    sha = _sha256_file(archive)
    version = "AmaranthusGDB sha256:" + sha[:12]
    member_wanted = _clean(fs.get("eggnog_tsv")) or (
        "Ahypochondriacus_v3/functional_annotation/eggnog_mapper/"
        "MM_yhvn4wzw.emapper.annotations.tsv"
    )
    warnings = []
    try:
        with tarfile.open(archive, "r:*") as tf:
            member = None
            members = tf.getmembers()
            for m in members:
                if m.name == member_wanted:
                    member = m
                    break
            if member is None:
                base = member_wanted.rsplit("/", 1)[-1]
                for m in members:
                    if m.name.rsplit("/", 1)[-1] == base:
                        member = m
                        break
            if member is None:
                raise ValueError(f"archive member not found: {member_wanted}")
            extracted = tf.extractfile(member)
            if extracted is None:
                raise ValueError(f"cannot read archive member: {member.name}")
            fh = io.TextIOWrapper(extracted, encoding="utf-8", errors="replace")
            rows, unmapped, ambiguous, n_rows = _parse_eggnog_stream(
                fh, ctx["annotation"], source, version, which
            )
    except Exception as exc:
        return _source_result(
            source,
            "error",
            f"cannot parse AmaranthusGDB archive: {exc}",
            version=version,
            url=ens.get("url"),
            sha=sha,
            fetched_at=_now_iso(datetime.fromtimestamp(archive.stat().st_mtime, timezone.utc)),
        )
    meta_path = _cache_meta_path(ctx["cache_dir"], source)
    meta = {
        "source": source,
        "source_type": "archive",
        "source_url": ens.get("url"),
        "archive_file": _display_path(ctx["root"], archive),
        "archive_member": member.name,
        "fetched_at": _now_iso(datetime.fromtimestamp(archive.stat().st_mtime, timezone.utc)),
        "sha256": sha,
        "bytes": archive.stat().st_size,
        "fingerprint": _fingerprint(
            {"source": source, "archive_sha256": sha, "member": member.name}
        ),
        "tool_version": TOOL_VERSION,
    }
    _atomic_write_json(meta_path, meta)
    return _source_result(
        source,
        "ok",
        f"parsed {n_rows} eggNOG-mapper row(s) from {member.name}",
        version=version,
        url=ens.get("url"),
        sha=sha,
        fetched_at=meta["fetched_at"],
        rows=rows,
        unmapped=unmapped,
        ambiguous=ambiguous,
        warnings=warnings,
        extra={
            "archive_file": _display_path(ctx["root"], archive),
            "archive_member": member.name,
            "n_source_rows": n_rows,
            "note": (
                "Most specific non-root eggNOG orthogroup selected from eggNOG_OGs"
                if which == "eggnog_og"
                else "Pfam domain assignments from eggNOG-mapper PFAMs column"
            ),
        },
    )


def _provider_eggnog_og(ctx):
    return _provider_amaranth_cache_source(ctx, "eggnog_og")


def _provider_pfam(ctx):
    return _provider_amaranth_cache_source(ctx, "pfam")


def _provider_mapman(ctx):
    source = "mapman_bin"
    org = ctx["organism"]
    code = _clean(org.get("code")).lower()
    if not code:
        return _source_result(source, "unavailable", "organism code is missing")
    ann_dir = Path(ctx["root"]) / "resources" / "annotation_cache" / code
    manifest = _safe_read_json(ann_dir / "annotation.manifest.json")
    coll = ((manifest or {}).get("collections") or {}).get("mapman")
    if not isinstance(coll, dict) or not str(coll.get("status", "")).startswith("ok"):
        detail = "MapMan collection is not available in annotation cache"
        if isinstance(coll, dict) and coll.get("status"):
            detail += f" (status: {coll.get('status')})"
        return _source_result(source, "unavailable", detail)
    sets_file = ann_dir / "sets" / "mapman.tsv.gz"
    if not sets_file.is_file():
        return _source_result(
            source,
            "unavailable",
            "annotation cache MapMan set file not found: "
            f"resources/annotation_cache/{code}/sets/mapman.tsv.gz",
        )
    sha = _sha256_file(sets_file)
    version = "annotation-cache mapman sha256:" + sha[:12]
    rows = []
    unmapped = 0
    ambiguous = 0
    n_rows = 0
    with gzip.open(sets_file, "rt", encoding="utf-8", errors="replace", newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        try:
            header = next(reader)
        except StopIteration:
            header = []
        cols = {str(h).strip().casefold(): i for i, h in enumerate(header)}
        c_term = cols.get("term_id", 0)
        c_name = cols.get("term_name")
        c_gene = cols.get("gene_id", 3)
        for row in reader:
            if not row:
                continue
            n_rows += 1
            term = _clean(row[c_term] if c_term < len(row) else "")
            gene_raw = _clean(row[c_gene] if c_gene < len(row) else "")
            if not term or not gene_raw:
                continue
            found = ctx["annotation"].resolve(gene_raw)
            if len(found) == 1:
                gid = found[0]
                name = _clean(row[c_name]) if c_name is not None and c_name < len(row) else term
                rows.append(
                    {
                        "family_id": term,
                        "family_name": name or term,
                        "family_source": source,
                        "family_source_version": version,
                        "gene_id": gid,
                        "gene_symbol": ctx["annotation"].symbol_for(gid),
                    }
                )
            elif len(found) > 1:
                ambiguous += 1
            else:
                unmapped += 1
    return _source_result(
        source,
        "ok",
        f"parsed {n_rows} MapMan membership row(s)",
        version=version,
        url=coll.get("source_url") or f"resources/annotation_cache/{code}/sets/mapman.tsv.gz",
        sha=sha,
        fetched_at=ctx["created"],
        rows=rows,
        unmapped=unmapped,
        ambiguous=ambiguous,
        extra={"annotation_collection_status": coll.get("status")},
    )


def _parse_custom_gmt(text, annotation, source, version, ctx):
    rows = []
    unmapped = 0
    ambiguous = 0
    for line in text.splitlines():
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        parts = line.rstrip("\r\n").split("\t")
        if len(parts) < 3:
            continue
        fam_id = _clean(parts[0])
        if not fam_id:
            continue
        desc = _clean(parts[1])
        fam_name = desc if desc and desc.casefold() not in ("na", "n/a", "none") else fam_id
        for member in parts[2:]:
            raw = _clean(member)
            if not raw:
                continue
            gid, reason = _map_identifier(annotation, raw)
            if gid:
                rows.append(
                    {
                        "family_id": fam_id,
                        "family_name": fam_name,
                        "family_source": source,
                        "family_source_version": version,
                        "gene_id": gid,
                        "gene_symbol": annotation.symbol_for(gid),
                    }
                )
            elif reason == "ambiguous":
                ambiguous += 1
            else:
                unmapped += 1
    return rows, unmapped, ambiguous


def _parse_custom_tsv(raw, annotation, source, version, ctx):
    rows = []
    unmapped = 0
    ambiguous = 0
    with open(raw, "r", encoding="utf-8-sig", errors="replace", newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        try:
            header = next(reader)
        except StopIteration:
            return rows, unmapped, ambiguous
        c_fam = _find_header_index(
            header, ("family_id", "id", "term_id", "family", "group", "gene_family")
        )
        c_name = _find_header_index(
            header, ("family_name", "name", "label", "term_name", "description")
        )
        c_gene = _find_header_index(header, ("gene_id", "gene", "symbol", "member", "gene_ids"))
        if c_fam is None or c_gene is None:
            raise ValueError(
                "custom_table TSV must contain family id (family_id/id/term_id) and "
                "gene (gene_id/gene/symbol/member) columns"
            )
        for row in reader:
            if not row:
                continue
            fam_id = _clean(row[c_fam] if c_fam < len(row) else "")
            if not fam_id:
                continue
            fam_name = _clean(row[c_name]) if c_name is not None and c_name < len(row) else fam_id
            fam_name = fam_name or fam_id
            gene_cell = row[c_gene] if c_gene < len(row) else ""
            for raw_id in re.split(r"[|;,]+", str(gene_cell or "")):
                raw_id = _clean(raw_id)
                if not raw_id:
                    continue
                gid, reason = _map_identifier(annotation, raw_id)
                if gid:
                    rows.append(
                        {
                            "family_id": fam_id,
                            "family_name": fam_name,
                            "family_source": source,
                            "family_source_version": version,
                            "gene_id": gid,
                            "gene_symbol": annotation.symbol_for(gid),
                        }
                    )
                elif reason == "ambiguous":
                    ambiguous += 1
                else:
                    unmapped += 1
    return rows, unmapped, ambiguous


def _provider_custom_table(ctx):
    source = "custom_table"
    value = ctx["options"].get("custom_table")
    if not value:
        return _source_result(source, "unavailable", "custom_table is not configured")
    raw, meta, warnings = _cached_local_or_url(ctx, source, "custom_table_raw.tsv", value)
    version = "custom_table sha256:" + meta["sha256"][:12]
    if raw.stat().st_size == 0:
        return _source_result(source, "error", "custom_table file is empty")
    suffix = str(value).casefold().split("?", 1)[0]
    try:
        if suffix.endswith(".gmt"):
            rows, unmapped, ambiguous = _parse_custom_gmt(
                raw.read_text(encoding="utf-8-sig", errors="replace"),
                ctx["annotation"],
                source,
                version,
                ctx,
            )
        else:
            rows, unmapped, ambiguous = _parse_custom_tsv(
                raw, ctx["annotation"], source, version, ctx
            )
    except Exception as exc:
        return _source_result(
            source,
            "error",
            f"cannot parse custom_table: {exc}",
            version=version,
            url=meta.get("source_url") or meta.get("source_file"),
            sha=meta.get("sha256"),
            fetched_at=meta.get("fetched_at"),
        )
    return _source_result(
        source,
        "ok",
        f"parsed custom_table {value}" + (" (cached copy)" if meta.get("cache_hit") else ""),
        version=version,
        url=meta.get("source_url") or meta.get("source_file"),
        sha=meta.get("sha256"),
        fetched_at=meta.get("fetched_at"),
        rows=rows,
        unmapped=unmapped,
        ambiguous=ambiguous,
        warnings=warnings,
        extra={"source_type": meta.get("source_type"), "source_file": meta.get("source_file")},
    )


def _provider_import_orthogroups(ctx):
    source = "import_orthogroups"
    value = ctx["options"].get("import_orthogroups")
    if not value:
        return _source_result(source, "unavailable", "import_orthogroups is not configured")
    raw, meta, warnings = _cached_local_or_url(ctx, source, "import_orthogroups_raw.tsv", value)
    version = "orthogroups sha256:" + meta["sha256"][:12]
    rows = []
    unmapped = 0
    ambiguous = 0
    fmt = "unknown"
    try:
        with open(raw, "r", encoding="utf-8-sig", errors="replace", newline="") as fh:
            text = fh.read()
        lines = text.splitlines()
        first_line = ""
        header_idx = None
        for idx_line, line in enumerate(lines):
            if not line.strip() or line.startswith("##"):
                continue
            if line.startswith("#"):
                # eggNOG-mapper uses a single '#' for its "#query" header.
                # Other '#' lines are comments, not the column header.
                stripped = line.lstrip("#").strip()
                if not stripped.casefold().startswith("query"):
                    continue
            first_line = line
            header_idx = idx_line
            break
        header = _parse_header_tsv(first_line) if first_line else []
        low = [h.casefold() for h in header]
        if low:
            # Ignore eggNOG-mapper's marker on the first column for detection
            # only; parsing still sees the original header.
            low[0] = low[0].lstrip("#").strip()
        if "query" in low and "eggnog_ogs" in low:
            fmt = "eggnog"
            rows, unmapped, ambiguous, _ = _parse_eggnog_stream(
                io.StringIO(text), ctx["annotation"], source, version, "eggnog_og"
            )
        elif len(header) >= 2 and low[0] in ("orthogroup", "orthogroup_id", "orthogroups"):
            fmt = "orthofinder_wide"
            data_lines = lines[(header_idx + 1) :] if header_idx is not None else []
            for line in data_lines:
                if not line.strip() or line.startswith("#"):
                    continue
                parts = next(csv.reader([line], delimiter="\t"), [])
                if not parts:
                    continue
                fam_id = _clean(parts[0])
                if not fam_id:
                    continue
                for cell in parts[1:]:
                    for raw_id in re.split(r"[,;\s]+", str(cell or "")):
                        raw_id = _clean(raw_id)
                        if not raw_id:
                            continue
                        gid, reason = _map_identifier(ctx["annotation"], raw_id)
                        if gid:
                            rows.append(
                                {
                                    "family_id": fam_id,
                                    "family_name": fam_id,
                                    "family_source": source,
                                    "family_source_version": version,
                                    "gene_id": gid,
                                    "gene_symbol": ctx["annotation"].symbol_for(gid),
                                }
                            )
                        elif reason == "ambiguous":
                            ambiguous += 1
                        else:
                            unmapped += 1
        else:
            fmt = "long"
            c_fam = _find_header_index(
                header,
                ("family_id", "orthogroup", "orthogroup_id", "group_id", "family", "gene_family"),
            )
            c_gene = _find_header_index(
                header, ("gene_id", "gene", "member", "sequence", "protein")
            )
            if c_fam is None or c_gene is None:
                raise ValueError(
                    "unrecognized orthogroup table format (expected OrthoFinder wide, "
                    "long family_id+gene_id TSV or eggNOG-mapper TSV)"
                )
            with open(raw, "r", encoding="utf-8-sig", errors="replace", newline="") as fh:
                reader = csv.reader(fh, delimiter="\t")
                next(reader, None)
                for parts in reader:
                    if not parts:
                        continue
                    fam_id = _clean(parts[c_fam] if c_fam < len(parts) else "")
                    gene_raw = _clean(parts[c_gene] if c_gene < len(parts) else "")
                    if not fam_id or not gene_raw:
                        continue
                    gid, reason = _map_identifier(ctx["annotation"], gene_raw)
                    if gid:
                        rows.append(
                            {
                                "family_id": fam_id,
                                "family_name": fam_id,
                                "family_source": source,
                                "family_source_version": version,
                                "gene_id": gid,
                                "gene_symbol": ctx["annotation"].symbol_for(gid),
                            }
                        )
                    elif reason == "ambiguous":
                        ambiguous += 1
                    else:
                        unmapped += 1
    except Exception as exc:
        return _source_result(
            source,
            "error",
            f"cannot parse import_orthogroups: {exc}",
            version=version,
            url=meta.get("source_url") or meta.get("source_file"),
            sha=meta.get("sha256"),
            fetched_at=meta.get("fetched_at"),
        )
    return _source_result(
        source,
        "ok",
        f"parsed import_orthogroups ({fmt}) {value}"
        + (" (cached copy)" if meta.get("cache_hit") else ""),
        version=version,
        url=meta.get("source_url") or meta.get("source_file"),
        sha=meta.get("sha256"),
        fetched_at=meta.get("fetched_at"),
        rows=rows,
        unmapped=unmapped,
        ambiguous=ambiguous,
        warnings=warnings,
        extra={
            "format": fmt,
            "source_type": meta.get("source_type"),
            "source_file": meta.get("source_file"),
        },
    )


def _resolve_shared_db_options(options):
    raw = (options or {}).get("shared_db")
    if not raw:
        return None
    if isinstance(raw, str):
        raw = {"path": raw}
    if not isinstance(raw, dict):
        return None
    path = _clean(raw.get("path"))
    if not path:
        return None
    diamond = dict(_DIAMOND_DEFAULTS)
    if isinstance(raw.get("diamond"), dict):
        diamond.update(raw["diamond"])
    fallback = dict(_FALLBACK_DEFAULTS)
    if isinstance(raw.get("fallback_de_novo"), dict):
        fallback.update(raw["fallback_de_novo"])
    if fallback.get("threads") in (None, ""):
        fallback["threads"] = diamond.get("threads", 4)
    return {
        "path": path,
        "registry_id": _clean(raw.get("registry_id")) or None,
        "diamond": diamond,
        "fallback_de_novo": fallback,
    }


def _query_fasta_path(ctx):
    options = ctx.get("options") or {}
    org = ctx.get("organism") or {}
    value = (
        _clean(options.get("query_fasta"))
        or _clean(org.get("proteins_fasta"))
        or _clean(org.get("proteome_fasta"))
    )
    if not value:
        return None
    return _resolve_path(ctx["root"], value)


def _query_gene_id(header, protein_id, ctx, params=None):
    org = ctx.get("organism") or {}
    params = params or {}
    regex = (
        params.get("query_id_regex")
        or org.get("proteins_gene_id_regex")
        or org.get("protein_id_regex")
    )
    strip = bool(params.get("query_strip_version") or org.get("proteins_strip_version"))
    gid = gfdb.extract_gene_id(header, regex, strip)
    return gid or protein_id


def _exe_path(explicit, default):
    name = _clean(explicit) or default
    if os.path.isabs(name) or os.sep in name or (os.altsep and os.altsep in name):
        return name if Path(name).is_file() else None
    return shutil.which(name)


def _exe_version(exe):
    if not exe:
        return None
    ansi = re.compile(r"\x1b\[[0-9;]*[A-Za-z]")
    for args in ([exe, "--version"], [exe, "-v"], [exe, "-h"]):
        try:
            res = subprocess.run(args, capture_output=True, text=True, timeout=30)
        except Exception:
            continue
        text = (res.stdout or res.stderr or "").strip()
        if text:
            return ansi.sub("", text.splitlines()[0]).strip()
    return None


def _run_logged(cmd, log_path):
    log_path = Path(log_path)
    log_path.parent.mkdir(parents=True, exist_ok=True)
    with open(log_path, "w", encoding="utf-8", newline="\n") as log:
        log.write("$ " + " ".join(str(x) for x in cmd) + "\n")
        log.flush()
        proc = subprocess.run(
            [str(x) for x in cmd], stdout=log, stderr=subprocess.STDOUT, text=True
        )
    if proc.returncode != 0:
        tail = ""
        try:
            tail = "\n".join(
                log_path.read_text(encoding="utf-8", errors="replace").splitlines()[-20:]
            )
        except Exception:
            pass
        raise RuntimeError(f"command failed (exit {proc.returncode}): {tail}")


def _diamond_mode_flag(mode):
    mapping = {
        "fast": "--fast",
        "mid-sensitive": "--mid-sensitive",
        "sensitive": "--sensitive",
        "more-sensitive": "--more-sensitive",
        "very-sensitive": "--very-sensitive",
    }
    key = _clean(mode).lower() or "sensitive"
    if key not in mapping:
        raise ValueError(f"unsupported diamond mode {mode!r}")
    return mapping[key]


def _diamond_extra_args(value):
    if value is None:
        return []
    if isinstance(value, (list, tuple)):
        return [str(x) for x in value if str(x)]
    return str(value).split()


def _diamond_db(ctx, exe, ref_fasta, cache_dir, threads, refresh):
    cache_dir = Path(cache_dir)
    cache_dir.mkdir(parents=True, exist_ok=True)
    db_prefix = cache_dir / "reference_db"
    meta_path = cache_dir / "reference_db.meta.json"
    ref_sha = _sha256_file(ref_fasta)
    version = _exe_version(exe)
    fingerprint = _fingerprint(
        {
            "source": "shared_orthofinder_db_diamond",
            "ref_sha256": ref_sha,
            "diamond_version": version,
        }
    )
    old = _safe_read_json(meta_path)
    dmnd = Path(str(db_prefix) + ".dmnd")
    if (
        not refresh
        and dmnd.is_file()
        and isinstance(old, dict)
        and old.get("fingerprint") == fingerprint
    ):
        meta = dict(old)
        meta["cache_hit"] = True
        return db_prefix, meta
    log_path = cache_dir / "diamond_makedb.log"
    cmd = [
        exe,
        "makedb",
        "--in",
        str(ref_fasta),
        "-d",
        str(db_prefix),
        "--threads",
        str(max(1, int(threads))),
        "--quiet",
    ]
    _run_logged(cmd, log_path)
    if not dmnd.is_file():
        raise RuntimeError(f"diamond makedb did not create {dmnd}")
    meta = {
        "source": "shared_orthofinder_db_diamond",
        "reference_fasta": str(ref_fasta),
        "reference_sha256": ref_sha,
        "db_prefix": str(db_prefix),
        "db_file": str(dmnd),
        "db_sha256": _sha256_file(dmnd),
        "diamond_version": version,
        "command": cmd,
        "fingerprint": fingerprint,
        "fetched_at": ctx["created"],
        "tool_version": TOOL_VERSION,
        "cache_hit": False,
    }
    _atomic_write_json(meta_path, meta)
    return db_prefix, meta


def _diamond_blast(ctx, exe, query_fasta, db_prefix, cache_dir, params, source):
    cache_dir = Path(cache_dir)
    cache_dir.mkdir(parents=True, exist_ok=True)
    hits_path = cache_dir / "hits.tsv"
    meta_path = cache_dir / "blast.meta.json"
    q_sha = _sha256_file(query_fasta)
    version = _exe_version(exe)
    fp = _fingerprint(
        {
            "source": source,
            "query_sha256": q_sha,
            "db_prefix": str(db_prefix),
            "db_mtime": Path(str(db_prefix) + ".dmnd").stat().st_mtime_ns
            if Path(str(db_prefix) + ".dmnd").is_file()
            else None,
            "diamond_version": version,
            "params": params,
        }
    )
    old = _safe_read_json(meta_path)
    if (
        not ctx.get("refresh")
        and hits_path.is_file()
        and isinstance(old, dict)
        and old.get("fingerprint") == fp
    ):
        meta = dict(old)
        meta["cache_hit"] = True
        return hits_path, meta
    log_path = cache_dir / "diamond_blastp.log"
    cmd = [
        exe,
        "blastp",
        "--query",
        str(query_fasta),
        "--db",
        str(db_prefix),
        "--out",
        str(hits_path),
        "--outfmt",
        "6",
        "qseqid",
        "sseqid",
        "pident",
        "length",
        "mismatch",
        "gapopen",
        "qstart",
        "qend",
        "sstart",
        "send",
        "evalue",
        "bitscore",
        "qlen",
        "slen",
        "--evalue",
        str(params.get("evalue", 1e-5)),
        "--max-target-seqs",
        str(int(params.get("max_targets", 25))),
        "--threads",
        str(max(1, int(params.get("threads", 1)))),
        "--quiet",
        _diamond_mode_flag(params.get("mode", "sensitive")),
    ] + _diamond_extra_args(params.get("extra_args"))
    _run_logged(cmd, log_path)
    if not hits_path.is_file():
        hits_path.write_text("", encoding="utf-8")
    meta = {
        "source": source,
        "query_fasta": str(query_fasta),
        "query_sha256": q_sha,
        "db_prefix": str(db_prefix),
        "diamond_version": version,
        "params": params,
        "command": cmd,
        "hits_file": str(hits_path),
        "hits_sha256": _sha256_file(hits_path),
        "hits_bytes": hits_path.stat().st_size,
        "fingerprint": fp,
        "fetched_at": ctx["created"],
        "tool_version": TOOL_VERSION,
        "cache_hit": False,
    }
    _atomic_write_json(meta_path, meta)
    return hits_path, meta


def _parse_diamond_hits(hits_path):
    cols = [
        "qseqid",
        "sseqid",
        "pident",
        "length",
        "mismatch",
        "gapopen",
        "qstart",
        "qend",
        "sstart",
        "send",
        "evalue",
        "bitscore",
        "qlen",
        "slen",
    ]
    hits = []
    path = Path(hits_path)
    if not path.is_file() or path.stat().st_size == 0:
        return hits
    with open(path, "r", encoding="utf-8", errors="replace", newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        for row in reader:
            if not row:
                continue
            rec = {cols[i]: (row[i] if i < len(row) else "") for i in range(len(cols))}
            try:
                rec["pident_f"] = float(rec["pident"])
                rec["length_f"] = float(rec["length"])
                rec["evalue_f"] = float(rec["evalue"])
                rec["bitscore_f"] = float(rec["bitscore"])
                rec["qlen_f"] = float(rec["qlen"]) if rec["qlen"] else 0.0
                rec["slen_f"] = float(rec["slen"]) if rec["slen"] else 0.0
            except ValueError:
                continue
            rec["qcov"] = (rec["length_f"] / rec["qlen_f"]) if rec["qlen_f"] > 0 else 0.0
            rec["scov"] = (rec["length_f"] / rec["slen_f"]) if rec["slen_f"] > 0 else 0.0
            hits.append(rec)
    return hits


def _filter_diamond_hits(hits, params, exclude_self=False):
    min_pident = float(params.get("pident", 0.0))
    max_evalue = float(params.get("evalue", 1e-5))
    min_qcov = float(params.get("query_cover", 0.0))
    min_scov = float(params.get("subject_cover", 0.0))
    best = {}
    for h in hits:
        if exclude_self and h["qseqid"] == h["sseqid"]:
            continue
        if h["pident_f"] < min_pident:
            continue
        if h["evalue_f"] > max_evalue:
            continue
        if h["qcov"] < min_qcov or h["scov"] < min_scov:
            continue
        key = (h["qseqid"], h["sseqid"])
        prev = best.get(key)
        if prev is None or (h["evalue_f"], -h["bitscore_f"]) < (
            prev["evalue_f"],
            -prev["bitscore_f"],
        ):
            best[key] = h
    return list(best.values())


def _shared_db_load(ctx):
    shared = _resolve_shared_db_options(ctx.get("options") or {})
    if not shared:
        raise ValueError("shared_db is not configured")
    db = gfdb.load_shared_family_db(shared["path"], ctx["root"])
    manifest = db.get("manifest") or {}
    if manifest.get("step") != "gene_family_db":
        raise ValueError("shared_db manifest is not a gene_family_db manifest")
    return shared, db


def _provider_shared_db(ctx):
    source = SHARED_DB_SOURCE
    try:
        shared, db = _shared_db_load(ctx)
    except Exception as exc:
        return _source_result(source, "unavailable", f"shared_db unavailable: {exc}")
    manifest = db["manifest"]
    release = db["release"]
    reg = gfdb.match_registry(
        db["registry"], ctx.get("organism") or {}, registry_id=shared.get("registry_id")
    )
    if reg is None:
        org = ctx.get("organism") or {}
        return _source_result(
            source,
            "unavailable",
            f"organism {org.get('profile_key') or org.get('code') or '?'} is not registered "
            f"in shared_db release {release}; use {SHARED_DB_DIAMOND_SOURCE} for DIAMOND projection",
            version=release,
        )
    pk = _clean(reg.get("profile_key"))
    warnings = []
    # Optional strict proteome-hash check when the organism config names a
    # local proteome; a mismatch means direct lookup is not safe.
    proteins_fasta = _query_fasta_path(ctx)
    if proteins_fasta is not None and proteins_fasta.is_file():
        reg_sha = _clean(reg.get("proteome_sha256"))
        if reg_sha:
            actual_sha = _sha256_file(proteins_fasta)
            if actual_sha != reg_sha:
                return _source_result(
                    source,
                    "unavailable",
                    "organism proteome SHA-256 differs from shared_db registry "
                    f"({actual_sha[:12]} vs {reg_sha[:12]}); use {SHARED_DB_DIAMOND_SOURCE}",
                    version=release,
                    extra={"fallback_reason": "proteome_sha256_mismatch"},
                )
    try:
        members, _ = gfdb._read_tsv(db["path"] / "members.tsv")
    except Exception as exc:
        return _source_result(
            source, "error", f"cannot read shared_db members.tsv: {exc}", version=release
        )
    rows = []
    unmapped = 0
    ambiguous = 0
    for m in members:
        if _clean(m.get("profile_key")) != pk:
            continue
        gene_raw = _clean(m.get("gene_id"))
        fam = _clean(m.get("family_id"))
        if not gene_raw or not fam:
            continue
        gid, reason = _map_identifier(ctx["annotation"], gene_raw)
        if gid:
            fam_rec = db["family_by_id"].get(fam, {})
            rows.append(
                {
                    "family_id": fam,
                    "family_name": _clean(fam_rec.get("family_name")) or fam,
                    "family_source": source,
                    "family_source_version": release,
                    "gene_id": gid,
                    "gene_symbol": ctx["annotation"].symbol_for(gid),
                }
            )
        elif reason == "ambiguous":
            ambiguous += 1
        else:
            unmapped += 1
    extra = {
        "db_path": str(db["path"]),
        "db_release": release,
        "registry_id": pk,
        "registry_profile_key": pk,
        "registry_code": _clean(reg.get("code")),
        "registry_assembly": _clean(reg.get("assembly")),
        "registry_annotation_release": _clean(reg.get("annotation_release")),
        "direct_lookup": True,
        "n_db_members_for_organism": len(rows) + unmapped + ambiguous,
    }
    if not rows:
        extra["fallback_reason"] = "zero_mapped_memberships"
    return _source_result(
        source,
        "ok" if rows else "empty",
        f"direct lookup from shared_db release {release} for {pk} "
        f"({len(rows)} mapped membership row(s))",
        version=release,
        url=str(db["path"] / "manifest.json"),
        sha=(manifest.get("file_sha256") or {}).get("members.tsv"),
        fetched_at=manifest.get("created"),
        rows=rows,
        unmapped=unmapped,
        ambiguous=ambiguous,
        warnings=warnings,
        extra=extra,
    )


def _provider_shared_db_diamond(ctx):
    source = SHARED_DB_DIAMOND_SOURCE
    try:
        shared, db = _shared_db_load(ctx)
    except Exception as exc:
        return _source_result(source, "unavailable", f"shared_db unavailable: {exc}")
    manifest = db["manifest"]
    release = db["release"]
    cfg = shared["diamond"]
    query_fasta = _query_fasta_path(ctx)
    if query_fasta is None:
        return _source_result(
            source,
            "unavailable",
            "query proteome FASTA is not configured (set organism.proteins_fasta or gene_families.query_fasta)",
            version=release,
        )
    if not query_fasta.is_file():
        return _source_result(
            source, "unavailable", f"query proteome FASTA not found: {query_fasta}", version=release
        )
    exe = _exe_path(cfg.get("executable"), "diamond")
    if not exe:
        return _source_result(
            source,
            "unavailable",
            f"diamond executable not found: {cfg.get('executable') or 'diamond'}",
            version=release,
        )
    ref_fasta = db["path"] / "reference_proteins.faa"
    if not ref_fasta.is_file():
        return _source_result(
            source, "error", f"reference_proteins.faa not found: {ref_fasta}", version=release
        )
    try:
        pf_rows, _ = gfdb._read_tsv(db["path"] / "protein_family.tsv")
    except Exception as exc:
        return _source_result(
            source, "error", f"cannot read protein_family.tsv: {exc}", version=release
        )
    ref_to_family = {_clean(r.get("reference_id")): _clean(r.get("family_id")) for r in pf_rows}
    # Parse query proteins and map them to genes.
    query_proteins = {}
    query_genes = set()
    for protein_id, header, _seq in gfdb.parse_fasta(query_fasta):
        gid = _query_gene_id(header, protein_id, ctx, cfg)
        query_proteins[protein_id] = gid
        query_genes.add(gid)
    if not query_genes:
        return _source_result(
            source, "empty", "query proteome contains no proteins", version=release
        )
    cache_dir = Path(ctx["cache_dir"]) / source
    warnings = []
    try:
        db_prefix, db_meta = _diamond_db(
            ctx, exe, ref_fasta, cache_dir, int(cfg.get("threads", 1)), ctx.get("refresh")
        )
        hits_path, blast_meta = _diamond_blast(
            ctx, exe, query_fasta, db_prefix, cache_dir, cfg, source
        )
    except Exception as exc:
        return _source_result(source, "error", f"DIAMOND projection failed: {exc}", version=release)
    hits = _parse_diamond_hits(hits_path)
    passing = _filter_diamond_hits(hits, cfg, exclude_self=False)
    # Aggregate best bitscore per gene/family.
    by_gene = {}
    n_hits_mapped = 0
    for h in passing:
        fam = ref_to_family.get(_clean(h["sseqid"]))
        gene = query_proteins.get(_clean(h["qseqid"]))
        if not fam or not gene:
            continue
        n_hits_mapped += 1
        rec = by_gene.setdefault(gene, {})
        prev = rec.get(fam)
        if (
            prev is None
            or h["bitscore_f"] > prev["bitscore"]
            or (h["bitscore_f"] == prev["bitscore"] and h["evalue_f"] < prev["evalue"])
        ):
            rec[fam] = {
                "bitscore": h["bitscore_f"],
                "evalue": h["evalue_f"],
                "pident": h["pident_f"],
                "subject": h["sseqid"],
            }
    rows = []
    ambiguous = 0
    ratio = float(cfg.get("bitscore_ratio", 0.8))
    for gene in sorted(by_gene):
        fam_hits = sorted(
            by_gene[gene].items(), key=lambda kv: (-kv[1]["bitscore"], kv[1]["evalue"], kv[0])
        )
        best_fam, best = fam_hits[0]
        if len(fam_hits) > 1 and ratio > 0:
            second = fam_hits[1][1]
            if second["bitscore"] >= best["bitscore"] * ratio:
                ambiguous += 1
                continue
        fam_rec = db["family_by_id"].get(best_fam, {})
        rows.append(
            {
                "family_id": best_fam,
                "family_name": _clean(fam_rec.get("family_name")) or best_fam,
                "family_source": source,
                "family_source_version": release,
                "gene_id": gene,
                "gene_symbol": ctx["annotation"].symbol_for(gene),
            }
        )
    mapped = len(rows)
    unmapped = len(query_genes) - mapped - ambiguous
    if ambiguous:
        warnings.append(
            f"{ambiguous} query gene(s) had conflicting best hits to multiple families "
            f"(bitscore_ratio={ratio}); left unassigned"
        )
    detail = (
        f"DIAMOND projection onto shared_db release {release}: "
        f"{mapped} mapped, {unmapped} unmapped, {ambiguous} ambiguous of {len(query_genes)} query gene(s)"
    )
    return _source_result(
        source,
        "ok",
        detail,
        version=release,
        url=str(db["path"] / "manifest.json"),
        sha=manifest.get("file_sha256", {}).get("reference_proteins.faa"),
        fetched_at=ctx["created"],
        rows=rows,
        unmapped=unmapped,
        ambiguous=ambiguous,
        warnings=warnings,
        extra={
            "db_path": str(db["path"]),
            "db_release": release,
            "query_fasta": _display_path(ctx["root"], query_fasta),
            "query_sha256": _sha256_file(query_fasta),
            "diamond_executable": exe,
            "diamond_version": _exe_version(exe),
            "params": dict(cfg),
            "n_query_proteins": len(query_proteins),
            "n_query_genes": len(query_genes),
            "n_hits_total": len(hits),
            "n_hits_passing": len(passing),
            "n_hits_mapped_to_family": n_hits_mapped,
            "n_mapped_genes": mapped,
            "n_unmapped_genes": unmapped,
            "n_ambiguous_genes": ambiguous,
            "db_cache_hit": bool(db_meta.get("cache_hit")),
            "hits_cache_hit": bool(blast_meta.get("cache_hit")),
            "db_file": db_meta.get("db_file"),
            "hits_file": _display_path(ctx["root"], hits_path),
        },
    )


def _connected_components(edges, min_size=2):
    parent = {}

    def find(x):
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra

    for a, b in edges:
        union(a, b)
    groups = {}
    for node in list(parent):
        groups.setdefault(find(node), set()).add(node)
    return [sorted(g) for g in groups.values() if len(g) >= int(min_size)]


def _run_mcl_clusters(edges, exe, inflation, threads, cache_dir, min_size):
    cache_dir = Path(cache_dir)
    cache_dir.mkdir(parents=True, exist_ok=True)
    graph_path = cache_dir / "mcl_input.txt"
    out_path = cache_dir / "mcl_clusters.txt"
    log_path = cache_dir / "mcl.log"
    with open(graph_path, "w", encoding="utf-8", newline="\n") as fh:
        for (a, b), w in sorted(edges.items()):
            if a == b:
                continue
            fh.write(f"{a}\t{b}\t{w:.6g}\n")
            fh.write(f"{b}\t{a}\t{w:.6g}\n")
    cmd = [
        exe,
        str(graph_path),
        "--abc",
        "-I",
        str(float(inflation)),
        "-o",
        str(out_path),
        "-te",
        str(max(1, int(threads))),
    ]
    _run_logged(cmd, log_path)
    if not out_path.is_file():
        raise RuntimeError("mcl did not create output")
    clusters = []
    for line in out_path.read_text(encoding="utf-8", errors="replace").splitlines():
        members = sorted({x.strip() for x in line.split() if x.strip()})
        if len(members) >= int(min_size):
            clusters.append(members)
    return clusters, cmd


def _self_cluster_id(members, used):
    base = hashlib.sha1("\x1f".join(sorted(members)).encode("utf-8")).hexdigest()[:12]
    fam = f"self_cluster_{base}"
    n = 1
    while fam in used:
        n += 1
        fam = f"self_cluster_{base}_{n}"
    used.add(fam)
    return fam


def _provider_diamond_self_clusters(ctx):
    source = DIAMOND_SELF_SOURCE
    shared = _resolve_shared_db_options(ctx.get("options") or {})
    cfg = dict(shared["fallback_de_novo"]) if shared else dict(_FALLBACK_DEFAULTS)
    if cfg.get("threads") in (None, ""):
        cfg["threads"] = 4
    query_fasta = _query_fasta_path(ctx)
    if query_fasta is None:
        return _source_result(
            source,
            "unavailable",
            "query proteome FASTA is not configured (set organism.proteins_fasta or gene_families.query_fasta)",
        )
    if not query_fasta.is_file():
        return _source_result(
            source, "unavailable", f"query proteome FASTA not found: {query_fasta}"
        )
    exe = _exe_path(cfg.get("executable"), "diamond")
    if not exe:
        return _source_result(
            source,
            "unavailable",
            f"diamond executable not found: {cfg.get('executable') or 'diamond'}",
        )
    regex = (
        cfg.get("query_id_regex")
        or (ctx.get("organism") or {}).get("proteins_gene_id_regex")
        or (ctx.get("organism") or {}).get("protein_id_regex")
    )
    strip = bool(
        cfg.get("query_strip_version") or (ctx.get("organism") or {}).get("proteins_strip_version")
    )
    collapsed, raw_count, skipped = gfdb.collapse_proteome(query_fasta, regex, strip, min_length=1)
    exclude = set(ctx.get("mapped_genes") or set())
    remaining = {g: rec for g, rec in collapsed.items() if g not in exclude}
    if not remaining:
        return _source_result(
            source,
            "ok",
            "no unmapped query genes remain after shared-database projection",
            version=f"diamond={_exe_version(exe)}",
            rows=[],
            extra={
                "query_fasta": _display_path(ctx["root"], query_fasta),
                "n_input_genes": len(collapsed),
                "n_excluded_mapped_genes": len(collapsed) - len(remaining),
                "n_unmapped_genes_input": 0,
                "clustering_method": "not_needed",
            },
        )
    cache_dir = Path(ctx["cache_dir"]) / source
    cache_dir.mkdir(parents=True, exist_ok=True)
    filtered_fasta = cache_dir / "unmapped_primary.faa"
    gfdb.write_fasta(filtered_fasta, [(g, remaining[g]["sequence"]) for g in sorted(remaining)])
    warnings = []
    try:
        db_prefix, db_meta = _diamond_db(
            ctx, exe, filtered_fasta, cache_dir, int(cfg.get("threads", 1)), ctx.get("refresh")
        )
        hits_path, blast_meta = _diamond_blast(
            ctx, exe, filtered_fasta, db_prefix, cache_dir, cfg, source
        )
    except Exception as exc:
        return _source_result(source, "error", f"DIAMOND all-vs-all failed: {exc}")
    hits = _parse_diamond_hits(hits_path)
    passing = _filter_diamond_hits(hits, cfg, exclude_self=True)
    edges = {}
    for h in passing:
        a, b = _clean(h["qseqid"]), _clean(h["sseqid"])
        if not a or not b or a == b:
            continue
        if a not in remaining or b not in remaining:
            continue
        key = (a, b) if a < b else (b, a)
        if h["bitscore_f"] > edges.get(key, float("-inf")):
            edges[key] = h["bitscore_f"]
    clusters = []
    method = "connected_components"
    mcl_exe = _exe_path(cfg.get("mcl_executable"), "mcl")
    mcl_cmd = None
    mcl_version = None
    if edges and mcl_exe:
        try:
            clusters, mcl_cmd = _run_mcl_clusters(
                edges,
                mcl_exe,
                cfg.get("mcl_inflation", 1.5),
                cfg.get("threads", 1),
                cache_dir,
                cfg.get("min_cluster_size", 2),
            )
            method = "mcl"
            mcl_version = _exe_version(mcl_exe)
        except Exception as exc:
            warnings.append(f"MCL clustering failed ({exc}); falling back to connected components")
            clusters = []
    if method != "mcl":
        if not mcl_exe and edges:
            warnings.append(
                f"MCL executable not found ({cfg.get('mcl_executable') or 'mcl'}); "
                "using connected components (may over-merge large families)"
            )
        clusters = _connected_components(list(edges.keys()), cfg.get("min_cluster_size", 2))
    used = set()
    rows = []
    clustered_genes = set()
    for members in clusters:
        fam = _self_cluster_id(members, used)
        for gene in sorted(members):
            if gene not in remaining:
                continue
            clustered_genes.add(gene)
            rows.append(
                {
                    "family_id": fam,
                    "family_name": fam,
                    "family_source": source,
                    "family_source_version": f"diamond={_exe_version(exe)};method={method};"
                    f"inflation={cfg.get('mcl_inflation', 1.5)};min_size={cfg.get('min_cluster_size', 2)}",
                    "gene_id": gene,
                    "gene_symbol": ctx["annotation"].symbol_for(gene),
                }
            )
    unmapped = len(remaining) - len(clustered_genes)
    detail = (
        f"DIAMOND de novo fallback: {len(clusters)} cluster(s) covering {len(clustered_genes)} "
        f"of {len(remaining)} unmapped gene(s) ({method})"
    )
    return _source_result(
        source,
        "ok",
        detail,
        version=f"diamond={_exe_version(exe)};method={method}",
        url=str(filtered_fasta),
        sha=_sha256_file(filtered_fasta),
        fetched_at=ctx["created"],
        rows=rows,
        unmapped=unmapped,
        ambiguous=0,
        warnings=warnings,
        extra={
            "query_fasta": _display_path(ctx["root"], query_fasta),
            "filtered_fasta": _display_path(ctx["root"], filtered_fasta),
            "n_input_genes": len(collapsed),
            "n_excluded_mapped_genes": len(collapsed) - len(remaining),
            "n_unmapped_genes_input": len(remaining),
            "n_edges": len(edges),
            "n_clusters": len(clusters),
            "n_clustered_genes": len(clustered_genes),
            "n_unclustered_genes": unmapped,
            "clustering_method": method,
            "diamond_version": _exe_version(exe),
            "diamond_params": dict(cfg),
            "mcl_executable": mcl_exe,
            "mcl_version": mcl_version,
            "mcl_command": mcl_cmd,
            "db_cache_hit": bool(db_meta.get("cache_hit")),
            "hits_cache_hit": bool(blast_meta.get("cache_hit")),
            "note": "within-organism DIAMOND+MCL/connected-component clusters; not cross-species orthogroups",
        },
    )


_PROVIDERS = {
    "hgnc_gene_groups": _provider_hgnc,
    "ensembl_paralogues": _provider_ensembl_paralogues,
    "eggnog_og": _provider_eggnog_og,
    "pfam": _provider_pfam,
    "mapman_bin": _provider_mapman,
    "custom_table": _provider_custom_table,
    "import_orthogroups": _provider_import_orthogroups,
    SHARED_DB_SOURCE: _provider_shared_db,
    SHARED_DB_DIAMOND_SOURCE: _provider_shared_db_diamond,
    DIAMOND_SELF_SOURCE: _provider_diamond_self_clusters,
}


# ---------------------------------------------------------------------------
# Options / auto source resolution
# ---------------------------------------------------------------------------
def normalize_options(config):
    raw = {}
    if isinstance(config, dict):
        if isinstance(config.get("gene_families"), dict):
            raw = config["gene_families"]
        elif any(k in config for k in _ALLOWED_OPTIONS):
            raw = config
    warnings = []
    for key in raw:
        if key not in _ALLOWED_OPTIONS:
            warnings.append(f"unknown gene_families option ignored: {key!r}")
    sources_raw = raw.get("sources", "auto")
    if isinstance(sources_raw, str):
        if sources_raw.strip().casefold() == "auto":
            sources_mode = "auto"
            sources = None
        else:
            sources_mode = "explicit"
            sources = [sources_raw.strip()]
    elif isinstance(sources_raw, (list, tuple)):
        sources_mode = "explicit"
        sources = []
        for item in sources_raw:
            if isinstance(item, str) and item.strip():
                sources.append(item.strip())
    else:
        sources_mode = "auto"
        sources = None
        warnings.append("gene_families.sources is not 'auto' or a list; using 'auto'")
    if sources is not None:
        unknown = [s for s in sources if s not in KNOWN_SOURCES]
        if unknown:
            raise ValueError(
                "unknown gene_families source(s): "
                + ", ".join(unknown)
                + "; known: "
                + ", ".join(KNOWN_SOURCES)
            )
        deduped = []
        for s in sources:
            if s not in deduped:
                deduped.append(s)
        sources = deduped
    release = raw.get("ensembl_release")
    if release is not None and not isinstance(release, bool):
        try:
            release = int(str(release).strip())
        except ValueError:
            warnings.append("ensembl_release is not an integer; ignoring release pin")
            release = None
    else:
        if release is not None:
            warnings.append("ensembl_release is not an integer; ignoring release pin")
        release = None
    shared_db = None
    if raw.get("shared_db") is not None:
        shared_db = _resolve_shared_db_options({"shared_db": raw.get("shared_db")})
        if shared_db is None:
            warnings.append("gene_families.shared_db is malformed or has no path; ignoring it")
    options = {
        "sources_mode": sources_mode,
        "sources": sources,
        "custom_table": _clean(raw.get("custom_table")) or None,
        "import_orthogroups": _clean(raw.get("import_orthogroups")) or None,
        "shared_db": shared_db,
        "query_fasta": _clean(raw.get("query_fasta")) or None,
        "ensembl_release": release,
        "refresh": _as_bool(raw.get("refresh"), False),
        "timeout": _as_float(raw.get("timeout"), DEFAULT_TIMEOUT, minimum=0.001),
        "min_family_size": _as_int(raw.get("min_family_size"), 1, minimum=1),
    }
    return options, warnings


def auto_sources(organism, options, root=None):
    org = organism or {}
    options = options or {}
    shared = _resolve_shared_db_options(options)
    if shared:
        # Shared DB takes priority in auto mode: direct lookup for registered
        # organisms, otherwise DIAMOND projection plus optional de novo fallback.
        try:
            db = gfdb.load_shared_family_db(shared["path"], root)
            reg = gfdb.match_registry(db["registry"], org, registry_id=shared.get("registry_id"))
        except Exception:
            reg = None
        if reg is not None:
            return [SHARED_DB_SOURCE]
        out = [SHARED_DB_DIAMOND_SOURCE]
        fallback = shared.get("fallback_de_novo") or {}
        if fallback.get("enabled", True):
            out.append(DIAMOND_SELF_SOURCE)
        return out
    key = _clean(org.get("profile_key")).casefold()
    ens_dir = _clean((org.get("ensembl") or {}).get("dir")).casefold()
    out = []
    is_human = key == "human" or ens_dir == "homo_sapiens"
    if is_human:
        # HGNC gene groups are curated and fast; the full-genome human
        # Ensembl BioMart paralogue query can be very slow, so it is opt-in
        # via an explicit sources list rather than part of 'auto'.
        out.append("hgnc_gene_groups")
    elif _ensembl_spec(org) is not None:
        out.append("ensembl_paralogues")
    fs = org.get("functional_source") or {}
    if isinstance(fs, dict) and str(fs.get("type", "")).casefold() == "amaranth_gdb_v3":
        out.extend(["eggnog_og", "pfam", "mapman_bin"])
    gene_sets = [str(g) for g in (org.get("gene_sets") or [])]
    if "mapman" in gene_sets:
        out.append("mapman_bin")
    if options.get("custom_table"):
        out.append("custom_table")
    if options.get("import_orthogroups"):
        out.append("import_orthogroups")
    deduped = []
    for s in out:
        if s in _PROVIDERS and s not in deduped:
            deduped.append(s)
    return deduped


def _resolve_sources(organism, options, root=None):
    if options["sources_mode"] == "auto":
        return auto_sources(organism, options, root=root)
    return list(options["sources"] or [])


# ---------------------------------------------------------------------------
# Main generator
# ---------------------------------------------------------------------------
def generate_gene_families(
    root,
    results_dir="results",
    out_dir=None,
    organism=None,
    config=None,
    plan=None,
    created=None,
):
    """Resolve family sources and write canonical gene_families outputs.

    Returns ``(manifest, payload)`` where payload contains normalized rows and
    per-family summaries used by tests/CLI.
    """
    root = Path(root).resolve()
    results_path = Path(str(results_dir))
    if not results_path.is_absolute():
        results_path = root / results_path
    if out_dir is None:
        out_path = results_path / "gene_families"
    else:
        out_path = Path(str(out_dir))
        if not out_path.is_absolute():
            out_path = root / out_path
    out_path.mkdir(parents=True, exist_ok=True)
    _clean_output_dir(out_path)

    if organism is None and isinstance(plan, dict):
        organism = plan.get("organism")
    if organism is None:
        plan_path = results_path / "analysis_plan.json"
        plan_json = _safe_read_json(plan_path)
        if isinstance(plan_json, dict):
            organism = plan_json.get("organism")
    organism = organism if isinstance(organism, dict) else {}
    options, opt_warnings = normalize_options(config)
    created_iso = _now_iso(created)

    annotation = load_annotation_index(root, organism)
    code = _clean(organism.get("code")).lower()
    cache_dir = root / "resources" / "annotation_cache" / (code or "_unknown") / "families"
    cache_dir.mkdir(parents=True, exist_ok=True)
    ctx = {
        "root": root,
        "results_dir": results_path,
        "out_dir": out_path,
        "organism": organism,
        "options": options,
        "cache_dir": cache_dir,
        "annotation": annotation,
        "created": created_iso,
        "refresh": options["refresh"],
        "timeout": options["timeout"],
    }
    resolved_sources = _resolve_sources(organism, options, root=root)
    warnings = list(opt_warnings)
    if annotation.status != "ok":
        warnings.append(
            "annotation cache unavailable: family members cannot be mapped to stable gene_id ("
            + str(annotation.reason or annotation.status)
            + ")"
        )

    source_results = []
    all_rows = []
    fallback_events = []
    pending_fallback_meta = {}
    if resolved_sources and annotation.status == "ok":
        source_queue = list(resolved_sources)
        qi = 0
        while qi < len(source_queue):
            sid = source_queue[qi]
            qi += 1
            provider = _PROVIDERS[sid]
            ctx["mapped_genes"] = {r["gene_id"] for r in all_rows if r.get("gene_id")}
            try:
                res = provider(ctx)
            except Exception as exc:
                res = _source_result(sid, "error", f"{type(exc).__name__}: {exc}")
            results = res if isinstance(res, list) else [res]
            for item in results:
                fb_meta = pending_fallback_meta.get(sid)
                if fb_meta:
                    item.setdefault("extra", {}).update(fb_meta)
                source_results.append(item)
                all_rows.extend(item.get("rows") or [])
            # In auto mode, a registered organism with a different proteome
            # (or one whose direct IDs map to zero annotation genes) must not
            # silently end with an empty family table. Fall back explicitly
            # to the documented DIAMOND projection and, if enabled, de novo
            # clustering of the remaining query proteins.
            if sid == SHARED_DB_SOURCE and options.get("sources_mode") == "auto":
                fallback_reasons = [
                    str((item.get("extra") or {}).get("fallback_reason") or "") for item in results
                ]
                fallback_reasons = [r for r in fallback_reasons if r]
                if fallback_reasons:
                    shared = _resolve_shared_db_options(options) or {}
                    candidates = [SHARED_DB_DIAMOND_SOURCE]
                    if bool((shared.get("fallback_de_novo") or {}).get("enabled", True)):
                        candidates.append(DIAMOND_SELF_SOURCE)
                    for fallback_source in candidates:
                        if fallback_source not in resolved_sources:
                            fb_reason = fallback_reasons[0]
                            resolved_sources.append(fallback_source)
                            source_queue.append(fallback_source)
                            pending_fallback_meta[fallback_source] = {
                                "fallback_from": SHARED_DB_SOURCE,
                                "fallback_reason": fb_reason,
                            }
                            fallback_events.append(
                                {
                                    "from": SHARED_DB_SOURCE,
                                    "to": fallback_source,
                                    "reason": fb_reason,
                                }
                            )
                            warnings.append(
                                f"{SHARED_DB_SOURCE}: {fb_reason}; "
                                f"falling back to {fallback_source}"
                            )
    elif resolved_sources and annotation.status != "ok":
        for sid in resolved_sources:
            source_results.append(
                _source_result(
                    sid,
                    "unavailable",
                    "annotation cache unavailable; cannot map family members "
                    f"(annotation status: {annotation.status}: {annotation.reason})",
                )
            )
    elif not resolved_sources:
        detail = (
            "no external gene-family source resolved for organism "
            f"{organism.get('profile_key') or code or '?'}; configure gene_families.sources, "
            "custom_table or import_orthogroups"
        )
        warnings.append(detail)

    min_size = options["min_family_size"]
    dedup = {}
    for row in all_rows:
        key = (row["family_source"], row["family_id"], row["gene_id"])
        if key not in dedup:
            dedup[key] = row
    # Filter families smaller than min_family_size after mapping.
    members_by_family = {}
    for row in dedup.values():
        key = (row["family_source"], row["family_id"])
        members_by_family.setdefault(key, set()).add(row["gene_id"])
    filtered_out = 0
    kept_families = set()
    for key, members in members_by_family.items():
        if len(members) >= min_size:
            kept_families.add(key)
        else:
            filtered_out += 1
    final_rows = [
        row for row in dedup.values() if (row["family_source"], row["family_id"]) in kept_families
    ]
    final_rows.sort(
        key=lambda r: (
            r["family_source"],
            r["family_id"],
            r["family_name"],
            r["family_source_version"],
            r["gene_id"],
        )
    )

    # Recompute per-source counters from final rows (provider counters retain
    # unmapped/ambiguous/source row counts).
    per_source_counts = {}
    for row in final_rows:
        st = per_source_counts.setdefault(
            row["family_source"], {"families": set(), "genes": set(), "rows": 0}
        )
        st["families"].add(row["family_id"])
        st["genes"].add(row["gene_id"])
        st["rows"] += 1

    sources_manifest = []
    for res in source_results:
        sid = res["source"]
        counts = per_source_counts.get(sid, {"families": set(), "genes": set(), "rows": 0})
        entry = {
            "source": sid,
            "status": res["status"],
            "status_detail": res["status_detail"],
            "source_version": res.get("source_version"),
            "source_url": res.get("source_url"),
            "fetched_at": res.get("fetched_at"),
            "sha256": res.get("sha256"),
            "tool_version": TOOL_VERSION,
            "n_families": len(counts["families"]),
            "n_memberships": int(counts["rows"]),
            "n_genes": len(counts["genes"]),
            "n_unmapped_members": int(res.get("n_unmapped_members", 0)),
            "n_ambiguous_members": int(res.get("n_ambiguous_members", 0)),
            "warnings": list(res.get("warnings") or []),
        }
        for k, v in (res.get("extra") or {}).items():
            if k not in entry:
                entry[k] = v
        sources_manifest.append(entry)
        for w in entry["warnings"]:
            warnings.append(f"{sid}: {w}")

    ok_sources = [s for s in sources_manifest if s["status"] == "ok"]
    bad_sources = [s for s in sources_manifest if s["status"] != "ok"]
    if final_rows:
        status = "ok" if not bad_sources else "partial"
        status_detail = (
            f"{len(final_rows)} membership row(s) in {len(kept_families)} family group(s) "
            f"from {len(ok_sources)} source(s)"
            + (f"; {len(bad_sources)} source(s) not ok" if bad_sources else "")
        )
    elif ok_sources:
        status = "empty"
        status_detail = "sources resolved but no mapped family memberships were produced"
    else:
        status = "unavailable"
        if source_results:
            status_detail = "no family source produced usable data: " + "; ".join(
                f"{s['source']}={s['status']} ({s['status_detail']})" for s in source_results
            )
        else:
            status_detail = (
                "no external gene-family source resolved for organism "
                f"{organism.get('profile_key') or code or '?'}"
            )
    default_source = None
    for pref in ok_sources or sources_manifest:
        if pref["status"] == "ok":
            default_source = pref["source"]
            break
    if default_source is None and sources_manifest:
        default_source = None

    family_index = {}
    for row in final_rows:
        key = (row["family_source"], row["family_id"])
        rec = family_index.setdefault(
            key,
            {
                "family_source": row["family_source"],
                "family_id": row["family_id"],
                "family_name": row["family_name"],
                "family_source_version": row["family_source_version"],
                "n_genes": 0,
                "_genes": set(),
            },
        )
        rec["_genes"].add(row["gene_id"])
    index_rows = []
    for key in sorted(family_index):
        rec = family_index[key]
        index_rows.append(
            {
                "family_source": rec["family_source"],
                "family_id": rec["family_id"],
                "family_name": rec["family_name"],
                "family_source_version": rec["family_source_version"],
                "n_genes": len(rec["_genes"]),
            }
        )

    _write_tsv(out_path / "gene_families.tsv", FAMILY_COLUMNS, final_rows)
    _write_tsv(out_path / "family_index.tsv", FAMILY_INDEX_COLUMNS, index_rows)

    manifest = {
        "step": "gene_families",
        "schema_version": GENE_FAMILIES_SCHEMA_VERSION,
        "status": status,
        "status_detail": status_detail,
        "created": created_iso,
        "organism": {
            "profile_key": organism.get("profile_key"),
            "code": organism.get("code"),
            "name": organism.get("name"),
            "kingdom": organism.get("kingdom"),
            "legacy": organism.get("legacy"),
        },
        "annotation": {
            "status": annotation.status,
            "reason": annotation.reason,
            "source_file": annotation.source_file,
            "n_genes": len(annotation.entries),
            "duplicate_gene_ids": annotation.duplicate_gene_ids,
        },
        "options": {
            "sources": options["sources_mode"]
            if options["sources"] is None
            else options["sources"],
            "resolved_sources": resolved_sources,
            "custom_table": options["custom_table"],
            "import_orthogroups": options["import_orthogroups"],
            "shared_db": options.get("shared_db"),
            "query_fasta": options.get("query_fasta"),
            "ensembl_release": options["ensembl_release"],
            "refresh": options["refresh"],
            "timeout": options["timeout"],
            "min_family_size": min_size,
        },
        "resolved_sources": resolved_sources,
        "fallbacks": fallback_events,
        "default_source": default_source,
        "sources": sources_manifest,
        "n_families": len(index_rows),
        "n_memberships": len(final_rows),
        "n_genes": len({r["gene_id"] for r in final_rows}),
        "filtered_small_families": filtered_out,
        "counts": {
            "n_families": len(index_rows),
            "n_memberships": len(final_rows),
            "n_genes": len({r["gene_id"] for r in final_rows}),
        },
        "warnings": warnings,
        "cache_dir": _display_path(root, cache_dir),
        "files": ["gene_families.tsv", "family_index.tsv"],
        "file_sizes": {},
        "tool_version": TOOL_VERSION,
    }
    sizes = {}
    for rel in manifest["files"]:
        sizes[rel] = (out_path / rel).stat().st_size
    manifest["file_sizes"] = sizes
    _atomic_write_json(out_path / "gene_families.manifest.json", manifest)
    payload = {
        "rows": final_rows,
        "family_index": index_rows,
        "manifest": manifest,
    }
    return manifest, payload


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", default=".")
    ap.add_argument("--results-dir", default="results")
    ap.add_argument("--out-dir", default=None)
    ap.add_argument("--config", default=None, help="workflow config YAML path")
    ap.add_argument("--config-b64", default=None, help="base64 JSON workflow/gene_families config")
    ap.add_argument("--organism-b64", default=None, help="base64 JSON organism profile")
    ap.add_argument("--plan", default=None, help="analysis_plan.json path")
    ap.add_argument("--created", default=None, help="fixed ISO timestamp (testing)")
    args = ap.parse_args(argv)
    cfg = None
    if args.config_b64:
        try:
            cfg = json.loads(base64.b64decode(args.config_b64).decode("utf-8"))
        except Exception as exc:
            print(f"error: cannot decode --config-b64: {exc}", file=sys.stderr)
            return 2
    elif args.config:
        try:
            import yaml

            with open(args.config, "r", encoding="utf-8") as fh:
                cfg = yaml.safe_load(fh) or {}
        except Exception as exc:
            print(f"error: cannot read config {args.config}: {exc}", file=sys.stderr)
            return 2
    org = None
    if args.organism_b64:
        try:
            org = json.loads(base64.b64decode(args.organism_b64).decode("utf-8"))
        except Exception as exc:
            print(f"error: cannot decode --organism-b64: {exc}", file=sys.stderr)
            return 2
    plan = None
    if args.plan:
        plan = _safe_read_json(args.plan)
        if plan is None:
            print(f"error: cannot read plan {args.plan}", file=sys.stderr)
            return 2
    try:
        manifest, _ = generate_gene_families(
            args.root,
            results_dir=args.results_dir,
            out_dir=args.out_dir,
            organism=org,
            config=cfg,
            plan=plan,
            created=args.created,
        )
    except Exception as exc:
        print(f"error: gene_families failed: {exc}", file=sys.stderr)
        return 1
    print(
        f"gene_families: status={manifest['status']} families={manifest['n_families']} "
        f"memberships={manifest['n_memberships']} genes={manifest['n_genes']} "
        f"sources={manifest['resolved_sources']}"
    )
    for s in manifest["sources"]:
        print(f"  {s['source']}: {s['status']} ({s['status_detail']})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
