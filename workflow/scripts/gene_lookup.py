"""Experiment-wide gene lookup and offline detail view (issue #19).

Builds a searchable gene catalogue from the active per-model
``modern/modern_de.manifest.json`` files, the cached organism annotation,
optional ``de_comparison`` / WGCNA / ``annotation_coverage`` results and
available CPM matrices.

Scientific/contract rules:
  * only files declared in the active step manifests are read (stale/foreign
    files in reused result directories are never discovered by scanning);
  * missing tables/modules/annotation/expression are explicit statuses
    ("not available", "missing", "not in ..."), never zero-filled;
  * descriptive two-sample models (``two_sample_log2fc_only``) are labelled as
    descriptive and never expose padj/p-values as inferential statistics;
  * unknown search queries return an explicit ``not_found`` result and never a
    synthesized record; ambiguous symbols/aliases return all candidates;
  * external links are deterministic (Ensembl/NCBI Gene/UniProt/InterPro) and
    marked unavailable with a reason when the required ID/organism metadata is
    absent; the HTML never loads external scripts/styles/CDN resources.

Outputs (``results/gene_lookup/``):
  gene_lookup.html, gene_lookup.manifest.json,
  gene_lookup_data.json, gene_index.tsv, gene_aliases.tsv,
  gene_annotations.tsv, gene_de.tsv, gene_method_agreement.tsv,
  method_agreement_overview.tsv, gene_consensus.tsv, gene_model_status.tsv,
  de_method_status.tsv, gene_expression_summary.tsv, gene_wgcna.tsv,
  gene_external_links.tsv, gene_families.tsv, gene_panel_membership.tsv.

Issue #78 adds multi-method DE evidence (p-value/statistic/logCPM + method
labels), documented 95% CI where statistically sound, descriptive
no-p-values labels, missing/skipped method reasons, manifest-declared
gene_panels membership, provenance/CI definitions and inline compact
heatmap/SVG forest-plot gene card visuals (offline, escaped, chunked).
"""
from __future__ import annotations

import base64
import csv
import gzip
import hashlib
import json
import math
import os
import re
import statistics
import sys
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import quote

from rtrans_core.io import (
    atomic_write_json as _atomic_write_json_core,
    atomic_write_text as _atomic_write_text_core,
    read_json_or_none as _read_json,
    write_tsv as _core_write_tsv,
)
from rtrans_core.text import html_escape as _core_html_escape
from i18n import (
    catalog_relpath,
    catalog_version,
    format_datetime,
    locale_metadata,
    normalize_locale,
    resolve_locale,
    t as _tr,
)
from report_redaction import RedactionContext

_SCRIPTS_DIR = Path(__file__).resolve().parent
if str(_SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPTS_DIR))

from de_method_registry import (  # noqa: E402
    correlation_method_specs as _registry_correlation_method_specs,
    descriptive_keys as _registry_descriptive_keys,
    is_correlation_key as _is_correlation_key,
    method_specs as _registry_method_specs,
)

GENE_LOOKUP_SCHEMA_VERSION = 1
DEFAULT_MAX_EMBEDDED_EXPRESSION_VALUES = 500_000
DEFAULT_MAX_STATIC_TABLE_ROWS = 500
_MISSING_TOKENS = {"", "NA", "N/A", "NAN", "NULL", "NONE", "NA_CHARACTER"}
_CI_Z_95 = 1.959963984540054
# Two-sided 95% Student-t critical values; same table/formula as de_uncertainty
# (workflow/scripts/advanced_steps.py) so gene card CIs are identical.
_T_CRIT_95 = {
    1: 12.706, 2: 4.303, 3: 3.182, 4: 2.776, 5: 2.571, 6: 2.447,
    7: 2.365, 8: 2.306, 9: 2.262, 10: 2.228, 11: 2.201, 12: 2.179,
    13: 2.160, 14: 2.145, 15: 2.131, 16: 2.120, 17: 2.110, 18: 2.101,
    19: 2.093, 20: 2.086, 21: 2.080, 22: 2.074, 23: 2.069, 24: 2.064,
    25: 2.060, 26: 2.056, 27: 2.052, 28: 2.048, 29: 2.045, 30: 2.042,
}
_CI_UNAVAILABLE_EDGER = (
    "not available: per-gene SE/df.total are not present in the committed "
    "de_edger_ql.tsv contract (logFC, logCPM, F, pvalue, padj); no CI is invented"
)
_CI_UNAVAILABLE_DF = (
    "not available: residual df cannot be derived from modern_de.manifest.json "
    "n_samples_used/design_columns; exact metrics shown without CI"
)
_CI_UNAVAILABLE_DESCRIPTIVE = (
    "not applicable (descriptive two-sample model; no inferential statistics or CI)"
)

GENE_INDEX_COLUMNS = [
    "gene_id", "symbol", "biotype", "description", "entrez", "aliases",
    "annotation_status", "wgcna_module", "wgcna_module_label", "own_kME",
    "wgcna_status", "models_with_de", "models_missing_de",
    "expression_models", "external_links_available",
]
GENE_ALIAS_COLUMNS = [
    "alias_key", "alias_key_normalized", "match_field", "raw_value",
    "gene_id", "symbol", "biotype", "description", "ambiguity_count",
    "is_ambiguous",
]
GENE_ANNOTATION_COLUMNS = [
    "gene_id", "symbol", "description", "biotype", "entrez", "aliases",
    "uniprot", "annotation_status", "missing_fields", "source_file",
]
GENE_DE_COLUMNS = [
    "gene_id", "symbol", "model_slug", "model_name", "model_class",
    "method_key", "method_label", "estimate", "source_file", "effect_column",
    "log2fc", "padj", "direction", "significance_status", "status", "reason",
    "pvalue", "statistic", "statistic_label", "logcpm", "lfc_se",
    "lfc_ci_low", "lfc_ci_high", "ci_method", "ci_status",
    "correlation_r", "correlation_p_value", "correlation_padj",
    "correlation_n", "correlation_method",
]
GENE_AGREEMENT_COLUMNS = [
    "gene_id", "model_slug", "method_key_a", "method_label_a",
    "method_key_b", "method_label_b", "log2fc_a", "log2fc_b",
    "sign_agreement", "padj_a", "padj_b", "pair_spearman_log2fc",
    "pair_pearson_log2fc", "pair_kendall_log2fc", "pair_n_shared_genes",
    "pair_n_sign_disagreements", "pair_fraction_sign_disagreements",
    "pair_n_both_significant_opposite_direction", "pair_status",
    "source_files",
]
METHOD_AGREEMENT_COLUMNS = [
    "model_slug", "model_name", "pair_id", "method_key_a", "method_label_a",
    "method_key_b", "method_label_b", "qstatus", "status", "reason",
    "n_shared_genes", "n_shared_finite_log2fc", "pearson_log2fc",
    "spearman_log2fc", "kendall_log2fc", "n_sign_disagreements",
    "fraction_sign_disagreements", "n_both_significant",
    "n_both_significant_same_direction",
    "n_both_significant_opposite_direction", "jaccard_significant",
    "padj_cutoff", "lfc_cutoff", "source_file",
]
GENE_CONSENSUS_COLUMNS = [
    "gene_id", "symbol", "model_slug", "model_name", "model_class",
    "consensus_status", "consensus_direction",
    "n_methods_available", "n_methods_significant",
    "n_methods_significant_up", "n_methods_significant_down",
    "n_methods_agreeing", "min_padj", "max_abs_log2fc",
    "consensus_score", "consensus_rank",
    "significant_methods", "significant_up_methods",
    "significant_down_methods", "missing_methods",
    "method_evidence", "source_file", "summary_source_file",
]
MODEL_STATUS_COLUMNS = [
    "model_slug", "model_name", "manifest_path", "manifest_status", "status",
    "model_class", "method", "direction", "direction_verified",
    "effect_description", "de_status", "de_reason", "expression_status",
    "expression_source", "expression_reason", "comparison_status",
    "comparison_reason", "consensus_status", "consensus_reason",
    "wgcna_status", "report_status", "report_path",
]
DE_METHOD_STATUS_COLUMNS = [
    "model_slug", "model_name", "method_key", "method_label", "model_class",
    "source_file", "effect_column", "padj_column", "status", "reason",
    "n_genes", "is_shrunken", "estimate", "feature", "pvalue_column",
    "stat_column", "stat_label", "logcpm_column", "ci_method", "ci_supported",
]
EXPRESSION_SUMMARY_COLUMNS = [
    "gene_id", "model_slug", "status", "source_type", "source_file",
    "n_samples", "n_finite", "mean_cpm", "median_cpm", "min_cpm",
    "max_cpm", "mean_log2cpm", "sample_level_embedded", "reason",
]
WGCNA_COLUMNS = [
    "gene_id", "symbol", "module", "module_label", "own_kME",
    "description", "wgcna_status", "source_file",
]
EXTERNAL_LINK_COLUMNS = [
    "gene_id", "symbol", "resource", "label", "url", "status", "reason",
]
GENE_FAMILY_COLUMNS = [
    "gene_id", "symbol", "family_source", "family_id", "family_name",
    "family_source_version", "anchor",
]
GENE_PANEL_MEMBERSHIP_COLUMNS = [
    "gene_id", "symbol", "panel_id", "panel_label", "panel_categories",
    "matched_by", "source_file",
]
_PANEL_MANIFEST_NAME = "gene_panels.manifest.json"
_PANEL_GENES_SUFFIX = "_genes.tsv"
_FAMILY_MANIFEST_NAME = "gene_families.manifest.json"
_FAMILY_DATA_FILE = "gene_families.tsv"
_FAMILY_INDEX_FILE = "family_index.tsv"
_FAMILY_DATA_COLUMNS = [
    "family_id", "family_name", "family_source", "family_source_version",
    "gene_id", "gene_symbol",
]
_FAMILY_INDEX_COLUMNS = [
    "family_source", "family_id", "family_name", "family_source_version",
    "n_genes",
]


# ---------------------------------------------------------------------------
# Small parsing/writing helpers
# ---------------------------------------------------------------------------
def normalize_query_text(value):
    """Trim, collapse whitespace and casefold a search query."""
    if value is None:
        return ""
    return " ".join(str(value).strip().split()).casefold()


def normalize_key(value):
    """Compact alphanumeric key (documented fallback normalization)."""
    if value is None:
        return ""
    return re.sub(r"[^0-9a-z]+", "", str(value).casefold())


def strip_version_suffix(value):
    """Strip a trailing Ensembl-style version suffix (``.12``)."""
    return re.sub(r"\.\d+$", "", str(value or ""))


def strip_version_suffix_safe(value):
    """Strip a trailing version suffix only when it cannot collapse gene IDs.

    Numeric-only suffix stripping is appropriate for identifiers such as
    ``ENSG00000141510.9`` or ``AT1G01010.1`` whose base still carries digits,
    but must not turn ``Atlant.gene.10`` into the shared stem ``Atlant.gene``
    (which would make every numbered custom-annotation gene ambiguous).
    """
    s = str(value or "")
    m = re.match(r"^(.*)\.\d+$", s)
    if not m:
        return s
    base = m.group(1)
    if not re.search(r"\d", base):
        return s
    return base


def _clean(value):
    if value is None:
        return None
    s = str(value).strip()
    if s.upper() in _MISSING_TOKENS:
        return None
    return s


def _parse_number(value):
    """Return (float|None, cleaned_text|None, issue|None)."""
    if value is None:
        return None, None, None
    if isinstance(value, bool):
        return None, None, f"boolean value {value!r} is not numeric"
    if isinstance(value, (int, float)):
        val = float(value)
        if not math.isfinite(val):
            return None, None, None
        return val, str(value), None
    s = str(value).strip()
    if s.upper() in _MISSING_TOKENS or s.upper() in {"INF", "-INF"}:
        return None, None, None
    try:
        val = float(s)
    except ValueError:
        return None, None, f"non-numeric value {s!r}"
    if not math.isfinite(val):
        return None, None, None
    return val, s, None


def _num(value):
    return _parse_number(value)[0]


def _parse_bool(value):
    if isinstance(value, bool):
        return value
    if value is None:
        return None
    s = str(value).strip().lower()
    if s in ("true", "1", "yes", "t"):
        return True
    if s in ("false", "0", "no", "f"):
        return False
    return None


def _fmt_num(value, digits=12):
    if value is None:
        return "NA"
    try:
        val = float(value)
    except Exception:
        return "NA"
    if not math.isfinite(val):
        return "NA"
    return format(val, f".{digits}g")


def _write_tsv(path, columns, rows):
    formatted = []
    for row in rows:
        vals = []
        for col in columns:
            v = row.get(col) if isinstance(row, dict) else None
            if v is None:
                vals.append("NA")
            elif isinstance(v, bool):
                vals.append("TRUE" if v else "FALSE")
            elif isinstance(v, float):
                vals.append(_fmt_num(v))
            else:
                vals.append(str(v).replace("\t", " ").replace("\r", " ").replace("\n", " "))
        formatted.append(vals)
    return _core_write_tsv(path, columns, formatted, cell=lambda v: v)


def _atomic_write_text(path, text):
    return _atomic_write_text_core(path, text)


def _atomic_write_json(path, payload):
    return _atomic_write_json_core(
        path, payload, indent=None, sort_keys=False,
        ensure_ascii=False, allow_nan=False, separators=(",", ":"),
    )


def _read_tsv_rows(path):
    with open(path, "r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames is None:
            return [], []
        fields = [str(f).strip() for f in reader.fieldnames]
        rows = []
        for raw in reader:
            if raw is None:
                continue
            row = {}
            for key, value in raw.items():
                if key is None:
                    continue
                row[str(key).strip()] = value
            rows.append(row)
        return fields, rows


def _rel_display(path, root):
    """Root-relative POSIX path when possible."""
    if path is None:
        return None
    p = Path(str(path))
    root = Path(str(root))
    try:
        if not p.is_absolute():
            p = root / p
        return p.resolve().relative_to(root.resolve()).as_posix()
    except Exception:
        try:
            return p.resolve().as_posix()
        except Exception:
            return p.as_posix().replace("\\", "/")


def _rel_url(base_dir, target):
    """Relative POSIX URL from base_dir (the HTML directory) to target."""
    try:
        rel = os.path.relpath(str(target), str(base_dir))
    except Exception:
        rel = str(target)
    return rel.replace("\\", "/")


def _file_problem(manifest, base_dir, rel):
    """Validate a declared manifest file (missing/size-changed => explicit reason)."""
    if rel is None or str(rel).strip() == "":
        return "file name is empty"
    rel_s = str(rel).replace("\\", "/")
    declared = manifest.get("files") if isinstance(manifest.get("files"), list) else []
    declared_set = {str(x).replace("\\", "/") for x in declared}
    if rel_s not in declared_set:
        return f"'{rel_s}' is not declared in the active manifest"
    fp = Path(base_dir) / rel_s
    if not fp.exists() or fp.is_dir():
        return f"declared file '{rel_s}' is missing on disk"
    sizes = manifest.get("file_sizes")
    if isinstance(sizes, dict):
        exp_raw = sizes.get(rel_s, sizes.get(str(rel)))
        exp = _num(exp_raw)
        if exp is not None:
            actual = fp.stat().st_size
            if actual != int(exp):
                return (
                    f"declared file '{rel_s}' changed size "
                    f"({actual} on disk != {int(exp)} recorded in manifest)"
                )
    return None


# ---------------------------------------------------------------------------
# Annotation, annotations coverage, external links
# ---------------------------------------------------------------------------
_ALIAS_COLUMN_RE = re.compile(r"(alias|synonym|prev_symbol|previous_symbol)", re.I)
_SPLIT_ALIAS_RE = re.compile(r"[|;,]+")


def load_annotation_table(root, organism):
    """Read ``resources/annotation_cache/<code>/annotation.tsv`` (optional columns)."""
    code = str((organism or {}).get("code") or "").strip().lower()
    rel = f"resources/annotation_cache/{code}/annotation.tsv" if code else None
    path = (Path(root) / rel) if rel else None
    result = {
        "status": "",
        "reason": None,
        "source_file": rel,
        "source_path": path,
        "exists": bool(path and path.exists() and path.is_file()),
        "entries": {},
        "duplicate_gene_ids": 0,
        "n_rows": 0,
        "optional_columns": [],
    }
    if not code:
        result["status"] = "not available (organism code is missing)"
        result["reason"] = result["status"]
        return result
    if not result["exists"]:
        result["status"] = f"not available (annotation cache file not found: {rel})"
        result["reason"] = result["status"]
        return result
    try:
        fields, rows = _read_tsv_rows(path)
    except Exception as exc:
        result["status"] = f"error (cannot read {rel}: {exc})"
        result["reason"] = result["status"]
        return result
    if not fields:
        result["status"] = f"empty (annotation table {rel} has no header)"
        result["reason"] = result["status"]
        return result

    def find_col(*names):
        lower = {f.lower(): f for f in fields}
        for n in names:
            if n.lower() in lower:
                return lower[n.lower()]
        return None

    col_gene = find_col("gene_id", "ensembl_gene_id", "gene")
    if not col_gene:
        result["status"] = f"error (annotation table {rel} has no gene_id column)"
        result["reason"] = result["status"]
        return result
    col_symbol = find_col("symbol", "gene_symbol", "external_gene_name", "gene_name")
    col_desc = find_col("description", "gene_description")
    col_biotype = find_col("biotype", "gene_biotype")
    col_entrez = find_col("entrez", "entrezgene_id", "entrez_id", "entrezid")
    col_uniprot = find_col("uniprot", "uniprot_id", "uniprotkb", "uniprot_accession")
    alias_cols = [f for f in fields if _ALIAS_COLUMN_RE.search(f)]
    optional = []
    for name, col in (
        ("symbol", col_symbol), ("description", col_desc), ("biotype", col_biotype),
        ("entrez", col_entrez), ("uniprot", col_uniprot),
    ):
        if col:
            optional.append(name)
    optional.extend([f"aliases:{c}" for c in alias_cols])
    result["optional_columns"] = optional
    result["n_rows"] = len(rows)
    for row in rows:
        gid = _clean(row.get(col_gene))
        if not gid:
            continue
        if gid in result["entries"]:
            result["duplicate_gene_ids"] += 1
            continue
        aliases = []
        for ac in alias_cols:
            raw = row.get(ac)
            if raw is None:
                continue
            for part in _SPLIT_ALIAS_RE.split(str(raw)):
                v = _clean(part)
                if v and v not in aliases:
                    aliases.append(v)
        symbol = _clean(row.get(col_symbol)) if col_symbol else None
        gene = {
            "gene_id": gid,
            "symbol": symbol,
            "description": _clean(row.get(col_desc)) if col_desc else None,
            "biotype": _clean(row.get(col_biotype)) if col_biotype else None,
            "entrez": _clean(row.get(col_entrez)) if col_entrez else None,
            "uniprot": _clean(row.get(col_uniprot)) if col_uniprot else None,
            "aliases": aliases,
        }
        result["entries"][gid] = gene
    result["status"] = "ok" if result["entries"] else "empty (no non-empty gene_id rows)"
    if not result["entries"]:
        result["reason"] = result["status"]
    return result


def load_annotation_coverage(root, results_dir):
    """Read optional annotation_coverage manifest + identifier_mapping.tsv."""
    results_abs = Path(results_dir)
    cov_dir = results_abs / "annotation_coverage"
    manifest_path = cov_dir / "annotation_coverage.manifest.json"
    rel_manifest = _rel_display(manifest_path, root)
    info = {
        "status": "not available (annotation_coverage.manifest.json not found)",
        "reason": "not available (annotation_coverage.manifest.json not found)",
        "source_file": rel_manifest,
        "manifest": None,
        "identifier_mapping": [],
        "identifier_mapping_file": None,
    }
    if not manifest_path.exists():
        return info
    manifest = _read_json(manifest_path)
    if not isinstance(manifest, dict):
        info["status"] = "error (cannot parse annotation_coverage.manifest.json)"
        info["reason"] = info["status"]
        return info
    info["manifest"] = manifest
    problem = _file_problem(manifest, cov_dir, "identifier_mapping.tsv")
    if problem:
        info["status"] = f"not available ({problem})"
        info["reason"] = info["status"]
        return info
    try:
        _, rows = _read_tsv_rows(cov_dir / "identifier_mapping.tsv")
    except Exception as exc:
        info["status"] = f"error (cannot read identifier_mapping.tsv: {exc})"
        info["reason"] = info["status"]
        return info
    info["identifier_mapping_file"] = _rel_display(cov_dir / "identifier_mapping.tsv", root)
    for row in rows:
        rec = {
            "scope": _clean(row.get("scope")),
            "identifier": _clean(row.get("identifier")),
            "status": _clean(row.get("status")),
            "total": _num(row.get("total")),
            "unique": _num(row.get("unique")),
            "present": _num(row.get("present")),
            "missing": _num(row.get("missing")),
            "duplicate": _num(row.get("duplicate")),
            "ambiguous": _num(row.get("ambiguous")),
            "matched": _num(row.get("matched")),
            "unmatched": _num(row.get("unmatched")),
            "denominator": _num(row.get("denominator")),
            "fraction": _num(row.get("fraction")),
            "details": _clean(row.get("details")),
        }
        info["identifier_mapping"].append(rec)
    info["status"] = "ok"
    info["reason"] = None
    return info


def compute_external_links(gene, organism):
    """Deterministic external links derived from real IDs + organism profile."""
    org = organism if isinstance(organism, dict) else {}
    gid = _clean(gene.get("gene_id"))
    symbol = _clean(gene.get("symbol"))
    entrez = _clean(gene.get("entrez"))
    uniprot = _clean(gene.get("uniprot"))
    taxid = _clean(org.get("taxid"))
    links = []

    # Ensembl: requires a configured public Ensembl source + species directory.
    ens = org.get("ensembl") if isinstance(org.get("ensembl"), dict) else {}
    source = str(ens.get("source") or "").strip().lower()
    ens_dir = _clean(ens.get("dir"))
    ensembl_host = {"ensembl": "https://www.ensembl.org",
                    "plants": "https://plants.ensembl.org",
                    "fungi": "https://fungi.ensembl.org"}.get(source)
    if not gid:
        links.append({
            "resource": "ensembl", "label": "Ensembl",
            "url": None, "status": "unavailable",
            "reason": "no stable gene_id available",
        })
    elif not ensembl_host or not ens_dir:
        links.append({
            "resource": "ensembl", "label": "Ensembl",
            "url": None, "status": "unavailable",
            "reason": (
                "organism profile has no public Ensembl site "
                f"(ensembl.source={source or 'unset'}, dir={ens_dir or 'unset'})"
            ),
        })
    else:
        url = f"{ensembl_host}/{quote(ens_dir, safe='')}/Gene/Summary?g={quote(gid, safe='')}"
        links.append({
            "resource": "ensembl", "label": "Ensembl",
            "url": url, "status": "available",
            "reason": f"Ensembl gene ID in configured {source} site ({ens_dir})",
        })

    # NCBI Gene: requires a numeric Entrez ID.
    if not entrez:
        links.append({
            "resource": "ncbi_gene", "label": "NCBI Gene",
            "url": None, "status": "unavailable",
            "reason": "no Entrez ID in annotation",
        })
    elif not re.fullmatch(r"\d+", entrez):
        links.append({
            "resource": "ncbi_gene", "label": "NCBI Gene",
            "url": None, "status": "unavailable",
            "reason": f"annotation Entrez value is not numeric: {entrez!r}",
        })
    else:
        links.append({
            "resource": "ncbi_gene", "label": "NCBI Gene",
            "url": f"https://www.ncbi.nlm.nih.gov/gene/{entrez}",
            "status": "available",
            "reason": "Entrez ID from annotation",
        })

    # UniProt: direct accession if optional annotation column exists, otherwise
    # an explicit symbol + organism taxid search (documented as a search).
    if uniprot:
        links.append({
            "resource": "uniprot", "label": "UniProt",
            "url": f"https://www.uniprot.org/uniprotkb/{quote(uniprot, safe='')}",
            "status": "available",
            "reason": "UniProt accession from annotation",
        })
    elif symbol and taxid:
        query = f"gene:{symbol} AND organism_id:{taxid}"
        links.append({
            "resource": "uniprot", "label": "UniProt search",
            "url": "https://www.uniprot.org/uniprotkb?query=" + quote(query, safe=""),
            "status": "available",
            "reason": "search link by gene symbol and organism taxid (not a direct accession)",
        })
    else:
        missing = []
        if not symbol:
            missing.append("gene symbol")
        if not taxid:
            missing.append("organism taxid")
        links.append({
            "resource": "uniprot", "label": "UniProt",
            "url": None, "status": "unavailable",
            "reason": "no UniProt accession; search link requires " + " and ".join(missing),
        })

    # InterPro: needs a real UniProt accession for a deterministic protein link.
    if uniprot:
        links.append({
            "resource": "interpro", "label": "InterPro",
            "url": f"https://www.ebi.ac.uk/interpro/protein/UniProt/{quote(uniprot, safe='')}/",
            "status": "available",
            "reason": "UniProt accession from annotation",
        })
    else:
        links.append({
            "resource": "interpro", "label": "InterPro",
            "url": None, "status": "unavailable",
            "reason": "no UniProt accession in annotation (required for a deterministic InterPro link)",
        })
    return links


# ---------------------------------------------------------------------------
# Manifest/DE/expression/comparison/WGCNA collection
# ---------------------------------------------------------------------------
def _direction_info(manifest):
    if _is_correlation_key(_clean(manifest.get("method")) or ""):
        return "", "not_applicable.correlation"
    contrast = manifest.get("contrast")
    if isinstance(contrast, dict):
        f = _clean(contrast.get("factor"))
        num = _clean(contrast.get("numerator"))
        den = _clean(contrast.get("denominator"))
        if f and num and den:
            return f"{f}:{num}_vs_{den}", "manifest.contrast"
    tsg = manifest.get("two_sample_groups")
    if isinstance(tsg, dict):
        num = _clean(tsg.get("numerator"))
        den = _clean(tsg.get("denominator"))
        if num and den:
            return f"two_sample:{num}_vs_{den}", "manifest.two_sample_groups"
    for key in ("limma_effect", "coefficient", "deseq2_coefficient", "effect_description"):
        val = _clean(manifest.get(key))
        if val:
            return val, f"manifest.{key}"
    return "", ""


def _ci_metadata_from_registry(reg):
    """Column/statistic/CI metadata derived from a canonical registry entry."""
    reg = reg if isinstance(reg, dict) else {}
    return {
        "feature": reg.get("feature"),
        "family": reg.get("family"),
        "effect_column": reg.get("effect_column"),
        "padj_column": reg.get("padj_column"),
        "pvalue_column": reg.get("pvalue_column"),
        "stat_column": reg.get("stat_column"),
        "stat_label": reg.get("stat_label"),
        "se_column": reg.get("se_column"),
        "logcpm_column": reg.get("logcpm_column"),
        "ci_supported": reg.get("ci_supported"),
        "ci_method": reg.get("ci_method"),
        "ci_formula": reg.get("ci_formula"),
        "ci_reason": reg.get("ci_reason"),
        "provenance": reg.get("provenance"),
    }


def _method_specs(manifest, warnings, slug):
    """Resolve DE method specs from the active modern_de manifest + registry."""
    method = _clean(manifest.get("method")) or ""
    declared = {str(x).replace("\\", "/") for x in (manifest.get("files") or [])} \
        if isinstance(manifest.get("files"), list) else set()
    specs = []
    registry = _registry_method_specs()
    descriptive = next((s for s in registry.values() if s.get("descriptive")), None)
    descriptive_key = descriptive["key"] if descriptive else "two_sample_log2fc_only"

    if _is_correlation_key(method):
        cs = _registry_correlation_method_specs().get(method)
        if cs is None:
            warnings.append({
                "code": "unsupported_model_method",
                "target": slug,
                "message": f"model '{slug}': correlation method {method!r} missing from registry",
            })
            return method, specs
        spec = {
            "method_key": cs["key"],
            "method_label": cs["label"],
            "model_class": "correlation",
            "feature": cs.get("feature") or "correlation",
            "family": cs.get("family") or "correlation",
            "source_file": cs.get("output_file") or "de_correlation.tsv",
            "effect_column": cs.get("effect_column") or "corr_r",
            "padj_column": cs.get("padj_column") or "padj",
            "pvalue_column": cs.get("pvalue_column") or "p_value",
            "stat_column": cs.get("stat_column") or "corr_r",
            "stat_label": cs.get("stat_label") or "r",
            "is_shrunken": False,
            "estimate": cs.get("estimate_display") or cs["label"],
            "significance_status": "inferential (correlation padj; r is not log2FC)",
        }
        spec.update(_ci_metadata_from_registry(cs))
        spec.update({
            "se_column": None,
            "logcpm_column": None,
            "ci_supported": False,
            "ci_method": "not_applicable",
            "ci_formula": None,
            "ci_reason": cs.get(
                "ci_reason",
                "not applicable (correlation coefficient r is not a log2fold change)",
            ),
        })
        specs.append(spec)
        return method, specs
    if method == descriptive_key and descriptive is not None:
        spec = {
            "method_key": descriptive["key"],
            "method_label": descriptive["label"],
            "model_class": "descriptive",
            "family": descriptive["family"],
            "source_file": descriptive["output_file"],
            "effect_column": descriptive["effect_column"],
            "padj_column": descriptive.get("padj_column"),
            "is_shrunken": bool(descriptive.get("is_shrunken")),
            "estimate": descriptive["estimate_display"],
            "significance_status": "not applicable (descriptive two-sample; no p-values)",
        }
        spec.update(_ci_metadata_from_registry(descriptive))
        # Descriptive two-sample tables never supply inferential fields even if
        # legacy tables still carry pvalue/stat columns.
        spec.update({
            "pvalue_column": None,
            "stat_column": None,
            "stat_label": None,
            "se_column": None,
            "logcpm_column": None,
            "ci_supported": False,
            "ci_method": "not_applicable",
            "ci_formula": None,
            "ci_reason": _CI_UNAVAILABLE_DESCRIPTIVE,
        })
        specs.append(spec)
        return method, specs
    if method != "deseq2/limma":
        warnings.append({
            "code": "unsupported_model_method",
            "target": slug,
            "message": f"model '{slug}': unsupported modern_de method {method!r}; no DE estimates used",
        })
        return method, specs

    deseq_specs = [s for s in registry.values() if s.get("family") == "deseq2"]
    ape_spec = next((s for s in deseq_specs if s["key"] == "deseq2_apeglm"), None)
    mle_spec = next((s for s in deseq_specs if s["key"] == "deseq2_mle"), None)
    ape_file = ape_spec["output_file"] if ape_spec else "de_deseq2_apeglm.tsv"
    mle_file = mle_spec["output_file"] if mle_spec else "de_deseq2_mle.tsv"
    valid_deseq_files = [s["output_file"] for s in deseq_specs]

    shrink = manifest.get("deseq2_shrinkage") if isinstance(manifest.get("deseq2_shrinkage"), dict) else {}
    d_file = _clean(manifest.get("deseq2_output_file")) or _clean(shrink.get("output_file"))
    if d_file and d_file not in valid_deseq_files:
        warnings.append({
            "code": "unsupported_deseq2_table",
            "target": slug,
            "message": f"model '{slug}': unsupported DESeq2 output file {d_file!r}; ignored",
        })
        d_file = None
    if not d_file:
        if ape_file in declared:
            d_file = ape_file
        elif mle_file in declared:
            d_file = mle_file
    if d_file:
        mle = d_file == mle_file
        actual = _clean(shrink.get("actual"))
        applied = shrink.get("applied")
        if actual and actual.upper() == "MLE":
            mle = True
        if applied is False:
            mle = True
        if d_file == ape_file and mle:
            warnings.append({
                "code": "manifest_inconsistency",
                "target": slug,
                "message": (
                    f"model '{slug}': manifest declares {ape_file} but "
                    "deseq2_shrinkage reports MLE/not applied; using explicit MLE label"
                ),
            })
        if d_file == mle_file and applied is True:
            warnings.append({
                "code": "manifest_inconsistency",
                "target": slug,
                "message": (
                    f"model '{slug}': manifest declares {mle_file} but "
                    "deseq2_shrinkage reports shrinkage applied"
                ),
            })
        spec = mle_spec if mle else ape_spec
        key = spec["key"] if spec else ("deseq2_mle" if mle else "deseq2_apeglm")
        label = _clean(shrink.get("method_label")) or (
            spec["label"] if spec else ("DESeq2 (MLE log2FC; unshrunken)" if mle else "DESeq2 + apeglm")
        )
        estimate = _clean(shrink.get("estimate")) or (
            spec["estimate_display"] if spec else ("MLE log2FC (unshrunken)" if mle else "apeglm-shrunk log2FC")
        )
        entry = {
            "method_key": key,
            "method_label": label,
            "model_class": "inferential",
            "family": spec["family"] if spec else "deseq2",
            "source_file": d_file,
            "effect_column": spec["effect_column"] if spec else "log2FoldChange",
            "padj_column": spec.get("padj_column") if spec else "padj",
            "is_shrunken": (not mle) if spec is None else bool(spec.get("is_shrunken")),
            "estimate": estimate,
            "significance_status": "inferential (DESeq2 padj)",
        }
        entry.update(_ci_metadata_from_registry(spec or {
            "feature": "deseq2", "family": "deseq2",
            "effect_column": "log2FoldChange", "padj_column": "padj",
            "pvalue_column": "pvalue", "stat_column": "stat",
            "stat_label": "stat", "se_column": "lfcSE",
            "ci_supported": True, "ci_method": "wald_normal_approx",
            "ci_formula": (
                "log2FoldChange +/- 1.959964*lfcSE (Wald normal approximation; "
                "MLE SE with shrunken LFC when apeglm is applied; approximate)"
            ),
        }))
        specs.append(entry)
    for reg in registry.values():
        if not reg.get("inferential") or reg.get("family") == "deseq2":
            continue
        fn = reg["output_file"]
        if fn in declared:
            entry = {
                "method_key": reg["key"],
                "method_label": reg["label"],
                "model_class": "inferential",
                "family": reg["family"],
                "source_file": fn,
                "effect_column": reg["effect_column"],
                "padj_column": reg.get("padj_column"),
                "is_shrunken": bool(reg.get("is_shrunken")),
                "estimate": reg["estimate_display"],
                "significance_status": f"inferential ({reg['family']} padj)",
            }
            entry.update(_ci_metadata_from_registry(reg))
            specs.append(entry)
    return method, specs


def _manifest_method_tokens(manifest):
    """Tokens naming methods requested/declared by a modern_de manifest."""
    tokens = set()
    for field in ("features", "de_methods_run"):
        raw = manifest.get(field)
        if isinstance(raw, list):
            for x in raw:
                t = _clean(x)
                if t:
                    tokens.add(t.lower())
        elif isinstance(raw, str):
            t = _clean(raw)
            if t:
                tokens.add(t.lower())
    return tokens


def _manifest_declared_files(manifest):
    raw = manifest.get("files") if isinstance(manifest, dict) else None
    if not isinstance(raw, list):
        return set()
    return {
        str(x).replace("\\", "/").rsplit("/", 1)[-1]
        for x in raw if str(x).strip()
    }


def _extra_method_status_entry(registry, manifest, method_key, status, reason,
                               model_class="inferential"):
    """Build a de_method_status row for a skipped/not-declared methods."""
    spec = registry.get(method_key) or {}
    ci = _ci_metadata_from_registry(spec)
    return {
        "method_key": method_key,
        "method_label": spec.get("label") or method_key,
        "model_class": model_class,
        "family": spec.get("family") or ci.get("family"),
        "feature": spec.get("feature") or ci.get("feature"),
        "source_file": spec.get("output_file"),
        "source_path": None,
        "effect_column": ci.get("effect_column"),
        "padj_column": ci.get("padj_column"),
        "pvalue_column": ci.get("pvalue_column"),
        "stat_column": ci.get("stat_column"),
        "stat_label": ci.get("stat_label"),
        "logcpm_column": ci.get("logcpm_column"),
        "ci_method": ci.get("ci_method"),
        "ci_supported": ci.get("ci_supported"),
        "status": status,
        "reason": reason,
        "n_genes": 0,
        "is_shrunken": spec.get("is_shrunken"),
        "estimate": spec.get("estimate_display"),
        "url": None,
    }



def _ensure_gene(genes, gid, symbol_hint=None):
    gid = _clean(gid)
    if not gid:
        return None
    if gid not in genes:
        genes[gid] = {
            "gene_id": gid,
            "symbol": _clean(symbol_hint),
            "symbol_source": "DE table" if _clean(symbol_hint) else None,
            "description": None,
            "biotype": None,
            "entrez": None,
            "uniprot": None,
            "aliases": [],
            "annotation_status": "not annotated (absent from annotation cache)",
            "annotation_missing_fields": [],
            "annotation_source": None,
            "de": {},          # slug -> list of DE records
            "expression": {},  # slug -> expression record
            "wgcna": None,
            "families": [],
            "panels": [],
            "links": [],
        }
    elif symbol_hint and not genes[gid].get("symbol"):
        genes[gid]["symbol"] = _clean(symbol_hint)
        genes[gid]["symbol_source"] = "DE table"
    return genes[gid]


def _tcrit95(df):
    df = int(max(1, min(1000, round(df))))
    if df <= 30:
        return _T_CRIT_95[df]
    if df >= 120:
        return 1.960
    frac = (df - 30) / (120 - 30)
    return 2.042 * (1 - frac) + 1.960 * frac


def _model_ci_context(manifest):
    """Derive limma residual df from modern_de manifest metadata only."""
    manifest = manifest if isinstance(manifest, dict) else {}
    n_val = _num(manifest.get("n_samples_used"))
    design_cols = manifest.get("design_columns")
    if n_val is not None and isinstance(design_cols, (list, tuple)) and len(design_cols) > 0:
        n = int(n_val)
        df = n - len(design_cols)
        if n > 0 and df >= 1:
            return {
                "residual_df": df,
                "residual_df_source": (
                    "modern_de.manifest.json: n_samples_used - length(design_columns)"
                ),
                "residual_df_reason": None,
            }
        return {
            "residual_df": None,
            "residual_df_source": (
                "modern_de.manifest.json: n_samples_used - length(design_columns)"
            ),
            "residual_df_reason": (
                "not available: n_samples_used "
                f"({n if n_val is not None else 'NA'}) - length(design_columns) "
                f"({len(design_cols)}) is not a positive residual df"
            ),
        }
    missing = []
    if n_val is None:
        missing.append("n_samples_used")
    if not isinstance(design_cols, (list, tuple)) or len(design_cols) == 0:
        missing.append("design_columns")
    return {
        "residual_df": None,
        "residual_df_source": None,
        "residual_df_reason": (
            "not available: residual df cannot be derived because modern_de.manifest.json "
            f"lacks {', '.join(missing)}; exact metrics shown without CI"
        ),
    }


def _compute_lfc_ci(spec, lfc, lfc_se, statistic, ci_context):
    """Method-specific 95% CI for log2FC without inventing missing inputs."""
    family = str(spec.get("family") or "").lower()
    ci_method = spec.get("ci_method") or "not_available"
    ci_supported = spec.get("ci_supported")
    if spec.get("model_class") == "descriptive" or family == "descriptive":
        return {
            "lfc_ci_low": None,
            "lfc_ci_high": None,
            "ci_method": "not_applicable",
            "ci_status": _CI_UNAVAILABLE_DESCRIPTIVE,
        }
    if family == "edger" or ci_supported is False:
        return {
            "lfc_ci_low": None,
            "lfc_ci_high": None,
            "ci_method": ci_method if ci_method != "not_available" else "not_available",
            "ci_status": spec.get("ci_reason") or _CI_UNAVAILABLE_EDGER,
        }
    if lfc is None or not math.isfinite(lfc):
        return {
            "lfc_ci_low": None, "lfc_ci_high": None,
            "ci_method": ci_method, "ci_status": "not available (log2FC is NA)",
        }
    if family == "deseq2" or ci_method == "wald_normal_approx":
        if lfc_se is None or not math.isfinite(lfc_se):
            return {
                "lfc_ci_low": None, "lfc_ci_high": None,
                "ci_method": "wald_normal_approx",
                "ci_status": (
                    "not available (lfcSE column/value is absent; approximate Wald CI "
                    "is not computed and no CI is invented)"
                ),
            }
        half = _CI_Z_95 * abs(lfc_se)
        return {
            "lfc_ci_low": lfc - half,
            "lfc_ci_high": lfc + half,
            "ci_method": "wald_normal_approx",
            "ci_status": (
                "ok (approximate 95% CI: log2FoldChange +/- 1.96*lfcSE; MLE SE with "
                "shrunken LFC when apeglm is applied)"
            ),
        }
    if family == "limma" or ci_method == "limma_moderated_t":
        ci_context = ci_context if isinstance(ci_context, dict) else {}
        df = ci_context.get("residual_df")
        if df is None:
            return {
                "lfc_ci_low": None, "lfc_ci_high": None,
                "ci_method": "limma_moderated_t",
                "ci_status": ci_context.get("residual_df_reason") or _CI_UNAVAILABLE_DF,
            }
        if statistic is None or not math.isfinite(statistic) or statistic == 0:
            return {
                "lfc_ci_low": None, "lfc_ci_high": None,
                "ci_method": "limma_moderated_t",
                "ci_status": (
                    "not available (moderated t statistic is absent or zero; "
                    "SE=abs(logFC/t) cannot be derived)"
                ),
            }
        se = abs(lfc / statistic)
        half = _tcrit95(df) * se
        return {
            "lfc_ci_low": lfc - half,
            "lfc_ci_high": lfc + half,
            "ci_method": "limma_moderated_t",
            "ci_status": (
                f"ok (95% CI: logFC +/- t(0.975, df={int(df)})*abs(logFC/t); "
                "residual df = n_samples_used - length(design_columns))"
            ),
        }
    return {
        "lfc_ci_low": None, "lfc_ci_high": None,
        "ci_method": ci_method,
        "ci_status": "not available (no documented CI definition for this method)",
    }


def _read_correlation_table(path, spec, model_name, slug, warnings, results_display):
    """Read a dedicated correlation table (corr_r/p_value/padj/n/method).

    Correlation records never populate log2fc: log2fc is explicitly None and
    correlation-specific fields are stored separately so downstream consumers
    cannot misread r as a log2 fold change.
    """
    required = ["gene_id", "corr_r", "p_value", "padj", "n", "method"]
    try:
        fields, rows = _read_tsv_rows(path)
    except Exception as exc:
        return {}, "error", f"cannot read {spec['source_file']}: {exc}", 0
    missing = [c for c in required if c not in fields]
    if missing:
        return {}, "error", (
            f"{spec['source_file']} is missing required correlation column(s): "
            + ", ".join(missing)
        ), 0
    records = {}
    issues = 0
    for row in rows:
        gid = _clean(row.get("gene_id"))
        if not gid:
            issues += 1
            continue
        if gid in records:
            return {}, "error", (
                f"{spec['source_file']} contains duplicate gene_id values (ambiguous; table not used)"
            ), len(rows)
        r_val, r_text, r_issue = _parse_number(row.get("corr_r"))
        p_val, p_text, p_issue = _parse_number(row.get("p_value"))
        padj_val, padj_text, padj_issue = _parse_number(row.get("padj"))
        n_val, n_text, n_issue = _parse_number(row.get("n"))
        method_val = _clean(row.get("method")) or ""
        for col, issue in (
            ("corr_r", r_issue),
            ("p_value", p_issue),
            ("padj", padj_issue),
            ("n", n_issue),
        ):
            if issue:
                warnings.append({
                    "code": "non_numeric_correlation_value",
                    "target": f"{slug}:{spec['method_key']}:{gid}",
                    "message": f"{spec['source_file']} {col} {issue} (kept as NA)",
                })
                issues += 1
        if r_val is not None and not (-1.0 <= r_val <= 1.0):
            warnings.append({
                "code": "out_of_range_correlation_r",
                "target": f"{slug}:{spec['method_key']}:{gid}",
                "message": f"{spec['source_file']} corr_r {r_val!r} outside [-1, 1] (kept as NA)",
            })
            r_val = None
            issues += 1
        if p_val is not None and not (0.0 <= p_val <= 1.0):
            warnings.append({
                "code": "out_of_range_correlation_p",
                "target": f"{slug}:{spec['method_key']}:{gid}",
                "message": f"{spec['source_file']} p_value {p_val!r} outside [0, 1] (kept as NA)",
            })
            p_val = None
            issues += 1
        if padj_val is not None and not (0.0 <= padj_val <= 1.0):
            warnings.append({
                "code": "out_of_range_correlation_padj",
                "target": f"{slug}:{spec['method_key']}:{gid}",
                "message": f"{spec['source_file']} padj {padj_val!r} outside [0, 1] (kept as NA)",
            })
            padj_val = None
            issues += 1
        n_int = None
        if n_val is not None:
            if n_val < 0 or int(n_val) != n_val:
                warnings.append({
                    "code": "invalid_correlation_n",
                    "target": f"{slug}:{spec['method_key']}:{gid}",
                    "message": f"{spec['source_file']} n {n_val!r} is not a non-negative integer (kept as NA)",
                })
                issues += 1
            else:
                n_int = int(n_val)
        symbol = _clean(row.get("symbol"))
        records[gid] = {
            "gene_id": gid,
            "symbol": symbol,
            "model_slug": slug,
            "model_name": model_name,
            "model_class": "correlation",
            "method_key": spec["method_key"],
            "method_label": spec["method_label"],
            "estimate": spec["estimate"],
            "source_file": spec["source_file"],
            "source_path": f"{results_display}/models/{slug}/modern/{spec['source_file']}",
            "effect_column": "corr_r",
            "padj_column": "padj",
            "pvalue_column": "p_value",
            "stat_column": "corr_r",
            "stat_label": "r",
            "logcpm_column": None,
            "se_column": None,
            "correlation_r": r_val,
            "correlation_r_text": r_text,
            "correlation_p_value": p_val,
            "correlation_p_value_text": p_text,
            "correlation_padj": padj_val,
            "correlation_padj_text": padj_text,
            "correlation_n": n_int,
            "correlation_n_text": n_text,
            "correlation_method": method_val or spec.get("variant"),
            "log2fc": None,
            "log2fc_text": None,
            "padj": padj_val,
            "padj_text": padj_text,
            "pvalue": p_val,
            "pvalue_text": p_text,
            "statistic": r_val,
            "statistic_text": r_text,
            "statistic_label": "r",
            "logcpm": None,
            "logcpm_text": None,
            "lfc_se": None,
            "lfc_se_text": None,
            "lfc_ci_low": None,
            "lfc_ci_high": None,
            "ci_method": "not_applicable",
            "ci_status": "not applicable (correlation test; r is not a log2 fold change)",
            "direction": None,
            "significance_status": "inferential (correlation padj; r is not log2FC)",
            "status": "ok",
            "reason": None,
        }
    if issues:
        warnings.append({
            "code": "correlation_table_row_issues",
            "target": f"{slug}:{spec['method_key']}",
            "message": f"{spec['source_file']}: {issues} row issue(s) recorded",
        })
    return records, "ok", None, len(rows)


def _read_de_table(path, spec, model_name, slug, warnings, results_display,
                   ci_context=None):
    """Read one DE TSV strictly with required columns; returns (map, status, reason, n)."""
    if spec.get("model_class") == "correlation":
        return _read_correlation_table(path, spec, model_name, slug, warnings, results_display)
    if spec["model_class"] == "descriptive":
        required = ["gene_id", spec["effect_column"]]
    else:
        required = ["gene_id", spec["effect_column"], spec["padj_column"]]
    try:
        fields, rows = _read_tsv_rows(path)
    except Exception as exc:
        return {}, "error", f"cannot read {spec['source_file']}: {exc}", 0
    missing = [c for c in required if c not in fields]
    if missing:
        return {}, "error", (
            f"{spec['source_file']} is missing required column(s): {', '.join(missing)}"
        ), 0

    def optional_number(row, column, code, label):
        nonlocal issues
        if not column or column not in fields:
            return None, None
        val, text, issue = _parse_number(row.get(column))
        if issue:
            warnings.append({
                "code": code,
                "target": f"{slug}:{spec['method_key']}:{gid}",
                "message": f"{spec['source_file']} {column} {issue} (kept as NA)",
            })
            issues += 1
        return val, text

    seen = set()
    dup = False
    records = {}
    issues = 0
    for row in rows:
        gid = _clean(row.get("gene_id"))
        if not gid:
            issues += 1
            continue
        if gid in seen:
            dup = True
            break
        seen.add(gid)
        lfc, lfc_text, issue = _parse_number(row.get(spec["effect_column"]))
        if issue:
            warnings.append({
                "code": "non_numeric_effect",
                "target": f"{slug}:{spec['method_key']}:{gid}",
                "message": f"{spec['source_file']} {spec['effect_column']} {issue} (kept as NA)",
            })
            issues += 1
        padj = None
        padj_text = None
        if spec["padj_column"]:
            padj, padj_text, issue = _parse_number(row.get(spec["padj_column"]))
            if issue:
                warnings.append({
                    "code": "non_numeric_padj",
                    "target": f"{slug}:{spec['method_key']}:{gid}",
                    "message": f"{spec['source_file']} {spec['padj_column']} {issue} (kept as NA)",
                })
                issues += 1
        else:
            # Descriptive two-sample: never read/interpret padj as inferential.
            padj = None
            padj_text = None
        pvalue = None
        pvalue_text = None
        statistic = None
        statistic_text = None
        logcpm = None
        logcpm_text = None
        lfc_se = None
        lfc_se_text = None
        if spec["model_class"] != "descriptive":
            pvalue, pvalue_text = optional_number(
                row, spec.get("pvalue_column"), "non_numeric_pvalue", "pvalue"
            )
            statistic, statistic_text = optional_number(
                row, spec.get("stat_column"), "non_numeric_statistic", "statistic"
            )
            logcpm, logcpm_text = optional_number(
                row, spec.get("logcpm_column"), "non_numeric_logcpm", "logCPM"
            )
            lfc_se, lfc_se_text = optional_number(
                row, spec.get("se_column"), "non_numeric_lfc_se", "lfcSE"
            )
        ci = _compute_lfc_ci(spec, lfc, lfc_se, statistic, ci_context)
        symbol = _clean(row.get("symbol"))
        if lfc is None or not math.isfinite(lfc):
            direction = None
        elif lfc > 0:
            direction = "up"
        elif lfc < 0:
            direction = "down"
        else:
            direction = "zero"
        records[gid] = {
            "gene_id": gid,
            "symbol": symbol,
            "model_slug": slug,
            "model_name": model_name,
            "model_class": spec["model_class"],
            "method_key": spec["method_key"],
            "method_label": spec["method_label"],
            "estimate": spec["estimate"],
            "source_file": spec["source_file"],
            "source_path": f"{results_display}/models/{slug}/modern/{spec['source_file']}",
            "effect_column": spec["effect_column"],
            "padj_column": spec["padj_column"],
            "pvalue_column": spec.get("pvalue_column"),
            "stat_column": spec.get("stat_column"),
            "stat_label": spec.get("stat_label"),
            "logcpm_column": spec.get("logcpm_column"),
            "se_column": spec.get("se_column"),
            "log2fc": lfc,
            "log2fc_text": lfc_text,
            "padj": padj,
            "padj_text": padj_text,
            "pvalue": pvalue,
            "pvalue_text": pvalue_text,
            "statistic": statistic,
            "statistic_text": statistic_text,
            "statistic_label": (
                spec.get("stat_label") if spec["model_class"] != "descriptive" else None
            ),
            "logcpm": logcpm,
            "logcpm_text": logcpm_text,
            "lfc_se": lfc_se,
            "lfc_se_text": lfc_se_text,
            "lfc_ci_low": ci["lfc_ci_low"],
            "lfc_ci_high": ci["lfc_ci_high"],
            "ci_method": ci["ci_method"],
            "ci_status": ci["ci_status"],
            "direction": direction,
            "significance_status": spec["significance_status"],
            "status": "ok",
            "reason": None,
        }
    if dup:
        return {}, "error", (
            f"{spec['source_file']} contains duplicate gene_id values (ambiguous; table not used)"
        ), len(rows)
    if issues:
        warnings.append({
            "code": "de_table_row_issues",
            "target": f"{slug}:{spec['method_key']}",
            "message": f"{spec['source_file']}: {issues} empty/invalid gene_id/value row(s) recorded",
        })
    return records, "ok", None, len(rows)


CONSENSUS_COUNT_FIELDS = (
    "n_genes",
    "n_robust_consensus",
    "n_robust_consensus_up",
    "n_robust_consensus_down",
    "n_direction_conflict",
    "n_method_disagreement",
    "n_method_disagreement_up",
    "n_method_disagreement_down",
    "n_not_significant",
    "n_insufficient_methods",
)


def _parse_consensus_summary_row(row):
    rec = {
        "model_slug": _clean(row.get("model_slug")),
        "model_name": _clean(row.get("model_name")),
        "status": _clean(row.get("status")),
        "status_reason": _clean(row.get("status_reason")),
        "enabled": _parse_bool(row.get("enabled")),
        "min_methods": _num(row.get("min_methods")),
        "padj_cutoff": _num(row.get("padj_cutoff")),
        "lfc_cutoff": _num(row.get("lfc_cutoff")),
        "rule": _clean(row.get("rule")),
        "n_methods_candidates": _num(row.get("n_methods_candidates")),
        "n_methods_usable": _num(row.get("n_methods_usable")),
        "n_methods_missing": _num(row.get("n_methods_missing")),
        "usable_methods": _clean(row.get("usable_methods")),
        "missing_methods": _clean(row.get("missing_methods")),
    }
    for field in CONSENSUS_COUNT_FIELDS:
        rec[field] = _num(row.get(field))
    return rec


def _parse_consensus_gene_rows(fields, rows):
    method_keys = []
    for field_name in fields:
        if field_name.startswith("m_evidence_status_"):
            key = field_name[len("m_evidence_status_"):]
            if key and key not in method_keys:
                method_keys.append(key)
    if not method_keys:
        for field_name in fields:
            if field_name.startswith("m_threshold_lfc_"):
                key = field_name[len("m_threshold_lfc_"):]
                if key and key not in method_keys:
                    method_keys.append(key)
    records = {}
    for row in rows:
        gid = _clean(row.get("gene_id"))
        if not gid:
            continue
        rec = {
            "gene_id": gid,
            "model_slug": _clean(row.get("model_slug")),
            "consensus_status": _clean(row.get("consensus_status")),
            "consensus_direction": _clean(row.get("consensus_direction")),
            "n_methods_available": _num(row.get("n_methods_available")),
            "n_methods_significant": _num(row.get("n_methods_significant")),
            "n_methods_significant_up": _num(row.get("n_methods_significant_up")),
            "n_methods_significant_down": _num(row.get("n_methods_significant_down")),
            "n_methods_agreeing": _num(row.get("n_methods_agreeing")),
            "min_padj": _num(row.get("min_padj")),
            "max_abs_log2fc": _num(row.get("max_abs_log2fc")),
            "consensus_score": _num(row.get("consensus_score")),
            "consensus_rank": _num(row.get("consensus_rank")),
            "significant_methods": _clean(row.get("significant_methods")),
            "significant_up_methods": _clean(row.get("significant_up_methods")),
            "significant_down_methods": _clean(row.get("significant_down_methods")),
            "missing_methods": _clean(row.get("missing_methods")),
            "evidence": {},
        }
        for key in method_keys:
            rec["evidence"][key] = {
                "threshold_lfc": _num(row.get(f"m_threshold_lfc_{key}")),
                "effect_lfc": _num(row.get(f"m_effect_lfc_{key}")),
                "padj": _num(row.get(f"m_padj_{key}")),
                "significant": _parse_bool(row.get(f"m_significant_{key}")),
                "direction": _clean(row.get(f"m_direction_{key}")),
                "status": _clean(row.get(f"m_evidence_status_{key}")),
                "reason": _clean(row.get(f"m_evidence_reason_{key}")),
            }
        records[gid] = rec
    return records, method_keys


def _consensus_evidence_text(evidence):
    if not isinstance(evidence, dict) or not evidence:
        return None
    parts = []
    for key, ev in evidence.items():
        if not isinstance(ev, dict):
            continue
        bits = [f"status={ev.get('status') or 'NA'}"]
        for label, fld, digits in (
            ("threshold_lfc", "threshold_lfc", 8),
            ("effect_lfc", "effect_lfc", 8),
            ("padj", "padj", 6),
        ):
            val = ev.get(fld)
            if val is not None:
                bits.append(f"{label}={_fmt_num(val, digits)}")
        sig = ev.get("significant")
        bits.append(
            "significant=NA" if sig is None
            else ("significant=TRUE" if sig else "significant=FALSE")
        )
        if ev.get("direction"):
            bits.append(f"direction={ev.get('direction')}")
        if ev.get("reason"):
            bits.append(f"reason={ev.get('reason')}")
        parts.append(f"{key}{{{';'.join(bits)}}}")
    return "|".join(parts) if parts else None


def _read_comparison(root, results_dir, slug, model_name, warnings):
    """Read optional de_comparison manifest/tables for one model."""
    comp_dir = Path(results_dir) / "models" / slug / "de_comparison"
    manifest_path = comp_dir / "de_comparison.manifest.json"
    out = {
        "status": "not available (de_comparison.manifest.json not found)",
        "reason": "not available (de_comparison.manifest.json not found)",
        "manifest_path": _rel_display(manifest_path, root),
        "manifest_url": None,
        "html_path": None,
        "html_url": None,
        "html_exists": False,
        "overview": [],
        "pairs": [],
        "disagreements": {},
        "consensus": {
            "status": "not_available",
            "reason": "de_comparison.manifest.json not found",
            "enabled": None,
            "policy": None,
            "thresholds": None,
            "summary": None,
            "counts": None,
            "method_keys": [],
            "n_genes": None,
            "genes_file": None,
            "summary_file": None,
            "source_file": None,
            "summary_source_file": None,
        },
        "consensus_records": {},
        "sources": [],
    }
    if not manifest_path.exists():
        return out
    manifest = _read_json(manifest_path)
    if not isinstance(manifest, dict):
        out["status"] = "error (cannot parse de_comparison.manifest.json)"
        out["reason"] = out["status"]
        out["consensus"]["status"] = "error"
        out["consensus"]["reason"] = out["reason"]
        return out
    if manifest.get("step") not in (None, "de_comparison") or (
        manifest.get("slug") not in (None, slug)
    ):
        out["status"] = "error (stale de_comparison manifest does not match model/slug)"
        out["reason"] = out["status"]
        out["consensus"]["status"] = "error"
        out["consensus"]["reason"] = out["reason"]
        out["sources"].append({
            "role": "de_comparison.manifest.json",
            "path": out["manifest_path"],
            "status": "error",
            "reason": out["reason"],
        })
        return out
    out["sources"].append({
        "role": "de_comparison.manifest.json",
        "path": out["manifest_path"],
        "status": "ok",
        "reason": None,
    })
    html_p = comp_dir / "de_comparison.html"
    out["html_path"] = _rel_display(html_p, root)
    out["html_exists"] = html_p.exists() and html_p.is_file() and html_p.stat().st_size > 0
    table_status = {}
    for rel, label in (
        ("de_method_overview.tsv", "overview"),
        ("de_method_pairs.tsv", "pairs"),
        ("de_sign_disagreements.tsv", "disagreements"),
    ):
        problem = _file_problem(manifest, comp_dir, rel)
        if problem:
            table_status[label] = f"not available ({problem})"
            out["sources"].append({
                "role": f"de_comparison.{rel}",
                "path": _rel_display(comp_dir / rel, root),
                "status": "unavailable",
                "reason": problem,
            })
            continue
        try:
            _, rows = _read_tsv_rows(comp_dir / rel)
        except Exception as exc:
            table_status[label] = f"error (cannot read {rel}: {exc})"
            continue
        table_status[label] = "ok"
        out["sources"].append({
            "role": f"de_comparison.{rel}",
            "path": _rel_display(comp_dir / rel, root),
            "status": "ok",
            "reason": None,
        })
        if label == "overview":
            for r in rows:
                out["overview"].append({
                    "method_key": _clean(r.get("method_key")),
                    "method_label": _clean(r.get("method_label")),
                    "method_family": _clean(r.get("method_family")),
                    "estimate_type": _clean(r.get("estimate_type")),
                    "is_shrunken": _parse_bool(r.get("is_shrunken")),
                    "source_file": _clean(r.get("source_file")),
                    "status": _clean(r.get("status")),
                    "status_reason": _clean(r.get("status_reason")),
                    "n_genes_table": _num(r.get("n_genes_table")),
                    "n_genes_used": _num(r.get("n_genes_used")),
                    "n_finite_log2fc": _num(r.get("n_finite_log2fc")),
                    "n_finite_padj": _num(r.get("n_finite_padj")),
                    "n_significant": _num(r.get("n_significant")),
                    "n_significant_up": _num(r.get("n_significant_up")),
                    "n_significant_down": _num(r.get("n_significant_down")),
                    "padj_cutoff": _num(r.get("padj_cutoff")),
                    "lfc_cutoff": _num(r.get("lfc_cutoff")),
                    "direction_verified": _parse_bool(r.get("direction_verified")),
                    "effect_description": _clean(r.get("effect_description")),
                })
        elif label == "pairs":
            for r in rows:
                out["pairs"].append({
                    "pair_id": _clean(r.get("pair_id")),
                    "method_key_a": _clean(r.get("method_key_a")),
                    "method_label_a": _clean(r.get("method_label_a")),
                    "method_key_b": _clean(r.get("method_key_b")),
                    "method_label_b": _clean(r.get("method_label_b")),
                    "n_shared_genes": _num(r.get("n_shared_genes")),
                    "n_shared_finite_log2fc": _num(r.get("n_shared_finite_log2fc")),
                    "pearson_log2fc": _num(r.get("pearson_log2fc")),
                    "spearman_log2fc": _num(r.get("spearman_log2fc")),
                    "kendall_log2fc": _num(r.get("kendall_log2fc")),
                    "n_sign_disagreements": _num(r.get("n_sign_disagreements")),
                    "fraction_sign_disagreements": _num(r.get("fraction_sign_disagreements")),
                    "n_both_significant": _num(r.get("n_both_significant")),
                    "n_both_significant_same_direction": _num(r.get("n_both_significant_same_direction")),
                    "n_both_significant_opposite_direction": _num(
                        r.get("n_both_significant_opposite_direction")
                    ),
                    "jaccard_significant": _num(r.get("jaccard_significant")),
                    "padj_cutoff": _num(r.get("padj_cutoff")),
                    "lfc_cutoff": _num(r.get("lfc_cutoff")),
                    "source_file": "de_method_pairs.tsv",
                })
        elif label == "disagreements":
            for r in rows:
                gid = _clean(r.get("gene_id"))
                if not gid:
                    continue
                rec = {
                    "pair_id": _clean(r.get("pair_id")),
                    "method_key_a": _clean(r.get("method_key_a")),
                    "method_key_b": _clean(r.get("method_key_b")),
                    "gene_id": gid,
                    "lfc_a": _num(r.get("lfc_a")),
                    "lfc_b": _num(r.get("lfc_b")),
                    "abs_lfc_max": _num(r.get("abs_lfc_max")),
                    "exceeds_lfc_cutoff": _parse_bool(r.get("exceeds_lfc_cutoff")),
                    "padj_a": _num(r.get("padj_a")),
                    "padj_b": _num(r.get("padj_b")),
                    "significant_a": _parse_bool(r.get("significant_a")),
                    "significant_b": _parse_bool(r.get("significant_b")),
                    "both_significant": _parse_bool(r.get("both_significant")),
                    "padj_cutoff": _num(r.get("padj_cutoff")),
                    "lfc_cutoff": _num(r.get("lfc_cutoff")),
                }
                out["disagreements"].setdefault(gid, []).append(rec)
    # ---- consensus outputs (issue #76; strict when declared) -----------------
    consensus_error = None
    cblock = manifest.get("consensus") if isinstance(manifest.get("consensus"), dict) else None
    declared_files = {
        str(x).replace("\\", "/")
        for x in (manifest.get("files") or [])
    } if isinstance(manifest.get("files"), list) else set()
    has_c_files = (
        "de_consensus.tsv" in declared_files
        or "de_consensus_summary.tsv" in declared_files
    )
    if cblock is None and not has_c_files:
        out["consensus"].update({
            "status": "not_declared",
            "reason": (
                "de_comparison.manifest.json does not declare consensus outputs "
                "(legacy manifest; consensus unavailable)"
            ),
        })
    else:
        if cblock is None:
            consensus_error = (
                "manifest declares consensus files without a consensus policy block"
            )
        elif (
            "de_consensus.tsv" not in declared_files
            or "de_consensus_summary.tsv" not in declared_files
        ):
            consensus_error = (
                "manifest consensus block must declare both de_consensus.tsv and "
                "de_consensus_summary.tsv"
            )
        else:
            sum_problem = _file_problem(manifest, comp_dir, "de_consensus_summary.tsv")
            gen_problem = _file_problem(manifest, comp_dir, "de_consensus.tsv")
            if sum_problem or gen_problem:
                consensus_error = "; ".join(
                    p for p in (sum_problem, gen_problem) if p
                )
        summary_rec = None
        records = {}
        method_keys = []
        if consensus_error is None:
            try:
                _, srows = _read_tsv_rows(comp_dir / "de_consensus_summary.tsv")
                if not srows:
                    raise ValueError("de_consensus_summary.tsv has no rows")
                summary_rec = _parse_consensus_summary_row(srows[0])
                gfields, grows = _read_tsv_rows(comp_dir / "de_consensus.tsv")
                records, method_keys = _parse_consensus_gene_rows(gfields, grows)
            except Exception as exc:
                consensus_error = (
                    f"cannot read consensus outputs: {type(exc).__name__}: {exc}"
                )
        if consensus_error is not None:
            out["consensus"].update({
                "status": "error",
                "reason": consensus_error,
                "genes_file": "de_consensus.tsv",
                "summary_file": "de_consensus_summary.tsv",
            })
            warnings.append({
                "code": "de_comparison_consensus_problem",
                "target": slug,
                "message": f"model '{slug}': consensus error: {consensus_error}",
            })
            for rel in ("de_consensus.tsv", "de_consensus_summary.tsv"):
                out["sources"].append({
                    "role": f"de_comparison.{rel}",
                    "path": _rel_display(comp_dir / rel, root),
                    "status": "unavailable",
                    "reason": consensus_error,
                })
        else:
            counts = {
                field: summary_rec.get(field) for field in CONSENSUS_COUNT_FIELDS
            }
            c_status = _clean(cblock.get("status")) or summary_rec.get("status") or "ok"
            c_reason = _clean(cblock.get("status_reason"))
            if c_reason is None:
                c_reason = summary_rec.get("status_reason")
            out["consensus"].update({
                "status": c_status,
                "reason": c_reason,
                "enabled": (
                    _parse_bool(cblock.get("enabled"))
                    if "enabled" in cblock else summary_rec.get("enabled")
                ),
                "policy": cblock.get("policy") if isinstance(cblock.get("policy"), dict) else None,
                "thresholds": (
                    cblock.get("thresholds")
                    if isinstance(cblock.get("thresholds"), dict)
                    else {
                        "min_methods": summary_rec.get("min_methods"),
                        "padj_cutoff": summary_rec.get("padj_cutoff"),
                        "lfc_cutoff": summary_rec.get("lfc_cutoff"),
                    }
                ),
                "rule": _clean(cblock.get("rule")) or summary_rec.get("rule"),
                "summary": summary_rec,
                "counts": counts,
                "method_keys": method_keys,
                "n_genes": len(records),
                "genes_file": "de_consensus.tsv",
                "summary_file": "de_consensus_summary.tsv",
                "source_file": _rel_display(comp_dir / "de_consensus.tsv", root),
                "summary_source_file": _rel_display(
                    comp_dir / "de_consensus_summary.tsv", root
                ),
            })
            out["consensus_records"] = records
            for rel in ("de_consensus.tsv", "de_consensus_summary.tsv"):
                out["sources"].append({
                    "role": f"de_comparison.{rel}",
                    "path": _rel_display(comp_dir / rel, root),
                    "status": "ok",
                    "reason": None,
                })
    ok_parts = [k for k, v in table_status.items() if v == "ok"]
    bad_parts = [f"{k}: {v}" for k, v in table_status.items() if v != "ok"]
    if consensus_error is not None:
        bad_parts.append(f"consensus: {consensus_error}")
    if ok_parts:
        out["status"] = "ok" if not bad_parts else "partial (" + "; ".join(bad_parts) + ")"
        out["reason"] = "; ".join(bad_parts) if bad_parts else None
    else:
        out["status"] = "not available (" + "; ".join(bad_parts or ["no tables"]) + ")"
        out["reason"] = out["status"]
        warnings.append({
            "code": "de_comparison_unavailable",
            "target": slug,
            "message": f"model '{slug}': {out['status']}",
        })
    return out


def _find_cpm_source(root, results_dir, slug, manifest, manifest_dir, manifest_problem):
    """Choose declared cpm_matrix.tsv (strict) or legacy results/CPMs.tsv fallback."""
    declared = {str(x).replace("\\", "/") for x in (manifest.get("files") or [])} \
        if isinstance(manifest.get("files"), list) else set()
    if "cpm_matrix.tsv" in declared:
        problem = _file_problem(manifest, manifest_dir, "cpm_matrix.tsv")
        if problem:
            return None, None, f"not available ({problem})"
        return manifest_dir / "cpm_matrix.tsv", "cpm_matrix.tsv", None
    legacy = Path(results_dir) / "CPMs.tsv"
    if legacy.exists() and legacy.is_file():
        return legacy, "legacy CPMs.tsv", None
    if manifest_problem:
        return None, None, f"not available ({manifest_problem})"
    return None, None, (
        "not available (cpm_matrix.tsv is not declared in modern_de.manifest.json "
        "and legacy results/CPMs.tsv is absent)"
    )


def _iter_cpm_matrix(path):
    """Yield (gene_id, {sample: cpm}) from cpm_matrix.tsv or legacy CPMs.tsv.

    Supports both layouts:
      * ``gene_id`` header + one column per sample;
      * legacy header of sample names + gene column followed by values.
    Missing/non-numeric values are yielded as None (never zero-filled).
    """
    with open(path, "r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        try:
            header = next(reader)
        except StopIteration:
            return
        header = [str(h).strip() for h in header]
        first = None
        for row in reader:
            if row and any(str(c).strip() for c in row):
                first = row
                break
        if first is None:
            return
        n_fields = len(first)
        if n_fields == len(header) + 1:
            samples = header
            col_start = 1
        elif n_fields == len(header):
            samples = header[1:]
            col_start = 1
        elif n_fields == len(header) - 1:
            samples = header[1:]
            col_start = 1
        else:
            raise ValueError(
                f"unexpected CPM matrix layout: {n_fields} columns in data row vs "
                f"{len(header)} header fields"
            )

        def emit(row):
            gid = _clean(row[0] if row else None)
            if not gid:
                return None
            values = []
            for idx in range(len(samples)):
                raw = row[col_start + idx] if col_start + idx < len(row) else None
                val, _, _ = _parse_number(raw)
                values.append(val)
            return gid, values

        produced = emit(first)
        if produced is not None:
            yield produced[0], samples, produced[1]
        for row in reader:
            if not row or not any(str(c).strip() for c in row):
                continue
            produced = emit(row)
            if produced is not None:
                yield produced[0], samples, produced[1]


def _compute_expression_stats(values):
    finite = [v for v in values if v is not None and math.isfinite(v)]
    if not finite:
        return {
            "n_samples": len(values),
            "n_finite": 0,
            "mean_cpm": None,
            "median_cpm": None,
            "min_cpm": None,
            "max_cpm": None,
            "mean_log2cpm": None,
        }
    logs = []
    for v in finite:
        if v + 1.0 > 0:
            logs.append(math.log2(v + 1.0))
    return {
        "n_samples": len(values),
        "n_finite": len(finite),
        "mean_cpm": sum(finite) / len(finite),
        "median_cpm": float(statistics.median(finite)),
        "min_cpm": min(finite),
        "max_cpm": max(finite),
        "mean_log2cpm": (sum(logs) / len(logs)) if logs else None,
    }


def _load_expression_for_model(
    root, results_dir, out_abs, slug, model_name, manifest, manifest_dir, manifest_problem,
    genes, warnings, embed_state,
):
    """Read CPM matrix for one model; returns model expression metadata."""
    meta = {
        "status": "not available",
        "reason": None,
        "source_file": None,
        "source_url": None,
        "source_type": None,
        "samples": [],
        "n_samples": 0,
        "n_genes": 0,
        "sample_level_embedded": False,
        "sample_level_status": None,
    }
    cpm_path, source_type, problem = _find_cpm_source(
        root, results_dir, slug, manifest, manifest_dir, manifest_problem
    )
    if problem:
        meta["status"] = problem.split(" (", 1)[0]
        meta["reason"] = problem
        return meta, None
    meta["source_type"] = source_type
    meta["source_file"] = _rel_display(cpm_path, root)
    meta["source_url"] = _rel_url(out_abs, cpm_path)
    samples_used = manifest.get("samples_used") if isinstance(manifest, dict) else None
    if isinstance(samples_used, list):
        samples_used = [str(x) for x in samples_used if str(x).strip()]
    else:
        samples_used = []
    try:
        data_rows = []
        sample_names = None
        for gid, samples, values in _iter_cpm_matrix(cpm_path):
            if sample_names is None:
                sample_names = samples
                if samples_used:
                    keep_idx = [i for i, s in enumerate(samples) if s in set(samples_used)]
                    if keep_idx:
                        meta["samples"] = [samples[i] for i in keep_idx]
                    else:
                        meta["samples"] = list(samples)
                else:
                    meta["samples"] = list(samples)
            data_rows.append((gid, samples, values))
    except Exception as exc:
        meta["status"] = "error"
        meta["reason"] = f"cannot read {meta['source_file']}: {exc}"
        warnings.append({
            "code": "expression_read_error",
            "target": slug,
            "message": f"model '{slug}': {meta['reason']}",
        })
        return meta, None

    if sample_names is None:
        meta["status"] = "empty"
        meta["reason"] = f"{meta['source_file']} contains no data rows"
        return meta, None

    # Map samples kept for this model.
    keep_names = meta["samples"]
    if samples_used:
        keep_indices = [i for i, s in enumerate(sample_names) if s in set(keep_names)]
        if not keep_indices:
            keep_indices = list(range(len(sample_names)))
            meta["samples"] = list(sample_names)
    else:
        keep_indices = list(range(len(sample_names)))
    meta["n_samples"] = len(keep_indices)
    meta["n_genes"] = len(data_rows)

    # Decide whether full sample-level expression fits the embedding budget.
    total_values = len(data_rows) * len(keep_indices)
    already = embed_state["values_embedded"]
    if total_values == 0 or already + total_values > embed_state["max_values"]:
        embed = False
        if total_values == 0:
            meta["sample_level_status"] = "not applicable (no samples/values)"
        else:
            meta["sample_level_status"] = (
                "not embedded: represents "
                f"{total_values} values and would exceed the configured cap "
                f"({embed_state['max_values']}); per-sample values remain in the source CPM matrix"
            )
    else:
        embed = True
        embed_state["values_embedded"] += total_values
        meta["sample_level_status"] = "embedded"
    meta["sample_level_embedded"] = embed

    maps = {}
    for gid, samples, values in data_rows:
        kept = [values[i] for i in keep_indices]
        stats = _compute_expression_stats(kept)
        rec = {
            "status": "ok",
            "n_samples": stats["n_samples"],
            "n_finite": stats["n_finite"],
            "mean_cpm": stats["mean_cpm"],
            "median_cpm": stats["median_cpm"],
            "min_cpm": stats["min_cpm"],
            "max_cpm": stats["max_cpm"],
            "mean_log2cpm": stats["mean_log2cpm"],
            "sample_level_embedded": embed,
            "reason": None,
        }
        if embed:
            # Model metadata already carries the sample list; do not duplicate
            # it inside every gene-model record (major JSON/HTML size win).
            rec["sample_expression"] = {
                "cpm": kept,
                "log2cpm": [
                    (math.log2(v + 1.0) if (v is not None and v + 1.0 > 0) else None)
                    for v in kept
                ],
            }
        maps[gid] = rec
        gene = _ensure_gene(genes, gid)
        if gene is not None:
            gene["expression"][slug] = rec
    meta["status"] = "ok"
    meta["reason"] = None
    return meta, maps


def load_wgcna(root, results_dir, out_abs, genes, warnings):
    wdir = Path(results_dir) / "wgcna"
    manifest_path = wdir / "wgcna.manifest.json"
    info = {
        "status": "not available (wgcna/wgcna.manifest.json not found; WGCNA not run or disabled)",
        "reason": "not available (wgcna/wgcna.manifest.json not found; WGCNA not run or disabled)",
        "source_file": _rel_display(manifest_path, root),
        "source_url": None,
        "manifest_status": None,
        "n_genes": 0,
    }
    if not manifest_path.exists():
        return info
    manifest = _read_json(manifest_path)
    if not isinstance(manifest, dict):
        info["status"] = "error (cannot parse wgcna.manifest.json)"
        info["reason"] = info["status"]
        return info
    info["manifest_status"] = _clean(manifest.get("status"))
    problem = _file_problem(manifest, wdir, "module_assignments.tsv")
    if problem:
        info["status"] = f"not available ({problem})"
        info["reason"] = info["status"]
        warnings.append({
            "code": "wgcna_unavailable",
            "target": "wgcna",
            "message": info["status"],
        })
        return info
    assign_path = wdir / "module_assignments.tsv"
    info["source_file"] = _rel_display(assign_path, root)
    info["source_url"] = _rel_url(out_abs, assign_path)
    try:
        fields, rows = _read_tsv_rows(assign_path)
    except Exception as exc:
        info["status"] = f"error (cannot read module_assignments.tsv: {exc})"
        info["reason"] = info["status"]
        return info
    if "gene_id" not in fields:
        info["status"] = "error (module_assignments.tsv has no gene_id column)"
        info["reason"] = info["status"]
        return info
    seen = set()
    dup = 0
    for row in rows:
        gid = _clean(row.get("gene_id"))
        if not gid:
            continue
        if gid in seen:
            dup += 1
            continue
        seen.add(gid)
        gene = _ensure_gene(genes, gid, row.get("symbol"))
        rec = {
            "status": "ok",
            "module": _clean(row.get("module")),
            "module_label": _clean(row.get("module_label")),
            "own_kME": _num(row.get("own_kME")),
            "symbol": _clean(row.get("symbol")),
            "description": _clean(row.get("description")),
            "source_file": info["source_file"],
            "source_url": info["source_url"],
        }
        if gene is not None:
            gene["wgcna"] = rec
    if dup:
        warnings.append({
            "code": "wgcna_duplicate_gene_ids",
            "target": "wgcna",
            "message": f"module_assignments.tsv: {dup} duplicate gene_id row(s) ignored (first kept)",
        })
    info["n_genes"] = len(seen)
    if not seen:
        info["status"] = "empty (module_assignments.tsv has no gene_id rows)"
        info["reason"] = info["status"]
    else:
        info["status"] = "ok"
        info["reason"] = None
    return info


def _family_anchor(family_source, family_id):
    """Deterministic HTML anchor for a (family_source, family_id) pair."""
    raw = f"{str(family_source or '')}\x1f{str(family_id or '')}".encode("utf-8")
    return "family-" + hashlib.sha1(raw).hexdigest()[:12]


def _safe_relative_name(rel):
    """Return a safe relative POSIX path or None (no absolute/traversal)."""
    if rel is None:
        return None
    s = str(rel).strip().replace("\\", "/")
    if not s or s.startswith("/") or re.match(r"^[A-Za-z]:", s):
        return None
    parts = s.split("/")
    if any(part in ("", ".", "..") for part in parts):
        return None
    return "/".join(parts)


def _declared_family_file(manifest, base_dir, rel):
    """Validate a manifest-declared gene_families file; return (path, problem)."""
    raw_files = manifest.get("files")
    declared = []
    if isinstance(raw_files, list):
        for x in raw_files:
            safe = _safe_relative_name(x)
            if safe is not None:
                declared.append(safe)
    if rel not in declared:
        return None, f"'{rel}' is not declared in {_FAMILY_MANIFEST_NAME}"
    fp = Path(base_dir) / rel
    if not fp.exists() or not fp.is_file():
        return None, f"declared file '{rel}' is missing on disk"
    sizes = manifest.get("file_sizes")
    if isinstance(sizes, dict):
        exp = _num(sizes.get(rel, sizes.get(str(rel))))
        if exp is not None:
            actual = fp.stat().st_size
            if actual != int(exp):
                return None, (
                    f"declared file '{rel}' changed size "
                    f"({actual} on disk != {int(exp)} recorded in manifest)"
                )
    return fp, None


def load_gene_families(root, results_dir, genes, warnings):
    """Read optional manifest-declared gene family memberships (offline).

    Strictly consumes only files declared in ``gene_families.manifest.json``
    inside ``results/gene_families/``. Missing step/manifest or invalid
    declared files produce explicit statuses/warnings; membership is never
    synthesized and unknown gene_ids never create genes.
    """
    results_abs = Path(results_dir)
    fdir = results_abs / "gene_families"
    manifest_path = fdir / _FAMILY_MANIFEST_NAME
    rel_manifest = _rel_display(manifest_path, root)
    genes = genes if isinstance(genes, dict) else {}
    family_warnings = []
    info = {
        "status": "not available (gene_families step not run or disabled)",
        "reason": "not available (gene_families step not run or disabled)",
        "status_detail": None,
        "manifest_file": rel_manifest,
        "manifest_status": None,
        "source_files": [],
        "sources": [],
        "default_source": None,
        "n_genes_mapped": 0,
        "n_memberships": 0,
        "n_families": 0,
        "n_unmapped_memberships": 0,
        "entries": {},
        "warnings": family_warnings,
    }

    def add_warning(code, message, target="gene_families"):
        rec = {"code": code, "target": target, "message": message}
        family_warnings.append(rec)
        warnings.append(rec)

    def add_source_file(name, status, reason=None, **extra):
        rec = {
            "role": f"gene_families:{name}",
            "path": _rel_display(fdir / name, root),
            "status": status,
            "reason": reason,
        }
        rec.update(extra)
        info["source_files"].append(rec)

    if not manifest_path.exists() or not manifest_path.is_file():
        return info
    manifest = _read_json(manifest_path)
    if not isinstance(manifest, dict):
        info["status"] = "error (cannot parse gene_families.manifest.json)"
        info["reason"] = info["status"]
        add_warning("gene_families_file_invalid", info["status"])
        return info
    if manifest.get("step") != "gene_families":
        info["status"] = (
            f"error (manifest step is {manifest.get('step')!r}, expected 'gene_families')"
        )
        info["reason"] = info["status"]
        add_warning("gene_families_file_invalid", info["status"])
        return info
    schema_version = manifest.get("schema_version")
    if schema_version is not None and schema_version != 1:
        info["status"] = (
            f"error (unsupported gene_families schema_version {schema_version!r})"
        )
        info["reason"] = info["status"]
        add_warning("gene_families_file_invalid", info["status"])
        return info
    raw_files = manifest.get("files")
    if raw_files is not None and not isinstance(raw_files, list):
        info["status"] = "error (gene_families.manifest.json files must be a list)"
        info["reason"] = info["status"]
        add_warning("gene_families_file_invalid", info["status"])
        return info
    declared_safe = set()
    if isinstance(raw_files, list):
        unsafe = []
        for x in raw_files:
            safe = _safe_relative_name(x)
            if safe is None:
                unsafe.append(str(x))
            else:
                declared_safe.add(safe)
        if unsafe:
            add_warning(
                "gene_families_unsafe_path",
                "unsafe declared file path(s) ignored: "
                + ", ".join(repr(x) for x in unsafe),
            )

    manifest_status = _clean(manifest.get("status"))
    info["manifest_status"] = manifest_status
    status_detail = _clean(manifest.get("status_detail"))
    info["status_detail"] = status_detail
    sources = manifest.get("sources")
    if isinstance(sources, list):
        cleaned_sources = []
        for src in sources:
            if not isinstance(src, dict):
                continue
            rec = {}
            for key in (
                "source", "status", "status_detail", "source_version",
                "source_url", "fetched_at", "sha256", "n_families",
                "n_memberships", "n_genes", "n_unmapped_members",
            ):
                if key in src:
                    rec[key] = src.get(key)
            if isinstance(src.get("warnings"), list):
                rec["warnings"] = src.get("warnings")
            cleaned_sources.append(rec)
        info["sources"] = cleaned_sources
    info["default_source"] = _clean(manifest.get("default_source"))

    if manifest_status not in ("ok", "partial"):
        st = manifest_status or "missing"
        if st == "error":
            info["status"] = "error (gene_families manifest status=error)"
        else:
            info["status"] = f"not available (gene_families manifest status={st})"
        if status_detail:
            info["status"] += f": {status_detail}"
        info["reason"] = info["status"]
        add_warning("gene_families_unavailable", info["status"])
        return info

    data_path, problem = _declared_family_file(manifest, fdir, _FAMILY_DATA_FILE)
    if problem:
        info["status"] = f"not available ({problem})"
        info["reason"] = info["status"]
        add_source_file(_FAMILY_DATA_FILE, "unavailable", problem)
        add_warning("gene_families_file_invalid", f"{_FAMILY_DATA_FILE}: {problem}")
        return info
    try:
        data_fields, data_rows = _read_tsv_rows(data_path)
    except Exception as exc:
        info["status"] = f"error (cannot read {_FAMILY_DATA_FILE}: {exc})"
        info["reason"] = info["status"]
        add_source_file(_FAMILY_DATA_FILE, "error", str(exc))
        add_warning("gene_families_file_invalid", f"{_FAMILY_DATA_FILE}: {exc}")
        return info
    if not data_fields:
        info["status"] = f"error ({_FAMILY_DATA_FILE} has no header)"
        info["reason"] = info["status"]
        add_source_file(_FAMILY_DATA_FILE, "error", "no header")
        add_warning("gene_families_file_invalid", f"{_FAMILY_DATA_FILE}: no header")
        return info
    missing_cols = [c for c in _FAMILY_DATA_COLUMNS if c not in data_fields]
    if missing_cols:
        info["status"] = (
            f"error ({_FAMILY_DATA_FILE} is missing required column(s): "
            f"{', '.join(missing_cols)})"
        )
        info["reason"] = info["status"]
        add_source_file(_FAMILY_DATA_FILE, "error", info["status"])
        add_warning("gene_families_file_invalid", info["status"])
        return info

    entries = {}
    seen = set()
    n_invalid_rows = 0
    n_duplicate_rows = 0
    n_unmapped = 0
    n_memberships = 0
    for row in data_rows:
        family_id = _clean(row.get("family_id"))
        family_source = _clean(row.get("family_source"))
        gid = _clean(row.get("gene_id"))
        if not family_id or not family_source or not gid:
            n_invalid_rows += 1
            continue
        key = (family_source, family_id, gid)
        if key in seen:
            n_duplicate_rows += 1
            continue
        seen.add(key)
        if gid not in genes:
            n_unmapped += 1
            continue
        rec = {
            "family_source": family_source,
            "family_id": family_id,
            "family_name": _clean(row.get("family_name")),
            "family_source_version": _clean(row.get("family_source_version")),
            "anchor": _family_anchor(family_source, family_id),
        }
        entries.setdefault(gid, []).append(rec)
        n_memberships += 1
    if n_invalid_rows:
        add_warning(
            "gene_families_invalid_rows",
            f"{_FAMILY_DATA_FILE}: {n_invalid_rows} row(s) with empty "
            "family_id/gene_id/family_source ignored",
        )
    if n_duplicate_rows:
        add_warning(
            "gene_families_duplicate_rows",
            f"{_FAMILY_DATA_FILE}: {n_duplicate_rows} duplicate membership row(s) "
            "ignored (first kept)",
        )
    if n_unmapped:
        add_warning(
            "gene_families_unmapped_memberships",
            f"{_FAMILY_DATA_FILE}: {n_unmapped} membership row(s) for gene_id(s) "
            "absent from the gene index ignored (no gene synthesized)",
        )
    for gid in list(entries):
        entries[gid].sort(key=lambda r: (
            r.get("family_source") or "",
            r.get("family_name") or "",
            r.get("family_id") or "",
            r.get("family_source_version") or "",
        ))
    add_source_file(_FAMILY_DATA_FILE, "ok", None, n_rows=len(data_rows))

    index_problem = None
    if _FAMILY_INDEX_FILE in declared_safe:
        idx_path, idx_problem = _declared_family_file(manifest, fdir, _FAMILY_INDEX_FILE)
        if idx_problem:
            index_problem = idx_problem
            add_source_file(_FAMILY_INDEX_FILE, "unavailable", idx_problem)
            add_warning(
                "gene_families_file_invalid", f"{_FAMILY_INDEX_FILE}: {idx_problem}"
            )
        else:
            try:
                idx_fields, idx_rows = _read_tsv_rows(idx_path)
            except Exception as exc:
                index_problem = f"cannot read {_FAMILY_INDEX_FILE}: {exc}"
                add_source_file(_FAMILY_INDEX_FILE, "error", index_problem)
                add_warning(
                    "gene_families_file_invalid", f"{_FAMILY_INDEX_FILE}: {exc}"
                )
            else:
                missing_idx = [c for c in _FAMILY_INDEX_COLUMNS if c not in idx_fields]
                if missing_idx:
                    index_problem = (
                        f"{_FAMILY_INDEX_FILE} is missing required column(s): "
                        f"{', '.join(missing_idx)}"
                    )
                    add_source_file(_FAMILY_INDEX_FILE, "error", index_problem)
                    add_warning("gene_families_file_invalid", index_problem)
                else:
                    add_source_file(
                        _FAMILY_INDEX_FILE, "ok", None, n_rows=len(idx_rows)
                    )

    family_keys = set()
    for gid_entries in entries.values():
        for rec in gid_entries:
            family_keys.add((rec["family_source"], rec["family_id"]))
    info["entries"] = entries
    info["n_genes_mapped"] = len(entries)
    info["n_memberships"] = n_memberships
    info["n_families"] = len(family_keys)
    info["n_unmapped_memberships"] = n_unmapped

    reasons = []
    if manifest_status == "partial":
        reasons.append(status_detail or "gene_families manifest status=partial")
    if index_problem:
        reasons.append(index_problem)
    if reasons:
        info["status"] = "partial (" + "; ".join(reasons) + ")"
        info["reason"] = "; ".join(reasons)
    elif n_memberships == 0:
        info["status"] = (
            "ok (no membership rows mapped to the gene index in gene_families.tsv)"
        )
        info["reason"] = None
    else:
        info["status"] = "ok"
        info["reason"] = None
    return info


def _declared_panel_file(manifest, base_dir, rel):
    """Validate a manifest-declared gene_panels table; return (path, problem)."""
    safe = _safe_relative_name(rel)
    if safe is None:
        return None, f"invalid/unsafe declared path {rel!r}"
    raw_files = manifest.get("files")
    declared = []
    if isinstance(raw_files, list):
        for x in raw_files:
            sx = _safe_relative_name(x)
            if sx is not None:
                declared.append(sx)
    if safe not in declared:
        return None, f"'{safe}' is not declared in {_PANEL_MANIFEST_NAME}"
    fp = Path(base_dir) / safe
    if not fp.exists() or not fp.is_file():
        return None, f"declared file '{safe}' is missing on disk"
    sizes = manifest.get("file_sizes")
    if isinstance(sizes, dict):
        exp = _num(sizes.get(safe, sizes.get(str(rel))))
        if exp is not None:
            actual = fp.stat().st_size
            if actual != int(exp):
                return None, (
                    f"declared file '{safe}' changed size "
                    f"({actual} on disk != {int(exp)} recorded in manifest)"
                )
    return fp, None


def load_gene_panels(root, results_dir, genes, warnings):
    """Read manifest-declared gene_panels membership tables (no scanning).

    Only ``results/gene_panels/gene_panels.manifest.json`` and the per-panel
    ``<panel>_genes.tsv`` tables it declares and size-validates are read.
    Missing/invalid manifests or tables produce explicit statuses/warnings and
    never synthesize membership; unknown gene IDs never create genes.
    """
    results_abs = Path(results_dir)
    pdir = results_abs / "gene_panels"
    manifest_path = pdir / _PANEL_MANIFEST_NAME
    rel_manifest = _rel_display(manifest_path, root)
    genes = genes if isinstance(genes, dict) else {}
    panel_warnings = []
    info = {
        "status": "not available (gene_panels step not run or disabled)",
        "reason": "not available (gene_panels step not run or disabled)",
        "status_detail": None,
        "manifest_file": rel_manifest,
        "manifest_status": None,
        "panels": [],
        "source_files": [],
        "n_genes_mapped": 0,
        "n_memberships": 0,
        "n_panels": 0,
        "n_unmapped_memberships": 0,
        "n_invalid_rows": 0,
        "entries": {},
        "warnings": panel_warnings,
    }

    def add_warning(code, message, target="gene_panels"):
        rec = {"code": code, "target": target, "message": message}
        panel_warnings.append(rec)
        warnings.append(rec)

    def add_source_file(name, status, reason=None, **extra):
        rec = {
            "role": f"gene_panels:{name}",
            "path": _rel_display(pdir / name, root),
            "status": status,
            "reason": reason,
        }
        rec.update(extra)
        info["source_files"].append(rec)

    if not manifest_path.exists() or not manifest_path.is_file():
        return info
    manifest = _read_json(manifest_path)
    if not isinstance(manifest, dict):
        info["status"] = "error (cannot parse gene_panels.manifest.json)"
        info["reason"] = info["status"]
        add_warning("gene_panels_file_invalid", info["status"])
        return info
    if manifest.get("step") != "gene_panels":
        info["status"] = (
            f"error (manifest step is {manifest.get('step')!r}, expected 'gene_panels')"
        )
        info["reason"] = info["status"]
        add_warning("gene_panels_file_invalid", info["status"])
        return info
    schema_version = manifest.get("schema_version")
    if schema_version is not None and schema_version != 1:
        info["status"] = (
            f"error (unsupported gene_panels schema_version {schema_version!r})"
        )
        info["reason"] = info["status"]
        add_warning("gene_panels_file_invalid", info["status"])
        return info
    raw_files = manifest.get("files")
    if raw_files is not None and not isinstance(raw_files, list):
        info["status"] = "error (gene_panels.manifest.json files must be a list)"
        info["reason"] = info["status"]
        add_warning("gene_panels_file_invalid", info["status"])
        return info
    if isinstance(raw_files, list):
        unsafe = [str(x) for x in raw_files if _safe_relative_name(x) is None]
        if unsafe:
            add_warning(
                "gene_panels_unsafe_path",
                "unsafe declared file path(s) ignored: "
                + ", ".join(repr(x) for x in unsafe),
            )
    manifest_status = _clean(manifest.get("status"))
    info["manifest_status"] = manifest_status
    status_detail = _clean(manifest.get("status_detail"))
    info["status_detail"] = status_detail
    if manifest_status not in (None, "ok", "partial"):
        st = manifest_status or "missing"
        if st == "error":
            info["status"] = "error (gene_panels manifest status=error)"
        else:
            info["status"] = f"not available (gene_panels manifest status={st})"
        if status_detail:
            info["status"] += f": {status_detail}"
        info["reason"] = info["status"]
        add_warning("gene_panels_unavailable", info["status"])
        return info
    raw_panels = manifest.get("panels")
    if not isinstance(raw_panels, dict) or not raw_panels:
        info["status"] = "not available (gene_panels.manifest.json declares no panels)"
        info["reason"] = info["status"]
        add_warning("gene_panels_unavailable", info["status"])
        return info

    entries = {}
    panels_meta = []
    problems = []
    n_unmapped = 0
    n_invalid = 0
    n_memberships = 0
    for pid_raw, panel_raw in raw_panels.items():
        pid = _clean(pid_raw)
        if not pid:
            n_invalid += 1
            continue
        pmeta = panel_raw if isinstance(panel_raw, dict) else {}
        label = _clean(pmeta.get("label")) or pid
        file_name = f"{pid}{_PANEL_GENES_SUFFIX}"
        entry_meta = {
            "panel_id": pid,
            "label": label,
            "description": _clean(pmeta.get("description")),
            "source_file": _rel_display(pdir / file_name, root),
            "status": "ok",
            "reason": None,
            "n_rows": 0,
            "n_members_mapped": 0,
        }
        fp, problem = _declared_panel_file(manifest, pdir, file_name)
        if problem:
            entry_meta["status"] = "error" if "missing on disk" in problem else "unavailable"
            entry_meta["reason"] = problem
            problems.append(f"{pid}: {problem}")
            add_source_file(file_name, "unavailable", problem)
            add_warning("gene_panels_file_invalid", f"{file_name}: {problem}")
            panels_meta.append(entry_meta)
            continue
        try:
            fields, rows = _read_tsv_rows(fp)
        except Exception as exc:
            msg = f"cannot read {file_name}: {exc}"
            entry_meta["status"] = "error"
            entry_meta["reason"] = msg
            problems.append(f"{pid}: {msg}")
            add_source_file(file_name, "error", msg)
            add_warning("gene_panels_file_invalid", f"{file_name}: {msg}")
            panels_meta.append(entry_meta)
            continue
        if not fields or "gene_id" not in fields:
            msg = f"{file_name} has no gene_id column"
            entry_meta["status"] = "error"
            entry_meta["reason"] = msg
            problems.append(f"{pid}: {msg}")
            add_source_file(file_name, "error", msg)
            add_warning("gene_panels_file_invalid", f"{file_name}: {msg}")
            panels_meta.append(entry_meta)
            continue
        entry_meta["n_rows"] = len(rows)
        seen_panel_genes = set()
        panel_mapped = 0
        dup_rows = 0
        for row in rows:
            gid = _clean(row.get("gene_id"))
            if not gid:
                n_invalid += 1
                continue
            if gid in seen_panel_genes:
                dup_rows += 1
                continue
            seen_panel_genes.add(gid)
            if gid not in genes:
                n_unmapped += 1
                continue
            rec = {
                "panel_id": pid,
                "panel_label": label,
                "panel_categories": _clean(row.get("panel_categories")) or pid,
                "matched_by": _clean(row.get("matched_by")),
                "source_file": _rel_display(fp, root),
            }
            entries.setdefault(gid, []).append(rec)
            panel_mapped += 1
            n_memberships += 1
        if dup_rows:
            add_warning(
                "gene_panels_duplicate_rows",
                f"{file_name}: {dup_rows} duplicate gene_id row(s) ignored (first kept)",
            )
        entry_meta["n_members_mapped"] = panel_mapped
        entry_meta["status"] = "ok"
        entry_meta["reason"] = None
        add_source_file(file_name, "ok", None, n_rows=len(rows))
        panels_meta.append(entry_meta)

    if n_invalid:
        add_warning(
            "gene_panels_invalid_rows",
            f"{n_invalid} row(s) with empty/unknown panel or gene_id ignored",
        )
    if n_unmapped:
        add_warning(
            "gene_panels_unmapped_memberships",
            f"{n_unmapped} membership row(s) for gene_id(s) absent from the gene "
            "index ignored (no gene synthesized)",
        )
    for gid in list(entries):
        entries[gid].sort(key=lambda r: (
            r.get("panel_id") or "",
            r.get("panel_label") or "",
            r.get("source_file") or "",
        ))
    info["entries"] = entries
    info["panels"] = panels_meta
    info["n_genes_mapped"] = len(entries)
    info["n_memberships"] = n_memberships
    info["n_panels"] = len(panels_meta)
    info["n_unmapped_memberships"] = n_unmapped
    info["n_invalid_rows"] = n_invalid
    ok_panels = [p for p in panels_meta if p.get("status") == "ok"]
    if problems:
        if ok_panels or n_memberships:
            info["status"] = "partial (" + "; ".join(problems) + ")"
            info["reason"] = "; ".join(problems)
        else:
            info["status"] = "not available (" + "; ".join(problems) + ")"
            info["reason"] = info["status"]
            add_warning("gene_panels_unavailable", info["status"])
        return info
    if manifest_status == "partial":
        detail = status_detail or "gene_panels manifest status=partial"
        info["status"] = f"partial ({detail})"
        info["reason"] = detail
    elif n_memberships == 0:
        info["status"] = (
            "ok (no membership rows mapped to the gene index in declared panel tables)"
        )
        info["reason"] = None
    else:
        info["status"] = "ok"
        info["reason"] = None
    return info


# ---------------------------------------------------------------------------
# Search/disambiguation
# ---------------------------------------------------------------------------
def build_alias_rows(genes):
    """Build deterministic search alias rows; flags ambiguous normalized keys."""
    raw = []
    for gid in sorted(genes):
        gene = genes[gid]
        if gene.get("gene_id"):
            raw.append(("gene_id", gene["gene_id"], gid))
        if gene.get("symbol"):
            raw.append(("symbol", gene["symbol"], gid))
        for alias in gene.get("aliases") or []:
            raw.append(("alias", alias, gid))
        if gene.get("entrez"):
            raw.append(("entrez", str(gene["entrez"]), gid))
    # ambiguity per (normalized text) and per compact key across genes
    text_genes = {}
    key_genes = {}
    for field, value, gid in raw:
        t = normalize_query_text(value)
        k = normalize_key(value)
        if not t:
            continue
        text_genes.setdefault(t, set()).add(gid)
        if k:
            key_genes.setdefault(k, set()).add(gid)
    rows = []
    for field, value, gid in raw:
        t = normalize_query_text(value)
        k = normalize_key(value)
        ids_text = text_genes.get(t, set())
        ids_key = key_genes.get(k, set()) if k else set()
        ids = set(ids_text) | set(ids_key)
        amb = len(ids)
        gene = genes[gid]
        rows.append({
            "alias_key": t,
            "alias_key_normalized": k,
            "match_field": field,
            "raw_value": value,
            "gene_id": gid,
            "symbol": gene.get("symbol"),
            "biotype": gene.get("biotype"),
            "description": gene.get("description"),
            "ambiguity_count": amb,
            "is_ambiguous": amb > 1,
        })
    rows.sort(key=lambda r: (r["alias_key"], r["match_field"], r["gene_id"], r["raw_value"]))
    return rows


def search_genes(query, genes):
    """Search by stable gene_id, symbol, alias, or Entrez with explicit disambiguation.

    Returns a JSON-serialisable dict with status:
      ``empty_query`` | ``found`` | ``ambiguous`` | ``not_found``.
    Exact stable gene_id matches take precedence; otherwise every symbol/alias/
    Entrez match is returned. Multiple distinct genes are never silently
    reduced to one candidate.
    """
    raw = "" if query is None else str(query)
    q_text = normalize_query_text(raw)
    q_key = normalize_key(raw)
    q_base_text = normalize_query_text(strip_version_suffix_safe(q_text))
    q_key_nov = normalize_key(strip_version_suffix_safe(q_text))
    base = {
        "query": raw,
        "normalized_query": q_text,
        "status": "not_found",
        "message": "",
        "match_type": None,
        "selected_gene_id": None,
        "candidates": [],
    }
    if not q_text:
        base["status"] = "empty_query"
        base["message"] = "Enter a stable gene ID, symbol, alias, or Entrez ID."
        return base

    def candidate(gid, field, matched_value, match_type, fields=None):
        gene = genes[gid]
        return {
            "gene_id": gid,
            "symbol": gene.get("symbol"),
            "biotype": gene.get("biotype"),
            "description": gene.get("description"),
            "match_field": field,
            "matched_value": matched_value,
            "match_type": match_type,
            "matched_fields": sorted(set(fields or [field])),
        }

    # 1) stable gene_id: exact case/whitespace-normalized matches take
    # precedence; version-suffix fallback only runs when no exact ID matches.
    # Compact punctuation-stripped matching is intentionally NOT used for
    # gene IDs (it would equate e.g. ``Atlant.gene.10.1`` with ``Atlant.gene.101``).
    id_hits = {}
    for gid in sorted(genes):
        if normalize_query_text(gid) == q_text:
            id_hits[gid] = ("exact", gid)
    if not id_hits and q_base_text:
        for gid in sorted(genes):
            gid_text = normalize_query_text(gid)
            gid_base_text = normalize_query_text(strip_version_suffix_safe(gid_text))
            if q_base_text == gid_base_text and (
                q_base_text != q_text or gid_base_text != gid_text
            ):
                id_hits[gid] = ("normalized", gid)
    if id_hits:
        cands = [
            candidate(gid, "gene_id", val, f"{mode}_gene_id")
            for gid, (mode, val) in id_hits.items()
        ]
        cands.sort(key=lambda c: c["gene_id"])
        if len(cands) == 1:
            base.update({
                "status": "found",
                "message": f"Matched stable gene_id {cands[0]['gene_id']}.",
                "match_type": "gene_id",
                "selected_gene_id": cands[0]["gene_id"],
                "candidates": cands,
            })
            return base
        base.update({
            "status": "ambiguous",
            "message": (
                f"Multiple genes match stable ID query {raw!r}; choose a candidate."
            ),
            "match_type": "gene_id",
            "candidates": cands,
        })
        return base

    # 2) symbol / alias / Entrez exact normalized text matches
    text_matches = {}
    for gid in sorted(genes):
        gene = genes[gid]
        fields = []
        matched_value = None

        def check(field, value):
            nonlocal matched_value
            v = _clean(value)
            if v is None:
                return
            if normalize_query_text(v) == q_text:
                fields.append(field)
                if matched_value is None or field == "symbol":
                    matched_value = v

        check("symbol", gene.get("symbol"))
        for alias in gene.get("aliases") or []:
            check("alias", alias)
        check("entrez", gene.get("entrez"))
        if fields:
            priority = {"symbol": 0, "alias": 1, "entrez": 2}
            fields_sorted = sorted(set(fields), key=lambda f: priority.get(f, 9))
            text_matches[gid] = candidate(
                gid, fields_sorted[0], matched_value, "exact", fields_sorted
            )
    if text_matches:
        cands = sorted(text_matches.values(), key=lambda c: c["gene_id"])
        if len(cands) == 1:
            c = cands[0]
            base.update({
                "status": "found",
                "message": (
                    f"Matched {c['match_field']} {c['matched_value']!r} -> {c['gene_id']}."
                ),
                "match_type": c["match_field"],
                "selected_gene_id": c["gene_id"],
                "candidates": cands,
            })
            return base
        base.update({
            "status": "ambiguous",
            "message": (
                f"Multiple genes match {raw!r} via symbol/alias/Entrez; "
                "choose a candidate (no silent selection)."
            ),
            "match_type": "symbol/alias/entrez",
            "candidates": cands,
        })
        return base

    # 3) compact alphanumeric matches (documented fallback normalization)
    key_matches = {}
    if q_key:
        for gid in sorted(genes):
            gene = genes[gid]
            fields = []
            matched_value = None

            def check_key(field, value):
                nonlocal matched_value
                v = _clean(value)
                if v is None:
                    return
                k = normalize_key(v)
                k_nov = normalize_key(strip_version_suffix_safe(normalize_query_text(v)))
                if k and (q_key == k or q_key_nov == k_nov):
                    fields.append(field)
                    if matched_value is None or field == "symbol":
                        matched_value = v

            check_key("symbol", gene.get("symbol"))
            for alias in gene.get("aliases") or []:
                check_key("alias", alias)
            check_key("entrez", gene.get("entrez"))
            if fields:
                priority = {"symbol": 0, "alias": 1, "entrez": 2}
                fields_sorted = sorted(set(fields), key=lambda f: priority.get(f, 9))
                key_matches[gid] = candidate(
                    gid, fields_sorted[0], matched_value, "normalized_compact", fields_sorted
                )
    if key_matches:
        cands = sorted(key_matches.values(), key=lambda c: c["gene_id"])
        if len(cands) == 1:
            c = cands[0]
            base.update({
                "status": "found",
                "message": (
                    f"Matched {c['match_field']} {c['matched_value']!r} -> {c['gene_id']} "
                    "(normalized compact key)."
                ),
                "match_type": c["match_field"],
                "selected_gene_id": c["gene_id"],
                "candidates": cands,
            })
            return base
        base.update({
            "status": "ambiguous",
            "message": (
                f"Multiple genes match normalized query {raw!r}; choose a candidate."
            ),
            "match_type": "normalized_compact",
            "candidates": cands,
        })
        return base

    base["message"] = (
        f"Not found: no gene matches {raw!r} in the experiment gene index "
        "(annotation, active DE tables, CPM matrices, WGCNA assignments). "
        "No record was synthesized."
    )
    return base


# ---------------------------------------------------------------------------
# Structured/faceted search, bulk lookup and selected-gene export (issue #79)
# ---------------------------------------------------------------------------
DEFAULT_MAX_SEARCH_RESULTS = 500
DEFAULT_MAX_BULK_ITEMS = 2000
DEFAULT_MAX_BULK_CANDIDATES = 20
DEFAULT_MAX_SELECTED_GENES = 5000
MAX_FACET_VALUE_CANDIDATES = 50
SEARCH_QUERY_SYNTAX_VERSION = 1
SEARCH_FACETS = (
    "model", "method", "direction", "family", "family_source", "orthogroup",
    "panel", "consensus",
)
SEARCH_THRESHOLD_FACETS = (
    "padj", "pvalue", "log2fc", "abs_log2fc", "stat", "statistic",
)
CONSENSUS_SEARCH_STATUSES = (
    "robust_consensus", "direction_conflict", "method_disagreement",
    "not_significant", "insufficient_methods", "disabled",
    "not_applicable", "not_available",
)
DIRECTION_SEARCH_VALUES = ("up", "down", "zero", "none")
GENE_SELECTION_COLUMNS = [
    "gene_id", "symbol", "biotype", "description", "entrez", "aliases",
]
_BULK_TSV_COLUMNS = [
    "input", "status", "gene_id", "symbol", "biotype", "description",
    "match_field", "matched_value", "match_type", "duplicate_of",
    "candidates_total", "candidates_truncated", "candidate_gene_ids",
    "candidates_json", "message",
]


def _genes_as_mapping(genes):
    if isinstance(genes, dict):
        return genes
    out = {}
    for gene in genes or []:
        if isinstance(gene, dict) and gene.get("gene_id"):
            out[str(gene["gene_id"])] = gene
    return out


def build_gene_search_index(genes):
    """Build a deterministic lookup index for gene search.

    The index reproduces the precedence and normalization of
    :func:`search_genes` (exact/normalized stable ID, exact normalized
    symbol/alias/Entrez, then compact alphanumeric fallback) so repeated
    lookups (bulk lists, structured queries) do not rescan every gene.
    """
    genes_map = _genes_as_mapping(genes)
    ids = sorted(genes_map)
    index = {
        "gene_ids": ids,
        "id_text": {},
        "id_base": {},
        "text": {},
        "key": {},
        "key_nov": {},
    }
    for gid in ids:
        gene = genes_map[gid] or {}
        gid_text = normalize_query_text(gid)
        gid_base = normalize_query_text(strip_version_suffix_safe(gid_text))
        index["id_text"].setdefault(gid_text, []).append(gid)
        index["id_base"].setdefault(gid_base, []).append(gid)
        fields = []
        if gene.get("symbol") is not None:
            fields.append(("symbol", gene.get("symbol")))
        for alias in gene.get("aliases") or []:
            fields.append(("alias", alias))
        if gene.get("entrez") is not None:
            fields.append(("entrez", gene.get("entrez")))
        for field, value in fields:
            v = _clean(value)
            if v is None:
                continue
            vt = normalize_query_text(v)
            if vt:
                index["text"].setdefault(vt, []).append((gid, field, v))
            k = normalize_key(v)
            if k:
                index["key"].setdefault(k, []).append((gid, field, v))
            knov = normalize_key(strip_version_suffix_safe(normalize_query_text(v)))
            if knov:
                index["key_nov"].setdefault(knov, []).append((gid, field, v))
    return index


def _search_genes_indexed(query, genes, index):
    """Indexed equivalent of :func:`search_genes` (same results/messages)."""
    genes_map = _genes_as_mapping(genes)
    raw = "" if query is None else str(query)
    q_text = normalize_query_text(raw)
    q_key = normalize_key(raw)
    q_base_text = normalize_query_text(strip_version_suffix_safe(q_text))
    q_key_nov = normalize_key(strip_version_suffix_safe(q_text))
    base = {
        "query": raw,
        "normalized_query": q_text,
        "status": "not_found",
        "message": "",
        "match_type": None,
        "selected_gene_id": None,
        "candidates": [],
    }
    if not q_text:
        base["status"] = "empty_query"
        base["message"] = "Enter a stable gene ID, symbol, alias, or Entrez ID."
        return base

    def candidate(gid, field, matched_value, match_type, fields=None):
        gene = genes_map[gid]
        return {
            "gene_id": gid,
            "symbol": gene.get("symbol"),
            "biotype": gene.get("biotype"),
            "description": gene.get("description"),
            "match_field": field,
            "matched_value": matched_value,
            "match_type": match_type,
            "matched_fields": sorted(set(fields or [field])),
        }

    id_hits = {}
    for gid in index["id_text"].get(q_text, []):
        id_hits[gid] = ("exact", gid)
    if not id_hits and q_base_text:
        for gid in index["id_base"].get(q_base_text, []):
            gid_text = normalize_query_text(gid)
            gid_base_text = normalize_query_text(strip_version_suffix_safe(gid_text))
            if q_base_text == gid_base_text and (
                q_base_text != q_text or gid_base_text != gid_text
            ):
                id_hits[gid] = ("normalized", gid)
    if id_hits:
        cands = [
            candidate(gid, "gene_id", val, f"{mode}_gene_id")
            for gid, (mode, val) in id_hits.items()
        ]
        cands.sort(key=lambda c: c["gene_id"])
        if len(cands) == 1:
            base.update({
                "status": "found",
                "message": f"Matched stable gene_id {cands[0]['gene_id']}.",
                "match_type": "gene_id",
                "selected_gene_id": cands[0]["gene_id"],
                "candidates": cands,
            })
            return base
        base.update({
            "status": "ambiguous",
            "message": (
                f"Multiple genes match stable ID query {raw!r}; choose a candidate."
            ),
            "match_type": "gene_id",
            "candidates": cands,
        })
        return base

    def _collect(entries, match_type):
        by_gid = {}
        for gid, field, value in entries:
            if gid not in genes_map:
                continue
            cur = by_gid.setdefault(gid, {"fields": set(), "matched_value": None})
            cur["fields"].add(field)
            if cur["matched_value"] is None or field == "symbol":
                cur["matched_value"] = value
        priority = {"symbol": 0, "alias": 1, "entrez": 2}
        cands = []
        for gid, cur in by_gid.items():
            fields_sorted = sorted(cur["fields"], key=lambda f: priority.get(f, 9))
            cands.append(candidate(
                gid, fields_sorted[0], cur["matched_value"], match_type, fields_sorted
            ))
        cands.sort(key=lambda c: c["gene_id"])
        return cands

    text_cands = _collect(index["text"].get(q_text, []), "exact")
    if text_cands:
        if len(text_cands) == 1:
            c = text_cands[0]
            base.update({
                "status": "found",
                "message": (
                    f"Matched {c['match_field']} {c['matched_value']!r} -> {c['gene_id']}."
                ),
                "match_type": c["match_field"],
                "selected_gene_id": c["gene_id"],
                "candidates": text_cands,
            })
            return base
        base.update({
            "status": "ambiguous",
            "message": (
                f"Multiple genes match {raw!r} via symbol/alias/Entrez; "
                "choose a candidate (no silent selection)."
            ),
            "match_type": "symbol/alias/entrez",
            "candidates": text_cands,
        })
        return base

    entries = []
    if q_key:
        entries.extend(index["key"].get(q_key, []))
    if q_key_nov:
        entries.extend(index["key_nov"].get(q_key_nov, []))
    key_cands = _collect(entries, "normalized_compact") if entries else []
    if key_cands:
        if len(key_cands) == 1:
            c = key_cands[0]
            base.update({
                "status": "found",
                "message": (
                    f"Matched {c['match_field']} {c['matched_value']!r} -> {c['gene_id']} "
                    "(normalized compact key)."
                ),
                "match_type": c["match_field"],
                "selected_gene_id": c["gene_id"],
                "candidates": key_cands,
            })
            return base
        base.update({
            "status": "ambiguous",
            "message": (
                f"Multiple genes match normalized query {raw!r}; choose a candidate."
            ),
            "match_type": "normalized_compact",
            "candidates": key_cands,
        })
        return base

    base["message"] = (
        f"Not found: no gene matches {raw!r} in the experiment gene index "
        "(annotation, active DE tables, CPM matrices, WGCNA assignments). "
        "No record was synthesized."
    )
    return base


# ---- Structured query parser ------------------------------------------------
_NUMERIC_RE = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?"
_OPERATOR_FACET_RE = re.compile(
    rf"^(?P<name>\|log2fc\||abs_log2fc|log2fc|padj|pvalue|stat|statistic)"
    rf"\s*(?P<op><=|>=|<|>|=)\s*(?P<num>{_NUMERIC_RE})$",
    re.I,
)
_CONSENSUS_THRESHOLD_RE = re.compile(
    r"^(?P<op>>=|<=|>|<|=)\s*(?P<k>\d+)\s*(?:/\s*(?P<n>\d+))?$"
)
_FACET_TOKEN_RE = re.compile(r"^([A-Za-z_][A-Za-z0-9_]*):(.*)$", re.S)


def _tokenize_search_query(raw):
    raw = "" if raw is None else str(raw)
    tokens = []
    i = 0
    n = len(raw)
    while i < n:
        while i < n and raw[i].isspace():
            i += 1
        if i >= n:
            break
        chars = []
        quoted = False
        leading_quote = raw[i] in ("'", '"')
        while i < n and not raw[i].isspace():
            ch = raw[i]
            if ch in ("'", '"'):
                quoted = True
                qchar = ch
                i += 1
                closed = False
                while i < n and raw[i] != qchar:
                    if raw[i] == "\\" and i + 1 < n:
                        chars.append(raw[i + 1])
                        i += 2
                    else:
                        chars.append(raw[i])
                        i += 1
                if i < n and raw[i] == qchar:
                    i += 1
                    closed = True
                if not closed:
                    return tokens, "unterminated quote in query"
            elif ch == "\\" and i + 1 < n:
                chars.append(raw[i + 1])
                i += 2
            else:
                chars.append(ch)
                i += 1
        tokens.append({
            "text": "".join(chars),
            "quoted": quoted,
            "leading_quote": leading_quote,
        })
    return tokens, None


def _parse_search_term(token):
    text = token["text"]
    if text == "":
        return {"kind": "empty", "error": "empty search token"}
    op_match = _OPERATOR_FACET_RE.match(text)
    if op_match:
        name = op_match.group("name").lower()
        if name == "|log2fc|":
            name = "abs_log2fc"
        elif name == "statistic":
            name = "stat"
        value = float(op_match.group("num"))
        if not math.isfinite(value):
            return {"kind": "invalid", "error": f"non-finite numeric value in {text!r}"}
        if name in ("padj", "pvalue") and (value < 0 or value > 1):
            return {
                "kind": "invalid",
                "error": f"{name} threshold must be between 0 and 1: {text!r}",
            }
        if name == "abs_log2fc" and value < 0:
            return {
                "kind": "invalid",
                "error": f"absolute log2FC threshold must be >= 0: {text!r}",
            }
        return {
            "kind": "threshold",
            "facet": name,
            "op": op_match.group("op"),
            "value": value,
            "raw": text,
        }
    facet_match = _FACET_TOKEN_RE.match(text)
    if facet_match and not token.get("leading_quote"):
        key = facet_match.group(1).lower()
        value = facet_match.group(2).strip()
        if key in SEARCH_THRESHOLD_FACETS:
            return {
                "kind": "invalid",
                "error": (
                    f"facet {key!r} requires a comparison operator without a colon, "
                    f"e.g. {key}<0.05 or |log2FC|>=1"
                ),
                "raw": text,
            }
        if key not in SEARCH_FACETS:
            return {
                "kind": "invalid",
                "error": f"unknown facet {key!r} in {text!r}",
                "candidates": list(SEARCH_FACETS),
                "raw": text,
            }
        if not value:
            return {
                "kind": "invalid",
                "error": f"facet {key!r} requires a non-empty value",
                "raw": text,
            }
        if key == "direction":
            norm = normalize_query_text(value)
            if norm not in DIRECTION_SEARCH_VALUES:
                return {
                    "kind": "invalid",
                    "error": (
                        f"unknown direction {value!r}; expected one of: "
                        + ", ".join(DIRECTION_SEARCH_VALUES)
                    ),
                    "candidates": list(DIRECTION_SEARCH_VALUES),
                    "raw": text,
                }
            return {"kind": "facet", "facet": key, "raw_value": value,
                    "normalized_value": norm, "raw": text}
        if key == "consensus":
            cons = _CONSENSUS_THRESHOLD_RE.match(value)
            if cons:
                k = int(cons.group("k"))
                n_val = int(cons.group("n")) if cons.group("n") is not None else None
                if n_val is not None and (n_val < 1 or k > n_val):
                    return {
                        "kind": "invalid",
                        "error": (
                            f"invalid consensus threshold {value!r}: expected "
                            "k/N with N >= 1 and 0 <= k <= N"
                        ),
                        "raw": text,
                    }
                return {
                    "kind": "consensus_threshold",
                    "op": cons.group("op"),
                    "k": k,
                    "n": n_val,
                    "raw": text,
                }
            norm = normalize_query_text(value)
            if norm not in CONSENSUS_SEARCH_STATUSES:
                return {
                    "kind": "invalid",
                    "error": (
                        f"unknown consensus value {value!r}; expected a status "
                        f"({', '.join(CONSENSUS_SEARCH_STATUSES)}) or >=k/N"
                    ),
                    "candidates": list(CONSENSUS_SEARCH_STATUSES),
                    "raw": text,
                }
            return {"kind": "facet", "facet": "consensus", "raw_value": value,
                    "normalized_value": norm, "raw": text}
        return {"kind": "facet", "facet": key, "raw_value": value,
                "normalized_value": normalize_query_text(value), "raw": text}
    return {
        "kind": "free_text",
        "raw": text,
        "normalized": normalize_query_text(text),
        "quoted": bool(token.get("quoted")),
    }


def parse_search_query(query):
    """Parse structured/faceted search syntax (pure syntax validation).

    Grammar (see ``docs/gene_search.md``):
      * whitespace-separated terms; implicit ``AND`` (also accepts uppercase
        ``AND``); uppercase ``OR`` separates AND-groups (lower precedence);
      * ``facet:value`` for model/method/direction/family/family_source/
        orthogroup/panel/consensus;
      * comparisons without spaces: ``padj<0.05``, ``pvalue<=0.01``,
        ``|log2FC|>=1``, ``abs_log2FC>=1``, ``log2FC>=1``, ``log2FC<=-1``,
        ``stat>=4`` (also ``statistic``);
      * quoted values (``method:"edgeR QL F-test"``) and backslash escapes.
    """
    raw = "" if query is None else str(query)
    tokens, err = _tokenize_search_query(raw)
    base = {
        "query": raw,
        "normalized_query": normalize_query_text(raw),
        "status": "ok",
        "message": "",
        "groups": [],
        "terms": [],
        "free_terms": [],
        "facet_terms": [],
        "threshold_terms": [],
        "consensus_threshold_terms": [],
        "uses_facets": False,
        "uses_or": False,
        "has_free_text": False,
        "candidates": [],
        "syntax_version": SEARCH_QUERY_SYNTAX_VERSION,
    }
    if err:
        base.update({"status": "invalid_query", "message": err})
        return base
    if not tokens:
        base.update({
            "status": "empty_query",
            "message": "Enter a gene ID/symbol/alias/Entrez or structured query.",
        })
        return base
    groups = [[]]
    saw_and = False
    skip_or = False
    for token in tokens:
        text = token["text"]
        if not token.get("quoted") and text in ("OR", "AND"):
            if text == "OR":
                if not groups[-1] or skip_or:
                    base.update({
                        "status": "invalid_query",
                        "message": "OR must be placed between non-empty term groups.",
                    })
                    return base
                groups.append([])
                skip_or = True
                base["uses_or"] = True
            else:
                saw_and = True
                if not groups[-1]:
                    base.update({
                        "status": "invalid_query",
                        "message": "AND must be placed between terms.",
                    })
                    return base
                skip_or = True
            continue
        term = _parse_search_term(token)
        if term["kind"] in ("invalid", "empty"):
            base.update({
                "status": "invalid_query",
                "message": term.get("error") or "invalid search term",
                "candidates": list(term.get("candidates") or []),
            })
            return base
        groups[-1].append(term)
        skip_or = False
    if not groups[-1]:
        base.update({
            "status": "invalid_query",
            "message": "search query cannot end with OR/AND.",
        })
        return base
    if skip_or:
        base.update({
            "status": "invalid_query",
            "message": "search query cannot end with OR/AND.",
        })
        return base
    if saw_and:
        pass
    base["groups"] = groups
    for group in groups:
        for term in group:
            base["terms"].append(term)
            kind = term["kind"]
            if kind == "free_text":
                base["has_free_text"] = True
                base["free_terms"].append(term)
            elif kind == "facet":
                base["uses_facets"] = True
                base["facet_terms"].append(term)
            elif kind == "threshold":
                base["uses_facets"] = True
                base["threshold_terms"].append(term)
            elif kind == "consensus_threshold":
                base["uses_facets"] = True
                base["consensus_threshold_terms"].append(term)
    return base


def _search_vocabulary(genes, models=None, families=None, panels=None):
    genes_map = _genes_as_mapping(genes)
    model_entries = []
    seen_slugs = set()

    def add_model(slug, name=None):
        slug = _clean(slug)
        if not slug:
            return
        if slug in seen_slugs:
            for entry in model_entries:
                if entry["slug"] == slug and not entry.get("name") and name:
                    entry["name"] = str(name)
            return
        seen_slugs.add(slug)
        model_entries.append({"slug": str(slug), "name": str(name) if name else None})

    if isinstance(models, dict):
        for slug, value in models.items():
            if isinstance(value, dict):
                add_model(value.get("slug") or slug, value.get("name"))
            else:
                add_model(slug, value)
    elif isinstance(models, (list, tuple)):
        for item in models:
            if isinstance(item, dict):
                add_model(item.get("slug") or item.get("name"), item.get("name"))
            else:
                add_model(item)
    elif isinstance(models, str):
        for item in models.split(","):
            add_model(item.strip())
    for gid in sorted(genes_map):
        md = _gene_model_data(genes_map[gid])
        for slug in md:
            add_model(slug)

    registry = {}
    try:
        registry = _registry_method_specs()
    except Exception:
        registry = {}
    method_entries = []
    seen_methods = set()
    for key, spec in (registry.items() if isinstance(registry, dict) else []):
        label = (spec or {}).get("label") if isinstance(spec, dict) else None
        if key not in seen_methods:
            seen_methods.add(key)
            method_entries.append({"key": str(key), "label": str(label or key)})
    try:
        correlation_registry = _registry_correlation_method_specs()
    except Exception:
        correlation_registry = {}
    for key, spec in (
        correlation_registry.items() if isinstance(correlation_registry, dict) else []
    ):
        label = (spec or {}).get("label") if isinstance(spec, dict) else None
        if key not in seen_methods:
            seen_methods.add(key)
            method_entries.append({"key": str(key), "label": str(label or key)})
    for gid in sorted(genes_map):
        md = _gene_model_data(genes_map[gid])
        for entry in md.values():
            for rec in (entry or {}).get("de") or []:
                mk = _clean(rec.get("method_key"))
                if mk and mk not in seen_methods:
                    seen_methods.add(mk)
                    method_entries.append({"key": str(mk), "label": str(mk)})

    family_entries = []
    seen_family = set()
    for gid in sorted(genes_map):
        for fam in genes_map[gid].get("families") or []:
            key = (
                _clean(fam.get("family_source")) or "",
                _clean(fam.get("family_id")) or "",
            )
            if not key[1] or key in seen_family:
                continue
            seen_family.add(key)
            family_entries.append({
                "family_source": key[0],
                "family_id": key[1],
                "family_name": _clean(fam.get("family_name")) or key[1],
            })
    if isinstance(families, (list, tuple)):
        for fam in families:
            if not isinstance(fam, dict):
                continue
            key = (
                _clean(fam.get("family_source")) or "",
                _clean(fam.get("family_id")) or "",
            )
            if not key[1] or key in seen_family:
                continue
            seen_family.add(key)
            family_entries.append({
                "family_source": key[0],
                "family_id": key[1],
                "family_name": _clean(fam.get("family_name")) or key[1],
            })

    panel_entries = []
    seen_panels = set()
    for gid in sorted(genes_map):
        for pan in genes_map[gid].get("panels") or []:
            pid = _clean(pan.get("panel_id"))
            if not pid or pid in seen_panels:
                continue
            seen_panels.add(pid)
            panel_entries.append({
                "panel_id": str(pid),
                "panel_label": _clean(pan.get("panel_label")) or str(pid),
            })
    if isinstance(panels, (list, tuple)):
        for pan in panels:
            if isinstance(pan, dict):
                pid = _clean(pan.get("panel_id") or pan.get("id"))
                if not pid or pid in seen_panels:
                    continue
                seen_panels.add(pid)
                panel_entries.append({
                    "panel_id": str(pid),
                    "panel_label": _clean(pan.get("panel_label") or pan.get("label")) or str(pid),
                })
    elif isinstance(panels, dict):
        for pid, pan in panels.items():
            if pid in seen_panels:
                continue
            seen_panels.add(pid)
            label = pan.get("label") if isinstance(pan, dict) else None
            panel_entries.append({"panel_id": str(pid), "panel_label": str(label or pid)})
    return {
        "models": model_entries,
        "methods": method_entries,
        "families": family_entries,
        "panels": panel_entries,
        "family_sources": sorted({
            fam["family_source"] for fam in family_entries if fam.get("family_source")
        }, key=lambda s: s.lower()),
        "consensus_statuses": list(CONSENSUS_SEARCH_STATUSES),
        "directions": list(DIRECTION_SEARCH_VALUES),
    }


def _facet_candidate(facet, value, label=None):
    return {
        "kind": "facet_value",
        "facet": facet,
        "value": value,
        "label": label if label is not None else value,
    }


def _resolve_simple_values(raw_value, entries, facet, value_key, label_key):
    norm = normalize_query_text(raw_value)
    exact = [
        e for e in entries
        if normalize_query_text(e.get(value_key)) == norm
        or normalize_query_text(e.get(label_key) or "") == norm
    ]
    # Prefer exact key/id matches over display labels when both could match.
    key_exact = [
        e for e in entries
        if normalize_query_text(e.get(value_key)) == norm
    ]
    if key_exact:
        exact = key_exact
    unique = []
    seen = set()
    for entry in exact:
        val = str(entry.get(value_key))
        if val not in seen:
            seen.add(val)
            unique.append(entry)
    candidates = [
        _facet_candidate(facet, str(e.get(value_key)), e.get(label_key))
        for e in entries[:MAX_FACET_VALUE_CANDIDATES]
    ]
    if len(unique) == 1:
        return {"status": "ok", "value": unique[0]}
    if len(unique) > 1:
        return {"status": "ambiguous", "candidates": [
            _facet_candidate(facet, str(e.get(value_key)), e.get(label_key))
            for e in unique[:MAX_FACET_VALUE_CANDIDATES]
        ]}
    return {"status": "invalid", "candidates": candidates}


def _resolve_family_value(raw_value, vocab, facet):
    norm = normalize_query_text(raw_value)
    families = vocab["families"]
    id_matches = [
        e for e in families if normalize_query_text(e["family_id"]) == norm
    ]
    if id_matches:
        ids = sorted({normalize_query_text(e["family_id"]) for e in id_matches})
        return {
            "status": "ok",
            "mode": "family_id",
            "norm_ids": ids,
            "display": id_matches[0]["family_id"],
        }
    name_matches = [
        e for e in families if normalize_query_text(e["family_name"]) == norm
    ]
    unique_ids = []
    seen = set()
    for e in name_matches:
        key = (e["family_source"], normalize_query_text(e["family_id"]))
        if key not in seen:
            seen.add(key)
            unique_ids.append(e)
    if len(unique_ids) == 1:
        e = unique_ids[0]
        return {
            "status": "ok",
            "mode": "family_key",
            "keys": [(e["family_source"], normalize_query_text(e["family_id"]))],
            "family_ids": [normalize_query_text(e["family_id"])],
            "display": e["family_name"],
        }
    # Same family name in multiple sources with different ids is ambiguous.
    distinct_ids = {normalize_query_text(e["family_id"]) for e in unique_ids}
    if len(distinct_ids) > 1:
        return {
            "status": "ambiguous",
            "candidates": [
                _facet_candidate(
                    facet, e["family_id"],
                    f"{e['family_name']} ({e['family_source']})",
                )
                for e in unique_ids[:MAX_FACET_VALUE_CANDIDATES]
            ],
        }
    if name_matches:
        e = name_matches[0]
        return {
            "status": "ok",
            "mode": "family_id",
            "norm_ids": [normalize_query_text(e["family_id"])],
            "display": e["family_id"],
        }
    return {
        "status": "invalid",
        "candidates": [
            _facet_candidate(facet, e["family_id"], e["family_name"])
            for e in families[:MAX_FACET_VALUE_CANDIDATES]
        ],
    }


def _resolve_family_source_value(raw_value, vocab):
    norm = normalize_query_text(raw_value)
    matches = [
        s for s in vocab["family_sources"] if normalize_query_text(s) == norm
    ]
    candidates = [
        _facet_candidate("family_source", s, s)
        for s in vocab["family_sources"][:MAX_FACET_VALUE_CANDIDATES]
    ]
    if len(matches) == 1:
        return {"status": "ok", "value": matches[0], "norm": normalize_query_text(matches[0])}
    if len(matches) > 1:
        return {
            "status": "ambiguous",
            "candidates": [_facet_candidate("family_source", s, s) for s in matches],
        }
    return {"status": "invalid", "candidates": candidates}


def _resolve_facet_term(term, vocab):
    facet = term["facet"]
    raw_value = term["raw_value"]
    if facet == "model":
        res = _resolve_simple_values(raw_value, vocab["models"], "model", "slug", "name")
        if res["status"] == "ok":
            return {"status": "ok", "value": res["value"]["slug"], "label": res["value"].get("name")}
        return res
    if facet == "method":
        res = _resolve_simple_values(raw_value, vocab["methods"], "method", "key", "label")
        if res["status"] == "ok":
            return {"status": "ok", "value": res["value"]["key"], "label": res["value"].get("label")}
        return res
    if facet in ("family", "orthogroup"):
        return _resolve_family_value(raw_value, vocab, facet)
    if facet == "family_source":
        return _resolve_family_source_value(raw_value, vocab)
    if facet == "panel":
        res = _resolve_simple_values(raw_value, vocab["panels"], "panel", "panel_id", "panel_label")
        if res["status"] == "ok":
            return {
                "status": "ok",
                "value": res["value"]["panel_id"],
                "label": res["value"].get("panel_label"),
            }
        return res
    if facet == "direction":
        return {"status": "ok", "value": term["normalized_value"]}
    if facet == "consensus":
        return {"status": "ok", "value": term["normalized_value"]}
    return {"status": "invalid", "candidates": list(SEARCH_FACETS)}


def _gene_model_data(gene):
    if not isinstance(gene, dict):
        return {}
    md = gene.get("model_data")
    if isinstance(md, dict):
        return md
    de_map = gene.get("de")
    if isinstance(de_map, dict):
        out = {}
        for slug, recs in de_map.items():
            if isinstance(recs, list):
                out[slug] = {"de": recs}
        cons = gene.get("consensus")
        if isinstance(cons, dict):
            for slug, rec in cons.items():
                if isinstance(rec, dict):
                    out.setdefault(slug, {})["consensus"] = rec
        return out
    return {}


def _record_direction(rec):
    lfc = _num(rec.get("log2fc"))
    if lfc is None:
        return None
    if lfc > 0:
        return "up"
    if lfc < 0:
        return "down"
    return "zero"


def _compare_values(value, op, threshold):
    if value is None or isinstance(value, bool):
        return False
    try:
        v = float(value)
    except (TypeError, ValueError):
        return False
    if not math.isfinite(v):
        return False
    if op == "<":
        return v < threshold
    if op == "<=":
        return v <= threshold
    if op == ">":
        return v > threshold
    if op == ">=":
        return v >= threshold
    if op == "=":
        return v == threshold
    return False


def _gene_records(gene, active_models=None, active_methods=None):
    md = _gene_model_data(gene)
    for slug, entry in md.items():
        if active_models is not None and slug not in active_models:
            continue
        for rec in (entry or {}).get("de") or []:
            if active_methods is not None and rec.get("method_key") not in active_methods:
                continue
            yield slug, rec


def _family_term_matches(gene, resolved):
    families = gene.get("families") or []
    if not families:
        return False
    if resolved.get("mode") == "family_id":
        norm_ids = set(resolved.get("norm_ids") or [])
        for fam in families:
            if normalize_query_text(fam.get("family_id")) in norm_ids:
                return True
        return False
    keys = set(resolved.get("keys") or [])
    norm_ids = set(resolved.get("family_ids") or [])
    for fam in families:
        key = (
            _clean(fam.get("family_source")) or "",
            normalize_query_text(fam.get("family_id")),
        )
        if key in keys or (not keys and normalize_query_text(fam.get("family_id")) in norm_ids):
            return True
    return False


def _panel_term_matches(gene, resolved):
    target = normalize_query_text(resolved.get("value"))
    for pan in gene.get("panels") or []:
        if normalize_query_text(pan.get("panel_id")) == target:
            return True
    return False


def evaluate_search_query(parsed, genes, *, models=None, max_results=DEFAULT_MAX_SEARCH_RESULTS,
                          vocabulary=None, index=None):
    """Evaluate a parsed structured query against genes.

    Semantics (documented in ``docs/gene_search.md``):
      * terms inside an AND-group must all match; OR-separated groups are
        alternatives (OR has lower precedence);
      * free-text terms use :func:`search_genes` disambiguation; ambiguous or
        unknown facet values return explicit ``ambiguous``/``invalid_query``
        results with candidates instead of silent matches;
      * ``model:``/``method:`` facets restrict the active model/method sets;
        threshold and ``direction:`` terms are satisfied when at least one
        active model/method record satisfies them; ``direction:none`` matches
        genes with no active DE record carrying a finite log2FC;
      * ``consensus:`` terms are evaluated per active model's consensus record;
        ``consensus:>=k/N`` requires ``n_methods_available == N`` and
        ``n_methods_significant >= k``; ``consensus:<status>`` matches the
        exact consensus_status.
    """
    genes_map = _genes_as_mapping(genes)
    raw_query = parsed.get("query") if isinstance(parsed, dict) else ""
    result = {
        "query": "" if raw_query is None else str(raw_query),
        "normalized_query": normalize_query_text(raw_query),
        "status": "not_found",
        "message": "",
        "matches": [],
        "total_matches": 0,
        "shown_matches": 0,
        "truncated": False,
        "max_results": max_results,
        "match_type": "structured_query",
        "candidates": [],
        "parsed": parsed,
    }
    if not isinstance(parsed, dict):
        result.update({"status": "invalid_query", "message": "parsed query is not a mapping"})
        return result
    if parsed.get("status") == "empty_query":
        result.update({"status": "empty_query", "message": parsed.get("message") or "empty query"})
        return result
    if parsed.get("status") == "invalid_query":
        result.update({
            "status": "invalid_query",
            "message": parsed.get("message") or "invalid query",
            "candidates": list(parsed.get("candidates") or []),
        })
        return result
    vocab = vocabulary if isinstance(vocabulary, dict) else _search_vocabulary(genes_map, models=models)
    index = index if isinstance(index, dict) else build_gene_search_index(genes_map)

    # Resolve all facet terms globally so ambiguity/unknown values are never
    # silently interpreted per-gene.
    resolved_terms = []  # parallel groups -> terms with resolved
    model_slugs = []
    method_keys = []
    for group in parsed.get("groups") or []:
        out_terms = []
        for term in group:
            kind = term.get("kind")
            if kind == "facet":
                facet = term.get("facet")
                res = _resolve_facet_term(term, vocab)
                if res["status"] == "ambiguous":
                    result.update({
                        "status": "ambiguous",
                        "message": (
                            f"Ambiguous {facet} value {term.get('raw_value')!r}; "
                            "choose one of the candidates."
                        ),
                        "candidates": res.get("candidates") or [],
                    })
                    return result
                if res["status"] == "invalid":
                    available = res.get("candidates") or []
                    hint = ""
                    if available:
                        hint = " Available: " + ", ".join(
                            str(c.get("value")) for c in available[:10]
                        )
                    result.update({
                        "status": "invalid_query",
                        "message": (
                            f"Unknown {facet} value {term.get('raw_value')!r}."
                            + hint
                        ),
                        "candidates": available,
                    })
                    return result
                if facet == "model":
                    model_slugs.append(res["value"])
                elif facet == "method":
                    method_keys.append(res["value"])
                out_terms.append({"kind": "facet", "term": term, "resolved": res})
            elif kind == "free_text":
                res = _search_genes_indexed(term.get("raw"), genes_map, index)
                if res.get("status") == "ambiguous":
                    result.update({
                        "status": "ambiguous",
                        "message": (
                            f"Ambiguous free-text term {term.get('raw')!r}: "
                            f"{res.get('message') or 'choose a candidate'}"
                        ),
                        "candidates": [
                            dict(c, kind="gene") for c in (res.get("candidates") or [])
                        ],
                    })
                    return result
                out_terms.append({"kind": "free_text", "term": term, "result": res})
            else:
                out_terms.append({"kind": kind, "term": term})
        resolved_terms.append(out_terms)

    active_models = set(model_slugs) if model_slugs else None
    active_methods = set(method_keys) if method_keys else None

    def term_matches(entry, gid, gene):
        kind = entry.get("kind")
        term = entry.get("term") or {}
        if kind == "free_text":
            res = entry.get("result") or {}
            if res.get("status") == "found":
                return res.get("selected_gene_id") == gid
            return False
        if kind == "threshold":
            facet = term.get("facet")
            op = term.get("op")
            threshold = term.get("value")
            for _slug, rec in _gene_records(gene, active_models, active_methods):
                field = facet
                if facet == "abs_log2fc":
                    lfc = _num(rec.get("log2fc"))
                    if lfc is None:
                        continue
                    val = abs(lfc)
                elif facet == "log2fc":
                    val = _num(rec.get("log2fc"))
                elif facet == "stat":
                    val = _num(rec.get("statistic"))
                else:
                    val = _num(rec.get(field))
                if _compare_values(val, op, threshold):
                    return True
            return False
        if kind == "facet":
            facet = term.get("facet")
            resolved = entry.get("resolved") or {}
            if facet == "model":
                slug = resolved.get("value")
                entry_md = _gene_model_data(gene).get(slug)
                return bool(entry_md and (entry_md.get("de") or []))
            if facet == "method":
                mk = resolved.get("value")
                for _slug, rec in _gene_records(gene, active_models, None):
                    if rec.get("method_key") == mk:
                        return True
                return False
            if facet == "direction":
                wanted = resolved.get("value")
                if wanted == "none":
                    for _slug, rec in _gene_records(gene, active_models, active_methods):
                        if _record_direction(rec) is not None:
                            return False
                    return True
                for _slug, rec in _gene_records(gene, active_models, active_methods):
                    if _record_direction(rec) == wanted:
                        return True
                return False
            if facet == "consensus":
                wanted = resolved.get("value")
                md = _gene_model_data(gene)
                for slug, entry_md in md.items():
                    if active_models is not None and slug not in active_models:
                        continue
                    cons = (entry_md or {}).get("consensus")
                    if isinstance(cons, dict) and (
                        normalize_query_text(cons.get("consensus_status")) == wanted
                    ):
                        return True
                return False
            if facet in ("family", "orthogroup"):
                return _family_term_matches(gene, resolved)
            if facet == "family_source":
                target = resolved.get("norm")
                for fam in gene.get("families") or []:
                    if normalize_query_text(fam.get("family_source")) == target:
                        return True
                return False
            if facet == "panel":
                return _panel_term_matches(gene, resolved)
            return False
        if kind == "consensus_threshold":
            op = term.get("op")
            k = term.get("k")
            n_req = term.get("n")
            md = _gene_model_data(gene)
            for slug, entry_md in md.items():
                if active_models is not None and slug not in active_models:
                    continue
                cons = (entry_md or {}).get("consensus")
                if not isinstance(cons, dict):
                    continue
                n_avail = _num(cons.get("n_methods_available"))
                n_sig = _num(cons.get("n_methods_significant"))
                if n_sig is None:
                    continue
                if n_req is not None:
                    if n_avail is None or int(n_avail) != int(n_req):
                        continue
                if _compare_values(n_sig, op, float(k)):
                    return True
            return False
        return False

    matched = []
    for gid in sorted(genes_map):
        gene = genes_map[gid]
        gene_match = False
        for group in resolved_terms:
            if all(term_matches(entry, gid, gene) for entry in group):
                gene_match = True
                break
        if gene_match:
            matched.append(gid)

    total = len(matched)
    limit = total if max_results is None else max(0, int(max_results))
    shown = matched[:limit]
    truncated = total > len(shown)
    if total:
        message = f"Matched {total} gene(s)"
        if truncated:
            message += f"; showing first {len(shown)} (cap {limit})"
        message += "."
        result.update({
            "status": "found",
            "message": message,
            "matches": shown,
        })
    else:
        result.update({
            "status": "not_found",
            "message": (
                "No genes match the structured query in the current experiment index. "
                "No record was synthesized."
            ),
        })
    result.update({
        "total_matches": total,
        "shown_matches": len(shown),
        "truncated": truncated,
        "max_results": limit,
        "active_models": sorted(active_models) if active_models is not None else None,
        "active_methods": sorted(active_methods) if active_methods is not None else None,
    })
    return result


def search_genes_structured(query, genes, *, models=None,
                            max_results=DEFAULT_MAX_SEARCH_RESULTS,
                            vocabulary=None, index=None):
    """Parse and evaluate a structured/faceted query (see docs/gene_search.md)."""
    parsed = parse_search_query(query)
    return evaluate_search_query(
        parsed, genes, models=models, max_results=max_results,
        vocabulary=vocabulary, index=index,
    )


# ---- Bulk search helpers ----------------------------------------------------
def bulk_input_tokens(raw):
    """Split pasted/uploaded bulk input on whitespace and commas."""
    if raw is None:
        return []
    if isinstance(raw, (list, tuple)):
        tokens = []
        for item in raw:
            tokens.extend(str(item).strip().split())
        return [t for t in tokens if t]
    text = str(raw)
    return [tok for tok in re.split(r"[\s,]+", text.strip()) if tok]


def bulk_search_genes(raw_input, genes, *, models=None,
                      max_items=DEFAULT_MAX_BULK_ITEMS,
                      max_candidates=DEFAULT_MAX_BULK_CANDIDATES,
                      index=None):
    """Resolve a bulk list of IDs/symbols/aliases/Entrez with explicit statuses."""
    genes_map = _genes_as_mapping(genes)
    tokens = bulk_input_tokens(raw_input)
    max_items = int(max_items) if max_items is not None else len(tokens)
    max_items = max(0, max_items)
    max_candidates = int(max_candidates) if max_candidates is not None else 0
    result = {
        "status": "empty_query" if not tokens else "ok",
        "message": "",
        "inputs_total": len(tokens),
        "inputs_processed": 0,
        "omitted": 0,
        "truncated": False,
        "max_items": max_items,
        "max_candidates_per_item": max(0, max_candidates),
        "rows": [],
        "summary": {
            "total_inputs": len(tokens),
            "processed_inputs": 0,
            "omitted_inputs": 0,
            "mapped": 0,
            "unmapped": 0,
            "ambiguous": 0,
            "duplicate": 0,
            "empty": 0,
        },
    }
    if not tokens:
        result["message"] = "Enter or upload a gene list (IDs/symbols/aliases/Entrez)."
        return result
    index = index if isinstance(index, dict) else build_gene_search_index(genes_map)
    kept = tokens[:max_items]
    omitted = max(0, len(tokens) - len(kept))
    seen = {}
    rows = []
    summary = result["summary"]
    for pos, token in enumerate(kept, start=1):
        norm = normalize_query_text(token)
        if not norm:
            rows.append({
                "input_index": pos, "input": token, "normalized_input": norm,
                "status": "empty", "gene_id": None, "symbol": None,
                "biotype": None, "description": None, "match_field": None,
                "matched_value": None, "match_type": None, "duplicate_of": None,
                "candidates": [], "candidates_total": 0,
                "candidates_truncated": False, "message": "empty input token",
            })
            summary["empty"] += 1
            continue
        if norm in seen:
            first = seen[norm]
            row = dict(first)
            row.update({
                "input_index": pos,
                "input": token,
                "normalized_input": norm,
                "status": "duplicate",
                "duplicate_of": first["input_index"],
                "candidates": list(first.get("candidates") or []),
                "message": f"Duplicate of input #{first['input_index']}.",
            })
            rows.append(row)
            summary["duplicate"] += 1
            continue
        res = _search_genes_indexed(token, genes_map, index)
        row = {
            "input_index": pos,
            "input": token,
            "normalized_input": norm,
            "status": "unmapped",
            "gene_id": None,
            "symbol": None,
            "biotype": None,
            "description": None,
            "match_field": None,
            "matched_value": None,
            "match_type": None,
            "duplicate_of": None,
            "candidates": [],
            "candidates_total": 0,
            "candidates_truncated": False,
            "message": res.get("message") or "",
        }
        if res.get("status") == "found":
            row.update({
                "status": "mapped",
                "gene_id": res.get("selected_gene_id"),
                "match_type": res.get("match_type"),
            })
            c = (res.get("candidates") or [{}])[0]
            row.update({
                "symbol": c.get("symbol"),
                "biotype": c.get("biotype"),
                "description": c.get("description"),
                "match_field": c.get("match_field"),
                "matched_value": c.get("matched_value"),
            })
            summary["mapped"] += 1
        elif res.get("status") == "ambiguous":
            cands = list(res.get("candidates") or [])
            total_c = len(cands)
            shown = cands[:max_candidates] if max_candidates else []
            row.update({
                "status": "ambiguous",
                "candidates": shown,
                "candidates_total": total_c,
                "candidates_truncated": total_c > len(shown),
                "message": res.get("message") or "",
            })
            summary["ambiguous"] += 1
        elif res.get("status") == "empty_query":
            row["status"] = "empty"
            summary["empty"] += 1
        else:
            summary["unmapped"] += 1
        seen[norm] = row
        rows.append(row)
    result.update({
        "inputs_processed": len(rows),
        "omitted": omitted,
        "truncated": omitted > 0,
        "rows": rows,
    })
    summary["processed_inputs"] = len(rows)
    summary["omitted_inputs"] = omitted
    msg = (
        f"Processed {len(rows)} input(s): {summary['mapped']} mapped, "
        f"{summary['unmapped']} unmapped, {summary['ambiguous']} ambiguous, "
        f"{summary['duplicate']} duplicate(s)"
    )
    if omitted:
        msg += f"; {omitted} input(s) omitted by cap max_bulk_items={max_items}"
    result["message"] = msg + "."
    return result


def format_bulk_results_tsv(result):
    """Format bulk search rows as TSV (same columns as UI export)."""
    def clean(value):
        if value is None:
            return ""
        if isinstance(value, bool):
            return "TRUE" if value else "FALSE"
        return str(value).replace("\t", " ").replace("\r", " ").replace("\n", " ")

    lines = ["\t".join(_BULK_TSV_COLUMNS)]
    for row in (result or {}).get("rows") or []:
        candidates = row.get("candidates") or []
        cand_ids = ";".join(
            str(c.get("gene_id")) for c in candidates if c.get("gene_id")
        )
        cand_json = json.dumps(candidates, ensure_ascii=False, separators=(",", ":"),
                               allow_nan=False)
        values = [
            row.get("input"), row.get("status"), row.get("gene_id"),
            row.get("symbol"), row.get("biotype"), row.get("description"),
            row.get("match_field"), row.get("matched_value"), row.get("match_type"),
            row.get("duplicate_of"), row.get("candidates_total"),
            row.get("candidates_truncated"), cand_ids, cand_json, row.get("message"),
        ]
        lines.append("\t".join(clean(v) for v in values))
    return "\n".join(lines) + "\n"


def format_gene_selection_tsv(genes, gene_ids):
    """Format selected genes as TSV (gene_id first; used by --genes-file)."""
    genes_map = _genes_as_mapping(genes)
    seen = set()
    ordered = []
    for gid in gene_ids or []:
        gid_s = "" if gid is None else str(gid).strip()
        if not gid_s or gid_s in seen or gid_s not in genes_map:
            continue
        seen.add(gid_s)
        ordered.append(gid_s)

    def clean(value):
        if value is None:
            return ""
        return str(value).replace("\t", " ").replace("\r", " ").replace("\n", " ")

    lines = ["\t".join(GENE_SELECTION_COLUMNS)]
    for gid in ordered:
        gene = genes_map[gid]
        aliases = gene.get("aliases") or []
        if not isinstance(aliases, (list, tuple)):
            aliases = [aliases]
        lines.append("\t".join(clean(v) for v in [
            gid, gene.get("symbol"), gene.get("biotype"),
            gene.get("description"), gene.get("entrez"), ";".join(str(a) for a in aliases),
        ]))
    return "\n".join(lines) + "\n"


def format_gene_selection_ids(gene_ids):
    """One selected gene ID per line (deduplicated, input order)."""
    seen = set()
    lines = []
    for gid in gene_ids or []:
        gid_s = "" if gid is None else str(gid).strip()
        if not gid_s or gid_s in seen:
            continue
        seen.add(gid_s)
        lines.append(gid_s)
    return ("\n".join(lines) + "\n") if lines else ""


def gene_selection_panel_command(*, selection_filename="gene_lookup_selection.tsv",
                                 results_dir="results", config="config/config.yaml",
                                 out_dir="results/gene_panels_custom", panel="custom"):
    """Reproducible bin/rtrans-gene-panel command for selected genes."""
    return (
        f"python bin/rtrans-gene-panel --results {results_dir} "
        f"--config {config} --out {out_dir} --panel {panel} "
        f"--genes-file {selection_filename}"
    )


# ---------------------------------------------------------------------------
# HTML rendering
# ---------------------------------------------------------------------------
def _html_escape(value):
    return _core_html_escape(value, na="", quote=True)


def _data_json_for_script(data):
    text = json.dumps(data, ensure_ascii=False, separators=(",", ":"),
                      allow_nan=False)
    return (
        text.replace("</", "<\\/")
        .replace("\u2028", "\\u2028")
        .replace("\u2029", "\\u2029")
    )


def _compressed_data_for_html(data):
    """Gzip+base64 encode the embedded lookup data for a manageable offline HTML."""
    raw = json.dumps(
        data, ensure_ascii=False, separators=(",", ":"), allow_nan=False
    ).encode("utf-8")
    return base64.b64encode(gzip.compress(raw, compresslevel=6)).decode("ascii")


# ---------------------------------------------------------------------------
# Compact/lazy embedded payload for the offline HTML
# ---------------------------------------------------------------------------
# Large studies can produce >1 GB of gene_lookup_data.json (one DE record per
# gene x model x method).  Embedding that as one JSON string cannot be decoded
# in browsers: Chromium/V8 rejects strings above ~512 MiB, which surfaced as a
# misleading "TypeError: Failed to fetch" from Response.text().  The offline
# HTML therefore embeds:
#   * a lightweight catalogue (annotation/search fields + per-gene DE model
#     bitmask) as the main payload, and
#   * compact, gzip+base64 gene-detail chunks (contiguous gene ranges) that
#     are decoded on demand when a gene is opened.
# Exact numeric values remain in gene_lookup_data.json and the TSV files; the
# embedded HTML view keeps 6 significant digits (more than the UI displays).
_EMBEDDED_CHUNK_GENES = 1500
_EMBEDDED_SIG_DIGITS = 6


def _round_sig(value, digits=_EMBEDDED_SIG_DIGITS):
    if value is None or isinstance(value, bool):
        return value
    if isinstance(value, (int, float)):
        f = float(value)
        if not math.isfinite(f):
            return None
        if f == 0:
            return 0
        return round(f, digits - 1 - int(math.floor(math.log10(abs(f)))))
    return value


def _direction_from_lfc(lfc):
    if lfc is None or isinstance(lfc, bool) or not isinstance(lfc, (int, float)):
        return None
    if not math.isfinite(float(lfc)):
        return None
    if lfc > 0:
        return "up"
    if lfc < 0:
        return "down"
    return "zero"


def _compact_string_fields(rows, fields, sid):
    """Encode string fields as constants or per-row arrays of string-table ids."""
    const = {}
    arrays = {}
    for field in fields:
        vals = [r.get(field) for r in rows]
        if all(v == vals[0] for v in vals):
            const[field] = None if vals[0] is None else sid(vals[0])
        else:
            arrays[field] = [None if v is None else sid(v) for v in vals]
    return const, arrays


def _compact_gene_chunks(data, chunk_size=None):
    """Build the lightweight catalogue and compact per-gene detail chunks."""
    if chunk_size is None:
        chunk_size = _EMBEDDED_CHUNK_GENES
    chunk_size = int(chunk_size)
    genes = data.get("genes") or []
    models = data.get("models") or []
    model_slugs = [m.get("slug") for m in models if m.get("slug")]
    model_idx_by_slug = {slug: i for i, slug in enumerate(model_slugs)}
    method_key_set = set()
    for gene in genes:
        for entry in (gene.get("model_data") or {}).values():
            for rec in (entry or {}).get("de") or []:
                mk = rec.get("method_key")
                if mk:
                    method_key_set.add(str(mk))
    method_keys = sorted(method_key_set)
    method_idx_by_key = {key: i for i, key in enumerate(method_keys)}
    consensus_statuses = list(CONSENSUS_SEARCH_STATUSES)
    cons_status_idx = {s: i for i, s in enumerate(consensus_statuses)}

    def _search_facets_for_gene(gene):
        de_rows = []
        cons_rows = []
        for slug, entry in (gene.get("model_data") or {}).items():
            mi = model_idx_by_slug.get(slug)
            if mi is None:
                continue
            for rec in (entry or {}).get("de") or []:
                mk = rec.get("method_key")
                ki = method_idx_by_key.get(str(mk)) if mk is not None else None
                if ki is None:
                    continue
                de_rows.append([
                    mi, ki,
                    _round_sig(_num(rec.get("log2fc"))),
                    _round_sig(_num(rec.get("padj"))),
                    _round_sig(_num(rec.get("pvalue"))),
                    _round_sig(_num(rec.get("statistic"))),
                ])
            cons = (entry or {}).get("consensus")
            if isinstance(cons, dict):
                status = normalize_query_text(cons.get("consensus_status"))
                si = cons_status_idx.get(status)
                if si is None:
                    consensus_statuses.append(status)
                    si = len(consensus_statuses) - 1
                    cons_status_idx[status] = si
                cons_rows.append([
                    mi, si,
                    _num(cons.get("n_methods_available")),
                    _num(cons.get("n_methods_significant")),
                ])
        if not de_rows and not cons_rows:
            return None
        out = {}
        if de_rows:
            out["d"] = de_rows
        if cons_rows:
            out["c"] = cons_rows
        return out

    main = {k: v for k, v in data.items() if k != "genes"}
    main["_embedded_model_data_format"] = "chunked-compact-v1"
    main["_gene_chunk_size"] = int(chunk_size)
    main["_gene_chunk_count"] = (len(genes) + int(chunk_size) - 1) // int(chunk_size)
    main["_embedded_numeric_significant_digits"] = _EMBEDDED_SIG_DIGITS
    main["_gene_chunks_are_rounded"] = True
    main["_exact_data_file"] = "gene_lookup_data.json"
    main["_search_index_meta"] = {
        "format": "compact-facets-v1",
        "model_slugs": list(model_slugs),
        "method_keys": list(method_keys),
        "consensus_statuses": consensus_statuses,
        "numeric_values_rounded": True,
        "significant_digits": int(_EMBEDDED_SIG_DIGITS),
    }

    catalog = []
    chunks = []
    for start in range(0, len(genes), int(chunk_size)):
        chunk_genes = genes[start:start + int(chunk_size)]
        strings = []
        smap = {}

        def sid(v):
            if v is None:
                return None
            s = str(v)
            idx = smap.get(s)
            if idx is None:
                idx = len(strings)
                strings.append(s)
                smap[s] = idx
            return idx

        models_out = {}
        for slug in model_slugs:
            de_groups = {}
            expr_rows = []
            dis_rows = {"g": [], "a": [], "b": [], "la": [], "lb": [], "f": []}
            for li, gene in enumerate(chunk_genes):
                md = (gene.get("model_data") or {}).get(slug)
                if not md:
                    continue
                for rec in md.get("de") or []:
                    mk = rec.get("method_key")
                    if mk not in de_groups:
                        de_groups[mk] = {
                            "idx": [], "lfc": [], "padj": [], "pvalue": [],
                            "statistic": [], "logcpm": [], "lfc_se": [],
                            "ci_low": [], "ci_high": [], "recs": [],
                        }
                    grp = de_groups[mk]
                    grp["idx"].append(li)
                    grp["lfc"].append(_round_sig(rec.get("log2fc")))
                    grp["padj"].append(_round_sig(rec.get("padj")))
                    grp["pvalue"].append(_round_sig(rec.get("pvalue")))
                    grp["statistic"].append(_round_sig(rec.get("statistic")))
                    grp["logcpm"].append(_round_sig(rec.get("logcpm")))
                    grp["lfc_se"].append(_round_sig(rec.get("lfc_se")))
                    grp["ci_low"].append(_round_sig(rec.get("lfc_ci_low")))
                    grp["ci_high"].append(_round_sig(rec.get("lfc_ci_high")))
                    grp["recs"].append(rec)
                ex = md.get("expression")
                if ex is not None:
                    expr_rows.append((li, ex))
                for dis in md.get("disagreements") or []:
                    dis_rows["g"].append(li)
                    dis_rows["a"].append(sid(dis.get("method_key_a")))
                    dis_rows["b"].append(sid(dis.get("method_key_b")))
                    dis_rows["la"].append(_round_sig(dis.get("lfc_a")))
                    dis_rows["lb"].append(_round_sig(dis.get("lfc_b")))
                    flags = 0
                    if dis.get("exceeds_lfc_cutoff"):
                        flags |= 1
                    if dis.get("significant_a"):
                        flags |= 2
                    if dis.get("significant_b"):
                        flags |= 4
                    if dis.get("both_significant"):
                        flags |= 8
                    dis_rows["f"].append(flags)

            model_out = {}
            if de_groups:
                de_out = {}
                for mk, grp in de_groups.items():
                    recs = grp["recs"]
                    rec_out = {
                        "g": grp["idx"],
                        "l": grp["lfc"],
                        "q": grp["padj"],
                    }
                    for out_key, grp_key in (
                        ("p", "pvalue"), ("s", "statistic"), ("m", "logcpm"),
                        ("se", "lfc_se"), ("cl", "ci_low"), ("ch", "ci_high"),
                    ):
                        vals = grp[grp_key]
                        if any(v is not None for v in vals):
                            rec_out[out_key] = vals
                    # Direction is deterministic from log2fc in gene_lookup;
                    # keep explicit overrides only if a future source differs.
                    overrides = {}
                    for pos, rec in enumerate(recs):
                        expected = _direction_from_lfc(rec.get("log2fc"))
                        if rec.get("direction") != expected:
                            overrides[str(pos)] = rec.get("direction")
                    if overrides:
                        rec_out["o"] = overrides
                    const, arrays = _compact_string_fields(
                        recs,
                        ("model_class", "significance_status", "status", "reason",
                         "statistic_label", "ci_method", "ci_status"),
                        sid,
                    )
                    rec_out["c"] = const
                    if arrays:
                        rec_out["v"] = arrays
                    de_out[mk] = rec_out
                model_out["d"] = de_out

            if expr_rows:
                ex_out = {
                    "g": [li for li, _ex in expr_rows],
                    "v": [
                        [
                            _ex.get("n_samples"),
                            _ex.get("n_finite"),
                            _round_sig(_ex.get("mean_cpm")),
                            _round_sig(_ex.get("median_cpm")),
                            _round_sig(_ex.get("min_cpm")),
                            _round_sig(_ex.get("max_cpm")),
                            _round_sig(_ex.get("mean_log2cpm")),
                        ]
                        for _li, _ex in expr_rows
                    ],
                }
                const, arrays = _compact_string_fields(
                    [ex for _li, ex in expr_rows], ("status", "reason"), sid
                )
                ex_out["c"] = const
                if arrays:
                    ex_out["v2"] = arrays
                sl_vals = [bool(ex.get("sample_level_embedded")) for _li, ex in expr_rows]
                if all(v == sl_vals[0] for v in sl_vals):
                    ex_out["sl"] = sl_vals[0]
                else:
                    ex_out["sl"] = sl_vals
                se = []
                for pos, (_li, ex) in enumerate(expr_rows):
                    sample_expr = ex.get("sample_expression")
                    if isinstance(sample_expr, dict):
                        cpm = [
                            _round_sig(v) if v is not None else None
                            for v in (sample_expr.get("cpm") or [])
                        ]
                        log2cpm = [
                            _round_sig(v) if v is not None else None
                            for v in (sample_expr.get("log2cpm") or [])
                        ]
                        se.append([pos, cpm, log2cpm])
                if se:
                    ex_out["se"] = se
                model_out["e"] = ex_out

            if dis_rows["g"]:
                model_out["x"] = dis_rows

            if model_out:
                models_out[slug] = model_out

        chunks.append({"format": "gene-detail-chunk-v1", "s": strings, "m": models_out})

        for gene in chunk_genes:
            md = gene.get("model_data") or {}
            mask = "".join(
                "1" if ((md.get(slug) or {}).get("de") or []) else "0"
                for slug in model_slugs
            )
            item = {k: v for k, v in gene.items() if k != "model_data"}
            item["_de_mask"] = mask
            sf = _search_facets_for_gene(gene)
            if sf:
                item["_sf"] = sf
            catalog.append(item)

    main["genes"] = catalog
    return main, chunks


def render_gene_lookup_html(data, manifest, max_static_rows=DEFAULT_MAX_STATIC_TABLE_ROWS,
                            out_dir=None, split_files=False, locale=None):
    """Render a self-contained offline HTML page (inline CSS/JS, no CDN).

    ``split_files=True`` writes the gzip+base64 embedded payload and per-gene
    detail chunks to separate ``.js`` files (loaded via relative classic
    ``<script src>`` so file:// still works) instead of inlining them in HTML.
    """
    locale = normalize_locale(locale)
    genes = data.get("genes") or []
    org = data.get("organism") or {}
    org_label = org.get("name") or org.get("profile_key") or org.get("code") or "unknown organism"
    status = manifest.get("status", "unknown")
    sources = manifest.get("source_files") or []
    static_genes = genes[:max_static_rows] if max_static_rows else []
    truncated = len(genes) > len(static_genes)
    warnings = manifest.get("warnings") or []

    def link_html(link):
        label = _html_escape(link.get("label") or link.get("resource"))
        if link.get("status") == "available" and link.get("url"):
            url = _html_escape(link["url"])
            return (
                f'<a href="{url}" target="_blank" rel="noopener noreferrer">{label}</a>'
                f' <span class="status ok">available</span>'
                f' <span class="hint">{_html_escape(link.get("reason"))}</span>'
            )
        return (
            f'<span>{label}</span> <span class="status na">unavailable</span>'
            f' <span class="hint">{_html_escape(link.get("reason"))}</span>'
        )

    model_rows = []
    for m in data.get("models") or []:
        report_bit = (
            f'<a href="{_html_escape(m["report"]["url"])}">model report</a>'
            if m.get("report", {}).get("exists")
            else f'<span class="status na">model report not available</span> '
                 f'<span class="hint">{_html_escape(m.get("report", {}).get("status"))}</span>'
        )
        manifest_bit = (
            f'<a href="{_html_escape(m["manifest"]["url"])}">manifest</a>'
            if m.get("manifest", {}).get("exists")
            else '<span class="status na">manifest missing</span>'
        )
        model_rows.append(
            "<li>"
            f"<strong>{_html_escape(m.get('name'))}</strong> "
            f"(<code>{_html_escape(m.get('slug'))}</code>) — "
            f"{_html_escape(m.get('model_class'))}; {report_bit}; {manifest_bit}"
            "</li>"
        )
    if not model_rows:
        model_rows.append(f"<li>{_html_escape(_tr(locale, 'gl.no_models'))}</li>")

    source_rows = "".join(
        "<tr>"
        f"<td>{_html_escape(s.get('role'))}</td>"
        f"<td><code>{_html_escape(s.get('path'))}</code></td>"
        f"<td>{_html_escape(s.get('status'))}</td>"
        f"<td>{_html_escape(s.get('reason') or '')}</td>"
        "</tr>"
        for s in sources
    )
    warning_rows = "".join(
        "<li>"
        f"<strong>{_html_escape(w.get('code'))}</strong> "
        f"({_html_escape(w.get('target'))}): {_html_escape(w.get('message'))}"
        "</li>"
        for w in warnings
    )

    static_header = (
        "<tr>"
        f"<th scope=\"col\">{_html_escape(_tr(locale, 'gl.gene_id'))}</th>"
        f"<th scope=\"col\">{_html_escape(_tr(locale, 'gl.symbol'))}</th>"
        f"<th scope=\"col\">{_html_escape(_tr(locale, 'gl.biotype'))}</th>"
        f"<th scope=\"col\">{_html_escape(_tr(locale, 'gl.description'))}</th>"
        f"<th scope=\"col\">{_html_escape(_tr(locale, 'gl.models_with_de'))}</th></tr>"
    )
    static_rows = []
    for g in static_genes:
        model_names = [
            slug for slug, md in sorted((g.get("model_data") or {}).items())
            if md.get("de")
        ]
        static_rows.append(
            "<tr>"
            f"<td><code>{_html_escape(g.get('gene_id'))}</code></td>"
            f"<td>{_html_escape(g.get('symbol') or 'NA')}</td>"
            f"<td>{_html_escape(g.get('biotype') or 'NA')}</td>"
            f"<td>{_html_escape(g.get('description') or 'NA')}</td>"
            f"<td>{_html_escape(', '.join(model_names) if model_names else 'none')}</td>"
            "</tr>"
        )
    if not static_rows:
        static_rows.append(
            f'<tr><td colspan="5">{_html_escape(_tr(locale, "gl.no_genes"))}</td></tr>'
        )
    static_note = (
        _tr(locale, "gl.static_note_truncated",
            shown=len(static_genes), total=len(genes))
        .replace("gene_index.tsv", '<a href="gene_index.tsv">gene_index.tsv</a>')
        if truncated
        else _tr(locale, "gl.static_note_all", total=len(genes))
    )

    families_meta = data.get("families") if isinstance(data.get("families"), dict) else {}
    fam_status = str(families_meta.get("status") or "not available")
    fam_manifest = families_meta.get("manifest_file")
    fam_available = bool(re.match(r"^(ok|partial)\b", fam_status))
    static_family_rows = []
    if fam_available:
        for g in static_genes:
            for fam in g.get("families") or []:
                if not isinstance(fam, dict):
                    continue
                anchor = str(fam.get("anchor") or "")
                fam_name = fam.get("family_name") or "NA"
                fam_link = (
                    f'<a href="../index.html#{_html_escape(anchor)}">'
                    f'{_html_escape(fam_name)}</a>'
                    if anchor else _html_escape(fam_name)
                )
                static_family_rows.append(
                    "<tr>"
                    f"<td><code>{_html_escape(g.get('gene_id'))}</code></td>"
                    f"<td>{_html_escape(g.get('symbol') or 'NA')}</td>"
                    f"<td>{_html_escape(fam.get('family_source') or 'NA')}</td>"
                    f"<td>{fam_link}</td>"
                    f"<td><code>{_html_escape(fam.get('family_id') or 'NA')}</code></td>"
                    f"<td>{_html_escape(fam.get('family_source_version') or 'NA')}</td>"
                    "</tr>"
                )
    if not fam_available:
        static_families_html = (
            f"<details><summary>{_html_escape(_tr(locale, 'gl.families_unavailable'))}</summary>"
            f'<p class="missing">{_html_escape(fam_status)}</p>'
            + (
                f'<p class="hint">{_html_escape(_tr(locale, "gl.manifest"))}: '
                f'<code>{_html_escape(fam_manifest)}</code></p>'
                if fam_manifest else ""
            )
            + "</details>"
        )
    elif static_family_rows:
        static_families_html = (
            "<details open><summary>"
            f"{_html_escape(_tr(locale, 'gl.families'))}: "
            f"{len(static_family_rows)}"
            "</summary>"
            '<div class="table-wrap"><table><caption>'
            f"{_html_escape(_tr(locale, 'gl.families'))} "
            "(gene_families.tsv)</caption>"
            f'<thead><tr><th scope="col">{_html_escape(_tr(locale, "gl.gene_id"))}</th>'
            f'<th scope="col">{_html_escape(_tr(locale, "gl.symbol"))}</th>'
            f'<th scope="col">{_html_escape(_tr(locale, "gl.role"))}</th>'
            f'<th scope="col">{_html_escape(_tr(locale, "gl.description"))}</th>'
            f'<th scope="col">id</th><th scope="col">version</th>'
            f'</tr></thead><tbody>{"".join(static_family_rows)}</tbody></table></div>'
            "</details>"
        )
    else:
        static_families_html = (
            f"<details><summary>{_html_escape(_tr(locale, 'gl.families'))}</summary>"
            f'<p class="hint">{_html_escape(_tr(locale, "gl.families_no_members", status=fam_status))}'
            "</p></details>"
        )

    panels_meta = data.get("panels") if isinstance(data.get("panels"), dict) else {}
    pan_status = str(panels_meta.get("status") or "not available")
    pan_manifest = panels_meta.get("manifest_file")
    pan_available = bool(re.match(r"^(ok|partial)\b", pan_status))
    static_panel_rows = []
    if pan_available:
        for g in static_genes:
            for pan in g.get("panels") or []:
                if not isinstance(pan, dict):
                    continue
                static_panel_rows.append(
                    "<tr>"
                    f"<td><code>{_html_escape(g.get('gene_id'))}</code></td>"
                    f"<td>{_html_escape(g.get('symbol') or 'NA')}</td>"
                    f"<td>{_html_escape(pan.get('panel_label') or pan.get('panel_id') or 'NA')}"
                    f" <code>{_html_escape(pan.get('panel_id') or 'NA')}</code></td>"
                    f"<td>{_html_escape(pan.get('panel_categories') or 'NA')}</td>"
                    f"<td>{_html_escape(pan.get('matched_by') or 'NA')}</td>"
                    f"<td><code>{_html_escape(pan.get('source_file') or 'NA')}</code></td>"
                    "</tr>"
                )
    if not pan_available:
        static_panels_html = (
            f"<details><summary>{_html_escape(_tr(locale, 'gl.panels_unavailable'))}</summary>"
            f'<p class="missing">{_html_escape(pan_status)}</p>'
            + (
                f'<p class="hint">{_html_escape(_tr(locale, "gl.manifest"))}: '
                f'<code>{_html_escape(pan_manifest)}</code></p>'
                if pan_manifest else ""
            )
            + "</details>"
        )
    elif static_panel_rows:
        static_panels_html = (
            "<details open><summary>"
            f"{_html_escape(_tr(locale, 'gl.panels'))}: {len(static_panel_rows)}"
            "</summary>"
            '<div class="table-wrap"><table><caption>'
            f"{_html_escape(_tr(locale, 'gl.panels'))} "
            "(gene_panel_membership.tsv)</caption>"
            f'<thead><tr><th scope="col">{_html_escape(_tr(locale, "gl.gene_id"))}</th>'
            f'<th scope="col">{_html_escape(_tr(locale, "gl.symbol"))}</th>'
            f'<th scope="col">{_html_escape(_tr(locale, "gl.panel"))}</th>'
            f'<th scope="col">{_html_escape(_tr(locale, "gl.panel_categories"))}</th>'
            f'<th scope="col">{_html_escape(_tr(locale, "gl.matched_by"))}</th>'
            f'<th scope="col">{_html_escape(_tr(locale, "gl.source_file"))}</th>'
            f'</tr></thead><tbody>{"".join(static_panel_rows)}</tbody></table></div>'
            "</details>"
        )
    else:
        static_panels_html = (
            f"<details><summary>{_html_escape(_tr(locale, 'gl.panels'))}</summary>"
            f'<p class="hint">{_html_escape(_tr(locale, "gl.panels_no_members", status=pan_status))}'
            "</p></details>"
        )

    css = """
:root { color-scheme: light dark; --fg:#1b1f23; --bg:#ffffff; --muted:#5a6672;
  --border:#d0d7de; --accent:#0969da; --bad:#b42318; --ok:#1a7f37; --warn:#9a6700; }
@media (prefers-color-scheme: dark) {
  :root { --fg:#e6edf3; --bg:#0d1117; --muted:#9da7b3; --border:#30363d;
    --accent:#58a6ff; --bad:#ff7b72; --ok:#3fb950; --warn:#d29922; }
}
* { box-sizing: border-box; }
body { margin: 0; padding: 1rem; font-family: system-ui, -apple-system, "Segoe UI", Roboto, sans-serif;
  line-height: 1.45; color: var(--fg); background: var(--bg); }
header, main, section { max-width: 1200px; margin: 0 auto; }
a { color: var(--accent); }
code, .mono { font-family: ui-monospace, SFMono-Regular, Consolas, monospace; font-size: 0.92em; }
.skip-link { position: absolute; left: -9999px; top: 0; background: var(--bg); padding: .5rem; }
.skip-link:focus { left: .5rem; z-index: 10; }
.search-bar { display: flex; flex-wrap: wrap; gap: .5rem; align-items: end; margin: 1rem 0; }
label { font-weight: 600; display: block; }
input[type="search"], select { padding: .45rem .6rem; font-size: 1rem; min-width: 18rem;
  border: 1px solid var(--border); border-radius: 6px; background: var(--bg); color: var(--fg); }
button { padding: .45rem .7rem; font-size: .95rem; border: 1px solid var(--border);
  border-radius: 6px; background: var(--bg); color: var(--fg); cursor: pointer; }
button:focus, input:focus, select:focus, a:focus { outline: 3px solid var(--accent); outline-offset: 2px; }
ul.results { list-style: none; padding: 0; margin: .5rem 0; border: 1px solid var(--border); border-radius: 6px; }
ul.results:empty { display: none; }
ul.results li { padding: .5rem .65rem; border-bottom: 1px solid var(--border); cursor: pointer; }
ul.results li:last-child { border-bottom: 0; }
ul.results li[aria-selected="true"] { background: color-mix(in srgb, var(--accent) 18%, transparent); }
.status { font-size: .8rem; padding: .1rem .35rem; border-radius: 999px; border: 1px solid var(--border); }
.status.ok { color: var(--ok); } .status.na { color: var(--bad); } .status.warn { color: var(--warn); }
.hint { color: var(--muted); font-size: .88rem; }
.badge { font-size: .78rem; padding: .1rem .4rem; border-radius: 4px; border: 1px solid var(--border); }
.badge.descriptive { color: var(--warn); } .badge.inferential { color: var(--ok); }
.message { margin: .5rem 0; min-height: 1.4em; }
.message.error { color: var(--bad); font-weight: 600; }
.card { border: 1px solid var(--border); border-radius: 8px; padding: .8rem 1rem; margin: 1rem 0; }
.table-wrap { overflow-x: auto; max-width: 100%; }
table { border-collapse: collapse; width: 100%; margin: .5rem 0 1rem; font-size: .92rem; }
th, td { border: 1px solid var(--border); padding: .35rem .5rem; text-align: left; vertical-align: top; }
th { font-weight: 600; }
.two-col { display: grid; grid-template-columns: repeat(auto-fit, minmax(280px, 1fr)); gap: 1rem; }
.missing { color: var(--bad); }
details { border: 1px solid var(--border); border-radius: 6px; padding: .5rem .7rem; margin: .6rem 0; }
summary { cursor: pointer; font-weight: 600; }
.table-controls { display: flex; flex-wrap: wrap; gap: .5rem .8rem; align-items: end; margin: .5rem 0; }
.table-controls label { display: flex; flex-direction: column; gap: .2rem; font-size: .88rem; }
.sort-button { padding: .1rem .3rem; border: 1px solid transparent; background: none; color: inherit;
  font: inherit; font-weight: 600; cursor: pointer; }
.sort-button:hover, .sort-button:focus { border-color: var(--border); }
th[aria-sort="ascending"] .sort-button::after { content: " ▲"; }
th[aria-sort="descending"] .sort-button::after { content: " ▼"; }
.nav-buttons { display: flex; gap: .5rem; flex-wrap: wrap; }
h1 { font-size: 1.6rem; } h2 { font-size: 1.25rem; } h3 { font-size: 1.05rem; }
.evidence-heatmap { width: 100%; border-collapse: collapse; font-size: .84rem; margin: .5rem 0 1rem; }
.evidence-heatmap th, .evidence-heatmap td { border: 1px solid var(--border); padding: .28rem .38rem; text-align: center; vertical-align: middle; }
.evidence-heatmap th[scope="row"] { text-align: left; white-space: nowrap; }
.hm-up { background: color-mix(in srgb, var(--ok) 26%, transparent); }
.hm-down { background: color-mix(in srgb, var(--bad) 26%, transparent); }
.hm-zero { background: color-mix(in srgb, var(--muted) 16%, transparent); }
.hm-desc { background: color-mix(in srgb, var(--warn) 18%, transparent); }
.hm-na { color: var(--muted); background: transparent; }
.evidence-visual { margin: .6rem 0 1rem; }
.evidence-visual figcaption { font-size: .88rem; color: var(--muted); margin-bottom: .25rem; }
.forest-svg { max-width: 100%; height: auto; display: block; border: 1px solid var(--border); border-radius: 6px; }
.forest-axis { stroke: var(--muted); stroke-width: 1; }
.forest-zero { stroke: var(--muted); stroke-width: 1; stroke-dasharray: 3 3; }
.forest-ci { stroke: var(--accent); stroke-width: 2; }
.forest-point { fill: var(--accent); }
.forest-point-noci { fill: var(--bg); stroke: var(--accent); stroke-width: 1.5; }
.forest-label { fill: var(--fg); font-size: 11px; }
.forest-na { fill: var(--muted); font-size: 10px; }
.provenance-list { margin: .3rem 0 .8rem; padding-left: 1.2rem; }
.provenance-list li { margin-bottom: .25rem; }
.bulk-input { width: 100%; min-height: 5.5rem; font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace;
  font-size: .86rem; padding: .35rem; border: 1px solid var(--border); border-radius: 4px; }
.bulk-controls { display: flex; flex-wrap: wrap; gap: .5rem .8rem; align-items: end; margin: .5rem 0; }
.bulk-controls label { display: flex; flex-direction: column; gap: .2rem; font-size: .88rem; }
.selection-panel { border: 1px solid var(--border); border-radius: 6px; padding: .55rem .7rem; margin: .7rem 0; background: var(--panel); }
.selection-panel textarea { width: 100%; font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace;
  font-size: .82rem; padding: .3rem; border: 1px solid var(--border); border-radius: 4px; }
.search-item-check { margin-right: .35rem; }
.structured-help { margin: .4rem 0 .6rem; }
.structured-help code { white-space: nowrap; }
.bulk-table-wrap { max-height: 420px; overflow: auto; }
.status-mapped { color: var(--ok); font-weight: 600; }
.status-unmapped { color: var(--bad); font-weight: 600; }
.status-ambiguous { color: var(--warn); font-weight: 600; }
.status-duplicate { color: var(--muted); font-weight: 600; }
"""

    js = r"""
(async function () {
  "use strict";
  var dataEl = document.getElementById("gene-lookup-data");
  if (!dataEl) { return; }
  function decodeEmbeddedData(el) {
    var text = String(el.textContent || "").trim();
    if (!text) {
      if (el.id === "gene-lookup-data" &&
          typeof window.__RTRANS_GENE_LOOKUP_MAIN__ === "string") {
        text = window.__RTRANS_GENE_LOOKUP_MAIN__.trim();
      } else if (el.getAttribute && el.hasAttribute("data-gene-chunk")) {
        var ci = parseInt(el.getAttribute("data-gene-chunk"), 10);
        var store = window.__RTRANS_GENE_LOOKUP_CHUNKS__ || {};
        if (isFinite(ci) && store[ci] !== undefined && store[ci] !== null) {
          text = String(store[ci]).trim();
        }
      }
    }
    var enc = String(el.getAttribute("data-encoding") || "json");
    if (!text) {
      return Promise.reject(new Error("embedded payload " + (el.id || "") +
        " is empty or external file " + (el.getAttribute("data-external") || "") +
        " was not loaded"));
    }
    if (enc === "json") { return Promise.resolve(JSON.parse(text)); }
    if (enc !== "gzip+base64") {
      return Promise.reject(new Error("unsupported embedded data encoding: " + enc));
    }
    if (typeof atob !== "function" || typeof DecompressionStream !== "function") {
      return Promise.reject(new Error("browser does not support gzip+base64 DecompressionStream decoding"));
    }
    var bin = atob(text);
    var bytes = new Uint8Array(bin.length);
    for (var i = 0; i < bin.length; i++) { bytes[i] = bin.charCodeAt(i); }
    var stream = new Blob([bytes]).stream().pipeThrough(new DecompressionStream("gzip"));
    return new Response(stream).text().then(function (jsonText) {
      return JSON.parse(jsonText);
    });
  }
  var DATA;
  try {
    DATA = await decodeEmbeddedData(dataEl);
  } catch (err) {
    var errBox = document.getElementById("search-status");
    if (errBox) {
      errBox.textContent = "Embedded gene data could not be decoded: " + err;
      errBox.className = "message error";
    }
    return;
  }
  var genes = DATA.genes || [];
  var byId = Object.create(null);
  var geneIndexById = Object.create(null);
  genes.forEach(function (g, idx) {
    byId[g.gene_id] = g;
    geneIndexById[g.gene_id] = idx;
  });
  var modelBySlug = Object.create(null);
  var modelIndexBySlug = Object.create(null);
  var modelSlugs = [];
  (DATA.models || []).forEach(function (m, idx) {
    modelBySlug[m.slug] = m;
    modelIndexBySlug[m.slug] = idx;
    modelSlugs.push(m.slug);
  });
  var genesSortedIds = genes.map(function (g) { return g.gene_id; });
  var labelsEl = document.getElementById("gene-lookup-labels");
  var LABELS = {};
  try {
    if (labelsEl) { LABELS = JSON.parse(labelsEl.textContent || "{}") || {}; }
  } catch (err) { LABELS = {}; }
  function L(key, fallback) {
    var v = LABELS[key];
    return (v === undefined || v === null || v === "") ? fallback : String(v);
  }
  function LF(key, fallback, params) {
    var text = L(key, fallback);
    if (!params) { return text; }
    Object.keys(params).forEach(function (k) {
      text = text.split("{" + k + "}").join(String(params[k]));
    });
    return text;
  }
  var selectedGeneId = null;
  var activeResultIndex = -1;
  var currentCandidates = [];
  var selectedGeneIds = Object.create(null);
  var selectedGeneOrder = [];
  var lastSelectableGeneIds = [];
  var lastBulkResult = null;
  var _geneSearchIndex = null;
  var _searchVocab = null;
  var chunkEls = Object.create(null);
  Array.prototype.forEach.call(
    document.querySelectorAll("script.gene-lookup-chunk"),
    function (el) {
      var ci = parseInt(el.getAttribute("data-gene-chunk"), 10);
      if (isFinite(ci)) { chunkEls[ci] = el; }
    }
  );
  var chunkCache = Object.create(null);
  var chunkPromises = Object.create(null);
  var chunkLru = [];
  var CHUNK_CACHE_LIMIT = 3;

  function normalizeText(v) {
    return String(v == null ? "" : v).trim().replace(/\s+/g, " ").toLowerCase();
  }
  function normalizeKey(v) {
    return String(v == null ? "" : v).toLowerCase().replace(/[^0-9a-z]+/g, "");
  }
  function stripVersion(v) {
    return String(v == null ? "" : v).replace(/\.\d+$/, "");
  }
  function stripVersionSafe(v) {
    var s = String(v == null ? "" : v);
    var m = /^(.*)\.\d+$/.exec(s);
    if (!m) { return s; }
    if (!/\d/.test(m[1])) { return s; }
    return m[1];
  }
  function escapeHtml(v) {
    return String(v == null ? "" : v).replace(/[&<>"']/g, function (ch) {
      return ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" })[ch];
    });
  }
  function fmtNum(v, digits) {
    if (v === null || v === undefined) { return "NA"; }
    var n = Number(v);
    if (!isFinite(n)) { return "NA"; }
    if (digits === undefined) { return (Math.round(n * 1e6) / 1e6).toString(); }
    return Number(n.toPrecision(digits)).toString();
  }
  function fmtVal(v) {
    if (v === null || v === undefined) { return "NA"; }
    return String(v);
  }
  function filterActive() {
    var modelSel = document.getElementById("filter-model");
    var onlyDe = document.getElementById("filter-only-de");
    return {
      model: modelSel ? modelSel.value : "",
      onlyDe: onlyDe ? onlyDe.checked : false
    };
  }
  function activeModels() {
    var models = DATA.models || [];
    var f = filterActive();
    if (!f.model) { return models; }
    return models.filter(function (m) { return m.slug === f.model; });
  }
  function modelHasDe(gene, slug) {
    if (gene.model_data) {
      var md = gene.model_data[slug];
      return !!(md && (md.de || []).length);
    }
    var idx = modelIndexBySlug[slug];
    if (idx === undefined) { return false; }
    return String(gene._de_mask || "").charAt(idx) === "1";
  }
  function geneHasDe(gene) {
    if (gene.model_data) {
      var md = gene.model_data;
      return Object.keys(md).some(function (slug) {
        return (md[slug].de || []).length > 0;
      });
    }
    return String(gene._de_mask || "").indexOf("1") !== -1;
  }
  function passesFilter(gene) {
    var f = filterActive();
    if (f.onlyDe && !geneHasDe(gene)) { return false; }
    if (f.model && !modelHasDe(gene, f.model)) { return false; }
    return true;
  }
  function lowerBound(arr, value) {
    var lo = 0, hi = arr.length;
    while (lo < hi) {
      var mid = (lo + hi) >> 1;
      if (arr[mid] < value) { lo = mid + 1; } else { hi = mid; }
    }
    return lo;
  }
  function parseEmbeddedChunk(cidx) {
    if (chunkCache[cidx]) { return Promise.resolve(chunkCache[cidx]); }
    if (chunkPromises[cidx]) { return chunkPromises[cidx]; }
    var el = chunkEls[cidx];
    if (!el) {
      return Promise.reject(new Error("gene detail chunk " + cidx + " is missing from this HTML"));
    }
    var p = decodeEmbeddedData(el).then(function (chunk) {
      chunkCache[cidx] = chunk;
      chunkLru.push(cidx);
      while (chunkLru.length > CHUNK_CACHE_LIMIT) {
        var old = chunkLru.shift();
        if (old !== cidx) { delete chunkCache[old]; }
      }
      return chunk;
    });
    chunkPromises[cidx] = p;
    p.then(function () { delete chunkPromises[cidx]; }, function () { delete chunkPromises[cidx]; });
    return p;
  }
  function inflateModelData(chunk, localIdx, models) {
    var strings = chunk.s || [];
    var byModel = chunk.m || {};
    function strVal(x) {
      return (x === null || x === undefined) ? null : strings[x];
    }
    function binaryFind(arr, value) {
      if (!arr || !arr.length) { return -1; }
      var p = lowerBound(arr, value);
      return (p < arr.length && arr[p] === value) ? p : -1;
    }
    var model_data = {};
    models.forEach(function (m) {
      var slug = m.slug;
      var cm = byModel[slug];
      if (!cm) { return; }
      var entry = {};
      if (cm.d) {
        var deOut = [];
        Object.keys(cm.d).forEach(function (mk) {
          var rec = cm.d[mk];
          var pos = binaryFind(rec.g, localIdx);
          if (pos < 0) { return; }
          function field(name) {
            if (rec.c && Object.prototype.hasOwnProperty.call(rec.c, name)) {
              return strVal(rec.c[name]);
            }
            if (rec.v && rec.v[name]) { return strVal(rec.v[name][pos]); }
            return null;
          }
          var lfc = rec.l[pos];
          var dir = (rec.o && Object.prototype.hasOwnProperty.call(rec.o, String(pos)))
            ? rec.o[String(pos)]
            : (lfc === null || lfc === undefined ? null :
              (lfc > 0 ? "up" : (lfc < 0 ? "down" : "zero")));
          deOut.push({
            method_key: mk,
            model_class: field("model_class"),
            log2fc: lfc,
            padj: rec.q[pos],
            pvalue: rec.p ? rec.p[pos] : null,
            statistic: rec.s ? rec.s[pos] : null,
            statistic_label: field("statistic_label"),
            logcpm: rec.m ? rec.m[pos] : null,
            lfc_se: rec.se ? rec.se[pos] : null,
            lfc_ci_low: rec.cl ? rec.cl[pos] : null,
            lfc_ci_high: rec.ch ? rec.ch[pos] : null,
            ci_method: field("ci_method"),
            ci_status: field("ci_status"),
            direction: dir,
            significance_status: field("significance_status"),
            status: field("status"),
            reason: field("reason")
          });
        });
        if (deOut.length) { entry.de = deOut; }
      }
      if (cm.e) {
        var e = cm.e;
        var epos = binaryFind(e.g, localIdx);
        if (epos >= 0) {
          var ev = e.v[epos] || [];
          function efield(name) {
            if (e.c && Object.prototype.hasOwnProperty.call(e.c, name)) {
              return strVal(e.c[name]);
            }
            if (e.v2 && e.v2[name]) { return strVal(e.v2[name][epos]); }
            return null;
          }
          var sl = e.sl;
          var expr = {
            status: efield("status"),
            n_samples: ev[0],
            n_finite: ev[1],
            mean_cpm: ev[2],
            median_cpm: ev[3],
            min_cpm: ev[4],
            max_cpm: ev[5],
            mean_log2cpm: ev[6],
            sample_level_embedded: Array.isArray(sl) ? sl[epos] : sl,
            reason: efield("reason")
          };
          if (e.se) {
            for (var si = 0; si < e.se.length; si++) {
              if (e.se[si][0] === epos) {
                expr.sample_expression = { cpm: e.se[si][1] || [], log2cpm: e.se[si][2] || [] };
                break;
              }
            }
          }
          entry.expression = expr;
        }
      }
      if (cm.x && cm.x.g) {
        var x = cm.x;
        var dis = [];
        var start = lowerBound(x.g, localIdx);
        for (var xi = start; xi < x.g.length && x.g[xi] === localIdx; xi++) {
          var a = strVal(x.a[xi]);
          var b = strVal(x.b[xi]);
          var la = x.la[xi];
          var lb = x.lb[xi];
          var fl = x.f[xi] || 0;
          dis.push({
            pair_id: a + "__" + b,
            method_key_a: a,
            method_key_b: b,
            lfc_a: la,
            lfc_b: lb,
            abs_lfc_max: (la === null || la === undefined)
              ? (lb === null || lb === undefined ? null : Math.abs(lb))
              : (lb === null || lb === undefined ? Math.abs(la) : Math.max(Math.abs(la), Math.abs(lb))),
            exceeds_lfc_cutoff: !!(fl & 1),
            significant_a: !!(fl & 2),
            significant_b: !!(fl & 4),
            both_significant: !!(fl & 8)
          });
        }
        if (dis.length) { entry.disagreements = dis; }
      }
      if (Object.keys(entry).length) { model_data[slug] = entry; }
    });
    return model_data;
  }
  function ensureModelData(gene) {
    if (gene.model_data) { return Promise.resolve(gene.model_data); }
    if (gene._modelDataPromise) { return gene._modelDataPromise; }
    var gi = geneIndexById[gene.gene_id];
    var chunkSize = parseInt(DATA._gene_chunk_size, 10) || 0;
    if (gi === undefined || !chunkSize) {
      gene.model_data = {};
      return Promise.resolve(gene.model_data);
    }
    var cidx = Math.floor(gi / chunkSize);
    var p = parseEmbeddedChunk(cidx).then(function (chunk) {
      var md = inflateModelData(chunk, gi - cidx * chunkSize, DATA.models || []);
      gene.model_data = md;
      delete gene._modelDataPromise;
      return md;
    });
    gene._modelDataPromise = p;
    return p;
  }
  function candidateFor(gid, field, matchedValue, matchType, fields) {
    var g = byId[gid];
    return {
      gene_id: gid, symbol: g.symbol || null, biotype: g.biotype || null,
      description: g.description || null, match_field: field,
      matched_value: matchedValue, match_type: matchType,
      matched_fields: (fields || [field]).slice().sort()
    };
  }
  function searchGenes(query) {
    var raw = query == null ? "" : String(query);
    var qText = normalizeText(raw);
    var qKey = normalizeKey(raw);
    var qBaseText = normalizeText(stripVersionSafe(qText));
    var qKeyNov = normalizeKey(stripVersionSafe(qText));
    var out = { query: raw, normalized_query: qText, status: "not_found",
      message: "", match_type: null, selected_gene_id: null, candidates: [] };
    if (!qText) {
      out.status = "empty_query";
      out.message = "Enter a stable gene ID, symbol, alias, or Entrez ID.";
      return out;
    }
    var idHits = {};
    genesSortedIds.forEach(function (gid) {
      if (normalizeText(gid) === qText) { idHits[gid] = ["exact", gid]; }
    });
    if (!Object.keys(idHits).length && qBaseText) {
      genesSortedIds.forEach(function (gid) {
        var gt = normalizeText(gid);
        var gb = normalizeText(stripVersionSafe(gt));
        if (qBaseText === gb && (qBaseText !== qText || gb !== gt)) {
          idHits[gid] = ["normalized", gid];
        }
      });
    }
    var idKeys = Object.keys(idHits).sort();
    if (idKeys.length) {
      out.candidates = idKeys.map(function (gid) {
        return candidateFor(gid, "gene_id", idHits[gid][1], idHits[gid][0] + "_gene_id");
      });
      if (out.candidates.length === 1) {
        out.status = "found"; out.match_type = "gene_id";
        out.selected_gene_id = out.candidates[0].gene_id;
        out.message = "Matched stable gene_id " + out.selected_gene_id + ".";
      } else {
        out.status = "ambiguous"; out.match_type = "gene_id";
        out.message = "Multiple genes match stable ID query '" + raw + "'; choose a candidate.";
      }
      return out;
    }
    var textMatches = {};
    var keyMatches = {};
    genesSortedIds.forEach(function (gid) {
      var g = byId[gid];
      var fields = [], matchedValue = null;
      function check(field, value) {
        if (value === null || value === undefined || value === "") { return; }
        if (normalizeText(value) === qText) {
          fields.push(field);
          if (matchedValue === null || field === "symbol") { matchedValue = String(value); }
        }
      }
      check("symbol", g.symbol);
      (g.aliases || []).forEach(function (a) { check("alias", a); });
      check("entrez", g.entrez);
      if (fields.length) {
        var prio = { symbol: 0, alias: 1, entrez: 2 };
        var sorted = Array.from(new Set(fields)).sort(function (a, b) {
          return (prio[a] == null ? 9 : prio[a]) - (prio[b] == null ? 9 : prio[b]);
        });
        textMatches[gid] = candidateFor(gid, sorted[0], matchedValue, "exact", sorted);
      }
      if (qKey) {
        var kfields = [], kmatched = null;
        function checkKey(field, value) {
          if (value === null || value === undefined || value === "") { return; }
          var k = normalizeKey(value);
          var kNov = normalizeKey(stripVersionSafe(normalizeText(value)));
          if (k && (qKey === k || qKeyNov === kNov)) {
            kfields.push(field);
            if (kmatched === null || field === "symbol") { kmatched = String(value); }
          }
        }
        checkKey("symbol", g.symbol);
        (g.aliases || []).forEach(function (a) { checkKey("alias", a); });
        checkKey("entrez", g.entrez);
        if (kfields.length) {
          var kprio = { symbol: 0, alias: 1, entrez: 2 };
          var ksorted = Array.from(new Set(kfields)).sort(function (a, b) {
            return (kprio[a] == null ? 9 : kprio[a]) - (kprio[b] == null ? 9 : kprio[b]);
          });
          keyMatches[gid] = candidateFor(gid, ksorted[0], kmatched, "normalized_compact", ksorted);
        }
      }
    });
    function finish(matches, label) {
      var ids = Object.keys(matches).sort();
      if (!ids.length) { return false; }
      out.candidates = ids.map(function (id) { return matches[id]; });
      if (ids.length === 1) {
        var c = out.candidates[0];
        out.status = "found"; out.match_type = c.match_field;
        out.selected_gene_id = c.gene_id;
        out.message = "Matched " + c.match_field + " '" + c.matched_value + "' -> " + c.gene_id + ".";
      } else {
        out.status = "ambiguous"; out.match_type = label;
        out.message = "Multiple genes match '" + raw + "' via symbol/alias/Entrez; choose a candidate (no silent selection).";
      }
      return true;
    }
    if (finish(textMatches, "symbol/alias/entrez")) { return out; }
    if (finish(keyMatches, "normalized_compact")) { return out; }
    out.message = "Not found: no gene matches '" + raw + "' in the experiment gene index " +
      "(annotation, active DE tables, CPM matrices, WGCNA assignments). No record was synthesized.";
    return out;
  }
  function buildGeneSearchIndex() {
    var idx = {
      ids: genesSortedIds.slice(),
      idText: Object.create(null),
      idBase: Object.create(null),
      text: Object.create(null),
      key: Object.create(null),
      keyNov: Object.create(null)
    };
    function push(map, key, value) {
      if (!key) { return; }
      if (!map[key]) { map[key] = []; }
      map[key].push(value);
    }
    idx.ids.forEach(function (gid) {
      var g = byId[gid] || {};
      var gt = normalizeText(gid);
      var gb = normalizeText(stripVersionSafe(gt));
      push(idx.idText, gt, gid);
      push(idx.idBase, gb, gid);
      var fields = [];
      if (g.symbol !== null && g.symbol !== undefined && g.symbol !== "") {
        fields.push(["symbol", g.symbol]);
      }
      (g.aliases || []).forEach(function (a) { fields.push(["alias", a]); });
      if (g.entrez !== null && g.entrez !== undefined && g.entrez !== "") {
        fields.push(["entrez", g.entrez]);
      }
      fields.forEach(function (pair) {
        var field = pair[0], value = pair[1];
        if (value === null || value === undefined || value === "") { return; }
        var v = String(value);
        push(idx.text, normalizeText(v), [gid, field, v]);
        var k = normalizeKey(v);
        push(idx.key, k, [gid, field, v]);
        var knov = normalizeKey(stripVersionSafe(normalizeText(v)));
        push(idx.keyNov, knov, [gid, field, v]);
      });
    });
    return idx;
  }
  function ensureGeneSearchIndex() {
    if (!_geneSearchIndex) { _geneSearchIndex = buildGeneSearchIndex(); }
    return _geneSearchIndex;
  }
  function searchGenesIndexed(query) {
    var idx = ensureGeneSearchIndex();
    var raw = query == null ? "" : String(query);
    var qText = normalizeText(raw);
    var qKey = normalizeKey(raw);
    var qBaseText = normalizeText(stripVersionSafe(qText));
    var qKeyNov = normalizeKey(stripVersionSafe(qText));
    var out = { query: raw, normalized_query: qText, status: "not_found",
      message: "", match_type: null, selected_gene_id: null, candidates: [] };
    if (!qText) {
      out.status = "empty_query";
      out.message = "Enter a stable gene ID, symbol, alias, or Entrez ID.";
      return out;
    }
    var idHits = {};
    (idx.idText[qText] || []).forEach(function (gid) { idHits[gid] = ["exact", gid]; });
    if (!Object.keys(idHits).length && qBaseText) {
      (idx.idBase[qBaseText] || []).forEach(function (gid) {
        var gt = normalizeText(gid);
        var gb = normalizeText(stripVersionSafe(gt));
        if (qBaseText === gb && (qBaseText !== qText || gb !== gt)) {
          idHits[gid] = ["normalized", gid];
        }
      });
    }
    var idKeys = Object.keys(idHits).sort();
    if (idKeys.length) {
      out.candidates = idKeys.map(function (gid) {
        return candidateFor(gid, "gene_id", idHits[gid][1], idHits[gid][0] + "_gene_id");
      });
      if (out.candidates.length === 1) {
        out.status = "found"; out.match_type = "gene_id";
        out.selected_gene_id = out.candidates[0].gene_id;
        out.message = "Matched stable gene_id " + out.selected_gene_id + ".";
      } else {
        out.status = "ambiguous"; out.match_type = "gene_id";
        out.message = "Multiple genes match stable ID query '" + raw + "'; choose a candidate.";
      }
      return out;
    }
    function collect(entries, matchType, label) {
      var byGid = {};
      (entries || []).forEach(function (e) {
        var gid = e[0], field = e[1], value = e[2];
        if (!byId[gid]) { return; }
        if (!byGid[gid]) { byGid[gid] = { fields: [], value: null }; }
        if (byGid[gid].fields.indexOf(field) < 0) { byGid[gid].fields.push(field); }
        if (byGid[gid].value === null || field === "symbol") {
          byGid[gid].value = String(value);
        }
      });
      var prio = { symbol: 0, alias: 1, entrez: 2 };
      var ids = Object.keys(byGid).sort();
      if (!ids.length) { return null; }
      out.candidates = ids.map(function (gid) {
        var cur = byGid[gid];
        var sorted = cur.fields.slice().sort(function (a, b) {
          return (prio[a] == null ? 9 : prio[a]) - (prio[b] == null ? 9 : prio[b]);
        });
        return candidateFor(gid, sorted[0], cur.value, matchType, sorted);
      });
      if (ids.length === 1) {
        var c = out.candidates[0];
        out.status = "found"; out.match_type = c.match_field;
        out.selected_gene_id = c.gene_id;
        out.message = label === "normalized_compact"
          ? ("Matched " + c.match_field + " '" + c.matched_value + "' -> " + c.gene_id +
             " (normalized compact key).")
          : ("Matched " + c.match_field + " '" + c.matched_value + "' -> " + c.gene_id + ".");
      } else {
        out.status = "ambiguous"; out.match_type = label;
        out.message = label === "normalized_compact"
          ? ("Multiple genes match normalized query '" + raw + "'; choose a candidate.")
          : ("Multiple genes match '" + raw + "' via symbol/alias/Entrez; choose a candidate (no silent selection).");
      }
      return true;
    }
    if (collect(idx.text[qText], "exact", "symbol/alias/entrez")) { return out; }
    var entries = [];
    if (qKey && idx.key[qKey]) { entries = entries.concat(idx.key[qKey]); }
    if (qKeyNov && idx.keyNov[qKeyNov]) { entries = entries.concat(idx.keyNov[qKeyNov]); }
    if (qKey && collect(entries, "normalized_compact", "normalized_compact")) { return out; }
    out.message = "Not found: no gene matches '" + raw + "' in the experiment gene index " +
      "(annotation, active DE tables, CPM matrices, WGCNA assignments). No record was synthesized.";
    return out;
  }
  var SEARCH_FACETS = ["model", "method", "direction", "family", "family_source",
    "orthogroup", "panel", "consensus"];
  var SEARCH_THRESHOLD_FACETS = ["padj", "pvalue", "log2fc", "abs_log2fc", "stat", "statistic"];
  var CONSENSUS_SEARCH_STATUSES = ["robust_consensus", "direction_conflict",
    "method_disagreement", "not_significant", "insufficient_methods", "disabled",
    "not_applicable", "not_available"];
  var DIRECTION_SEARCH_VALUES = ["up", "down", "zero", "none"];
  var NUMERIC_RE_SRC = "[+-]?(?:\\d+(?:\\.\\d*)?|\\.\\d+)(?:[eE][+-]?\\d+)?";
  function tokenizeSearchQuery(raw) {
    var text = raw == null ? "" : String(raw);
    var tokens = [];
    var i = 0, n = text.length;
    while (i < n) {
      while (i < n && /\s/.test(text.charAt(i))) { i++; }
      if (i >= n) { break; }
      var chars = [];
      var quoted = false;
      var leadingQuote = text.charAt(i) === '"' || text.charAt(i) === "'";
      while (i < n && !/\s/.test(text.charAt(i))) {
        var ch = text.charAt(i);
        if (ch === '"' || ch === "'") {
          quoted = true;
          var qchar = ch;
          i++;
          var closed = false;
          while (i < n && text.charAt(i) !== qchar) {
            if (text.charAt(i) === "\\" && i + 1 < n) {
              chars.push(text.charAt(i + 1)); i += 2;
            } else {
              chars.push(text.charAt(i)); i++;
            }
          }
          if (i < n && text.charAt(i) === qchar) { i++; closed = true; }
          if (!closed) { return { tokens: tokens, error: "unterminated quote in query" }; }
        } else if (ch === "\\" && i + 1 < n) {
          chars.push(text.charAt(i + 1)); i += 2;
        } else {
          chars.push(ch); i++;
        }
      }
      tokens.push({ text: chars.join(""), quoted: quoted, leading_quote: leadingQuote });
    }
    return { tokens: tokens, error: null };
  }
  function parseSearchTerm(token) {
    var text = token.text;
    if (text === "") { return { kind: "invalid", error: "empty search token" }; }
    var opRe = new RegExp("^(\\|log2fc\\||abs_log2fc|log2fc|padj|pvalue|stat|statistic)\\s*(<=|>=|<|>|=)\\s*(" + NUMERIC_RE_SRC + ")$", "i");
    var om = opRe.exec(text);
    if (om) {
      var name = om[1].toLowerCase();
      if (name === "|log2fc|") { name = "abs_log2fc"; }
      else if (name === "statistic") { name = "stat"; }
      var value = Number(om[3]);
      if (!isFinite(value)) { return { kind: "invalid", error: "non-finite numeric value in '" + text + "'" }; }
      if ((name === "padj" || name === "pvalue") && (value < 0 || value > 1)) {
        return { kind: "invalid", error: name + " threshold must be between 0 and 1: '" + text + "'" };
      }
      if (name === "abs_log2fc" && value < 0) {
        return { kind: "invalid", error: "absolute log2FC threshold must be >= 0: '" + text + "'" };
      }
      return { kind: "threshold", facet: name, op: om[2], value: value, raw: text };
    }
    var fm = /^([A-Za-z_][A-Za-z0-9_]*):([\s\S]*)$/.exec(text);
    if (fm && !token.leading_quote) {
      var key = fm[1].toLowerCase();
      var rawValue = fm[2].trim();
      if (SEARCH_THRESHOLD_FACETS.indexOf(key) >= 0) {
        return { kind: "invalid", error: "facet '" + key + "' requires a comparison operator without a colon, e.g. " + key + "<0.05 or |log2FC|>=1", raw: text };
      }
      if (SEARCH_FACETS.indexOf(key) < 0) {
        return { kind: "invalid", error: "unknown facet '" + key + "' in '" + text + "'", candidates: SEARCH_FACETS.slice(), raw: text };
      }
      if (!rawValue) { return { kind: "invalid", error: "facet '" + key + "' requires a non-empty value", raw: text }; }
      if (key === "direction") {
        var dn = normalizeText(rawValue);
        if (DIRECTION_SEARCH_VALUES.indexOf(dn) < 0) {
          return { kind: "invalid", error: "unknown direction '" + rawValue + "'; expected one of: " + DIRECTION_SEARCH_VALUES.join(", "), candidates: DIRECTION_SEARCH_VALUES.slice(), raw: text };
        }
        return { kind: "facet", facet: key, raw_value: rawValue, normalized_value: dn, raw: text };
      }
      if (key === "consensus") {
        var cm = /^(>=|<=|>|<|=)\s*(\d+)\s*(?:\/\s*(\d+))?$/.exec(rawValue);
        if (cm) {
          var k = parseInt(cm[2], 10);
          var nVal = cm[3] !== undefined ? parseInt(cm[3], 10) : null;
          if (nVal !== null && (nVal < 1 || k > nVal)) {
            return { kind: "invalid", error: "invalid consensus threshold '" + rawValue + "': expected k/N with N >= 1 and 0 <= k <= N", raw: text };
          }
          return { kind: "consensus_threshold", op: cm[1], k: k, n: nVal, raw: text };
        }
        var cn = normalizeText(rawValue);
        if (CONSENSUS_SEARCH_STATUSES.indexOf(cn) < 0) {
          return { kind: "invalid", error: "unknown consensus value '" + rawValue + "'; expected a status (" + CONSENSUS_SEARCH_STATUSES.join(", ") + ") or >=k/N", candidates: CONSENSUS_SEARCH_STATUSES.slice(), raw: text };
        }
        return { kind: "facet", facet: key, raw_value: rawValue, normalized_value: cn, raw: text };
      }
      return { kind: "facet", facet: key, raw_value: rawValue, normalized_value: normalizeText(rawValue), raw: text };
    }
    return { kind: "free_text", raw: text, normalized: normalizeText(text), quoted: !!token.quoted };
  }
  function parseStructuredQuery(query) {
    var raw = query == null ? "" : String(query);
    var tk = tokenizeSearchQuery(raw);
    var out = { query: raw, normalized_query: normalizeText(raw), status: "ok", message: "",
      groups: [], terms: [], free_terms: [], facet_terms: [], threshold_terms: [],
      consensus_threshold_terms: [], uses_facets: false, uses_or: false,
      has_free_text: false, candidates: [], syntax_version: 1 };
    if (tk.error) { out.status = "invalid_query"; out.message = tk.error; return out; }
    if (!tk.tokens.length) {
      out.status = "empty_query";
      out.message = L("search_empty_msg", "Enter a stable gene ID, symbol, alias, or Entrez ID.");
      return out;
    }
    var groups = [[]];
    var skipOr = false;
    for (var ti = 0; ti < tk.tokens.length; ti++) {
      var token = tk.tokens[ti];
      if (!token.quoted && (token.text === "OR" || token.text === "AND")) {
        if (token.text === "OR") {
          if (!groups[groups.length - 1].length || skipOr) {
            out.status = "invalid_query";
            out.message = "OR must be placed between non-empty term groups.";
            return out;
          }
          groups.push([]);
          skipOr = true;
          out.uses_or = true;
        } else {
          if (!groups[groups.length - 1].length) {
            out.status = "invalid_query";
            out.message = "AND must be placed between terms.";
            return out;
          }
          skipOr = true;
        }
        continue;
      }
      var term = parseSearchTerm(token);
      if (term.kind === "invalid") {
        out.status = "invalid_query";
        out.message = term.error || "invalid search term";
        out.candidates = (term.candidates || []).slice();
        return out;
      }
      groups[groups.length - 1].push(term);
      skipOr = false;
    }
    if (!groups[groups.length - 1].length) {
      out.status = "invalid_query"; out.message = "search query cannot end with OR/AND."; return out;
    }
    if (skipOr) {
      out.status = "invalid_query"; out.message = "search query cannot end with OR/AND."; return out;
    }
    out.groups = groups;
    groups.forEach(function (group) {
      group.forEach(function (term) {
        out.terms.push(term);
        if (term.kind === "free_text") { out.has_free_text = true; out.free_terms.push(term); }
        else if (term.kind === "facet") { out.uses_facets = true; out.facet_terms.push(term); }
        else if (term.kind === "threshold") { out.uses_facets = true; out.threshold_terms.push(term); }
        else if (term.kind === "consensus_threshold") { out.uses_facets = true; out.consensus_threshold_terms.push(term); }
      });
    });
    return out;
  }
  function buildSearchVocabulary() {
    if (_searchVocab) { return _searchVocab; }
    var modelEntries = [];
    var seenModels = {};
    function addModel(slug, name) {
      if (!slug) { return; }
      slug = String(slug);
      if (seenModels[slug]) {
        if (name && !seenModels[slug].name) { seenModels[slug].name = String(name); }
        return;
      }
      var entry = { slug: slug, name: name ? String(name) : null };
      seenModels[slug] = entry;
      modelEntries.push(entry);
    }
    (DATA.models || []).forEach(function (m) { addModel(m.slug, m.name); });
    var meta = DATA._search_index_meta || {};
    (meta.model_slugs || []).forEach(function (s) { addModel(s, null); });
    var methodEntries = [];
    var seenMethods = {};
    function addMethod(key, label) {
      if (!key) { return; }
      key = String(key);
      if (seenMethods[key]) {
        if (label && (!seenMethods[key].label || seenMethods[key].label === key)) {
          seenMethods[key].label = String(label);
        }
        return;
      }
      var entry = { key: key, label: label ? String(label) : key };
      seenMethods[key] = entry;
      methodEntries.push(entry);
    }
    (meta.method_keys || []).forEach(function (k) { addMethod(k, null); });
    (DATA.models || []).forEach(function (m) {
      (m.de_methods || []).forEach(function (ms) {
        addMethod(ms.method_key, ms.method_label);
      });
    });
    var familyEntries = [];
    var seenFamily = {};
    genesSortedIds.forEach(function (gid) {
      (byId[gid].families || []).forEach(function (fam) {
        var source = fam.family_source || "";
        var fid = fam.family_id || "";
        if (!fid) { return; }
        var key = source + "\u001f" + fid;
        if (seenFamily[key]) { return; }
        seenFamily[key] = true;
        familyEntries.push({ family_source: source, family_id: fid,
          family_name: fam.family_name || fid });
      });
    });
    var panelEntries = [];
    var seenPanels = {};
    genesSortedIds.forEach(function (gid) {
      (byId[gid].panels || []).forEach(function (pan) {
        var pid = pan.panel_id || "";
        if (!pid || seenPanels[pid]) { return; }
        seenPanels[pid] = true;
        panelEntries.push({ panel_id: pid, panel_label: pan.panel_label || pid });
      });
    });
    var panelsMeta = (DATA.panels && DATA.panels.panels) || [];
    if (Array.isArray(panelsMeta)) {
      panelsMeta.forEach(function (p) {
        if (!p) { return; }
        var pid = p.panel_id || p.id || "";
        if (!pid || seenPanels[pid]) { return; }
        seenPanels[pid] = true;
        panelEntries.push({ panel_id: pid, panel_label: p.panel_label || p.label || pid });
      });
    }
    var sources = [];
    familyEntries.forEach(function (f) {
      if (f.family_source && sources.indexOf(f.family_source) < 0) { sources.push(f.family_source); }
    });
    sources.sort(function (a, b) { return a.toLowerCase() < b.toLowerCase() ? -1 : (a.toLowerCase() > b.toLowerCase() ? 1 : 0); });
    _searchVocab = {
      models: modelEntries,
      methods: methodEntries,
      families: familyEntries,
      panels: panelEntries,
      family_sources: sources,
      consensus_statuses: CONSENSUS_SEARCH_STATUSES.slice(),
      directions: DIRECTION_SEARCH_VALUES.slice()
    };
    return _searchVocab;
  }
  function facetCandidate(facet, value, label) {
    return { kind: "facet_value", facet: facet, value: value,
      label: (label === undefined || label === null) ? value : label };
  }
  function resolveSimpleValues(rawValue, entries, facet, valueKey, labelKey) {
    var norm = normalizeText(rawValue);
    var keyExact = entries.filter(function (e) {
      return normalizeText(e[valueKey]) === norm;
    });
    var exact = keyExact.length ? keyExact : entries.filter(function (e) {
      return normalizeText(e[valueKey]) === norm || normalizeText(e[labelKey] || "") === norm;
    });
    var unique = [], seen = {};
    exact.forEach(function (e) {
      var val = String(e[valueKey]);
      if (!seen[val]) { seen[val] = true; unique.push(e); }
    });
    var candidates = entries.slice(0, 50).map(function (e) {
      return facetCandidate(facet, String(e[valueKey]), e[labelKey]);
    });
    if (unique.length === 1) { return { status: "ok", value: unique[0] }; }
    if (unique.length > 1) {
      return { status: "ambiguous", candidates: unique.slice(0, 50).map(function (e) {
        return facetCandidate(facet, String(e[valueKey]), e[labelKey]);
      }) };
    }
    return { status: "invalid", candidates: candidates };
  }
  function resolveFamilyValue(rawValue, vocab, facet) {
    var norm = normalizeText(rawValue);
    var families = vocab.families;
    var idMatches = families.filter(function (e) { return normalizeText(e.family_id) === norm; });
    if (idMatches.length) {
      var ids = [];
      idMatches.forEach(function (e) {
        var nid = normalizeText(e.family_id);
        if (ids.indexOf(nid) < 0) { ids.push(nid); }
      });
      ids.sort();
      return { status: "ok", mode: "family_id", norm_ids: ids, display: idMatches[0].family_id };
    }
    var nameMatches = families.filter(function (e) { return normalizeText(e.family_name) === norm; });
    var unique = [], seen = {};
    nameMatches.forEach(function (e) {
      var key = e.family_source + "\u001f" + normalizeText(e.family_id);
      if (!seen[key]) { seen[key] = true; unique.push(e); }
    });
    if (unique.length === 1) {
      return { status: "ok", mode: "family_key",
        keys: [[unique[0].family_source, normalizeText(unique[0].family_id)]],
        family_ids: [normalizeText(unique[0].family_id)], display: unique[0].family_name };
    }
    var distinct = [];
    unique.forEach(function (e) {
      var nid = normalizeText(e.family_id);
      if (distinct.indexOf(nid) < 0) { distinct.push(nid); }
    });
    if (distinct.length > 1) {
      return { status: "ambiguous", candidates: unique.slice(0, 50).map(function (e) {
        return facetCandidate(facet, e.family_id, e.family_name + " (" + e.family_source + ")");
      }) };
    }
    if (nameMatches.length) {
      return { status: "ok", mode: "family_id",
        norm_ids: [normalizeText(nameMatches[0].family_id)], display: nameMatches[0].family_id };
    }
    return { status: "invalid", candidates: families.slice(0, 50).map(function (e) {
      return facetCandidate(facet, e.family_id, e.family_name);
    }) };
  }
  function resolveFamilySourceValue(rawValue, vocab) {
    var norm = normalizeText(rawValue);
    var matches = vocab.family_sources.filter(function (s) { return normalizeText(s) === norm; });
    var candidates = vocab.family_sources.slice(0, 50).map(function (s) {
      return facetCandidate("family_source", s, s);
    });
    if (matches.length === 1) { return { status: "ok", value: matches[0], norm: normalizeText(matches[0]) }; }
    if (matches.length > 1) {
      return { status: "ambiguous", candidates: matches.map(function (s) { return facetCandidate("family_source", s, s); }) };
    }
    return { status: "invalid", candidates: candidates };
  }
  function resolveFacetTerm(term, vocab) {
    var facet = term.facet, rawValue = term.raw_value;
    if (facet === "model") {
      var rm = resolveSimpleValues(rawValue, vocab.models, "model", "slug", "name");
      return rm.status === "ok" ? { status: "ok", value: rm.value.slug, label: rm.value.name } : rm;
    }
    if (facet === "method") {
      var rme = resolveSimpleValues(rawValue, vocab.methods, "method", "key", "label");
      return rme.status === "ok" ? { status: "ok", value: rme.value.key, label: rme.value.label } : rme;
    }
    if (facet === "family" || facet === "orthogroup") { return resolveFamilyValue(rawValue, vocab, facet); }
    if (facet === "family_source") { return resolveFamilySourceValue(rawValue, vocab); }
    if (facet === "panel") {
      var rp = resolveSimpleValues(rawValue, vocab.panels, "panel", "panel_id", "panel_label");
      return rp.status === "ok" ? { status: "ok", value: rp.value.panel_id, label: rp.value.panel_label } : rp;
    }
    if (facet === "direction") { return { status: "ok", value: term.normalized_value }; }
    if (facet === "consensus") { return { status: "ok", value: term.normalized_value }; }
    return { status: "invalid", candidates: SEARCH_FACETS.slice() };
  }
  function compareValues(value, op, threshold) {
    if (value === null || value === undefined || typeof value === "boolean") { return false; }
    var v = Number(value);
    if (!isFinite(v)) { return false; }
    if (op === "<") { return v < threshold; }
    if (op === "<=") { return v <= threshold; }
    if (op === ">") { return v > threshold; }
    if (op === ">=") { return v >= threshold; }
    if (op === "=") { return v === threshold; }
    return false;
  }
  function evaluateStructuredQuery(parsed) {
    var maxResults = (DATA.limits && DATA.limits.max_search_results !== undefined)
      ? parseInt(DATA.limits.max_search_results, 10) : 500;
    if (!isFinite(maxResults) || maxResults < 0) { maxResults = 500; }
    var result = { query: parsed.query || "", status: "not_found", message: "",
      matches: [], total_matches: 0, shown_matches: 0, truncated: false,
      max_results: maxResults, match_type: "structured_query", candidates: [],
      parsed: parsed };
    if (parsed.status === "empty_query") {
      result.status = "empty_query"; result.message = parsed.message || ""; return result;
    }
    if (parsed.status === "invalid_query") {
      result.status = "invalid_query"; result.message = parsed.message || "invalid query";
      result.candidates = (parsed.candidates || []).slice(); return result;
    }
    var vocab = buildSearchVocabulary();
    var resolvedGroups = [];
    var modelSlugs = [], methodKeys = [];
    for (var gi = 0; gi < parsed.groups.length; gi++) {
      var group = parsed.groups[gi];
      var outTerms = [];
      for (var ti = 0; ti < group.length; ti++) {
        var term = group[ti];
        if (term.kind === "facet") {
          var res = resolveFacetTerm(term, vocab);
          if (res.status === "ambiguous") {
            result.status = "ambiguous";
            result.message = "Ambiguous " + term.facet + " value '" + term.raw_value + "'; choose one of the candidates.";
            result.candidates = res.candidates || [];
            return result;
          }
          if (res.status === "invalid") {
            var available = res.candidates || [];
            var hint = "";
            if (available.length) {
              hint = " Available: " + available.slice(0, 10).map(function (c) { return String(c.value); }).join(", ");
            }
            result.status = "invalid_query";
            result.message = "Unknown " + term.facet + " value '" + term.raw_value + "'." + hint;
            result.candidates = available;
            return result;
          }
          if (term.facet === "model") { modelSlugs.push(res.value); }
          else if (term.facet === "method") { methodKeys.push(res.value); }
          outTerms.push({ kind: "facet", term: term, resolved: res });
        } else if (term.kind === "free_text") {
          var fres = searchGenesIndexed(term.raw);
          if (fres.status === "ambiguous") {
            result.status = "ambiguous";
            result.message = "Ambiguous free-text term '" + term.raw + "': " + (fres.message || "choose a candidate");
            result.candidates = (fres.candidates || []).map(function (c) {
              return Object.assign({ kind: "gene" }, c);
            });
            return result;
          }
          outTerms.push({ kind: "free_text", term: term, result: fres });
        } else {
          outTerms.push({ kind: term.kind, term: term });
        }
      }
      resolvedGroups.push(outTerms);
    }
    var meta = DATA._search_index_meta || {};
    var modelSlugsMeta = meta.model_slugs || (DATA.models || []).map(function (m) { return m.slug; });
    var modelIdxBySlug = Object.create(null);
    modelSlugsMeta.forEach(function (s, i) { modelIdxBySlug[s] = i; });
    var methodKeysMeta = meta.method_keys || [];
    var methodIdxByKey = Object.create(null);
    methodKeysMeta.forEach(function (k, i) { methodIdxByKey[k] = i; });
    var consStatuses = meta.consensus_statuses || CONSENSUS_SEARCH_STATUSES;
    var activeModels = modelSlugs.length ? {} : null;
    if (activeModels) {
      modelSlugs.forEach(function (s) {
        if (modelIdxBySlug[s] !== undefined) { activeModels[modelIdxBySlug[s]] = true; }
      });
    }
    var activeModelSlugsSet = modelSlugs.length ? {} : null;
    if (activeModelSlugsSet) { modelSlugs.forEach(function (s) { activeModelSlugsSet[s] = true; }); }
    var activeMethods = methodKeys.length ? {} : null;
    if (activeMethods) {
      methodKeys.forEach(function (k) {
        if (methodIdxByKey[k] !== undefined) { activeMethods[methodIdxByKey[k]] = true; }
      });
    }
    function geneDeRows(gene) { return (gene._sf && gene._sf.d) ? gene._sf.d : []; }
    function geneConsRows(gene) { return (gene._sf && gene._sf.c) ? gene._sf.c : []; }
    function geneHasDeModel(gene, mi) {
      var rows = geneDeRows(gene);
      if (rows.length) {
        for (var i = 0; i < rows.length; i++) { if (rows[i][0] === mi) { return true; } }
        return false;
      }
      var mask = String(gene._de_mask || "");
      return mask.length > mi && mask.charAt(mi) === "1";
    }
    function activeDeRows(gene) {
      var rows = geneDeRows(gene);
      if (!activeModels && !activeMethods) { return rows; }
      return rows.filter(function (r) {
        if (activeModels && !activeModels[r[0]]) { return false; }
        if (activeMethods && !activeMethods[r[1]]) { return false; }
        return true;
      });
    }
    function directionOfLfc(lfc) {
      if (lfc === null || lfc === undefined || typeof lfc === "boolean") { return null; }
      var v = Number(lfc);
      if (!isFinite(v)) { return null; }
      if (v > 0) { return "up"; }
      if (v < 0) { return "down"; }
      return "zero";
    }
    function familyMatches(gene, resolved) {
      var families = gene.families || [];
      if (!families.length) { return false; }
      if (resolved.mode === "family_id") {
        var ids = resolved.norm_ids || [];
        return families.some(function (f) {
          return ids.indexOf(normalizeText(f.family_id)) >= 0;
        });
      }
      var keys = resolved.keys || [];
      return families.some(function (f) {
        var key = [f.family_source || "", normalizeText(f.family_id)];
        return keys.some(function (k) {
          return k[0] === key[0] && k[1] === key[1];
        });
      });
    }
    function termMatches(entry, gid, gene) {
      var kind = entry.kind, term = entry.term || {};
      if (kind === "free_text") {
        return entry.result && entry.result.status === "found" &&
          entry.result.selected_gene_id === gid;
      }
      if (kind === "threshold") {
        var rows = activeDeRows(gene);
        for (var i = 0; i < rows.length; i++) {
          var val = null;
          if (term.facet === "log2fc") { val = rows[i][2]; }
          else if (term.facet === "padj") { val = rows[i][3]; }
          else if (term.facet === "pvalue") { val = rows[i][4]; }
          else if (term.facet === "stat") { val = rows[i][5]; }
          else if (term.facet === "abs_log2fc") {
            val = (rows[i][2] === null || rows[i][2] === undefined) ? null : Math.abs(Number(rows[i][2]));
          }
          if (compareValues(val, term.op, term.value)) { return true; }
        }
        return false;
      }
      if (kind === "facet") {
        var facet = term.facet, res = entry.resolved || {};
        if (facet === "model") {
          var mi = modelIdxBySlug[res.value];
          return mi !== undefined && geneHasDeModel(gene, mi);
        }
        if (facet === "method") {
          var ki = methodIdxByKey[res.value];
          if (ki === undefined) { return false; }
          var rowsM = activeDeRows(gene);
          for (var j = 0; j < rowsM.length; j++) {
            if (rowsM[j][1] === ki) { return true; }
          }
          return false;
        }
        if (facet === "direction") {
          var wanted = res.value;
          var rowsD = activeDeRows(gene);
          if (wanted === "none") {
            for (var d = 0; d < rowsD.length; d++) {
              if (directionOfLfc(rowsD[d][2]) !== null) { return false; }
            }
            return true;
          }
          for (var d2 = 0; d2 < rowsD.length; d2++) {
            if (directionOfLfc(rowsD[d2][2]) === wanted) { return true; }
          }
          return false;
        }
        if (facet === "consensus") {
          var consRows = geneConsRows(gene);
          for (var c = 0; c < consRows.length; c++) {
            var row = consRows[c];
            if (activeModels && !activeModels[row[0]]) { continue; }
            var status = consStatuses[row[1]];
            if (status && normalizeText(status) === res.value) { return true; }
          }
          return false;
        }
        if (facet === "family" || facet === "orthogroup") { return familyMatches(gene, res); }
        if (facet === "family_source") {
          return (gene.families || []).some(function (f) {
            return normalizeText(f.family_source) === res.norm;
          });
        }
        if (facet === "panel") {
          return (gene.panels || []).some(function (p) {
            return normalizeText(p.panel_id) === normalizeText(res.value);
          });
        }
        return false;
      }
      if (kind === "consensus_threshold") {
        var cRows = geneConsRows(gene);
        for (var cc = 0; cc < cRows.length; cc++) {
          var cr = cRows[cc];
          if (activeModels && !activeModels[cr[0]]) { continue; }
          var nAvail = cr[2], nSig = cr[3];
          if (nSig === null || nSig === undefined) { continue; }
          if (term.n !== null && term.n !== undefined) {
            if (nAvail === null || nAvail === undefined || parseInt(nAvail, 10) !== parseInt(term.n, 10)) { continue; }
          }
          if (compareValues(nSig, term.op, Number(term.k))) { return true; }
        }
        return false;
      }
      return false;
    }
    var matched = [];
    genesSortedIds.forEach(function (gid) {
      var gene = byId[gid];
      var ok = false;
      for (var g = 0; g < resolvedGroups.length; g++) {
        var all = true;
        for (var t = 0; t < resolvedGroups[g].length; t++) {
          if (!termMatches(resolvedGroups[g][t], gid, gene)) { all = false; break; }
        }
        if (all) { ok = true; break; }
      }
      if (ok) { matched.push(gid); }
    });
    var total = matched.length;
    var shown = matched.slice(0, maxResults);
    var truncated = total > shown.length;
    result.total_matches = total;
    result.shown_matches = shown.length;
    result.truncated = truncated;
    if (total) {
      result.status = "found";
      result.matches = shown;
      var msg = "Matched " + total + " gene(s)";
      if (truncated) { msg += "; showing first " + shown.length + " (cap " + maxResults + ")"; }
      result.message = msg + ".";
    } else {
      result.status = "not_found";
      result.message = "No genes match the structured query in the current experiment index. No record was synthesized.";
    }
    return result;
  }
  function downloadTextFile(filename, text, mime) {
    var blob = new Blob([text], { type: mime || "text/plain;charset=utf-8" });
    var a = document.createElement("a");
    a.href = URL.createObjectURL(blob);
    a.download = filename;
    document.body.appendChild(a);
    a.click();
    a.remove();
  }
  function maxSelectionGenes() {
    var v = (DATA.limits && DATA.limits.max_selection_genes !== undefined)
      ? parseInt(DATA.limits.max_selection_genes, 10) : 5000;
    return (isFinite(v) && v > 0) ? v : 5000;
  }
  function selectedGeneCount() { return selectedGeneOrder.length; }
  function setSelectionStatus(text) {
    var el = document.getElementById("selection-status");
    if (el) { el.textContent = text || ""; }
  }
  function updateSelectionUi() {
    var countEl = document.getElementById("selection-count");
    if (countEl) {
      countEl.textContent = LF(
        "selection_count",
        "Selected genes: {count} (limit {cap})",
        { count: selectedGeneOrder.length, cap: maxSelectionGenes() }
      );
    }
    var cmdEl = document.getElementById("selection-command");
    if (cmdEl) {
      var resultsDir = DATA.results_dir || "results";
      var cmd = "python bin/rtrans-gene-panel --results " + resultsDir +
        " --config config/config.yaml --out results/gene_panels_custom " +
        "--panel custom --genes-file gene_lookup_selection.tsv";
      if (cmdEl.value !== cmd) { cmdEl.value = cmd; }
    }
    Array.prototype.forEach.call(
      document.querySelectorAll("input[data-select-gene]"),
      function (cb) {
        var gid = cb.getAttribute("data-select-gene");
        cb.checked = !!selectedGeneIds[gid];
      }
    );
  }
  function toggleSelectedGene(gid, on) {
    if (!gid) { return; }
    if (on) {
      if (selectedGeneIds[gid]) { return; }
      if (selectedGeneOrder.length >= maxSelectionGenes()) {
        setSelectionStatus(LF(
          "selection_limit_reached",
          "Selection limit reached ({cap}); clear or export the current selection first.",
          { cap: maxSelectionGenes() }
        ));
        updateSelectionUi();
        return;
      }
      selectedGeneIds[gid] = true;
      selectedGeneOrder.push(gid);
      setSelectionStatus("");
    } else {
      if (!selectedGeneIds[gid]) { return; }
      delete selectedGeneIds[gid];
      selectedGeneOrder = selectedGeneOrder.filter(function (x) { return x !== gid; });
      setSelectionStatus("");
    }
    updateSelectionUi();
  }
  function clearSelection() {
    selectedGeneIds = Object.create(null);
    selectedGeneOrder = [];
    setSelectionStatus("");
    updateSelectionUi();
  }
  function selectAllResults() {
    var ids = [];
    var seenId = Object.create(null);
    Array.prototype.forEach.call(
      document.querySelectorAll("input[data-select-gene]"),
      function (cb) {
        var gid = cb.getAttribute("data-select-gene");
        if (gid && !seenId[gid]) { seenId[gid] = true; ids.push(gid); }
      }
    );
    lastSelectableGeneIds.forEach(function (gid) {
      if (gid && !seenId[gid]) { seenId[gid] = true; ids.push(gid); }
    });
    var added = 0, skipped = 0;
    for (var i = 0; i < ids.length; i++) {
      var gid = ids[i];
      if (!byId[gid] || selectedGeneIds[gid]) { continue; }
      if (selectedGeneOrder.length >= maxSelectionGenes()) { skipped++; continue; }
      selectedGeneIds[gid] = true;
      selectedGeneOrder.push(gid);
      added++;
    }
    if (skipped) {
      setSelectionStatus(LF(
        "selection_select_all_truncated",
        "Selected {added}; {skipped} result(s) omitted by selection limit {cap}.",
        { added: added, skipped: skipped, cap: maxSelectionGenes() }
      ));
    } else {
      setSelectionStatus("");
    }
    updateSelectionUi();
  }
  function selectionTsvText() {
    function clean(v) {
      return String(v == null ? "" : v).replace(/[\t\r\n]+/g, " ");
    }
    var lines = ["gene_id\tsymbol\tbiotype\tdescription\tentrez\taliases"];
    selectedGeneOrder.forEach(function (gid) {
      var g = byId[gid];
      if (!g) { return; }
      var aliases = (g.aliases || []).join(";");
      lines.push([gid, g.symbol || "", g.biotype || "", g.description || "",
        g.entrez || "", aliases].map(clean).join("\t"));
    });
    return lines.join("\n") + "\n";
  }
  function selectionIdsText() {
    return selectedGeneOrder.length ? (selectedGeneOrder.join("\n") + "\n") : "";
  }
  function exportSelectionTsv() {
    downloadTextFile("gene_lookup_selection.tsv", selectionTsvText(),
      "text/tab-separated-values;charset=utf-8");
  }
  function exportSelectionIds() {
    downloadTextFile("gene_lookup_selection_ids.txt", selectionIdsText(),
      "text/plain;charset=utf-8");
  }
  function bulkInputTokens(raw) {
    var text = String(raw == null ? "" : raw).trim();
    if (!text) { return []; }
    return text.split(/[\s,]+/).filter(function (t) { return t.length > 0; });
  }
  function bulkSearchGenes(rawInput) {
    var tokens = bulkInputTokens(rawInput);
    var maxItems = (DATA.limits && DATA.limits.max_bulk_items !== undefined)
      ? parseInt(DATA.limits.max_bulk_items, 10) : 2000;
    if (!isFinite(maxItems) || maxItems < 0) { maxItems = 2000; }
    var maxCand = (DATA.limits && DATA.limits.max_bulk_candidates_per_item !== undefined)
      ? parseInt(DATA.limits.max_bulk_candidates_per_item, 10) : 20;
    if (!isFinite(maxCand) || maxCand < 0) { maxCand = 20; }
    var result = {
      status: tokens.length ? "ok" : "empty_query",
      message: "",
      inputs_total: tokens.length,
      inputs_processed: 0,
      omitted: 0,
      truncated: false,
      max_items: maxItems,
      max_candidates_per_item: maxCand,
      rows: [],
      summary: { total_inputs: tokens.length, processed_inputs: 0,
        omitted_inputs: 0, mapped: 0, unmapped: 0, ambiguous: 0,
        duplicate: 0, empty: 0 }
    };
    if (!tokens.length) {
      result.message = L("bulk_empty_msg", "Enter or upload a gene list (IDs/symbols/aliases/Entrez).");
      return result;
    }
    var kept = tokens.slice(0, maxItems);
    var omitted = Math.max(0, tokens.length - kept.length);
    var seen = Object.create(null);
    var rows = [];
    var summary = result.summary;
    kept.forEach(function (token, idx) {
      var pos = idx + 1;
      var norm = normalizeText(token);
      if (!norm) {
        rows.push({ input_index: pos, input: token, normalized_input: norm,
          status: "empty", gene_id: null, symbol: null, biotype: null,
          description: null, match_field: null, matched_value: null,
          match_type: null, duplicate_of: null, candidates: [],
          candidates_total: 0, candidates_truncated: false,
          message: "empty input token" });
        summary.empty++;
        return;
      }
      if (seen[norm]) {
        var first = seen[norm];
        var dup = Object.assign({}, first);
        dup.input_index = pos;
        dup.input = token;
        dup.normalized_input = norm;
        dup.status = "duplicate";
        dup.duplicate_of = first.input_index;
        dup.candidates = (first.candidates || []).slice();
        dup.message = "Duplicate of input #" + first.input_index + ".";
        rows.push(dup);
        summary.duplicate++;
        return;
      }
      var res = searchGenesIndexed(token);
      var row = { input_index: pos, input: token, normalized_input: norm,
        status: "unmapped", gene_id: null, symbol: null, biotype: null,
        description: null, match_field: null, matched_value: null,
        match_type: null, duplicate_of: null, candidates: [],
        candidates_total: 0, candidates_truncated: false,
        message: res.message || "" };
      if (res.status === "found") {
        row.status = "mapped";
        row.gene_id = res.selected_gene_id;
        row.match_type = res.match_type;
        var c = (res.candidates || [])[0] || {};
        row.symbol = c.symbol || null;
        row.biotype = c.biotype || null;
        row.description = c.description || null;
        row.match_field = c.match_field || null;
        row.matched_value = c.matched_value || null;
        summary.mapped++;
      } else if (res.status === "ambiguous") {
        var cands = (res.candidates || []).slice();
        var totalC = cands.length;
        var shownC = maxCand ? cands.slice(0, maxCand) : [];
        row.status = "ambiguous";
        row.candidates = shownC;
        row.candidates_total = totalC;
        row.candidates_truncated = totalC > shownC.length;
        summary.ambiguous++;
      } else if (res.status === "empty_query") {
        row.status = "empty"; summary.empty++;
      } else {
        summary.unmapped++;
      }
      seen[norm] = row;
      rows.push(row);
    });
    result.rows = rows;
    result.inputs_processed = rows.length;
    result.omitted = omitted;
    result.truncated = omitted > 0;
    summary.processed_inputs = rows.length;
    summary.omitted_inputs = omitted;
    result.message = "Processed " + rows.length + " input(s): " + summary.mapped +
      " mapped, " + summary.unmapped + " unmapped, " + summary.ambiguous +
      " ambiguous, " + summary.duplicate + " duplicate(s)" +
      (omitted ? ("; " + omitted + " input(s) omitted by cap max_bulk_items=" + maxItems) : "") + ".";
    return result;
  }
  function formatBulkResultsTsv(result) {
    function clean(v) {
      if (v === null || v === undefined) { return ""; }
      if (typeof v === "boolean") { return v ? "TRUE" : "FALSE"; }
      return String(v).replace(/\t/g, " ").replace(/\r/g, " ").replace(/\n/g, " ");
    }
    var header = ["input", "status", "gene_id", "symbol", "biotype", "description",
      "match_field", "matched_value", "match_type", "duplicate_of",
      "candidates_total", "candidates_truncated", "candidate_gene_ids",
      "candidates_json", "message"];
    var lines = [header.join("\t")];
    ((result && result.rows) || []).forEach(function (row) {
      var cands = row.candidates || [];
      var candIds = cands.map(function (c) { return c.gene_id; })
        .filter(function (x) { return x; }).join(";");
      var values = [row.input, row.status, row.gene_id, row.symbol, row.biotype,
        row.description, row.match_field, row.matched_value, row.match_type,
        row.duplicate_of, row.candidates_total, row.candidates_truncated,
        candIds, JSON.stringify(cands), row.message];
      lines.push(values.map(clean).join("\t"));
    });
    return lines.join("\n") + "\n";
  }
  function renderBulkResults(result) {
    lastBulkResult = result;
    var statusEl = document.getElementById("bulk-status");
    var summaryEl = document.getElementById("bulk-summary");
    var tbody = document.getElementById("bulk-results-body");
    if (!tbody) { return; }
    tbody.innerHTML = "";
    lastSelectableGeneIds = [];
    var s = result.summary || {};
    if (statusEl) {
      if (result.status === "empty_query") {
        statusEl.textContent = L("bulk_empty_msg", "Enter or upload a gene list (IDs/symbols/aliases/Entrez).");
        statusEl.className = "message";
      } else {
        statusEl.textContent = LF(
          "bulk_summary",
          "Processed {processed} of {total} input(s): {mapped} mapped, {unmapped} unmapped, {ambiguous} ambiguous, {duplicate} duplicate(s), omitted by cap {omitted} (cap {cap}).",
          { processed: result.inputs_processed, total: result.inputs_total,
            mapped: s.mapped || 0, unmapped: s.unmapped || 0,
            ambiguous: s.ambiguous || 0, duplicate: s.duplicate || 0,
            omitted: result.omitted || 0, cap: result.max_items }
        );
        statusEl.className = "message" + (result.truncated ? " error" : "");
      }
    }
    if (summaryEl) {
      summaryEl.textContent = L("bulk_candidate_cap_note",
        "Ambiguous candidates are capped per input; full candidates are in the exported TSV.") +
        " (" + L("bulk_export_hint", "Bulk export filename: gene_lookup_bulk_results.tsv") + ")";
    }
    var seenSelectable = {};
    (result.rows || []).forEach(function (row) {
      var tr = document.createElement("tr");
      function addCell(text, cls) {
        var td = document.createElement("td");
        if (cls) { td.className = cls; }
        td.textContent = text == null ? "" : String(text);
        tr.appendChild(td);
        return td;
      }
      addCell(row.input);
      addCell(row.status, "status-" + row.status);
      addCell(row.gene_id || "—");
      addCell(row.symbol || "—");
      var detail = [];
      if (row.biotype) { detail.push(row.biotype); }
      if (row.description) { detail.push(row.description); }
      if (row.match_field) { detail.push("match: " + row.match_field + " = " + (row.matched_value || "")); }
      if (row.duplicate_of) { detail.push(L("bulk_duplicate_of", "duplicate of") + " #" + row.duplicate_of); }
      if (row.message && row.status !== "mapped") { detail.push(row.message); }
      addCell(detail.join(" — "));
      var candText = "—";
      if ((row.candidates || []).length) {
        candText = row.candidates.map(function (c) {
          return c.gene_id + (c.symbol ? " (" + c.symbol + ")" : "");
        }).join("; ");
        if (row.candidates_truncated) {
          candText += " … (" + row.candidates.length + "/" + row.candidates_total + ")";
        }
      }
      addCell(candText);
      var selTd = document.createElement("td");
      if (row.status === "mapped" && row.gene_id && byId[row.gene_id]) {
        var cb = document.createElement("input");
        cb.type = "checkbox";
        cb.className = "search-item-check";
        cb.setAttribute("data-select-gene", row.gene_id);
        cb.checked = !!selectedGeneIds[row.gene_id];
        cb.setAttribute("aria-label", LF("select_gene_aria", "Select gene {gene_id}", { gene_id: row.gene_id }));
        cb.addEventListener("change", function () {
          toggleSelectedGene(row.gene_id, cb.checked);
        });
        selTd.appendChild(cb);
        if (!seenSelectable[row.gene_id]) {
          seenSelectable[row.gene_id] = true;
          lastSelectableGeneIds.push(row.gene_id);
        }
      } else {
        selTd.textContent = "—";
      }
      tr.appendChild(selTd);
      tbody.appendChild(tr);
    });
    updateSelectionUi();
  }
  function runBulkSearch() {
    var ta = document.getElementById("bulk-input");
    var result = bulkSearchGenes(ta ? ta.value : "");
    renderBulkResults(result);
  }
  function exportBulkTsv() {
    var result = lastBulkResult || bulkSearchGenes("");
    downloadTextFile("gene_lookup_bulk_results.tsv", formatBulkResultsTsv(result),
      "text/tab-separated-values;charset=utf-8");
  }
  function appendSearchCheckbox(li, gid) {
    var cb = document.createElement("input");
    cb.type = "checkbox";
    cb.className = "search-item-check";
    cb.setAttribute("data-select-gene", gid);
    cb.checked = !!selectedGeneIds[gid];
    cb.setAttribute("aria-label", LF("select_gene_aria", "Select gene {gene_id}", { gene_id: gid }));
    cb.addEventListener("click", function (ev) { ev.stopPropagation(); });
    cb.addEventListener("change", function () { toggleSelectedGene(gid, cb.checked); });
    li.appendChild(cb);
  }
  function renderStructuredResults(result) {
    var list = document.getElementById("search-results");
    var statusEl = document.getElementById("search-status");
    var countsEl = document.getElementById("search-counts");
    var input = document.getElementById("gene-search");
    list.innerHTML = "";
    currentCandidates = [];
    activeResultIndex = -1;
    lastSelectableGeneIds = [];
    if (statusEl) {
      statusEl.textContent = result.message || "";
      statusEl.className = "message" +
        ((result.status === "not_found" || result.status === "invalid_query" || result.status === "ambiguous") ? " error" : "");
    }
    if (countsEl) {
      if (result.status === "found" || result.status === "not_found") {
        countsEl.textContent = LF(
          "search_counts",
          "Matches: {shown} shown of {total}; search cap {cap}; truncated: {truncated}",
          { shown: result.shown_matches || 0, total: result.total_matches || 0,
            cap: result.max_results, truncated: (result.truncated ? "yes" : "no") }
        );
      } else {
        countsEl.textContent = "";
      }
    }
    if (result.status === "empty_query") {
      if (input) { input.setAttribute("aria-expanded", "false"); }
      return;
    }
    if (result.status === "not_found" || result.status === "invalid_query") {
      if (input) { input.setAttribute("aria-expanded", "false"); }
      return;
    }
    if (result.status === "ambiguous") {
      (result.candidates || []).slice(0, 50).forEach(function (c, idx) {
        var li = document.createElement("li");
        li.id = "search-option-" + idx;
        li.textContent = c.gene_id
          ? (c.gene_id + (c.symbol ? " (" + c.symbol + ")" : "") + " — " +
             (c.match_field || "") + " = " + (c.matched_value || ""))
          : ((c.facet || "facet") + ": " + (c.value || "") +
             (c.label && c.label !== c.value ? " (" + c.label + ")" : ""));
        if (c.gene_id && byId[c.gene_id]) {
          appendSearchCheckbox(li, c.gene_id);
          li.addEventListener("click", function () { selectGene(c.gene_id); });
        }
        list.appendChild(li);
      });
      if (input) { input.setAttribute("aria-expanded", "false"); }
      return;
    }
    var matches = (result.matches || []).map(function (gid) {
      var g = byId[gid] || {};
      return {
        gene_id: gid, symbol: g.symbol || null, biotype: g.biotype || null,
        description: g.description || null, match_field: "structured_query",
        matched_value: "", match_type: "structured_query", matched_fields: []
      };
    });
    var filtered = matches.filter(function (c) {
      return byId[c.gene_id] && passesFilter(byId[c.gene_id]);
    });
    if (!filtered.length && matches.length) {
      if (statusEl) {
        statusEl.textContent = L("search_hidden_by_filter",
          "Matches were found but are hidden by the current model/DE filter.");
        statusEl.className = "message error";
      }
      if (input) { input.setAttribute("aria-expanded", "false"); }
      return;
    }
    currentCandidates = filtered;
    filtered.forEach(function (c, idx) {
      var li = document.createElement("li");
      li.id = "search-option-" + idx;
      li.setAttribute("role", "option");
      li.setAttribute("aria-selected", "false");
      li.tabIndex = -1;
      appendSearchCheckbox(li, c.gene_id);
      var span = document.createElement("span");
      span.innerHTML = "<strong>" + escapeHtml(c.gene_id) + "</strong>" +
        (c.symbol ? " (" + escapeHtml(c.symbol) + ")" : "") +
        " <span class=\"hint\">" + escapeHtml(c.biotype || "biotype NA") +
        " — " + escapeHtml(c.description || "description NA") + "</span>";
      li.appendChild(span);
      li.addEventListener("click", function () { selectGene(c.gene_id); });
      list.appendChild(li);
      if (lastSelectableGeneIds.indexOf(c.gene_id) < 0) {
        lastSelectableGeneIds.push(c.gene_id);
      }
    });
    if (input) {
      input.setAttribute("aria-expanded", filtered.length ? "true" : "false");
    }
    if (filtered.length) {
      setActiveResult(0, false);
      if (result.status === "found" && filtered.length === 1 && result.total_matches === 1 &&
          selectedGeneId === null) {
        selectGene(filtered[0].gene_id);
      }
    }
    updateSelectionUi();
  }
  function renderSearchResults(result) {
    var list = document.getElementById("search-results");
    var statusEl = document.getElementById("search-status");
    var countsEl = document.getElementById("search-counts");
    var input = document.getElementById("gene-search");
    list.innerHTML = "";
    currentCandidates = [];
    activeResultIndex = -1;
    lastSelectableGeneIds = [];
    if (statusEl) {
      statusEl.textContent = result.message || "";
      statusEl.className = "message" + (result.status === "not_found" ? " error" : "");
    }
    if (countsEl) {
      if (result.status === "found" || result.status === "ambiguous") {
        countsEl.textContent = LF(
          "search_candidates_count",
          "Candidates: {count}",
          { count: (result.candidates || []).length }
        );
      } else {
        countsEl.textContent = "";
      }
    }
    if (result.status === "empty_query") {
      if (input) { input.setAttribute("aria-expanded", "false"); }
      return;
    }
    var filtered = (result.candidates || []).filter(function (c) {
      return byId[c.gene_id] && passesFilter(byId[c.gene_id]);
    });
    if (result.status === "not_found") {
      if (input) { input.setAttribute("aria-expanded", "false"); }
      return;
    }
    if (!filtered.length && (result.candidates || []).length) {
      if (statusEl) {
        statusEl.textContent = L("search_hidden_by_filter",
          "Matches were found but are hidden by the current model/DE filter.");
        statusEl.className = "message error";
      }
      if (input) { input.setAttribute("aria-expanded", "false"); }
      return;
    }
    currentCandidates = filtered;
    filtered.forEach(function (c, idx) {
      var li = document.createElement("li");
      li.id = "search-option-" + idx;
      li.setAttribute("role", "option");
      li.setAttribute("aria-selected", "false");
      li.tabIndex = -1;
      appendSearchCheckbox(li, c.gene_id);
      var span = document.createElement("span");
      span.innerHTML = "<strong>" + escapeHtml(c.gene_id) + "</strong>" +
        (c.symbol ? " (" + escapeHtml(c.symbol) + ")" : "") +
        " <span class=\"hint\">match: " + escapeHtml(c.match_field) +
        " = " + escapeHtml(c.matched_value) + "</span>" +
        " <span class=\"hint\">" + escapeHtml(c.biotype || "biotype NA") +
        " — " + escapeHtml(c.description || "description NA") + "</span>";
      li.appendChild(span);
      li.addEventListener("click", function () { selectGene(c.gene_id); });
      list.appendChild(li);
      if (lastSelectableGeneIds.indexOf(c.gene_id) < 0) {
        lastSelectableGeneIds.push(c.gene_id);
      }
    });
    if (input) {
      input.setAttribute("aria-expanded", filtered.length ? "true" : "false");
    }
    if (result.status === "found" && filtered.length === 1) {
      setActiveResult(0, false);
      if (selectedGeneId === null) { selectGene(filtered[0].gene_id); }
    } else if (filtered.length) {
      setActiveResult(0, false);
    }
    updateSelectionUi();
  }
  function setActiveResult(idx, focusInput) {
    var list = document.getElementById("search-results");
    var input = document.getElementById("gene-search");
    var items = list ? list.querySelectorAll("li[role='option']") : [];
    if (!items.length) { return; }
    if (idx < 0) { idx = 0; }
    if (idx >= items.length) { idx = items.length - 1; }
    activeResultIndex = idx;
    Array.prototype.forEach.call(items, function (li, i) {
      li.setAttribute("aria-selected", i === idx ? "true" : "false");
    });
    if (input) { input.setAttribute("aria-activedescendant", items[idx].id); }
    if (focusInput && input) { input.focus(); }
  }
  function renderGeneFilteredOut(g) {
    var detail = document.getElementById("gene-detail");
    if (!detail) { return; }
    var f = filterActive();
    var why = f.model
      ? ("model '" + f.model + "' has no DE estimates for this gene")
      : "the current filter";
    detail.innerHTML =
      "<div class=\"card\"><h2 id=\"gene-detail-heading\" tabindex=\"-1\">Gene detail</h2>" +
      "<p class=\"message error\">Gene " + escapeHtml(g ? g.gene_id : "") +
      " is hidden by the current filter (" + escapeHtml(why) +
      "). Choose \"All models\" or uncheck \"Only genes with DE estimates\" to view it.</p></div>";
    var heading = document.getElementById("gene-detail-heading");
    if (heading) { try { heading.focus(); } catch (e) {} }
  }
  function selectGene(gid) {
    var g = byId[gid];
    if (!g) { return; }
    selectedGeneId = gid;
    if (!passesFilter(g)) {
      renderGeneFilteredOut(g);
      return;
    }
    var detail = document.getElementById("gene-detail");
    if (detail && !g.model_data) {
      detail.innerHTML =
        "<div class=\"card\"><h2 id=\"gene-detail-heading\" tabindex=\"-1\">" +
        escapeHtml(g.symbol || g.gene_id) + " <code>" + escapeHtml(g.gene_id) +
        "</code></h2><p class=\"hint\">Loading gene detail data…</p></div>";
    }
    ensureModelData(g).then(function () {
      if (selectedGeneId !== gid) { return; }
      renderGene(g);
    }).catch(function (err) {
      if (selectedGeneId !== gid) { return; }
      var box = document.getElementById("gene-detail");
      if (box) {
        box.innerHTML =
          "<div class=\"card\"><h2 id=\"gene-detail-heading\" tabindex=\"-1\">Gene detail</h2>" +
          "<p class=\"message error\">Embedded gene data could not be decoded: " +
          escapeHtml(err && err.message ? err.message : String(err)) + "</p></div>";
      }
    });
  }
  function linkList(links) {
    if (!links || !links.length) { return "<p class=\"hint\">No external links evaluated.</p>"; }
    return "<ul>" + links.map(function (l) {
      var label = escapeHtml(l.label || l.resource);
      if (l.status === "available" && l.url) {
        return "<li><a href=\"" + escapeHtml(l.url) + "\" target=\"_blank\" rel=\"noopener noreferrer\">" +
          label + "</a> <span class=\"status ok\">available</span> <span class=\"hint\">" +
          escapeHtml(l.reason || "") + "</span></li>";
      }
      return "<li><span>" + label + "</span> <span class=\"status na\">unavailable</span> " +
        "<span class=\"hint\">" + escapeHtml(l.reason || "") + "</span></li>";
    }).join("") + "</ul>";
  }
  function renderAnnotation(g) {
    var missing = (g.annotation_missing_fields || []);
    var covRows = (DATA.annotation_coverage && DATA.annotation_coverage.identifier_mapping) || [];
    var covBits = covRows.filter(function (r) {
      return ["gene_id", "symbol", "entrez"].indexOf(r.identifier) >= 0;
    }).map(function (r) {
      return "<tr><td>" + escapeHtml(r.identifier) + "</td><td>" +
        escapeHtml(r.status || "NA") + "</td><td>" + fmtVal(r.present) + " / " +
        fmtVal(r.total) + "</td><td>" + fmtVal(r.ambiguous) + "</td><td>" +
        escapeHtml(r.details || "") + "</td></tr>";
    }).join("");
    return "<div class=\"card\"><h2>Annotation</h2>" +
      "<p><strong>Symbol:</strong> " + escapeHtml(g.symbol || "NA") +
      " &nbsp; <strong>Biotype:</strong> " + escapeHtml(g.biotype || "NA") +
      " &nbsp; <strong>Entrez:</strong> " + escapeHtml(g.entrez || "NA") + "</p>" +
      "<p><strong>Description:</strong> " + escapeHtml(g.description || "NA") + "</p>" +
      "<p><strong>Aliases:</strong> " + escapeHtml((g.aliases || []).join(", ") || "none") + "</p>" +
      "<p><strong>Annotation status:</strong> " + escapeHtml(g.annotation_status || "NA") +
      (missing.length ? " (missing fields: " + escapeHtml(missing.join(", ")) + ")" : "") +
      " &nbsp; <span class=\"hint\">source: " + escapeHtml((DATA.annotation && DATA.annotation.source_file) || "NA") +
      "</span></p>" +
      "<p><strong>Annotation coverage:</strong> " +
      escapeHtml((DATA.annotation_coverage && DATA.annotation_coverage.status) || "not available") +
      "</p>" +
      (covBits ? "<div class=\"table-wrap\"><table><caption>Identifier mapping coverage</caption>" +
        "<thead><tr><th scope=\"col\">identifier</th><th scope=\"col\">status</th>" +
        "<th scope=\"col\">present / total</th><th scope=\"col\">ambiguous</th>" +
        "<th scope=\"col\">details</th></tr></thead><tbody>" + covBits +
        "</tbody></table></div>" : "") +
      "</div>";
  }
  function renderExpression(g) {
    var models = activeModels();
    var rows = models.map(function (m) {
      var em = m.expression || {};
      var rec = ((g.model_data || {})[m.slug] || {}).expression;
      var status = em.status === "ok"
        ? (rec ? "ok" : "gene not present in CPM matrix (NA; no zero-fill)")
        : (em.reason || em.status || "not available");
      if (!rec) {
        return "<div class=\"card\"><h3>" + escapeHtml(m.name) +
          " <code>" + escapeHtml(m.slug) + "</code></h3>" +
          "<p class=\"missing\">" + escapeHtml(status) + "</p>" +
          (em.source_url ? "<p class=\"hint\">source: <a href=\"" + escapeHtml(em.source_url) +
            "\">" + escapeHtml(em.source_file || "CPM matrix") + "</a></p>" : "") +
          "</div>";
      }
      var recSourceFile = rec.source_file || em.source_file || "NA";
      var recSourceUrl = rec.source_url || em.source_url || null;
      var recSourceType = rec.source_type || em.source_type || "NA";
      var stats = "<p><strong>Source:</strong> " +
        (recSourceUrl ? "<a href=\"" + escapeHtml(recSourceUrl) + "\">" +
          escapeHtml(recSourceFile) + "</a>" : escapeHtml(recSourceFile)) +
        " (" + escapeHtml(recSourceType) + ") &nbsp; <strong>samples:</strong> " +
        fmtVal(rec.n_samples) + " (finite: " + fmtVal(rec.n_finite) + ")" +
        " &nbsp; <strong>mean CPM:</strong> " + fmtNum(rec.mean_cpm, 6) +
        " &nbsp; <strong>median CPM:</strong> " + fmtNum(rec.median_cpm, 6) +
        " &nbsp; <strong>range:</strong> " + fmtNum(rec.min_cpm, 6) + " – " +
        fmtNum(rec.max_cpm, 6) + " &nbsp; <strong>mean log2(CPM+1):</strong> " +
        fmtNum(rec.mean_log2cpm, 6) + "</p>";
      var sampleTable = "";
      if (rec.sample_expression &&
          (rec.sample_expression.cpm || rec.sample_expression.log2cpm)) {
        var se = rec.sample_expression;
        var seSamples = se.samples || em.samples || [];
        var cpmVals = se.cpm || [];
        var log2Vals = se.log2cpm || [];
        var nRowsSample = Math.max(seSamples.length, cpmVals.length, log2Vals.length);
        var sampleHeaders = [["sample", 0], ["CPM", 1], ["log2(CPM+1)", 2]];
        var sampleHead = sampleHeaders.map(function (h) {
          return "<th scope=\"col\" aria-sort=\"none\"><button type=\"button\" class=\"sort-button\" " +
            "data-sample-sort=\"" + h[1] + "\" aria-label=\"Sort by " + escapeHtml(h[0]) + "\">" +
            escapeHtml(h[0]) + "</button></th>";
        }).join("");
        var sampleBody = [];
        for (var si = 0; si < nRowsSample; si++) {
          sampleBody.push("<tr data-original-index=\"" + si + "\"><td>" +
            escapeHtml(seSamples[si] !== undefined ? seSamples[si] : ("sample_" + (si + 1))) +
            "</td><td>" + fmtNum(cpmVals[si], 6) + "</td><td>" +
            fmtNum(log2Vals[si], 6) + "</td></tr>");
        }
        var sampleKey = escapeHtml(m.slug);
        sampleTable = "<details open><summary>Sample-level CPM / log2(CPM+1) (" +
          nRowsSample + " samples; sortable/filterable)</summary>" +
          "<div class=\"table-controls\">" +
          "<label>Filter sample or value <input type=\"search\" class=\"sample-filter\" " +
          "data-sample-filter=\"" + sampleKey + "\" placeholder=\"sample or value\" autocomplete=\"off\"></label>" +
          "<button type=\"button\" class=\"sample-reset\" data-sample-reset=\"" + sampleKey +
          "\">Clear filter and sort</button>" +
          "<span class=\"hint sample-count\" data-sample-count=\"" + sampleKey +
          "\">Showing " + nRowsSample + " of " + nRowsSample + " rows</span>" +
          "</div>" +
          "<div class=\"table-wrap\"><table class=\"sample-expression-table\" data-sample-table=\"" +
          sampleKey + "\"><caption>" + escapeHtml(m.name) +
          " sample-level expression; columns sortable (CPM and log2(CPM+1) numeric), " +
          "NA values stay NA and sort last</caption>" +
          "<thead><tr>" + sampleHead + "</tr></thead><tbody>" +
          sampleBody.join("") + "</tbody></table></div></details>";
      } else {
        sampleTable = "<p class=\"hint\">Sample-level CPM/log2(CPM+1) is not embedded in this HTML (" +
          escapeHtml(em.sample_level_status || "not embedded") +
          "); per-sample values remain available in the linked CPM matrix source file.</p>";
      }
      return "<div class=\"card\"><h3>" + escapeHtml(m.name) + " <code>" +
        escapeHtml(m.slug) + "</code></h3>" + stats + sampleTable + "</div>";
    }).join("");
    return "<section aria-labelledby=\"expression-heading\"><h2 id=\"expression-heading\">Normalized expression (CPM)</h2>" +
      "<p class=\"hint\">log2(CPM + 1) is a descriptive transform; missing/absent values are never zero-filled.</p>" +
      rows + "</section>";
  }
  function significanceText(rec) {
    if (rec.model_class === "descriptive") {
      return "not applicable (descriptive two-sample; no p-values)";
    }
    if (rec.significance_status) { return rec.significance_status; }
    return rec.model_class || "NA";
  }
  function finiteNum(v) {
    if (v === null || v === undefined || typeof v === "boolean") { return null; }
    var n = Number(v);
    return isFinite(n) ? n : null;
  }
  function ciPair(rec) {
    var lo = finiteNum(rec ? rec.lfc_ci_low : null);
    var hi = finiteNum(rec ? rec.lfc_ci_high : null);
    if (lo === null || hi === null) { return [null, null]; }
    return [lo, hi];
  }
  function heatmapClass(rec, modelClass) {
    if (!rec) { return "hm-na"; }
    if (modelClass === "descriptive") { return "hm-desc"; }
    var lfc = finiteNum(rec.log2fc);
    if (lfc === null) { return "hm-na"; }
    if (lfc > 0) { return "hm-up"; }
    if (lfc < 0) { return "hm-down"; }
    return "hm-zero";
  }
  function renderEvidenceHeatmap(g, models) {
    var present = Object.create(null);
    var labels = Object.create(null);
    models.forEach(function (m) {
      (m.de_methods || []).forEach(function (ms) {
        if (ms.method_key) {
          present[ms.method_key] = true;
          if (!labels[ms.method_key]) { labels[ms.method_key] = ms.method_label || ms.method_key; }
        }
      });
      var md = ((g.model_data || {})[m.slug] || {});
      (md.de || []).forEach(function (r) {
        if (r.method_key) { present[r.method_key] = true; }
      });
    });
    var order = (DATA.provenance && DATA.provenance.method_order) || [];
    var cols = [];
    order.forEach(function (k) { if (present[k]) { cols.push(k); } });
    Object.keys(present).sort().forEach(function (k) {
      if (cols.indexOf(k) < 0) { cols.push(k); }
    });
    if (!cols.length) { return ""; }
    var head = "<tr><th scope=\"col\">model</th>" + cols.map(function (k) {
      return "<th scope=\"col\">" + escapeHtml(labels[k] || k) + "</th>";
    }).join("") + "</tr>";
    var body = models.map(function (m) {
      var md = ((g.model_data || {})[m.slug] || {});
      var byMethod = Object.create(null);
      (md.de || []).forEach(function (r) { byMethod[r.method_key] = r; });
      var metaBy = Object.create(null);
      (m.de_methods || []).forEach(function (ms) { metaBy[ms.method_key] = ms; });
      var cells = cols.map(function (k) {
        var rec = byMethod[k];
        var ms = metaBy[k];
        if (!rec) {
          var status = ms ? (ms.status || "not_available") : "not_available";
          var why = ms ? (ms.reason || ms.status || "") : "method not available for this model";
          return "<td class=\"hm-na\" title=\"" + escapeHtml(why) + "\">NA<br>" +
            "<span class=\"hint\">" + escapeHtml(status) + "</span></td>";
        }
        var cls = heatmapClass(rec, rec.model_class || m.model_class);
        var arrow = cls === "hm-up" ? "↑" : (cls === "hm-down" ? "↓" : "•");
        var padjText = rec.model_class === "descriptive" || m.model_class === "descriptive"
          ? "no p-values" : "FDR " + fmtNum(rec.padj, 3);
        return "<td class=\"" + cls + "\">" + arrow + " " +
          escapeHtml(fmtNum(rec.log2fc, 3)) + "<br><span class=\"hint\">" +
          escapeHtml(padjText) + "</span></td>";
      }).join("");
      return "<tr><th scope=\"row\">" + escapeHtml(m.name || m.slug) +
        " <code>" + escapeHtml(m.slug) + "</code></th>" + cells + "</tr>";
    }).join("");
    var cap = L("de_heatmap_caption",
      "Compact method × model evidence heatmap (direction, log2FC, FDR)");
    return "<figure class=\"evidence-visual\"><figcaption>" + escapeHtml(cap) +
      "</figcaption><div class=\"table-wrap\"><table class=\"evidence-heatmap\">" +
      "<caption>" + escapeHtml(cap) + "</caption><thead>" + head +
      "</thead><tbody>" + body + "</tbody></table></div></figure>";
  }
  function renderForestSvg(m, entries) {
    var rows = entries || [];
    if (!rows.length) { return ""; }
    var maxAbs = 0.5;
    rows.forEach(function (e) {
      var lfc = finiteNum(e.lfc);
      if (lfc !== null) { maxAbs = Math.max(maxAbs, Math.abs(lfc)); }
      if (e.lo !== null && e.lo !== undefined) { maxAbs = Math.max(maxAbs, Math.abs(Number(e.lo))); }
      if (e.hi !== null && e.hi !== undefined) { maxAbs = Math.max(maxAbs, Math.abs(Number(e.hi))); }
    });
    maxAbs = maxAbs * 1.1;
    var width = 760, left = 210, right = 220, rowH = 22, top = 26, bottom = 32;
    var plotW = width - left - right;
    var height = top + rows.length * rowH + bottom;
    var center = left + plotW / 2;
    function xOf(v) { return center + (v / maxAbs) * (plotW / 2); }
    var zeroX = xOf(0);
    var cap = L("de_forest_caption",
      "Forest plot of log2FC (95% CI when available; points without CI show exact available metrics only)");
    var svg = "<svg class=\"forest-svg\" viewBox=\"0 0 " + width + " " + height +
      "\" role=\"img\" aria-label=\"" + escapeHtml(cap + ": " + (m.name || m.slug)) +
      "\"><title>" + escapeHtml((m.name || m.slug) + " — " + cap) + "</title>";
    svg += "<line class=\"forest-axis\" x1=\"" + left + "\" y1=\"" + top +
      "\" x2=\"" + left + "\" y2=\"" + (height - bottom) + "\"></line>";
    svg += "<line class=\"forest-zero\" x1=\"" + zeroX + "\" y1=\"" + top +
      "\" x2=\"" + zeroX + "\" y2=\"" + (height - bottom) + "\"></line>";
    svg += "<text class=\"forest-label\" x=\"" + left + "\" y=\"" + (height - 8) +
      "\">-" + escapeHtml(fmtNum(maxAbs, 3)) + "</text>";
    svg += "<text class=\"forest-label\" x=\"" + zeroX + "\" y=\"" + (height - 8) +
      "\" text-anchor=\"middle\">0</text>";
    svg += "<text class=\"forest-label\" x=\"" + (left + plotW) + "\" y=\"" +
      (height - 8) + "\" text-anchor=\"end\">+" + escapeHtml(fmtNum(maxAbs, 3)) + "</text>";
    rows.forEach(function (e, i) {
      var y = top + i * rowH + rowH / 2;
      var label = String(e.label || e.method_key || "");
      if (label.length > 34) { label = label.slice(0, 31) + "..."; }
      svg += "<text class=\"forest-label\" x=\"6\" y=\"" + (y + 4) + "\">" +
        escapeHtml(label) + "</text>";
      var lfc = finiteNum(e.lfc);
      if (lfc === null) {
        svg += "<text class=\"forest-na\" x=\"" + left + "\" y=\"" + (y + 4) +
          "\">NA</text>";
        return;
      }
      var hasCi = e.lo !== null && e.lo !== undefined && e.hi !== null && e.hi !== undefined;
      if (hasCi) {
        svg += "<line class=\"forest-ci\" x1=\"" + xOf(Number(e.lo)).toFixed(2) +
          "\" y1=\"" + y + "\" x2=\"" + xOf(Number(e.hi)).toFixed(2) +
          "\" y2=\"" + y + "\"></line>";
      }
      svg += "<circle class=\"" + (hasCi ? "forest-point" : "forest-point-noci") +
        "\" cx=\"" + xOf(lfc).toFixed(2) + "\" cy=\"" + y + "\" r=\"3.5\"></circle>";
      if (hasCi) {
        svg += "<text class=\"forest-na\" x=\"" + (left + plotW + 8) + "\" y=\"" +
          (y + 4) + "\">" + escapeHtml(fmtNum(lfc, 3) + " [" +
          fmtNum(e.lo, 3) + ", " + fmtNum(e.hi, 3) + "]") + "</text>";
      } else {
        svg += "<text class=\"forest-na\" x=\"" + (left + plotW + 8) + "\" y=\"" +
          (y + 4) + "\">" + escapeHtml(L("de_ci_unavailable", "CI not available")) + "</text>";
      }
    });
    svg += "</svg>";
    return "<figure class=\"evidence-visual\">" + svg + "</figure>";
  }
  function renderDe(g) {
    var models = activeModels();
    var heatmap = renderEvidenceHeatmap(g, models);
    var sections = models.map(function (m) {
      var md = ((g.model_data || {})[m.slug] || {});
      var geneDe = md.de || [];
      var byMethod = Object.create(null);
      geneDe.forEach(function (r) { byMethod[r.method_key] = r; });
      var methodMeta = Object.create(null);
      (m.de_methods || []).forEach(function (ms) { methodMeta[ms.method_key] = ms; });
      var forestEntries = [];
      var methodRows = (m.de_methods || []).map(function (ms) {
        var rec = byMethod[ms.method_key];
        var label = ms.method_label || ms.method_key;
        if (ms.status !== "ok") {
          forestEntries.push({ label: label, lfc: null, lo: null, hi: null });
          return "<tr><td>" + escapeHtml(label) +
            " <span class=\"hint\">" + escapeHtml(ms.source_file || "") + "</span></td>" +
            "<td>" + escapeHtml(ms.model_class || m.model_class) +
            "</td><td colspan=\"7\" class=\"missing\">" +
            escapeHtml(ms.status + ": " + (ms.reason || ms.status)) + "</td></tr>";
        }
        if (!rec) {
          forestEntries.push({ label: label, lfc: null, lo: null, hi: null });
          return "<tr><td>" + escapeHtml(label) +
            " <span class=\"hint\">" + escapeHtml(ms.source_file || "") + "</span></td>" +
            "<td>" + escapeHtml(ms.model_class) +
            "</td><td colspan=\"7\" class=\"missing\">gene not present in this method table (NA; no zero-fill)</td></tr>";
        }
        var meta = methodMeta[rec.method_key] || ms || {};
        var methodLabel = monoLabel(rec.method_key, meta);
        var sourceFile = meta.source_file || "";
        var modelClass = rec.model_class || meta.model_class || m.model_class;
        var effectColumn = meta.effect_column || "";
        var ci = ciPair(rec);
        forestEntries.push({
          label: methodLabel, lfc: rec.log2fc,
          lo: modelClass === "descriptive" ? null : ci[0],
          hi: modelClass === "descriptive" ? null : ci[1]
        });
        var ciCell;
        if (modelClass === "descriptive") {
          ciCell = "not applicable (descriptive two-sample; no CI)";
        } else if (ci[0] !== null && ci[1] !== null) {
          ciCell = "[" + fmtNum(ci[0], 5) + ", " + fmtNum(ci[1], 5) + "]";
        } else {
          ciCell = "<span class=\"hint\">" +
            escapeHtml(L("de_ci_unavailable", "CI not available")) + "</span>" +
            (rec.ci_status ? "<br><span class=\"hint\">" +
              escapeHtml(rec.ci_status) + "</span>" : "");
        }
        var noP = "not applicable (descriptive two-sample; no p-values)";
        var pvalueCell = modelClass === "descriptive" ? noP : fmtNum(rec.pvalue, 4);
        var padjCell = modelClass === "descriptive" ? noP : fmtNum(rec.padj, 4);
        var statCell = modelClass === "descriptive" ? noP : (
          rec.statistic === null || rec.statistic === undefined ? "NA" :
          escapeHtml(fmtNum(rec.statistic, 4) + (rec.statistic_label ? " " + rec.statistic_label : ""))
        );
        var logcpmCell = modelClass === "descriptive" ? "NA" : fmtNum(rec.logcpm, 4);
        return "<tr><td>" + escapeHtml(methodLabel) +
          " <span class=\"hint\">" + escapeHtml(sourceFile) + "</span></td>" +
          "<td><span class=\"badge " + escapeHtml(modelClass) + "\">" +
          escapeHtml(modelClass) + "</span></td>" +
          "<td>" + fmtNum(rec.log2fc, 6) + " " + escapeHtml(effectColumn) +
          "<br><span class=\"hint\">" + ciCell + "</span></td>" +
          "<td>" + pvalueCell + "</td>" +
          "<td>" + padjCell + "</td>" +
          "<td>" + statCell + "</td>" +
          "<td>" + logcpmCell + "</td>" +
          "<td>" + escapeHtml(rec.direction || "NA") + "</td>" +
          "<td>" + escapeHtml(significanceText(rec)) + "</td></tr>";
      }).join("");
      if (!methodRows) {
        methodRows = "<tr><td colspan=\"9\" class=\"missing\">No supported DE table declared for this model: " +
          escapeHtml(m.de_status_reason || m.model_class || "not available") + "</td></tr>";
      }
      var forestSvg = renderForestSvg(m, forestEntries);
      var consHtml = "";
      if (md.consensus) {
        var co = md.consensus;
        consHtml = "<p><strong>" + escapeHtml(L("consensus", "Method consensus:")) + "</strong> " +
          escapeHtml(co.consensus_status || "NA") +
          (co.consensus_direction ? " (" + escapeHtml(co.consensus_direction) + ")" : "") +
          "; agreeing methods " + fmtVal(co.n_methods_agreeing) + "/" +
          fmtVal(co.n_methods_available) +
          "; significant " + fmtVal(co.n_methods_significant) +
          " (up " + fmtVal(co.n_methods_significant_up) +
          ", down " + fmtVal(co.n_methods_significant_down) + ")" +
          "; score " + fmtNum(co.consensus_score, 4) +
          "; rank " + fmtVal(co.consensus_rank) +
          "; significant methods: " + escapeHtml(co.significant_methods || "none") +
          (co.missing_methods ? "; missing methods: " + escapeHtml(co.missing_methods) : "") +
          "</p>";
        if (co.evidence && typeof co.evidence === "object") {
          var evParts = Object.keys(co.evidence).map(function (k) {
            var e = co.evidence[k] || {};
            return escapeHtml(k) + ": status=" + escapeHtml(e.status || "NA") +
              ", threshold_lfc=" + fmtNum(e.threshold_lfc, 5) +
              ", effect_lfc=" + fmtNum(e.effect_lfc, 5) +
              ", padj=" + fmtNum(e.padj, 4) +
              ", significant=" + (e.significant === true ? "TRUE" : (e.significant === false ? "FALSE" : "NA")) +
              ", direction=" + escapeHtml(e.direction || "NA") +
              (e.reason ? ", reason=" + escapeHtml(e.reason) : "");
          });
          consHtml += "<p class=\"hint\"><strong>" +
            escapeHtml(L("consensus_evidence", "Per-method consensus evidence:")) +
            "</strong> " + evParts.join("; ") + "</p>";
        }
      } else if (m.comparison && m.comparison.consensus && m.comparison.consensus.status) {
        var mc = m.comparison.consensus;
        consHtml = "<p class=\"hint\"><strong>" +
          escapeHtml(L("consensus", "Method consensus:")) + "</strong> " +
          escapeHtml(mc.status) +
          (mc.reason ? " — " + escapeHtml(mc.reason) : "") + "</p>";
      }
      return "<div class=\"card\"><h3>" + escapeHtml(m.name) + " <code>" +
        escapeHtml(m.slug) + "</code> <span class=\"badge " +
        escapeHtml(m.model_class) + "\">" + escapeHtml(m.model_class) + "</span></h3>" +
        "<p class=\"hint\"><strong>Model status:</strong> " +
        escapeHtml(m.status) + "; <strong>direction/effect:</strong> " +
        escapeHtml(m.direction || "not recorded") +
        (m.effect_description ? " — " + escapeHtml(m.effect_description) : "") +
        (m.residual_df !== null && m.residual_df !== undefined
          ? "; residual df=" + fmtVal(m.residual_df)
          : (m.residual_df_reason ? "; residual df: " + escapeHtml(m.residual_df_reason) : "")) +
        "</p>" +
        "<div class=\"table-wrap\"><table><caption>" +
        escapeHtml(m.name + " — " + L("de_evidence_heading", "Multi-method DE evidence")) +
        "</caption><thead><tr><th scope=\"col\">method</th>" +
        "<th scope=\"col\">class</th><th scope=\"col\">log2FC (" +
        escapeHtml(L("de_ci95", "95% CI")) + ")</th>" +
        "<th scope=\"col\">" + escapeHtml(L("de_pvalue", "p-value")) + "</th>" +
        "<th scope=\"col\">FDR/padj</th>" +
        "<th scope=\"col\">" + escapeHtml(L("de_statistic", "statistic")) + "</th>" +
        "<th scope=\"col\">" + escapeHtml(L("de_logcpm", "logCPM")) + "</th>" +
        "<th scope=\"col\">direction</th>" +
        "<th scope=\"col\">status</th></tr></thead><tbody>" + methodRows +
        "</tbody></table></div>" + forestSvg + consHtml + "</div>";
    }).join("");
    return "<section aria-labelledby=\"de-heading\"><h2 id=\"de-heading\">" +
      escapeHtml(L("de_evidence_heading", "Multi-method DE evidence")) + "</h2>" +
      "<p class=\"hint\">All active/missing/skipped methods per model are listed with exact " +
      "available metrics; descriptive two-sample models never show inferential p-values; " +
      "95% CI is shown only where statistically sound and documented.</p>" +
      heatmap + sections + "</section>";
  }
  function monoLabel(methodKey, meta) {
    if (meta && meta.method_label) { return meta.method_label; }
    return methodKey || "NA";
  }
  function signAgreement(a, b) {
    if (a === null || a === undefined || b === null || b === undefined) { return "NA"; }
    if (!isFinite(Number(a)) || !isFinite(Number(b))) { return "NA"; }
    var x = Number(a), y = Number(b);
    if (x === 0 || y === 0) { return "zero"; }
    return (x > 0 && y > 0) || (x < 0 && y < 0) ? "agree" : "disagree";
  }
  function renderAgreement(g) {
    var models = activeModels();
    var blocks = models.map(function (m) {
      var comp = m.comparison || {};
      var md = ((g.model_data || {})[m.slug] || {});
      var geneDe = md.de || [];
      var pairRows = "";
      for (var i = 0; i < geneDe.length; i++) {
        for (var j = i + 1; j < geneDe.length; j++) {
          var a = geneDe[i], b = geneDe[j];
          var agree = signAgreement(a.log2fc, b.log2fc);
          var disagreement = (md.disagreements || []).filter(function (d) {
            return ((d.method_key_a === a.method_key && d.method_key_b === b.method_key) ||
                    (d.method_key_a === b.method_key && d.method_key_b === a.method_key));
          });
          pairRows += "<tr><td>" + escapeHtml(a.method_key) + " vs " +
            escapeHtml(b.method_key) + "</td><td>" + fmtNum(a.log2fc, 5) +
            "</td><td>" + fmtNum(b.log2fc, 5) + "</td><td>" + escapeHtml(agree) +
            "</td><td>" + (disagreement.length ? "listed in de_sign_disagreements.tsv" : "none") +
            "</td></tr>";
        }
      }
      if (!pairRows) {
        pairRows = "<tr><td colspan=\"5\" class=\"missing\">Fewer than two method estimates available for this gene/model; pairwise gene sign agreement is not available.</td></tr>";
      }
      var overviewRows = (comp.pairs || []).map(function (p) {
        return "<tr><td>" + escapeHtml(p.pair_id || (p.method_key_a + "__" + p.method_key_b)) +
          "</td><td>" + fmtNum(p.spearman_log2fc, 4) + "</td><td>" +
          fmtNum(p.pearson_log2fc, 4) + "</td><td>" + fmtVal(p.n_shared_genes) +
          "</td><td>" + fmtVal(p.n_sign_disagreements) + "</td><td>" +
          fmtNum(p.fraction_sign_disagreements, 4) + "</td><td>" +
          fmtVal(p.n_both_significant_opposite_direction) + "</td></tr>";
      }).join("");
      var consSummary = "";
      if (comp.consensus && comp.consensus.status) {
        var csum = comp.consensus.summary || {};
        var counts = comp.consensus.counts || {};
        consSummary = "<p><strong>Method consensus status:</strong> " +
          escapeHtml(comp.consensus.status) +
          (comp.consensus.reason ? " — " + escapeHtml(comp.consensus.reason) : "") +
          (csum.min_methods !== undefined && csum.min_methods !== null
            ? "; min_methods k=" + fmtVal(csum.min_methods) : "") +
          (counts.n_robust_consensus !== undefined && counts.n_robust_consensus !== null
            ? "; robust=" + fmtVal(counts.n_robust_consensus)
              + ", conflict=" + fmtVal(counts.n_direction_conflict)
              + ", disagreement=" + fmtVal(counts.n_method_disagreement)
            : "") + "</p>";
      }
      return "<div class=\"card\"><h3>" + escapeHtml(m.name) + " <code>" +
        escapeHtml(m.slug) + "</code></h3>" +
        "<p><strong>de_comparison status:</strong> " + escapeHtml(comp.status || "not available") +
        (comp.html_exists && comp.html_url ? " — <a href=\"" + escapeHtml(comp.html_url) +
          "\">de_comparison.html</a>" : "") + "</p>" + consSummary +
        "<h4>Gene-level sign agreement</h4>" +
        "<div class=\"table-wrap\"><table><thead><tr><th scope=\"col\">method pair</th>" +
        "<th scope=\"col\">log2FC A</th><th scope=\"col\">log2FC B</th>" +
        "<th scope=\"col\">sign</th><th scope=\"col\">de_sign_disagreements</th>" +
        "</tr></thead><tbody>" + pairRows + "</tbody></table></div>" +
        "<h4>Model method-pair agreement overview</h4>" +
        (overviewRows
          ? "<div class=\"table-wrap\"><table><thead><tr><th scope=\"col\">pair</th>" +
            "<th scope=\"col\">Spearman</th><th scope=\"col\">Pearson</th>" +
            "<th scope=\"col\">shared genes</th><th scope=\"col\">sign disagreements</th>" +
            "<th scope=\"col\">fraction</th><th scope=\"col\">opposite significant</th>" +
            "</tr></thead><tbody>" + overviewRows + "</tbody></table></div>"
          : "<p class=\"hint\">No de_comparison pairwise metrics available: " +
            escapeHtml(comp.reason || comp.status || "not available") + "</p>") +
        "</div>";
    }).join("");
    return "<section aria-labelledby=\"agreement-heading\"><h2 id=\"agreement-heading\">Method agreement</h2>" +
      "<p class=\"hint\">Method agreement is descriptive concordance, not independent validation. " +
      "Consensus across methods on the same samples measures estimator/model sensitivity, not independent validation.</p>" +
      blocks + "</section>";
  }
  function renderWgcna(g) {
    var wg = DATA.wgcna || {};
    var rec = g.wgcna;
    if (!rec) {
      var msg = wg.status === "ok"
        ? "not in WGCNA selected genes (no module assigned in module_assignments.tsv)"
        : (wg.reason || wg.status || "WGCNA not available");
      return "<section aria-labelledby=\"wgcna-heading\"><h2 id=\"wgcna-heading\">WGCNA membership</h2>" +
        "<p class=\"missing\">" + escapeHtml(msg) + "</p>" +
        (wg.source_file ? "<p class=\"hint\">source: <code>" + escapeHtml(wg.source_file) + "</code></p>" : "") +
        "</section>";
    }
    var mod = rec.module || "NA";
    var label = rec.module_label || "NA";
    var note = mod === "grey" ? " (grey = unassigned module)" : "";
    return "<section aria-labelledby=\"wgcna-heading\"><h2 id=\"wgcna-heading\">WGCNA membership</h2>" +
      "<div class=\"card\"><p><strong>Module:</strong> " + escapeHtml(mod) + note +
      " &nbsp; <strong>Module label:</strong> " + escapeHtml(label) +
      " &nbsp; <strong>own kME:</strong> " + fmtNum(rec.own_kME, 6) + "</p>" +
      (rec.source_url ? "<p class=\"hint\">source: <a href=\"" + escapeHtml(rec.source_url) +
        "\">" + escapeHtml(rec.source_file) + "</a></p>" : "") +
      "</div></section>";
  }
  function familiesAvailable() {
    var st = String((DATA.families || {}).status || "");
    return /^(ok|partial)\b/.test(st);
  }
  function renderFamilies(g) {
    var fam = DATA.families || {};
    var status = String(fam.status || "not available");
    var memberships = g.families || [];
    var head = "<section aria-labelledby=\"families-heading\">" +
      "<h2 id=\"families-heading\">Gene families</h2>";
    if (!familiesAvailable()) {
      var reason = fam.reason || fam.status_detail || status;
      return head + "<p class=\"message missing\">Gene family memberships are not available: " +
        escapeHtml(reason) + "</p>" +
        (fam.manifest_file ? "<p class=\"hint\">manifest: <code>" +
          escapeHtml(fam.manifest_file) + "</code></p>" : "") +
        "</section>";
    }
    if (!memberships.length) {
      return head + "<p class=\"message\">No family membership for this gene in the " +
        "declared gene family sources. <span class=\"hint\">status: " +
        escapeHtml(status) + "</span></p>" +
        (fam.manifest_file ? "<p class=\"hint\">manifest: <code>" +
          escapeHtml(fam.manifest_file) + "</code></p>" : "") +
        "</section>";
    }
    var rows = memberships.map(function (f) {
      var anchor = String(f.anchor || "");
      var name = f.family_name || "NA";
      var famLink = anchor
        ? "<a href=\"../index.html#" + escapeHtml(anchor) + "\">" +
          escapeHtml(name) + "</a>"
        : escapeHtml(name);
      return "<tr><td>" + escapeHtml(f.family_source || "NA") + "</td><td>" + famLink +
        "</td><td><code>" + escapeHtml(f.family_id || "NA") + "</code></td><td>" +
        escapeHtml(f.family_source_version || "NA") + "</td><td><code>" +
        escapeHtml(anchor || "NA") + "</code></td></tr>";
    }).join("");
    return head +
      "<div class=\"table-wrap\"><table><caption>Gene family memberships (" +
      escapeHtml(memberships.length) + ")</caption>" +
      "<thead><tr><th scope=\"col\">source</th><th scope=\"col\">family</th>" +
      "<th scope=\"col\">family id</th><th scope=\"col\">source version</th>" +
      "<th scope=\"col\">anchor</th></tr></thead><tbody>" + rows + "</tbody></table></div>" +
      (fam.manifest_file ? "<p class=\"hint\">manifest: <code>" +
        escapeHtml(fam.manifest_file) +
        "</code>; family links open ../index.html anchors.</p>" : "") +
      "</section>";
  }
  function panelsAvailable() {
    var st = String((DATA.panels || {}).status || "");
    return /^(ok|partial)\b/.test(st);
  }
  function renderPanels(g) {
    var pan = DATA.panels || {};
    var status = String(pan.status || "not available");
    var memberships = g.panels || [];
    var head = "<section aria-labelledby=\"panels-heading\"><h2 id=\"panels-heading\">" +
      escapeHtml(L("panels_title", "Gene panel memberships")) + "</h2>";
    if (!panelsAvailable()) {
      var reason = pan.reason || pan.status_detail || status;
      return head + "<p class=\"message missing\">" +
        escapeHtml(L("panels_unavailable_text", "Gene panel memberships are not available:")) +
        " " + escapeHtml(reason) + "</p>" +
        (pan.manifest_file ? "<p class=\"hint\">manifest: <code>" +
          escapeHtml(pan.manifest_file) + "</code></p>" : "") + "</section>";
    }
    if (!memberships.length) {
      return head + "<p class=\"message\">" +
        escapeHtml(L("panels_no_gene", "No panel membership for this gene in the declared gene_panels tables.")) +
        " <span class=\"hint\">status: " + escapeHtml(status) + "</span></p>" +
        (pan.manifest_file ? "<p class=\"hint\">manifest: <code>" +
          escapeHtml(pan.manifest_file) + "</code></p>" : "") + "</section>";
    }
    var rows = memberships.map(function (p) {
      return "<tr><td>" + escapeHtml(p.panel_label || p.panel_id || "NA") +
        " <code>" + escapeHtml(p.panel_id || "NA") + "</code></td><td>" +
        escapeHtml(p.panel_categories || "NA") + "</td><td>" +
        escapeHtml(p.matched_by || "NA") + "</td><td><code>" +
        escapeHtml(p.source_file || "NA") + "</code></td></tr>";
    }).join("");
    return head + "<div class=\"table-wrap\"><table><caption>" +
      escapeHtml(L("panels_title", "Gene panel memberships")) + " (" +
      escapeHtml(String(memberships.length)) + ")</caption>" +
      "<thead><tr><th scope=\"col\">panel</th><th scope=\"col\">categories</th>" +
      "<th scope=\"col\">matched_by</th><th scope=\"col\">source file</th>" +
      "</tr></thead><tbody>" + rows + "</tbody></table></div>" +
      (pan.manifest_file ? "<p class=\"hint\">manifest: <code>" +
        escapeHtml(pan.manifest_file) + "</code></p>" : "") + "</section>";
  }
  function renderProvenance(g) {
    var prov = DATA.provenance || {};
    var ci = prov.ci_definitions || {};
    var ciRows = Object.keys(ci).map(function (k) {
      var d = ci[k] || {};
      var formula = d.ci_supported === false
        ? (d.ci_reason || "not available") : (d.ci_formula || "");
      return "<tr><td>" + escapeHtml(d.label || k) + " <code>" + escapeHtml(k) +
        "</code></td><td>" + escapeHtml(String(d.ci_supported)) + "</td><td>" +
        escapeHtml(d.ci_method || "NA") + "</td><td>" +
        escapeHtml(formula || "NA") + "</td></tr>";
    }).join("");
    var modelItems = (DATA.models || []).map(function (m) {
      var ver = m.software_versions && typeof m.software_versions === "object"
        ? JSON.stringify(m.software_versions) : "NA";
      var edger = m.edger_ql ? ("edgeR QL package: " +
        (m.edger_ql.package_version || m.edger_ql.version || "recorded"))
        : "edgeR QL metadata: not recorded";
      var shrink = m.deseq2_shrinkage ? ("DESeq2 shrinkage: " +
        (m.deseq2_shrinkage.actual || m.deseq2_shrinkage.method || "recorded"))
        : "DESeq2 shrinkage: not recorded";
      var methodItems = (m.de_methods || []).map(function (ms) {
        return "<li><code>" + escapeHtml(ms.method_key || "") + "</code> — " +
          escapeHtml(ms.status || "NA") +
          (ms.source_file ? " (<code>" + escapeHtml(ms.source_file) + "</code>)" : "") +
          (ms.reason ? " — " + escapeHtml(ms.reason) : "") + "</li>";
      }).join("");
      return "<li><strong>" + escapeHtml(m.name || m.slug) + "</strong> <code>" +
        escapeHtml(m.slug || "") + "</code>: manifest <code>" +
        escapeHtml(((m.manifest || {}).path) || "NA") + "</code>; " +
        (m.comparison && m.comparison.manifest_path
          ? "de_comparison manifest <code>" + escapeHtml(m.comparison.manifest_path) + "</code>; "
          : "") +
        "<span class=\"hint\">software_versions: <code>" + escapeHtml(ver) +
        "</code>; " + escapeHtml(edger) + "; " + escapeHtml(shrink) + "</span>" +
        (m.residual_df !== null && m.residual_df !== undefined
          ? " <span class=\"hint\">residual df=" + escapeHtml(String(m.residual_df)) + "</span>"
          : "") +
        (methodItems ? "<ul>" + methodItems + "</ul>" : "") + "</li>";
    }).join("");
    var consItems = (prov.consensus_manifests || []).map(function (c) {
      return "<li><code>" + escapeHtml(c.model_slug || "") + "</code>: manifest <code>" +
        escapeHtml(c.manifest_path || "NA") + "</code>; de_consensus.tsv <code>" +
        escapeHtml(c.consensus_genes_file || "NA") + "</code>; summary <code>" +
        escapeHtml(c.consensus_summary_file || "NA") + "</code> (consensus status: " +
        escapeHtml(c.consensus_status || "NA") + ")</li>";
    }).join("");
    var manifestItems = [
      "<li>annotation: <code>" + escapeHtml(prov.annotation_source || "NA") + "</code></li>",
      "<li>gene_families manifest: <code>" + escapeHtml(prov.families_manifest || "NA") + "</code></li>",
      "<li>gene_panels manifest: <code>" + escapeHtml(prov.panels_manifest || "NA") + "</code></li>"
    ].join("");
    return "<section aria-labelledby=\"provenance-heading\">" +
      "<h2 id=\"provenance-heading\">" + escapeHtml(L("provenance", "Provenance")) + "</h2>" +
      "<div class=\"card\"><p class=\"hint\">Gene records are built only from active " +
      "manifest-declared files and the cached annotation table; missing sources remain explicit NA/unavailable.</p>" +
      "<h3>" + escapeHtml(L("provenance_versions", "Method package versions and source tables")) +
      "</h3><ul class=\"provenance-list\">" + (modelItems || "<li>No models configured.</li>") + "</ul>" +
      "<h3>" + escapeHtml(L("provenance_consensus", "Consensus sources")) + "</h3>" +
      "<ul class=\"provenance-list\">" + (consItems || "<li>No consensus manifest records.</li>") + "</ul>" +
      "<h3>Manifests</h3><ul class=\"provenance-list\">" + manifestItems + "</ul>" +
      "<h3>" + escapeHtml(L("provenance_ci", "95% CI definitions")) + "</h3>" +
      "<div class=\"table-wrap\"><table><thead><tr><th scope=\"col\">method</th>" +
      "<th scope=\"col\">CI supported</th><th scope=\"col\">CI method</th>" +
      "<th scope=\"col\">definition / reason</th></tr></thead><tbody>" +
      (ciRows || "<tr><td colspan=\"4\">no CI definitions</td></tr>") +
      "</tbody></table></div>" +
      "<p><button type=\"button\" id=\"export-gene-json\">Export this gene as JSON</button> " +
      "<button type=\"button\" id=\"back-to-search\">Back to search</button></p></div></section>";
  }
  function renderModelLinks(g) {
    var rows = activeModels().map(function (m) {
      var parts = [];
      if (m.report && m.report.exists && m.report.url) {
        parts.push("<a href=\"" + escapeHtml(m.report.url) + "\">model report HTML</a>");
      } else {
        parts.push("<span class=\"status na\">model report not available</span> <span class=\"hint\">" +
          escapeHtml((m.report && m.report.status) || "missing") + "</span>");
      }
      if (m.manifest && m.manifest.exists && m.manifest.url) {
        parts.push("<a href=\"" + escapeHtml(m.manifest.url) + "\">modern_de.manifest.json</a>");
      } else {
        parts.push("<span class=\"status na\">manifest missing</span>");
      }
      (m.de_methods || []).forEach(function (ms) {
        if (ms.status === "ok" && ms.url) {
          parts.push("<a href=\"" + escapeHtml(ms.url) + "\">" + escapeHtml(ms.source_file) + "</a>");
        } else {
          parts.push("<span class=\"status na\">" + escapeHtml(ms.source_file + ": " +
            (ms.reason || ms.status)) + "</span>");
        }
      });
      if (m.comparison && m.comparison.html_exists && m.comparison.html_url) {
        parts.push("<a href=\"" + escapeHtml(m.comparison.html_url) + "\">de_comparison.html</a>");
      }
      return "<li><strong>" + escapeHtml(m.name) + "</strong> (<code>" +
        escapeHtml(m.slug) + "</code>): " + parts.join("; ") + "</li>";
    }).join("");
    return "<section aria-labelledby=\"models-heading\"><h2 id=\"models-heading\">Source models and links back</h2>" +
      "<ul>" + (rows || "<li>No models configured.</li>") + "</ul></section>";
  }
  function parseFiniteCell(text) {
    var s = String(text == null ? "" : text).trim();
    if (s === "" || s.toUpperCase() === "NA") { return null; }
    var v = Number(s);
    return isFinite(v) ? v : null;
  }
  function updateSampleCount(table) {
    var details = table.closest("details") || document;
    var countEl = details.querySelector("[data-sample-count]");
    if (!countEl) { return; }
    var rows = table.querySelectorAll("tbody tr");
    var shown = 0;
    for (var i = 0; i < rows.length; i++) {
      if (rows[i].style.display !== "none") { shown += 1; }
    }
    countEl.textContent = "Showing " + shown + " of " + rows.length + " rows";
  }
  function filterSampleTable(input) {
    var details = input.closest("details") || document;
    var table = details.querySelector("table.sample-expression-table");
    if (!table) { return; }
    var q = String(input.value || "").trim().toLowerCase();
    var rows = table.querySelectorAll("tbody tr");
    for (var i = 0; i < rows.length; i++) {
      var text = String(rows[i].textContent || "").toLowerCase();
      rows[i].style.display = (!q || text.indexOf(q) !== -1) ? "" : "none";
    }
    updateSampleCount(table);
  }
  function sortSampleTable(btn) {
    var table = btn.closest("table");
    if (!table) { return; }
    var tbody = table.querySelector("tbody");
    if (!tbody) { return; }
    var col = parseInt(btn.getAttribute("data-sample-sort"), 10);
    if (!isFinite(col)) { return; }
    var th = btn.closest("th");
    var currentDir = th ? th.getAttribute("aria-sort") : "none";
    var dir = currentDir === "ascending" ? -1 : 1;
    Array.prototype.forEach.call(table.querySelectorAll("thead th"), function (h) {
      h.setAttribute("aria-sort", "none");
    });
    if (th) { th.setAttribute("aria-sort", dir > 0 ? "ascending" : "descending"); }
    var rows = Array.prototype.slice.call(tbody.querySelectorAll("tr"));
    rows.sort(function (a, b) {
      var ac = a.cells[col] ? String(a.cells[col].textContent || "") : "";
      var bc = b.cells[col] ? String(b.cells[col].textContent || "") : "";
      var an = col > 0 ? parseFiniteCell(ac) : null;
      var bn = col > 0 ? parseFiniteCell(bc) : null;
      var cmp;
      if (col > 0) {
        if (an === null && bn === null) {
          cmp = ac.localeCompare(bc, undefined, { numeric: true, sensitivity: "base" });
        } else if (an === null) {
          return 1;
        } else if (bn === null) {
          return -1;
        } else {
          cmp = an - bn;
        }
      } else {
        cmp = ac.localeCompare(bc, undefined, { numeric: true, sensitivity: "base" });
      }
      if (cmp === 0) {
        return (parseInt(a.getAttribute("data-original-index"), 10) || 0) -
          (parseInt(b.getAttribute("data-original-index"), 10) || 0);
      }
      return cmp * dir;
    });
    rows.forEach(function (row) { tbody.appendChild(row); });
  }
  function resetSampleTable(btn) {
    var details = btn.closest("details") || document;
    var table = details.querySelector("table.sample-expression-table");
    if (!table) { return; }
    var input = details.querySelector("[data-sample-filter]");
    if (input) {
      input.value = "";
      filterSampleTable(input);
    }
    var tbody = table.querySelector("tbody");
    if (tbody) {
      var rows = Array.prototype.slice.call(tbody.querySelectorAll("tr"));
      rows.sort(function (a, b) {
        return (parseInt(a.getAttribute("data-original-index"), 10) || 0) -
          (parseInt(b.getAttribute("data-original-index"), 10) || 0);
      });
      rows.forEach(function (row) {
        row.style.display = "";
        tbody.appendChild(row);
      });
    }
    Array.prototype.forEach.call(table.querySelectorAll("thead th"), function (h) {
      h.setAttribute("aria-sort", "none");
    });
    updateSampleCount(table);
  }
  function renderGene(g) {
    var detail = document.getElementById("gene-detail");
    if (!detail) { return; }
    var visibleIds = genesSortedIds.filter(function (id) { return passesFilter(byId[id]); });
    var idx = visibleIds.indexOf(g.gene_id);
    var prevId = idx > 0 ? visibleIds[idx - 1] : null;
    var nextId = idx >= 0 && idx < visibleIds.length - 1 ? visibleIds[idx + 1] : null;
    var nav = "<div class=\"nav-buttons\">" +
      (prevId ? "<button type=\"button\" data-gene-link=\"" + escapeHtml(prevId) +
        "\" aria-label=\"Previous gene " + escapeHtml(prevId) + "\">← Previous gene</button>" : "") +
      (nextId ? "<button type=\"button\" data-gene-link=\"" + escapeHtml(nextId) +
        "\" aria-label=\"Next gene " + escapeHtml(nextId) + "\">Next gene →</button>" : "") +
      "</div>";
    var f = filterActive();
    var filterNote = "";
    if (f.model || f.onlyDe) {
      var bits = [];
      if (f.model) { bits.push("model <code>" + escapeHtml(f.model) + "</code>"); }
      if (f.onlyDe) { bits.push("only genes with DE estimates"); }
      filterNote = "<div class=\"card\"><p class=\"hint\"><strong>Active filter:</strong> " +
        bits.join(" + ") + " — showing " + visibleIds.length + " matching gene(s); " +
        "DE, expression, agreement and source-model sections below are restricted to the filtered model. " +
        "Choose <em>All models</em> and uncheck <em>Only genes with DE estimates</em> to see every model.</p></div>";
    }
    detail.innerHTML =
      "<div class=\"card\"><h2 id=\"gene-detail-heading\" tabindex=\"-1\">" +
      escapeHtml(g.symbol || g.gene_id) + " <code>" + escapeHtml(g.gene_id) + "</code></h2>" +
      nav +
      "<p><strong>External links:</strong></p>" + linkList(g.links) +
      "</div>" +
      filterNote +
      renderAnnotation(g) +
      renderExpression(g) +
      renderDe(g) +
      renderAgreement(g) +
      renderWgcna(g) +
      renderFamilies(g) +
      renderPanels(g) +
      renderModelLinks(g) +
      renderProvenance(g);
    var exportBtn = document.getElementById("export-gene-json");
    if (exportBtn) {
      exportBtn.addEventListener("click", function () {
        var blob = new Blob([JSON.stringify(g, null, 2)], { type: "application/json" });
        var a = document.createElement("a");
        a.href = URL.createObjectURL(blob);
        a.download = "gene_" + g.gene_id.replace(/[^A-Za-z0-9_.-]+/g, "_") + ".json";
        document.body.appendChild(a); a.click(); a.remove();
      });
    }
    var backBtn = document.getElementById("back-to-search");
    if (backBtn) {
      backBtn.addEventListener("click", function () {
        var input = document.getElementById("gene-search");
        if (input) { input.focus(); }
      });
    }
    Array.prototype.forEach.call(detail.querySelectorAll("[data-gene-link]"), function (btn) {
      btn.addEventListener("click", function () { selectGene(btn.getAttribute("data-gene-link")); });
    });
    var heading = document.getElementById("gene-detail-heading");
    if (heading) { try { heading.focus(); } catch (e) {} }
  }
  function runSearch(focusInput) {
    var input = document.getElementById("gene-search");
    var text = input ? input.value : "";
    var parsed = parseStructuredQuery(text);
    var isStructured = parsed.status === "invalid_query" || parsed.uses_facets ||
      parsed.uses_or || ((parsed.terms || []).length > 1);
    if (isStructured) {
      var sresult = evaluateStructuredQuery(parsed);
      renderStructuredResults(sresult);
      if (sresult.status === "found" && sresult.matches.length === 1) {
        var singleId = sresult.matches[0];
        var singleGene = byId[singleId];
        if (singleGene && passesFilter(singleGene)) {
          selectGene(singleId);
        } else if (singleGene) {
          selectedGeneId = singleId;
          renderGeneFilteredOut(singleGene);
        }
      } else if (selectedGeneId && byId[selectedGeneId]) {
        var sCur = byId[selectedGeneId];
        if (passesFilter(sCur)) { selectGene(selectedGeneId); }
        else { renderGeneFilteredOut(sCur); }
      }
      if (focusInput && input) { input.focus(); }
      return;
    }
    var result = searchGenes(text);
    renderSearchResults(result);
    if (result.status === "found" && result.selected_gene_id) {
      var found = byId[result.selected_gene_id];
      if (found && passesFilter(found)) {
        selectGene(result.selected_gene_id);
      } else {
        selectedGeneId = result.selected_gene_id;
        renderGeneFilteredOut(found);
      }
    } else if (selectedGeneId && byId[selectedGeneId]) {
      var current = byId[selectedGeneId];
      if (passesFilter(current)) {
        selectGene(selectedGeneId);
      } else {
        renderGeneFilteredOut(current);
      }
    }
    if (focusInput && input) { input.focus(); }
  }
  function nextSearchResult(step) {
    if (!currentCandidates.length) { return; }
    var next = activeResultIndex + step;
    if (next < 0) { next = currentCandidates.length - 1; }
    if (next >= currentCandidates.length) { next = 0; }
    setActiveResult(next, false);
  }
  function updateActiveFromKeyboard() {
    if (currentCandidates.length) {
      var chosen = currentCandidates[activeResultIndex >= 0 ? activeResultIndex : 0];
      if (chosen) { selectGene(chosen.gene_id); }
    }
  }
  function exportCandidatesTsv() {
    var rows = [["gene_id", "symbol", "biotype", "description", "match_field", "matched_value"]];
    currentCandidates.forEach(function (c) {
      rows.push([c.gene_id, c.symbol || "", c.biotype || "", c.description || "",
        c.match_field, c.matched_value]);
    });
    var text = rows.map(function (r) {
      return r.map(function (v) {
        return String(v == null ? "" : v).replace(/[\t\r\n]+/g, " ");
      }).join("\t");
    }).join("\n") + "\n";
    var blob = new Blob([text], { type: "text/tab-separated-values" });
    var a = document.createElement("a");
    a.href = URL.createObjectURL(blob);
    a.download = "gene_lookup_candidates.tsv";
    document.body.appendChild(a); a.click(); a.remove();
  }
  var input = document.getElementById("gene-search");
  var list = document.getElementById("search-results");
  if (input) {
    input.addEventListener("input", function () {
      if (input.value.trim() === "") {
        renderSearchResults({ status: "empty_query", message: L("search_empty_msg", "Enter a stable gene ID, symbol, alias, or Entrez ID."), candidates: [] });
      } else {
        runSearch(false);
      }
    });
    input.addEventListener("keydown", function (ev) {
      if (ev.key === "ArrowDown" || ev.key === "ArrowUp") {
        ev.preventDefault();
        nextSearchResult(ev.key === "ArrowDown" ? 1 : -1);
      } else if (ev.key === "Enter") {
        if (currentCandidates.length) {
          ev.preventDefault();
          updateActiveFromKeyboard();
        } else {
          runSearch(false);
        }
      } else if (ev.key === "Escape") {
        renderSearchResults({ status: "empty_query", message: L("search_cleared_msg", "Search cleared."), candidates: [] });
      }
    });
  }
  if (list) {
    list.addEventListener("keydown", function (ev) {
      if (ev.key === "ArrowDown" || ev.key === "ArrowUp") {
        ev.preventDefault();
        if (list.querySelectorAll("li[role='option']").length) {
          nextSearchResult(ev.key === "ArrowDown" ? 1 : -1);
        }
        if (input) { input.focus(); }
      }
    });
  }
  ["filter-model", "filter-only-de"].forEach(function (id) {
    var el = document.getElementById(id);
    if (el) {
      el.addEventListener("change", function () {
        if (input && input.value.trim()) {
          runSearch(false);
        } else if (selectedGeneId && byId[selectedGeneId]) {
          var current = byId[selectedGeneId];
          if (passesFilter(current)) {
            selectGene(selectedGeneId);
          } else {
            renderGeneFilteredOut(current);
          }
        }
      });
    }
  });
  var exportCand = document.getElementById("export-candidates");
  if (exportCand) { exportCand.addEventListener("click", exportCandidatesTsv); }
  function bindButton(id, handler) {
    var el = document.getElementById(id);
    if (el) { el.addEventListener("click", handler); }
  }
  bindButton("select-all-results", selectAllResults);
  bindButton("clear-selection", clearSelection);
  bindButton("export-selection-tsv", exportSelectionTsv);
  bindButton("export-selection-ids", exportSelectionIds);
  bindButton("bulk-run", function () { runBulkSearch(); });
  bindButton("bulk-export", function () { exportBulkTsv(); });
  bindButton("bulk-clear", function () {
    var ta = document.getElementById("bulk-input");
    if (ta) { ta.value = ""; }
    renderBulkResults({ status: "empty_query", message: L("bulk_empty_msg", "Enter or upload a gene list (IDs/symbols/aliases/Entrez)."), inputs_total: 0, inputs_processed: 0, omitted: 0, truncated: false, max_items: (DATA.limits && DATA.limits.max_bulk_items) || 2000, rows: [], summary: { total_inputs: 0, processed_inputs: 0, omitted_inputs: 0, mapped: 0, unmapped: 0, ambiguous: 0, duplicate: 0, empty: 0 } });
  });
  bindButton("copy-selection-command", function () {
    var cmdEl = document.getElementById("selection-command");
    var cmd = cmdEl ? String(cmdEl.value || cmdEl.textContent || "") : "";
    if (navigator.clipboard && navigator.clipboard.writeText) {
      navigator.clipboard.writeText(cmd).then(function () {
        setSelectionStatus(L("selection_command_copied", "Command copied to clipboard."));
      }, function () {
        setSelectionStatus(L("selection_command_copy_failed", "Could not copy automatically; select and copy the command text."));
      });
    } else {
      if (cmdEl) { try { cmdEl.select(); } catch (e) {} }
      setSelectionStatus(L("selection_command_copy_failed", "Could not copy automatically; select and copy the command text."));
    }
  });
  var bulkInput = document.getElementById("bulk-input");
  if (bulkInput) {
    bulkInput.addEventListener("keydown", function (ev) {
      if ((ev.ctrlKey || ev.metaKey) && ev.key === "Enter") {
        ev.preventDefault();
        runBulkSearch();
      }
    });
  }
  var bulkFile = document.getElementById("bulk-file");
  if (bulkFile) {
    bulkFile.addEventListener("change", function (ev) {
      var files = (ev.target && ev.target.files) || [];
      if (!files.length) { return; }
      var reader = new FileReader();
      reader.onload = function () {
        var text = String(reader.result == null ? "" : reader.result);
        var ta = document.getElementById("bulk-input");
        if (ta) { ta.value = text; }
        runBulkSearch();
      };
      reader.onerror = function () {
        var statusEl = document.getElementById("bulk-status");
        if (statusEl) {
          statusEl.textContent = L("bulk_file_read_error", "Could not read the selected file.");
          statusEl.className = "message error";
        }
      };
      reader.readAsText(files[0], "utf-8");
    });
  }
  var _geneDetailEl = document.getElementById("gene-detail");
  if (_geneDetailEl) {
    _geneDetailEl.addEventListener("click", function (ev) {
      var t = ev.target;
      if (!t || !t.closest) { return; }
      var sortBtn = t.closest("[data-sample-sort]");
      if (sortBtn) { sortSampleTable(sortBtn); return; }
      var resetBtn = t.closest("[data-sample-reset]");
      if (resetBtn) { resetSampleTable(resetBtn); }
    });
    _geneDetailEl.addEventListener("input", function (ev) {
      var t = ev.target;
      if (t && t.getAttribute && t.getAttribute("data-sample-filter") !== null) {
        filterSampleTable(t);
      }
    });
  }
  try {
    var _params = new URLSearchParams(window.location.search || "");
    var _paramGene = _params.get("gene") || "";
    var _paramQ = _params.get("q") || "";
    var _paramQuery = _params.get("query") || "";
    var _paramModel = _params.get("model") || "";
    var _modelSel = document.getElementById("filter-model");
    var _modelKnown = false;
    if (_paramModel && _modelSel) {
      for (var _oi = 0; _oi < _modelSel.options.length; _oi++) {
        if (_modelSel.options[_oi].value === _paramModel) {
          _modelSel.value = _paramModel;
          _modelKnown = true;
          break;
        }
      }
    }
    function _quoteFacetValue(v) {
      var s = String(v == null ? "" : v);
      if (/[\s"'\\]/.test(s)) {
        return '"' + s.replace(/\\/g, "\\\\").replace(/"/g, '\\"') + '"';
      }
      return s;
    }
    var _bits = [];
    if (_paramQuery) {
      _bits.push(_paramQuery);
    } else {
      ["panel", "family", "orthogroup", "method", "direction", "consensus"].forEach(function (key) {
        _params.getAll(key).forEach(function (v) {
          if (v) { _bits.push(key + ":" + _quoteFacetValue(v)); }
        });
      });
      var _thresholdKeys = { padj: "<", pvalue: "<", abs_log2fc: ">=", log2fc: ">=" };
      Object.keys(_thresholdKeys).forEach(function (key) {
        _params.getAll(key).forEach(function (v) {
          if (!v) { return; }
          var facetName = key === "abs_log2fc" ? "abs_log2FC" : key;
          if (/^(<=|>=|<|>|=)/.test(v)) {
            _bits.push(facetName + v);
          } else {
            _bits.push(facetName + _thresholdKeys[key] + v);
          }
        });
      });
      if (_paramModel && !_modelKnown) {
        _bits.push("model:" + _quoteFacetValue(_paramModel));
      }
      if (!_bits.length && !_paramQ && !_paramGene && _paramModel && _modelKnown) {
        _bits.push("model:" + _quoteFacetValue(_paramModel));
      }
    }
    var _initialQuery = "";
    if (_bits.length) {
      _initialQuery = _bits.join(" ");
    } else if (_paramQ) {
      _initialQuery = _paramQ;
    } else if (_paramGene) {
      _initialQuery = _paramGene;
    }
    if (_initialQuery && input && !input.value.trim()) { input.value = _initialQuery; }
    if (input && input.value.trim()) { runSearch(false); }
    if (_paramGene && !(_bits.length === 0 && !_paramQ) && byId[_paramGene]) {
      if (passesFilter(byId[_paramGene])) { selectGene(_paramGene); }
      else { selectedGeneId = _paramGene; renderGeneFilteredOut(byId[_paramGene]); }
    }
  } catch (err) { /* URL params unavailable (e.g. restricted file:// context) */ }
  updateSelectionUi();
  if (typeof window !== "undefined") {
    window.__RTRANS_GENE_SEARCH__ = {
      parseStructuredQuery: parseStructuredQuery,
      evaluateStructuredQuery: evaluateStructuredQuery,
      searchGenesIndexed: searchGenesIndexed,
      searchGenes: searchGenes,
      bulkSearchGenes: bulkSearchGenes,
      formatBulkResultsTsv: formatBulkResultsTsv,
      selectionTsvText: selectionTsvText,
      selectionIdsText: selectionIdsText,
      toggleSelectedGene: toggleSelectedGene,
      selectAllResults: selectAllResults,
      clearSelection: clearSelection,
      getSelectedIds: function () { return selectedGeneOrder.slice(); }
    };
  }
})();
"""

    model_filter_options = [
        f'<option value="">{_html_escape(_tr(locale, "gl.all_models"))}</option>'
    ] + [
        f'<option value="{_html_escape(m.get("slug"))}">{_html_escape(m.get("name"))} '
        f'({_html_escape(m.get("slug"))})</option>'
        for m in (data.get("models") or [])
    ]

    head_links = []
    summary_html = data.get("summary_report_url")
    if summary_html:
        head_links.append(
            f'<a href="{_html_escape(summary_html)}">'
            f'{_html_escape(_tr(locale, "gl.summary_report"))}</a>'
        )
    head_links.append('<a href="gene_index.tsv">gene_index.tsv</a>')
    head_links.append('<a href="gene_panel_membership.tsv">gene_panel_membership.tsv</a>')
    head_links.append(
        f'<a href="gene_lookup.manifest.json">{_html_escape(_tr(locale, "gl.manifest"))}</a>'
    )
    head_links.append(
        f'<a href="gene_lookup_data.json">{_html_escape(_tr(locale, "gl.structured_json"))}</a>'
    )

    embedded_main, embedded_chunks = _compact_gene_chunks(data)
    embedded_main_b64 = _compressed_data_for_html(embedded_main)
    payload_mode = "split_files" if split_files else "inline_chunks"
    if split_files:
        if out_dir is None:
            raise ValueError("split_files=True requires out_dir for staging payload files")
        out_path = Path(out_dir)
        main_js_rel = "gene_lookup_embedded.js"
        main_js_text = (
            "window.__RTRANS_GENE_LOOKUP_MAIN__ = "
            + json.dumps(embedded_main_b64)
            + ";\n"
        )
        _atomic_write_text(out_path / main_js_rel, main_js_text)
        main_script = (
            f'<script src="{main_js_rel}"></script>\n'
            '<script type="application/octet-stream" id="gene-lookup-data" '
            'data-encoding="gzip+base64" '
            f'data-external="{main_js_rel}"></script>'
        )
        chunk_scripts = []
        for chunk_idx, chunk in enumerate(embedded_chunks):
            rel = f"gene_lookup_chunks/gene_chunk_{chunk_idx:05d}.js"
            b64 = _compressed_data_for_html(chunk)
            js_text = (
                "window.__RTRANS_GENE_LOOKUP_CHUNKS__ = "
                "window.__RTRANS_GENE_LOOKUP_CHUNKS__ || {};\n"
                f"window.__RTRANS_GENE_LOOKUP_CHUNKS__[{chunk_idx}] = "
                f"{json.dumps(b64)};\n"
            )
            _atomic_write_text(out_path / rel, js_text)
            chunk_scripts.append(
                f'<script src="{rel}"></script>\n'
                f'<script type="application/octet-stream" class="gene-lookup-chunk" '
                f'id="gene-lookup-chunk-{chunk_idx}" data-gene-chunk="{chunk_idx}" '
                f'data-encoding="gzip+base64" data-external="{rel}"></script>'
            )
    else:
        main_script = (
            '<script type="application/octet-stream" id="gene-lookup-data" '
            f'data-encoding="gzip+base64">{embedded_main_b64}</script>'
        )
        chunk_scripts = []
        for chunk_idx, chunk in enumerate(embedded_chunks):
            chunk_scripts.append(
                f'<script type="application/octet-stream" class="gene-lookup-chunk" '
                f'id="gene-lookup-chunk-{chunk_idx}" data-gene-chunk="{chunk_idx}" '
                f'data-encoding="gzip+base64">{_compressed_data_for_html(chunk)}</script>'
            )
    embedded_chunks_html = "\n".join(chunk_scripts)
    limits_manifest = manifest.get("limits") if isinstance(manifest.get("limits"), dict) else {}
    static_limit_note = _tr(
        locale, "gl.static_limit_note",
        shown=len(static_genes), total=len(genes), max_rows=max_static_rows,
        cap=limits_manifest.get("max_embedded_expression_values", "NA"),
        digits=_EMBEDDED_SIG_DIGITS, mode=payload_mode,
        chunks=len(embedded_chunks),
    )
    generated_display = format_datetime(manifest.get("created"), locale)
    locale_meta = locale_metadata(locale)
    locale_note = _tr(locale, "gl.locale_note", lang=locale,
                      version=locale_meta["locale_version"])
    bulk_limits_text = _tr(
        locale, "gl.bulk_limits",
        max_items=DEFAULT_MAX_BULK_ITEMS,
        max_candidates=DEFAULT_MAX_BULK_CANDIDATES,
        max_selection=DEFAULT_MAX_SELECTED_GENES,
    )
    initial_selection_command = gene_selection_panel_command(
        results_dir=str(data.get("results_dir") or "results"),
    )
    ui_labels = {
        "de_evidence_heading": _tr(locale, "gl.de_evidence_heading"),
        "de_heatmap_caption": _tr(locale, "gl.de_heatmap_caption"),
        "de_forest_caption": _tr(locale, "gl.de_forest_caption"),
        "de_pvalue": _tr(locale, "gl.de_pvalue"),
        "de_statistic": _tr(locale, "gl.de_statistic"),
        "de_ci95": _tr(locale, "gl.de_ci95"),
        "de_ci_unavailable": _tr(locale, "gl.de_ci_unavailable"),
        "de_logcpm": _tr(locale, "gl.de_logcpm"),
        "consensus": _tr(locale, "gl.consensus"),
        "consensus_evidence": _tr(locale, "gl.consensus_evidence"),
        "panels_title": _tr(locale, "gl.panels"),
        "panels_unavailable_text": _tr(locale, "gl.panels_unavailable_text"),
        "panels_no_gene": _tr(locale, "gl.panels_no_gene"),
        "provenance": _tr(locale, "gl.provenance"),
        "provenance_versions": _tr(locale, "gl.provenance_versions"),
        "provenance_consensus": _tr(locale, "gl.provenance_consensus"),
        "provenance_ci": _tr(locale, "gl.provenance_ci"),
        "search_cleared_msg": _tr(locale, "gl.search_cleared_msg"),
        "search_empty_msg": _tr(locale, "gl.search_empty_msg"),
        "search_hidden_by_filter": _tr(locale, "gl.search_hidden_by_filter"),
        "search_candidates_count": _tr(locale, "gl.search_candidates_count"),
        "search_counts": _tr(locale, "gl.search_counts"),
        "select_gene_aria": _tr(locale, "gl.select_gene_aria"),
        "selection_count": _tr(locale, "gl.selection_count"),
        "selection_limit_reached": _tr(locale, "gl.selection_limit_reached"),
        "selection_select_all_truncated": _tr(locale, "gl.selection_select_all_truncated"),
        "selection_command_copied": _tr(locale, "gl.selection_command_copied"),
        "selection_command_copy_failed": _tr(locale, "gl.selection_command_copy_failed"),
        "bulk_empty_msg": _tr(locale, "gl.bulk_empty_msg"),
        "bulk_summary": _tr(locale, "gl.bulk_summary"),
        "bulk_candidate_cap_note": _tr(locale, "gl.bulk_candidate_cap_note"),
        "bulk_export_hint": _tr(locale, "gl.bulk_export_hint"),
        "bulk_duplicate_of": _tr(locale, "gl.bulk_duplicate_of"),
        "bulk_file_read_error": _tr(locale, "gl.bulk_file_read_error"),
    }
    ui_labels_json = _data_json_for_script(ui_labels)

    html_doc = f"""<!DOCTYPE html>
<html lang="{locale}">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta name="rtrans-locale" content="{_html_escape(locale)}">
<meta name="rtrans-locale-version" content="{_html_escape(catalog_version(locale))}">
<title>{_html_escape(_tr(locale, "gl.title", org=org_label))}</title>
<style>{css}</style>
</head>
<body>
<a class="skip-link" href="#main">{_html_escape(_tr(locale, "gl.skip"))}</a>
<header>
<h1>{_html_escape(_tr(locale, "gl.h1"))}</h1>
<p>{_html_escape(_tr(locale, "gl.organism"))}<strong>{_html_escape(org_label)}</strong>
(<code>{_html_escape(org.get('code') or 'NA')}</code>).
{_html_escape(_tr(locale, "gl.status"))}<strong>{_html_escape(status)}</strong>.
{_html_escape(_tr(locale, "gl.genes_indexed"))}<strong>{len(genes)}</strong>; {_html_escape(_tr(locale, "gl.models"))}<strong>{len(data.get('models') or [])}</strong>.
{_html_escape(_tr(locale, "gl.generated"))}<span class="mono">{_html_escape(generated_display)}</span>.
<span class="hint">{_html_escape(locale_note)}</span></p>
<p>{' · '.join(head_links)}</p>
<p class="hint">{_html_escape(_tr(locale, "gl.hint", digits=_EMBEDDED_SIG_DIGITS))}</p>
<p class="hint" id="payload-limits">{_html_escape(static_limit_note)}</p>
</header>
<main id="main">
<section aria-labelledby="search-heading">
<h2 id="search-heading">{_html_escape(_tr(locale, "gl.search"))}</h2>
<div class="search-bar">
<div>
<label for="gene-search">{_html_escape(_tr(locale, "gl.search_label"))}</label>
<input id="gene-search" name="gene-search" type="search" role="combobox"
  aria-autocomplete="list" aria-controls="search-results" aria-expanded="false"
  aria-describedby="search-help" autocomplete="off" spellcheck="false"
  placeholder="{_html_escape(_tr(locale, "gl.search_placeholder"))}">
<span id="search-help" class="hint">{_html_escape(_tr(locale, "gl.search_help"))}</span>
<details class="structured-help" id="structured-help">
<summary>{_html_escape(_tr(locale, "gl.syntax_help_toggle"))}</summary>
<p class="hint">{_html_escape(_tr(locale, "gl.structured_help_intro"))}</p>
<ul class="hint">
<li><code>model:inferential_a method:edger_ql padj&lt;0.05 |log2FC|&gt;=1 direction:up</code></li>
<li><code>family:OG0001234</code>, <code>family_source:orthofinder</code>, <code>orthogroup:OG0001234</code>, <code>panel:cell_wall</code></li>
<li><code>consensus:robust_consensus</code>, <code>consensus:&gt;=2/4</code>, <code>method:"edgeR QL F-test"</code></li>
<li><code>PTEN padj&lt;0.05 OR TP53 pvalue&lt;=0.01</code> (uppercase OR separates alternative AND-groups)</li>
</ul>
<p class="hint">{_html_escape(_tr(locale, "gl.deep_link_help"))}</p>
</details>
</div>
<div>
<label for="filter-model">{_html_escape(_tr(locale, "gl.filter_model"))}</label>
<select id="filter-model">{''.join(model_filter_options)}</select>
</div>
<div>
<label><input id="filter-only-de" type="checkbox"> {_html_escape(_tr(locale, "gl.only_de"))}</label>
</div>
<button type="button" id="export-candidates">{_html_escape(_tr(locale, "gl.export_candidates"))}</button>
</div>
<div id="search-status" class="message" role="status" aria-live="polite"></div>
<div id="search-counts" class="hint" role="status" aria-live="polite"></div>
<ul id="search-results" class="results" role="listbox" aria-label="{_html_escape(_tr(locale, "gl.search"))}"></ul>
<div id="selection-panel" class="selection-panel" aria-labelledby="selection-heading">
<h3 id="selection-heading">{_html_escape(_tr(locale, "gl.selection_heading"))}</h3>
<p id="selection-count" class="hint" role="status" aria-live="polite">{_html_escape(_tr(locale, "gl.selection_count", count=0, cap=DEFAULT_MAX_SELECTED_GENES))}</p>
<div class="nav-buttons">
<button type="button" id="select-all-results">{_html_escape(_tr(locale, "gl.select_all"))}</button>
<button type="button" id="clear-selection">{_html_escape(_tr(locale, "gl.clear_selection"))}</button>
<button type="button" id="export-selection-tsv">{_html_escape(_tr(locale, "gl.export_selection_tsv"))}</button>
<button type="button" id="export-selection-ids">{_html_escape(_tr(locale, "gl.export_selection_ids"))}</button>
<button type="button" id="copy-selection-command">{_html_escape(_tr(locale, "gl.copy_command"))}</button>
</div>
<p id="selection-status" class="hint" role="status" aria-live="polite"></p>
<label for="selection-command">{_html_escape(_tr(locale, "gl.selection_command_label"))}</label>
<textarea id="selection-command" readonly rows="2" spellcheck="false" aria-label="{_html_escape(_tr(locale, "gl.selection_command_label"))}">{_html_escape(initial_selection_command)}</textarea>
</div>
</section>
<section id="bulk-section" aria-labelledby="bulk-heading">
<h2 id="bulk-heading">{_html_escape(_tr(locale, "gl.bulk_heading"))}</h2>
<p class="hint">{_html_escape(_tr(locale, "gl.bulk_help"))}</p>
<div class="bulk-controls">
<div>
<label for="bulk-input">{_html_escape(_tr(locale, "gl.bulk_label"))}</label>
<textarea id="bulk-input" class="bulk-input" rows="4" spellcheck="false"
  aria-describedby="bulk-limits"></textarea>
</div>
<div>
<label for="bulk-file">{_html_escape(_tr(locale, "gl.bulk_file_label"))}</label>
<input id="bulk-file" type="file" accept=".txt,.tsv,.csv,text/plain,text/tab-separated-values,text/csv">
</div>
<button type="button" id="bulk-run">{_html_escape(_tr(locale, "gl.bulk_run"))}</button>
<button type="button" id="bulk-clear">{_html_escape(_tr(locale, "gl.bulk_clear"))}</button>
<button type="button" id="bulk-export">{_html_escape(_tr(locale, "gl.bulk_export"))}</button>
</div>
<p id="bulk-limits" class="hint">{_html_escape(bulk_limits_text)}</p>
<div id="bulk-status" class="message" role="status" aria-live="polite"></div>
<div id="bulk-summary" class="hint" aria-live="polite"></div>
<div class="table-wrap bulk-table-wrap">
<table id="bulk-results-table">
<caption>{_html_escape(_tr(locale, "gl.bulk_results_caption"))}</caption>
<thead><tr>
<th scope="col">{_html_escape(_tr(locale, "gl.bulk_col_input"))}</th>
<th scope="col">{_html_escape(_tr(locale, "gl.bulk_col_status"))}</th>
<th scope="col">{_html_escape(_tr(locale, "gl.bulk_col_gene_id"))}</th>
<th scope="col">{_html_escape(_tr(locale, "gl.bulk_col_symbol"))}</th>
<th scope="col">{_html_escape(_tr(locale, "gl.bulk_col_details"))}</th>
<th scope="col">{_html_escape(_tr(locale, "gl.bulk_col_candidates"))}</th>
<th scope="col">{_html_escape(_tr(locale, "gl.bulk_col_select"))}</th>
</tr></thead>
<tbody id="bulk-results-body"></tbody>
</table>
</div>
</section>
<section id="gene-detail" aria-labelledby="gene-detail-heading" aria-live="polite">
<h2 id="gene-detail-heading">{_html_escape(_tr(locale, "gl.gene_detail"))}</h2>
<p>{_html_escape(_tr(locale, "gl.gene_detail_intro"))}</p>
</section>
<section aria-labelledby="models-overview-heading">
<h2 id="models-overview-heading">{_html_escape(_tr(locale, "gl.models_overview"))}</h2>
<ul>{''.join(model_rows)}</ul>
</section>
<section aria-labelledby="static-heading">
<h2 id="static-heading">{_html_escape(_tr(locale, "gl.static_heading"))}</h2>
<noscript><p class="message error">{_html_escape(_tr(locale, "gl.noscript"))}</p></noscript>
<p class="hint">{_html_escape(static_note)}</p>
<div class="table-wrap">
<table id="static-gene-table">
<caption>{_html_escape(_tr(locale, "gl.caption"))}</caption>
<thead>{static_header}</thead>
<tbody>{''.join(static_rows)}</tbody>
</table>
</div>
{static_families_html}
{static_panels_html}
</section>
<section aria-labelledby="sources-heading">
<h2 id="sources-heading">{_html_escape(_tr(locale, "gl.sources"))}</h2>
<div class="table-wrap"><table>
<thead><tr><th scope="col">{_html_escape(_tr(locale, "gl.role"))}</th>
<th scope="col">{_html_escape(_tr(locale, "gl.path"))}</th>
<th scope="col">status</th>
<th scope="col">{_html_escape(_tr(locale, "gl.reason"))}</th></tr></thead>
<tbody>{source_rows or f'<tr><td colspan="4">{_html_escape(_tr(locale, "gl.no_sources"))}</td></tr>'}</tbody>
</table></div>
{f'<h3>{_html_escape(_tr(locale, "gl.warnings"))}</h3><ul>{warning_rows}</ul>' if warning_rows else ''}
</section>
</main>
{main_script}
{embedded_chunks_html}
<script type="application/json" id="gene-lookup-labels">{ui_labels_json}</script>
<script>{js}</script>
</body>
</html>
"""
    return html_doc


# ---------------------------------------------------------------------------
# Build/write the complete gene lookup output
# ---------------------------------------------------------------------------
def _clean_output_dir(out_dir):
    out_dir = Path(out_dir)
    if not out_dir.exists():
        return
    for child in out_dir.iterdir():
        if child.name in (".gitkeep",):
            continue
        if child.is_dir():
            import shutil
            shutil.rmtree(child)
        else:
            child.unlink()


def generate_gene_lookup(
    root,
    results_dir,
    out_dir,
    config=None,
    organism=None,
    models=None,
    max_embedded_expression_values=DEFAULT_MAX_EMBEDDED_EXPRESSION_VALUES,
    max_static_table_rows=DEFAULT_MAX_STATIC_TABLE_ROWS,
    split_files=False,
    locale=None,
    redaction=None,
    share=False,
    redact=False,
):
    """Collect all gene lookup data and write the canonical output directory.

    Returns ``(manifest, data)``.
    """
    root = Path(root).resolve()
    results_abs = Path(str(results_dir))
    if not results_abs.is_absolute():
        results_abs = root / results_abs
    out_abs = Path(str(out_dir))
    if not out_abs.is_absolute():
        out_abs = root / out_abs
    out_abs.mkdir(parents=True, exist_ok=True)
    _clean_output_dir(out_abs)

    config = config if isinstance(config, dict) else {}
    redaction_ctx = RedactionContext.from_config(
        root, config, explicit=redaction, share=share, redact=redact
    )
    locale = resolve_locale(config, explicit=locale)
    organism = organism if isinstance(organism, dict) else {}
    if models is None:
        models = config.get("models") or []
    model_entries = []
    for m in models or []:
        if not isinstance(m, dict):
            continue
        name = _clean(m.get("name")) or _clean(m.get("slug")) or "?"
        slug = _clean(m.get("slug")) or name
        entry = {"name": name, "slug": slug}
        for key in ("formula", "coefficient", "contrast", "reference_levels"):
            if key in m and m[key] is not None:
                entry[key] = m[key]
        model_entries.append(entry)

    warnings = []
    source_files = []
    created = datetime.now(timezone.utc).replace(microsecond=0).isoformat()

    ann = load_annotation_table(root, organism)
    source_files.append({
        "role": "annotation",
        "path": ann.get("source_file"),
        "status": ann.get("status"),
        "reason": ann.get("reason"),
    })
    if ann.get("duplicate_gene_ids"):
        warnings.append({
            "code": "duplicate_annotation_gene_ids",
            "target": "annotation",
            "message": (
                f"{ann['duplicate_gene_ids']} duplicate gene_id row(s) in annotation table "
                "ignored (first row kept)"
            ),
        })

    genes = {}
    for gid, entry in ann["entries"].items():
        missing_fields = [
            f for f in ("symbol", "description", "biotype", "entrez")
            if not entry.get(f)
        ]
        genes[gid] = {
            "gene_id": gid,
            "symbol": entry.get("symbol"),
            "symbol_source": "annotation" if entry.get("symbol") else None,
            "description": entry.get("description"),
            "biotype": entry.get("biotype"),
            "entrez": entry.get("entrez"),
            "uniprot": entry.get("uniprot"),
            "aliases": list(entry.get("aliases") or []),
            "annotation_status": "annotated" if not missing_fields else "annotated (partial)",
            "annotation_missing_fields": missing_fields,
            "annotation_source": ann.get("source_file"),
            "de": {},
            "expression": {},
            "wgcna": None,
            "families": [],
            "panels": [],
            "links": [],
        }

    embed_state = {
        "max_values": int(max_embedded_expression_values),
        "values_embedded": 0,
        "embedded_models": [],
    }
    model_metas = []
    de_rows = []
    de_method_status_rows = []
    model_status_rows = []
    expression_summary_rows = []
    method_agreement_rows = []
    comparison_overview_rows = []

    # ---- per-model collection -------------------------------------------------
    for m in model_entries:
        slug, name = m["slug"], m["name"]
        manifest_path = results_abs / "models" / slug / "modern" / "modern_de.manifest.json"
        manifest_dir = manifest_path.parent
        meta = {
            "slug": slug,
            "name": name,
            "manifest": {
                "path": _rel_display(manifest_path, root),
                "url": _rel_url(out_abs, manifest_path),
                "exists": manifest_path.exists() and manifest_path.is_file(),
                "status": "",
                "reason": None,
            },
            "status": "",
            "model_class": "unavailable",
            "method": None,
            "direction": "",
            "direction_source": "",
            "direction_verified": False,
            "effect_description": None,
            "de_status": "",
            "de_status_reason": None,
            "de_methods": [],
            "software_versions": {},
            "edger_ql": None,
            "limma_normalization": None,
            "deseq2_shrinkage": None,
            "de_methods_run": [],
            "features": [],
            "residual_df": None,
            "residual_df_source": None,
            "residual_df_reason": None,
            "report": {
                "path": _rel_display(results_abs / "models" / slug / "report" / "model_report.html", root),
                "url": None,
                "exists": False,
                "status": "",
            },
            "expression": {
                "status": "not available",
                "reason": None,
                "source_file": None,
                "source_url": None,
                "source_type": None,
                "samples": [],
                "n_samples": 0,
                "n_genes": 0,
                "sample_level_embedded": False,
                "sample_level_status": None,
            },
            "comparison": {
                "status": "not available",
                "reason": None,
                "manifest_path": None,
                "manifest_url": None,
                "html_path": None,
                "html_url": None,
                "html_exists": False,
                "overview": [],
                "pairs": [],
            },
        }
        report_path = results_abs / "models" / slug / "report" / "model_report.html"
        report_exists = report_path.exists() and report_path.is_file() and report_path.stat().st_size > 0
        meta["report"]["exists"] = report_exists
        meta["report"]["url"] = _rel_url(out_abs, report_path) if report_exists else None
        meta["report"]["status"] = (
            "ok" if report_exists else "model report HTML not available (not built or steps.reports=false)"
        )
        source_files.append({
            "role": f"model:{slug}:report",
            "path": meta["report"]["path"],
            "status": "ok" if report_exists else "not available",
            "reason": None if report_exists else meta["report"]["status"],
        })

        manifest = None
        manifest_problem = None
        if not meta["manifest"]["exists"]:
            manifest_problem = f"active modern_de.manifest.json is missing: {meta['manifest']['path']}"
            meta["manifest"]["status"] = "missing"
            meta["manifest"]["reason"] = manifest_problem
        else:
            manifest = _read_json(manifest_path)
            if not isinstance(manifest, dict):
                manifest_problem = "cannot parse modern_de.manifest.json"
                meta["manifest"]["status"] = "invalid"
                meta["manifest"]["reason"] = manifest_problem
                manifest = None
            else:
                if manifest.get("step") != "modern_de":
                    manifest_problem = (
                        f"manifest step is {manifest.get('step')!r}, expected 'modern_de'"
                    )
                elif manifest.get("slug") not in (None, slug):
                    manifest_problem = (
                        f"manifest slug is {manifest.get('slug')!r}, expected {slug!r} (stale manifest)"
                    )
                elif manifest.get("model") not in (None, name):
                    manifest_problem = (
                        f"manifest model is {manifest.get('model')!r}, expected {name!r} (stale manifest)"
                    )
                if manifest_problem:
                    meta["manifest"]["status"] = "invalid"
                    meta["manifest"]["reason"] = manifest_problem
                    warnings.append({
                        "code": "invalid_manifest",
                        "target": slug,
                        "message": f"model '{slug}': {manifest_problem}",
                    })
                    manifest = None
                else:
                    meta["manifest"]["status"] = "ok"
        source_files.append({
            "role": f"model:{slug}:modern_de.manifest.json",
            "path": meta["manifest"]["path"],
            "status": meta["manifest"]["status"],
            "reason": meta["manifest"]["reason"],
        })
        meta["status"] = "ok" if manifest is not None else meta["manifest"]["status"]

        if manifest is not None:
            meta["method"] = _clean(manifest.get("method"))
            direction, dir_src = _direction_info(manifest)
            meta["direction"] = direction
            meta["direction_source"] = dir_src
            meta["direction_verified"] = bool(direction)
            meta["effect_description"] = _clean(manifest.get("effect_description"))
            meta["software_versions"] = (
                manifest.get("software_versions")
                if isinstance(manifest.get("software_versions"), dict) else {}
            )
            meta["edger_ql"] = (
                manifest.get("edger_ql") if isinstance(manifest.get("edger_ql"), dict)
                else None
            )
            meta["limma_normalization"] = (
                manifest.get("limma_normalization")
                if isinstance(manifest.get("limma_normalization"), dict) else None
            )
            meta["deseq2_shrinkage"] = (
                manifest.get("deseq2_shrinkage")
                if isinstance(manifest.get("deseq2_shrinkage"), dict) else None
            )
            for field in ("de_methods_run", "features"):
                raw = manifest.get(field)
                meta[field] = [str(x) for x in raw] if isinstance(raw, list) else (
                    [str(raw)] if isinstance(raw, str) and raw else []
                )
            ci_context = _model_ci_context(manifest)
            meta["residual_df"] = ci_context.get("residual_df")
            meta["residual_df_source"] = ci_context.get("residual_df_source")
            meta["residual_df_reason"] = ci_context.get("residual_df_reason")
            method_name, specs = _method_specs(manifest, warnings, slug)
            if _is_correlation_key(method_name) or any(
                s.get("model_class") == "correlation" for s in specs
            ):
                meta["model_class"] = "correlation"
                meta["correlation"] = (
                    manifest.get("correlation")
                    if isinstance(manifest.get("correlation"), dict) else None
                )
            elif method_name == _registry_descriptive_keys()[0] or any(
                s.get("model_class") == "descriptive" for s in specs
            ):
                meta["model_class"] = "descriptive"
            elif method_name == "deseq2/limma":
                meta["model_class"] = "inferential"
            else:
                meta["model_class"] = "unavailable"
            meta["de_status"] = "ok" if specs else "not available (no supported DE table declared)"
            meta["de_status_reason"] = None if specs else meta["de_status"]
            method_maps = {}
            any_ok = False
            for spec in specs:
                problem = _file_problem(manifest, manifest_dir, spec["source_file"])
                if problem:
                    method_status = {
                        "model_slug": slug,
                        "model_name": name,
                        "method_key": spec["method_key"],
                        "method_label": spec["method_label"],
                        "model_class": spec["model_class"],
                        "feature": spec.get("feature"),
                        "source_file": spec["source_file"],
                        "source_path": f"models/{slug}/modern/{spec['source_file']}",
                        "effect_column": spec["effect_column"],
                        "padj_column": spec["padj_column"],
                        "pvalue_column": spec.get("pvalue_column"),
                        "stat_column": spec.get("stat_column"),
                        "stat_label": spec.get("stat_label"),
                        "logcpm_column": spec.get("logcpm_column"),
                        "ci_method": spec.get("ci_method"),
                        "ci_supported": spec.get("ci_supported"),
                        "status": "missing" if "not declared" in problem or "missing on disk" in problem else "error",
                        "reason": problem,
                        "n_genes": 0,
                        "is_shrunken": spec.get("is_shrunken"),
                        "estimate": spec.get("estimate"),
                        "url": _rel_url(out_abs, manifest_dir / spec["source_file"]),
                    }
                    meta["de_methods"].append(method_status)
                    de_method_status_rows.append(method_status)
                    source_files.append({
                        "role": f"model:{slug}:de:{spec['source_file']}",
                        "path": _rel_display(manifest_dir / spec["source_file"], root),
                        "status": "unavailable",
                        "reason": problem,
                    })
                    continue
                table_path = manifest_dir / spec["source_file"]
                results_display = _rel_display(results_abs, root) or str(results_dir)
                records, st, reason, n_table = _read_de_table(
                    table_path, spec, name, slug, warnings, results_display,
                    ci_context=ci_context,
                )
                method_status = {
                    "model_slug": slug,
                    "model_name": name,
                    "method_key": spec["method_key"],
                    "method_label": spec["method_label"],
                    "model_class": spec["model_class"],
                    "feature": spec.get("feature"),
                    "source_file": spec["source_file"],
                    "source_path": f"models/{slug}/modern/{spec['source_file']}",
                    "effect_column": spec["effect_column"],
                    "padj_column": spec["padj_column"],
                    "pvalue_column": spec.get("pvalue_column"),
                    "stat_column": spec.get("stat_column"),
                    "stat_label": spec.get("stat_label"),
                    "logcpm_column": spec.get("logcpm_column"),
                    "ci_method": spec.get("ci_method"),
                    "ci_supported": spec.get("ci_supported"),
                    "status": st,
                    "reason": reason,
                    "n_genes": len(records) if st == "ok" else (n_table or 0),
                    "is_shrunken": spec.get("is_shrunken"),
                    "estimate": spec.get("estimate"),
                    "url": _rel_url(out_abs, table_path),
                }
                meta["de_methods"].append(method_status)
                de_method_status_rows.append(method_status)
                source_files.append({
                    "role": f"model:{slug}:de:{spec['source_file']}",
                    "path": _rel_display(table_path, root),
                    "status": st,
                    "reason": reason,
                })
                if st != "ok":
                    continue
                any_ok = True
                method_maps[spec["method_key"]] = records
                ordered = sorted(records)
                for gid in ordered:
                    rec = records[gid]
                    gene = _ensure_gene(genes, gid, rec.get("symbol"))
                    if gene is not None:
                        gene["de"].setdefault(slug, []).append({
                            "method_key": rec["method_key"],
                            "model_class": rec["model_class"],
                            "log2fc": rec["log2fc"],
                            "padj": rec["padj"],
                            "pvalue": rec["pvalue"],
                            "statistic": rec["statistic"],
                            "statistic_label": rec["statistic_label"],
                            "logcpm": rec["logcpm"],
                            "lfc_se": rec["lfc_se"],
                            "lfc_ci_low": rec["lfc_ci_low"],
                            "lfc_ci_high": rec["lfc_ci_high"],
                            "ci_method": rec["ci_method"],
                            "ci_status": rec["ci_status"],
                            "direction": rec["direction"],
                            "significance_status": rec["significance_status"],
                            "status": rec["status"],
                            "reason": rec["reason"],
                            "correlation_r": rec.get("correlation_r"),
                            "correlation_p_value": rec.get("correlation_p_value"),
                            "correlation_padj": rec.get("correlation_padj"),
                            "correlation_n": rec.get("correlation_n"),
                            "correlation_method": rec.get("correlation_method"),
                        })
                    desc_msg = "not applicable (descriptive two-sample; no p-values)"
                    is_desc = rec["model_class"] == "descriptive"
                    row = dict(rec)
                    row.update({
                        "symbol": (gene or {}).get("symbol") or rec.get("symbol"),
                        "log2fc": rec["log2fc_text"] if rec["log2fc"] is not None else None,
                        "padj": desc_msg if is_desc else rec["padj_text"],
                        "pvalue": desc_msg if is_desc else (
                            rec["pvalue_text"] if rec["pvalue"] is not None else None
                        ),
                        "statistic": desc_msg if is_desc else (
                            rec["statistic_text"] if rec["statistic"] is not None else None
                        ),
                        "statistic_label": desc_msg if is_desc else rec["statistic_label"],
                        "logcpm": (
                            rec["logcpm_text"] if rec["logcpm"] is not None else None
                        ),
                        "lfc_se": (
                            rec["lfc_se_text"] if rec["lfc_se"] is not None else None
                        ),
                        "status": "ok",
                        "reason": None,
                    })
                    de_rows.append(row)
            registry_specs = _registry_method_specs()
            active_keys = {s["method_key"] for s in specs}
            declared_names = _manifest_declared_files(manifest)
            tokens = _manifest_method_tokens(manifest)
            edger_meta = manifest.get("edger_ql") if isinstance(manifest.get("edger_ql"), dict) else {}
            edger_output = (
                _clean(edger_meta.get("output_file"))
                or _clean(manifest.get("edger_ql_output_file"))
            )
            for key, reg in registry_specs.items():
                if not reg.get("inferential") or key in active_keys:
                    continue
                if meta["model_class"] == "descriptive":
                    extra_status = "not_applicable"
                    extra_reason = (
                        "descriptive two-sample model: inferential method not run; "
                        "no p-values/CI"
                    )
                elif meta["model_class"] == "inferential":
                    if reg.get("family") == "deseq2":
                        active_deseq = next(
                            (s for s in specs if s.get("family") == "deseq2"), None
                        )
                        if active_deseq is not None:
                            extra_status = "not_active"
                            extra_reason = (
                                f"not active: manifest selects {active_deseq['source_file']} "
                                f"({active_deseq['method_label']})"
                            )
                        else:
                            extra_status = "not_declared"
                            extra_reason = (
                                "not requested/declared in modern_de.manifest.json "
                                "(no DESeq2 table selected)"
                            )
                    else:
                        feature = str(reg.get("feature") or "").lower()
                        run_token = str(reg.get("run_token") or "").lower()
                        expected = (
                            key.lower() in tokens
                            or (bool(feature) and feature in tokens)
                            or (bool(run_token) and run_token in tokens)
                            or reg.get("output_file") in declared_names
                            or (
                                key == "edger_ql"
                                and edger_output == reg.get("output_file")
                            )
                        )
                        if expected:
                            extra_status = "missing"
                            extra_reason = (
                                "requested/declared in modern_de.manifest.json but supported "
                                f"output table {reg.get('output_file')} is not declared/readable"
                            )
                        else:
                            extra_status = "not_declared"
                            extra_reason = (
                                "not requested/declared in modern_de.manifest.json "
                                "(method not run or disabled)"
                            )
                else:
                    continue
                extra = _extra_method_status_entry(
                    reg, manifest, key, extra_status, extra_reason, "inferential"
                )
                extra.update({
                    "model_slug": slug,
                    "model_name": name,
                    "source_path": (
                        f"models/{slug}/modern/{reg.get('output_file')}"
                        if reg.get("output_file") else None
                    ),
                    "url": (
                        _rel_url(out_abs, manifest_dir / reg["output_file"])
                        if reg.get("output_file") else None
                    ),
                })
                meta["de_methods"].append(extra)
                de_method_status_rows.append(extra)
                if extra_status == "missing" and reg.get("output_file"):
                    source_files.append({
                        "role": f"model:{slug}:de:{reg['output_file']}",
                        "path": _rel_display(manifest_dir / reg["output_file"], root),
                        "status": "unavailable",
                        "reason": extra_reason,
                    })
            if not any_ok:
                if meta["de_status"] == "ok":
                    meta["de_status"] = "not available (no DE table could be read)"
                    meta["de_status_reason"] = "; ".join(
                        f"{x['method_key']}: {x['reason']}" for x in meta["de_methods"]
                        if x.get("reason")
                    ) or meta["de_status"]
            # expression
            exp_meta, exp_maps = _load_expression_for_model(
                root, results_abs, out_abs, slug, name, manifest, manifest_dir, None,
                genes, warnings, embed_state,
            )
            meta["expression"] = exp_meta
            if exp_meta.get("sample_level_embedded"):
                embed_state["embedded_models"].append(slug)
            source_files.append({
                "role": f"model:{slug}:expression",
                "path": exp_meta.get("source_file"),
                "status": exp_meta.get("status"),
                "reason": exp_meta.get("reason"),
            })
            if exp_maps:
                for gid, rec in exp_maps.items():
                    expression_summary_rows.append({
                        "gene_id": gid,
                        "model_slug": slug,
                        "status": rec["status"],
                        "source_type": exp_meta.get("source_type"),
                        "source_file": exp_meta.get("source_file"),
                        "n_samples": rec["n_samples"],
                        "n_finite": rec["n_finite"],
                        "mean_cpm": rec["mean_cpm"],
                        "median_cpm": rec["median_cpm"],
                        "min_cpm": rec["min_cpm"],
                        "max_cpm": rec["max_cpm"],
                        "mean_log2cpm": rec["mean_log2cpm"],
                        "sample_level_embedded": rec["sample_level_embedded"],
                        "reason": rec["reason"],
                    })

            # de_comparison
            comp = _read_comparison(root, results_abs, slug, name, warnings)
            consensus_records = comp.pop("consensus_records", {}) or {}
            if comp.get("html_exists"):
                comp["html_url"] = _rel_url(out_abs, results_abs / "models" / slug / "de_comparison" / "de_comparison.html")
            if comp.get("manifest_path"):
                comp["manifest_url"] = _rel_url(
                    out_abs, results_abs / "models" / slug / "de_comparison" / "de_comparison.manifest.json"
                )
            meta["comparison"] = comp
            meta["_consensus_records"] = consensus_records
            source_files.extend(comp.get("sources") or [])
            if comp.get("pairs"):
                for p in comp["pairs"]:
                    r = dict(p)
                    r.update({
                        "model_slug": slug,
                        "model_name": name,
                        "qstatus": comp.get("status"),
                        "status": "ok",
                        "reason": None,
                    })
                    comparison_overview_rows.append(r)
            else:
                comparison_overview_rows.append({
                    "model_slug": slug,
                    "model_name": name,
                    "pair_id": None,
                    "method_key_a": None,
                    "method_label_a": None,
                    "method_key_b": None,
                    "method_label_b": None,
                    "qstatus": comp.get("status"),
                    "status": "not available",
                    "reason": comp.get("reason") or comp.get("status"),
                    "source_file": "de_pairs",
                })
            # recompute method agreement per gene (global later after all genes created)
            keys_ok = [ms["method_key"] for ms in meta["de_methods"] if ms["status"] == "ok"]
            pairs_manifest = {}
            for p in comp.get("pairs") or []:
                pairs_manifest[(p.get("method_key_a"), p.get("method_key_b"))] = p
                pairs_manifest[(p.get("method_key_b"), p.get("method_key_a"))] = p
            for i in range(len(keys_ok)):
                for j in range(i + 1, len(keys_ok)):
                    ka, kb = keys_ok[i], keys_ok[j]
                    ma = method_maps.get(ka) or {}
                    mb = method_maps.get(kb) or {}
                    if not ma or not mb:
                        continue
                    pair_metric = pairs_manifest.get((ka, kb))
                    label_a = next((ms["method_label"] for ms in meta["de_methods"] if ms["method_key"] == ka), ka)
                    label_b = next((ms["method_label"] for ms in meta["de_methods"] if ms["method_key"] == kb), kb)
                    for gid in sorted(set(ma) & set(mb)):
                        ra, rb = ma[gid], mb[gid]
                        la, lb = ra.get("log2fc"), rb.get("log2fc")
                        if la is None or lb is None:
                            sign = "NA"
                        elif la == 0 or lb == 0:
                            sign = "zero"
                        elif (la > 0 and lb > 0) or (la < 0 and lb < 0):
                            sign = "agree"
                        else:
                            sign = "disagree"
                        row = {
                            "gene_id": gid,
                            "model_slug": slug,
                            "method_key_a": ka,
                            "method_label_a": label_a,
                            "method_key_b": kb,
                            "method_label_b": label_b,
                            "log2fc_a": la,
                            "log2fc_b": lb,
                            "sign_agreement": sign,
                            "padj_a": ra.get("padj"),
                            "padj_b": rb.get("padj"),
                            "pair_spearman_log2fc": (pair_metric or {}).get("spearman_log2fc"),
                            "pair_pearson_log2fc": (pair_metric or {}).get("pearson_log2fc"),
                            "pair_kendall_log2fc": (pair_metric or {}).get("kendall_log2fc"),
                            "pair_n_shared_genes": (pair_metric or {}).get("n_shared_genes"),
                            "pair_n_sign_disagreements": (pair_metric or {}).get("n_sign_disagreements"),
                            "pair_fraction_sign_disagreements": (pair_metric or {}).get("fraction_sign_disagreements"),
                            "pair_n_both_significant_opposite_direction": (
                                (pair_metric or {}).get("n_both_significant_opposite_direction")
                            ),
                            "pair_status": "ok" if pair_metric else (
                                f"de_comparison pair metrics not available ({comp.get('status')})"
                            ),
                            "source_files": (
                                f"{ra.get('source_file')};{rb.get('source_file')}"
                                + (";de_method_pairs.tsv" if pair_metric else "")
                            ),
                        }
                        method_agreement_rows.append(row)
            meta.pop("_method_maps", None)
        else:
            # No usable manifest: still record explicit expression/comparison status.
            meta["de_status"] = "not available (manifest is missing/invalid)"
            meta["de_status_reason"] = manifest_problem
            meta["expression"]["status"] = "not available"
            meta["expression"]["reason"] = f"not available ({manifest_problem})"
            meta["comparison"]["status"] = "not available (modern_de manifest missing/invalid)"
            meta["comparison"]["reason"] = meta["comparison"]["status"]
            meta["comparison"]["consensus"] = {
                "status": "not_available",
                "reason": "modern_de manifest missing/invalid",
                "enabled": None,
                "policy": None,
                "thresholds": None,
                "summary": None,
                "counts": None,
                "method_keys": [],
                "n_genes": None,
                "genes_file": None,
                "summary_file": None,
                "source_file": None,
                "summary_source_file": None,
            }
            meta["_consensus_records"] = {}
            comparison_overview_rows.append({
                "model_slug": slug,
                "model_name": name,
                "pair_id": None,
                "method_key_a": None,
                "method_label_a": None,
                "method_key_b": None,
                "method_label_b": None,
                "qstatus": meta["comparison"]["status"],
                "status": "not available",
                "reason": meta["comparison"]["status"],
                "source_file": "de_pairs",
            })

        # Status row per model
        model_status_rows.append({
            "model_slug": slug,
            "model_name": name,
            "manifest_path": meta["manifest"]["path"],
            "manifest_status": meta["manifest"]["status"],
            "status": meta["status"],
            "model_class": meta["model_class"],
            "method": meta["method"],
            "direction": meta["direction"],
            "direction_verified": meta["direction_verified"],
            "effect_description": meta["effect_description"],
            "de_status": meta["de_status"],
            "de_reason": meta["de_status_reason"],
            "expression_status": meta["expression"].get("status"),
            "expression_source": meta["expression"].get("source_file"),
            "expression_reason": meta["expression"].get("reason"),
            "comparison_status": meta["comparison"].get("status"),
            "comparison_reason": meta["comparison"].get("reason"),
            "consensus_status": (meta["comparison"].get("consensus") or {}).get("status"),
            "consensus_reason": (meta["comparison"].get("consensus") or {}).get("reason"),
            "wgcna_status": None,
            "report_status": meta["report"]["status"],
            "report_path": meta["report"]["path"],
        })
        model_metas.append(meta)

    # ---- WGCNA ---------------------------------------------------------------
    wgcna_info = load_wgcna(root, results_abs, out_abs, genes, warnings)
    source_files.append({
        "role": "wgcna",
        "path": wgcna_info.get("source_file"),
        "status": wgcna_info.get("status"),
        "reason": wgcna_info.get("reason"),
    })
    for row in model_status_rows:
        row["wgcna_status"] = wgcna_info.get("status")

    # ---- gene families (optional, manifest-declared) -------------------------
    families_info = load_gene_families(root, results_abs, genes, warnings)
    source_files.append({
        "role": "gene_families",
        "path": families_info.get("manifest_file"),
        "status": families_info.get("status"),
        "reason": families_info.get("reason"),
    })
    for sf in families_info.get("source_files") or []:
        source_files.append({
            "role": sf.get("role"),
            "path": sf.get("path"),
            "status": sf.get("status"),
            "reason": sf.get("reason"),
        })

    # ---- gene panels (optional, manifest-declared membership tables) ---------
    panels_info = load_gene_panels(root, results_abs, genes, warnings)
    source_files.append({
        "role": "gene_panels",
        "path": panels_info.get("manifest_file"),
        "status": panels_info.get("status"),
        "reason": panels_info.get("reason"),
    })
    for sf in panels_info.get("source_files") or []:
        source_files.append({
            "role": sf.get("role"),
            "path": sf.get("path"),
            "status": sf.get("status"),
            "reason": sf.get("reason"),
        })

    # ---- annotation coverage -------------------------------------------------
    ann_cov = load_annotation_coverage(root, results_abs)
    source_files.append({
        "role": "annotation_coverage",
        "path": ann_cov.get("source_file"),
        "status": ann_cov.get("status"),
        "reason": ann_cov.get("reason"),
    })

    # ---- finalize genes: annotation status for non-annotation genes, links ---
    for gid, gene in genes.items():
        if gid not in ann["entries"]:
            if ann.get("status") == "ok":
                gene["annotation_status"] = "not annotated (absent from annotation cache)"
            else:
                gene["annotation_status"] = "annotation cache not available"
        if not gene.get("annotation_source"):
            gene["annotation_source"] = ann.get("source_file")
        gene["families"] = list(
            (families_info.get("entries") or {}).get(gid) or []
        )
        gene["panels"] = list(
            (panels_info.get("entries") or {}).get(gid) or []
        )
        gene["links"] = compute_external_links(gene, organism)
        if gene.get("de"):
            # ensure deterministic method order inside each model
            for slug in list(gene["de"].keys()):
                gene["de"][slug] = sorted(
                    gene["de"][slug], key=lambda r: (r.get("method_key") or "", r.get("model_class") or "")
                )

    # Move per-gene disagreements into model_data for JSON
    # (re-read from model_metas' comparison? we stored only temporarily above;
    # build again quickly from comparison disagreement maps saved per model)

    # ---- sort/order outputs --------------------------------------------------
    sorted_ids = sorted(genes)
    alias_rows = build_alias_rows(genes)

    # gene_index
    gene_index_rows = []
    gene_annotation_rows = []
    gene_wgcna_rows = []
    gene_families_rows = []
    gene_panel_rows = []
    external_link_rows = []
    for gid in sorted_ids:
        gene = genes[gid]
        models_with_de = []
        models_missing_de = []
        expression_models = []
        for m in model_metas:
            slug = m["slug"]
            de_list = (gene.get("de") or {}).get(slug) or []
            if de_list:
                models_with_de.append(slug)
            elif m["status"] == "ok":
                models_missing_de.append(slug)
            else:
                models_missing_de.append(slug)
            if (gene.get("expression") or {}).get(slug):
                expression_models.append(slug)
        w = gene.get("wgcna")
        if w:
            wgcna_status = w.get("status")
            w_module = w.get("module")
            w_label = w.get("module_label")
            w_kme = w.get("own_kME")
            gene_wgcna_rows.append({
                "gene_id": gid,
                "symbol": gene.get("symbol"),
                "module": w_module,
                "module_label": w_label,
                "own_kME": w_kme,
                "description": w.get("description"),
                "wgcna_status": wgcna_status,
                "source_file": w.get("source_file"),
            })
        else:
            wgcna_status = (
                "not in WGCNA selected genes" if wgcna_info.get("status") == "ok"
                else wgcna_info.get("status")
            )
            w_module = None
            w_label = None
            w_kme = None
        links = gene.get("links") or []
        n_links_avail = sum(1 for link in links if link.get("status") == "available")
        gene_index_rows.append({
            "gene_id": gid,
            "symbol": gene.get("symbol"),
            "biotype": gene.get("biotype"),
            "description": gene.get("description"),
            "entrez": gene.get("entrez"),
            "aliases": ";".join(gene.get("aliases") or []),
            "annotation_status": gene.get("annotation_status"),
            "wgcna_module": w_module,
            "wgcna_module_label": w_label,
            "own_kME": w_kme,
            "wgcna_status": wgcna_status,
            "models_with_de": ";".join(models_with_de),
            "models_missing_de": ";".join(models_missing_de),
            "expression_models": ";".join(expression_models),
            "external_links_available": n_links_avail,
        })
        gene_annotation_rows.append({
            "gene_id": gid,
            "symbol": gene.get("symbol"),
            "description": gene.get("description"),
            "biotype": gene.get("biotype"),
            "entrez": gene.get("entrez"),
            "aliases": ";".join(gene.get("aliases") or []),
            "uniprot": gene.get("uniprot"),
            "annotation_status": gene.get("annotation_status"),
            "missing_fields": ";".join(gene.get("annotation_missing_fields") or []),
            "source_file": gene.get("annotation_source"),
        })
        for link in links:
            external_link_rows.append({
                "gene_id": gid,
                "symbol": gene.get("symbol"),
                "resource": link.get("resource"),
                "label": link.get("label"),
                "url": link.get("url"),
                "status": link.get("status"),
                "reason": link.get("reason"),
            })
        for fam in gene.get("families") or []:
            gene_families_rows.append({
                "gene_id": gid,
                "symbol": gene.get("symbol"),
                "family_source": fam.get("family_source"),
                "family_id": fam.get("family_id"),
                "family_name": fam.get("family_name"),
                "family_source_version": fam.get("family_source_version"),
                "anchor": fam.get("anchor"),
            })
        for pan in gene.get("panels") or []:
            gene_panel_rows.append({
                "gene_id": gid,
                "symbol": gene.get("symbol"),
                "panel_id": pan.get("panel_id"),
                "panel_label": pan.get("panel_label"),
                "panel_categories": pan.get("panel_categories"),
                "matched_by": pan.get("matched_by"),
                "source_file": pan.get("source_file"),
            })

    gene_families_rows.sort(key=lambda r: (
        r.get("gene_id") or "",
        r.get("family_source") or "",
        r.get("family_name") or "",
        r.get("family_id") or "",
    ))
    gene_panel_rows.sort(key=lambda r: (
        r.get("gene_id") or "",
        r.get("panel_id") or "",
        r.get("panel_label") or "",
    ))

    # de rows deterministic order: gene_id, model order, method key
    model_order = {m["slug"]: i for i, m in enumerate(model_metas)}
    de_rows.sort(key=lambda r: (
        r.get("gene_id") or "",
        model_order.get(r.get("model_slug"), 999),
        r.get("method_key") or "",
    ))
    method_agreement_rows.sort(key=lambda r: (
        r.get("gene_id") or "",
        model_order.get(r.get("model_slug"), 999),
        r.get("method_key_a") or "",
        r.get("method_key_b") or "",
    ))
    expression_summary_rows.sort(key=lambda r: (
        r.get("gene_id") or "",
        model_order.get(r.get("model_slug"), 999),
    ))

    # ---- JSON data (strip internal model keys) --------------------------------
    models_json = []
    for m in model_metas:
        mj = {k: v for k, v in m.items() if not k.startswith("_")}
        mj["expression"] = dict(m.get("expression") or {})
        mj["comparison"] = dict(m.get("comparison") or {})
        # Per-gene disagreements are already attached under gene.model_data;
        # do not duplicate the whole model map inside model metadata.
        mj["comparison"].pop("disagreements", None)
        # attach compact pair overview for UI
        pairs_for_ui = []
        for row in comparison_overview_rows:
            if row.get("model_slug") == m["slug"] and row.get("pair_id"):
                pairs_for_ui.append({
                    "pair_id": row.get("pair_id"),
                    "method_key_a": row.get("method_key_a"),
                    "method_label_a": row.get("method_label_a"),
                    "method_key_b": row.get("method_key_b"),
                    "method_label_b": row.get("method_label_b"),
                    "n_shared_genes": row.get("n_shared_genes"),
                    "n_shared_finite_log2fc": row.get("n_shared_finite_log2fc"),
                    "pearson_log2fc": row.get("pearson_log2fc"),
                    "spearman_log2fc": row.get("spearman_log2fc"),
                    "kendall_log2fc": row.get("kendall_log2fc"),
                    "n_sign_disagreements": row.get("n_sign_disagreements"),
                    "fraction_sign_disagreements": row.get("fraction_sign_disagreements"),
                    "n_both_significant_opposite_direction": row.get(
                        "n_both_significant_opposite_direction"
                    ),
                    "status": row.get("status"),
                    "reason": row.get("reason"),
                })
        mj["comparison"]["pairs"] = pairs_for_ui
        mj["comparison"].pop("overview", None)
        models_json.append(mj)

    return _finish_gene_lookup(
        root=root,
        results_abs=results_abs,
        out_abs=out_abs,
        config=config,
        organism=organism,
        model_entries=model_entries,
        model_metas=model_metas,
        models_json=models_json,
        genes=genes,
        sorted_ids=sorted_ids,
        alias_rows=alias_rows,
        gene_index_rows=gene_index_rows,
        gene_annotation_rows=gene_annotation_rows,
        de_rows=de_rows,
        de_method_status_rows=de_method_status_rows,
        method_agreement_rows=method_agreement_rows,
        comparison_overview_rows=comparison_overview_rows,
        model_status_rows=model_status_rows,
        expression_summary_rows=expression_summary_rows,
        gene_wgcna_rows=gene_wgcna_rows,
        gene_families_rows=gene_families_rows,
        gene_panel_rows=gene_panel_rows,
        external_link_rows=external_link_rows,
        ann=ann,
        ann_cov=ann_cov,
        wgcna_info=wgcna_info,
        families_info=families_info,
        panels_info=panels_info,
        source_files=source_files,
        warnings=warnings,
        created=created,
        embed_state=embed_state,
        max_static_table_rows=max_static_table_rows,
        split_files=split_files,
        locale=locale,
        redaction_ctx=redaction_ctx,
    )


def _finish_gene_lookup(
    *, root, results_abs, out_abs, config, organism, model_entries, model_metas,
    models_json, genes, sorted_ids, alias_rows, gene_index_rows,
    gene_annotation_rows, de_rows, de_method_status_rows, method_agreement_rows,
    comparison_overview_rows, model_status_rows, expression_summary_rows,
    gene_wgcna_rows, gene_families_rows, gene_panel_rows, external_link_rows,
    ann, ann_cov, wgcna_info, families_info, panels_info, source_files,
    warnings, created, embed_state, max_static_table_rows, split_files=False,
    locale=None, redaction_ctx=None,
):
    locale = resolve_locale(config if isinstance(config, dict) else None, explicit=locale)
    if redaction_ctx is None:
        redaction_ctx = RedactionContext.from_config(root, config)
    # Build disagreement lookup from model comparison data.  We need the raw
    # disagreement rows per model/gene; reload from manifest-declared files only
    # if present (already validated once; this is a cheap in-memory re-read of
    # only disagreement tables). Instead we retain them via model_metas? store
    # below from a fresh strict read to keep JSON self-contained.
    disagreements_by_slug = {}
    for meta in model_metas:
        slug = meta["slug"]
        comp_dir = results_abs / "models" / slug / "de_comparison"
        manifest_path = comp_dir / "de_comparison.manifest.json"
        if not manifest_path.exists():
            continue
        manifest = _read_json(manifest_path)
        if not isinstance(manifest, dict):
            continue
        if _file_problem(manifest, comp_dir, "de_sign_disagreements.tsv"):
            continue
        try:
            _, rows = _read_tsv_rows(comp_dir / "de_sign_disagreements.tsv")
        except Exception:
            continue
        for r in rows:
            gid = _clean(r.get("gene_id"))
            if not gid or gid not in genes:
                continue
            rec = {
                "pair_id": _clean(r.get("pair_id")),
                "method_key_a": _clean(r.get("method_key_a")),
                "method_key_b": _clean(r.get("method_key_b")),
                "lfc_a": _num(r.get("lfc_a")),
                "lfc_b": _num(r.get("lfc_b")),
                "abs_lfc_max": _num(r.get("abs_lfc_max")),
                "exceeds_lfc_cutoff": _parse_bool(r.get("exceeds_lfc_cutoff")),
                "significant_a": _parse_bool(r.get("significant_a")),
                "significant_b": _parse_bool(r.get("significant_b")),
                "both_significant": _parse_bool(r.get("both_significant")),
            }
            disagreements_by_slug.setdefault(slug, {}).setdefault(gid, []).append(rec)

    consensus_by_slug = {}
    consensus_model_summaries = []
    for meta in model_metas:
        slug = meta["slug"]
        consensus_by_slug[slug] = meta.get("_consensus_records") or {}
        cons_meta = (meta.get("comparison") or {}).get("consensus") or {}
        summary = cons_meta.get("summary") if isinstance(cons_meta, dict) else None
        consensus_model_summaries.append({
            "model_slug": slug,
            "model_name": meta.get("name"),
            "model_class": meta.get("model_class"),
            "status": (summary or {}).get("status") if isinstance(summary, dict) else cons_meta.get("status"),
            "reason": (
                (summary or {}).get("status_reason")
                if isinstance(summary, dict) and (summary or {}).get("status_reason") is not None
                else cons_meta.get("reason")
            ),
            "enabled": cons_meta.get("enabled"),
            "rule": cons_meta.get("rule"),
            "thresholds": cons_meta.get("thresholds"),
            "counts": cons_meta.get("counts"),
            "n_genes": cons_meta.get("n_genes"),
            "genes_file": cons_meta.get("source_file"),
            "summary_file": cons_meta.get("summary_source_file"),
            "summary": summary,
        })
    consensus_statuses = [
        str(item.get("status") or "") for item in consensus_model_summaries
    ]
    if not consensus_statuses or all(
        s in ("", "not_declared", "not_available") for s in consensus_statuses
    ):
        consensus_overall = "not_declared"
    elif all(s == "not_applicable" for s in consensus_statuses):
        consensus_overall = "not_applicable"
    elif any(s == "error" for s in consensus_statuses):
        consensus_overall = "partial"
    elif any(s == "ok" for s in consensus_statuses):
        consensus_overall = (
            "ok" if all(
                s in ("ok", "not_applicable", "not_available", "not_declared", "")
                for s in consensus_statuses
            )
            else "partial"
        )
    else:
        consensus_overall = "partial"
    gene_consensus_rows = []
    model_order_c = {m["slug"]: i for i, m in enumerate(model_metas)}
    genes_json = []
    for gid in sorted_ids:
        gene = genes[gid]
        model_data = {}
        for m in model_metas:
            slug = m["slug"]
            entry = {}
            de_list = (gene.get("de") or {}).get(slug)
            if de_list:
                entry["de"] = de_list
            exp = (gene.get("expression") or {}).get(slug)
            if exp:
                entry["expression"] = exp
            dis = (disagreements_by_slug.get(slug) or {}).get(gid)
            if dis:
                entry["disagreements"] = dis
            cons_rec = (consensus_by_slug.get(slug) or {}).get(gid)
            if cons_rec:
                entry["consensus"] = cons_rec
                gene_consensus_rows.append({
                    "gene_id": gid,
                    "symbol": gene.get("symbol") or gid,
                    "model_slug": slug,
                    "model_name": m.get("name"),
                    "model_class": m.get("model_class"),
                    "consensus_status": cons_rec.get("consensus_status"),
                    "consensus_direction": cons_rec.get("consensus_direction"),
                    "n_methods_available": cons_rec.get("n_methods_available"),
                    "n_methods_significant": cons_rec.get("n_methods_significant"),
                    "n_methods_significant_up": cons_rec.get("n_methods_significant_up"),
                    "n_methods_significant_down": cons_rec.get("n_methods_significant_down"),
                    "n_methods_agreeing": cons_rec.get("n_methods_agreeing"),
                    "min_padj": cons_rec.get("min_padj"),
                    "max_abs_log2fc": cons_rec.get("max_abs_log2fc"),
                    "consensus_score": cons_rec.get("consensus_score"),
                    "consensus_rank": cons_rec.get("consensus_rank"),
                    "significant_methods": cons_rec.get("significant_methods"),
                    "significant_up_methods": cons_rec.get("significant_up_methods"),
                    "significant_down_methods": cons_rec.get("significant_down_methods"),
                    "missing_methods": cons_rec.get("missing_methods"),
                    "method_evidence": _consensus_evidence_text(cons_rec.get("evidence")),
                    "source_file": _rel_display(
                        results_abs / "models" / slug / "de_comparison" / "de_consensus.tsv",
                        root,
                    ),
                    "summary_source_file": _rel_display(
                        results_abs / "models" / slug / "de_comparison" / "de_consensus_summary.tsv",
                        root,
                    ),
                })
            if entry:
                model_data[slug] = entry
        g = {
            "gene_id": gid,
            "symbol": gene.get("symbol"),
            "description": gene.get("description"),
            "biotype": gene.get("biotype"),
            "entrez": gene.get("entrez"),
            "uniprot": gene.get("uniprot"),
            "aliases": gene.get("aliases") or [],
            "annotation_status": gene.get("annotation_status"),
            "annotation_missing_fields": gene.get("annotation_missing_fields") or [],
            "wgcna": gene.get("wgcna"),
            "families": gene.get("families") or [],
            "panels": gene.get("panels") or [],
            "links": gene.get("links") or [],
            "model_data": model_data,
        }
        genes_json.append(g)

    gene_consensus_rows.sort(key=lambda r: (
        r.get("gene_id") or "",
        model_order_c.get(r.get("model_slug"), 999),
    ))
    consensus_block = {
        "status": consensus_overall,
        "status_detail": (
            "consensus outputs declared by de_comparison manifests"
            if consensus_overall in ("ok", "partial", "not_applicable")
            else "consensus outputs not declared/unavailable (legacy de_comparison manifests)"
        ),
        "models": consensus_model_summaries,
        "n_gene_rows": len(gene_consensus_rows),
    }
    if any(
        isinstance(item.get("summary"), dict) and
        item["summary"].get("n_robust_consensus") is not None
        for item in consensus_model_summaries
    ):
        consensus_block["n_robust_consensus"] = int(sum(
            (item.get("counts") or {}).get("n_robust_consensus") or 0
            for item in consensus_model_summaries
        ))
    if any(
        isinstance(item.get("summary"), dict) and
        item["summary"].get("n_direction_conflict") is not None
        for item in consensus_model_summaries
    ):
        consensus_block["n_direction_conflict"] = int(sum(
            (item.get("counts") or {}).get("n_direction_conflict") or 0
            for item in consensus_model_summaries
        ))
    if any(
        isinstance(item.get("summary"), dict) and
        item["summary"].get("n_method_disagreement") is not None
        for item in consensus_model_summaries
    ):
        consensus_block["n_method_disagreement"] = int(sum(
            (item.get("counts") or {}).get("n_method_disagreement") or 0
            for item in consensus_model_summaries
        ))

    families_block = {
        "status": families_info.get("status"),
        "reason": families_info.get("reason"),
        "status_detail": families_info.get("status_detail"),
        "manifest_file": families_info.get("manifest_file"),
        "manifest_status": families_info.get("manifest_status"),
        "default_source": families_info.get("default_source"),
        "sources": families_info.get("sources") or [],
        "source_files": [
            {
                "role": sf.get("role"),
                "path": sf.get("path"),
                "status": sf.get("status"),
                "reason": sf.get("reason"),
            }
            for sf in (families_info.get("source_files") or [])
        ],
        "n_genes_mapped": int(families_info.get("n_genes_mapped") or 0),
        "n_memberships": int(families_info.get("n_memberships") or 0),
        "n_families": int(families_info.get("n_families") or 0),
        "n_unmapped_memberships": int(
            families_info.get("n_unmapped_memberships") or 0
        ),
        "warnings": list(families_info.get("warnings") or []),
    }

    panels_block = {
        "status": panels_info.get("status"),
        "reason": panels_info.get("reason"),
        "status_detail": panels_info.get("status_detail"),
        "manifest_file": panels_info.get("manifest_file"),
        "manifest_status": panels_info.get("manifest_status"),
        "source_files": [
            {
                "role": sf.get("role"),
                "path": sf.get("path"),
                "status": sf.get("status"),
                "reason": sf.get("reason"),
            }
            for sf in (panels_info.get("source_files") or [])
        ],
        "panels": list(panels_info.get("panels") or []),
        "n_genes_mapped": int(panels_info.get("n_genes_mapped") or 0),
        "n_memberships": int(panels_info.get("n_memberships") or 0),
        "n_panels": int(panels_info.get("n_panels") or 0),
        "n_unmapped_memberships": int(
            panels_info.get("n_unmapped_memberships") or 0
        ),
        "n_invalid_rows": int(panels_info.get("n_invalid_rows") or 0),
        "warnings": list(panels_info.get("warnings") or []),
    }

    registry_specs = _registry_method_specs()
    ci_definitions = {}
    for key, spec in registry_specs.items():
        ci_definitions[key] = {
            "method_key": key,
            "label": spec.get("label"),
            "family": spec.get("family"),
            "inferential": bool(spec.get("inferential")),
            "descriptive": bool(spec.get("descriptive")),
            "ci_supported": spec.get("ci_supported"),
            "ci_method": spec.get("ci_method"),
            "ci_formula": spec.get("ci_formula"),
            "ci_reason": spec.get("ci_reason"),
            "se_column": spec.get("se_column"),
            "logcpm_column": spec.get("logcpm_column"),
        }
    model_provenance = []
    consensus_manifest_sources = []
    for m in model_metas:
        comp = m.get("comparison") or {}
        cons = comp.get("consensus") or {}
        methods_prov = []
        for ms in m.get("de_methods") or []:
            methods_prov.append({
                "method_key": ms.get("method_key"),
                "method_label": ms.get("method_label"),
                "model_class": ms.get("model_class"),
                "status": ms.get("status"),
                "reason": ms.get("reason"),
                "source_file": ms.get("source_file"),
                "source_path": ms.get("source_path"),
                "effect_column": ms.get("effect_column"),
                "padj_column": ms.get("padj_column"),
                "pvalue_column": ms.get("pvalue_column"),
                "stat_column": ms.get("stat_column"),
                "stat_label": ms.get("stat_label"),
                "logcpm_column": ms.get("logcpm_column"),
                "ci_method": ms.get("ci_method"),
                "ci_supported": ms.get("ci_supported"),
            })
        model_provenance.append({
            "slug": m.get("slug"),
            "name": m.get("name"),
            "model_class": m.get("model_class"),
            "manifest_path": (m.get("manifest") or {}).get("path"),
            "manifest_status": (m.get("manifest") or {}).get("status"),
            "manifest_reason": (m.get("manifest") or {}).get("reason"),
            "software_versions": m.get("software_versions") or {},
            "edger_ql": m.get("edger_ql"),
            "limma_normalization": m.get("limma_normalization"),
            "deseq2_shrinkage": m.get("deseq2_shrinkage"),
            "correlation": m.get("correlation"),
            "de_methods_run": m.get("de_methods_run") or [],
            "features": m.get("features") or [],
            "residual_df": m.get("residual_df"),
            "residual_df_source": m.get("residual_df_source"),
            "residual_df_reason": m.get("residual_df_reason"),
            "methods": methods_prov,
            "comparison_manifest": comp.get("manifest_path"),
            "comparison_status": comp.get("status"),
            "comparison_reason": comp.get("reason"),
            "consensus_status": cons.get("status"),
            "consensus_reason": cons.get("reason"),
            "consensus_genes_file": cons.get("source_file"),
            "consensus_summary_file": cons.get("summary_source_file"),
        })
        consensus_manifest_sources.append({
            "model_slug": m.get("slug"),
            "manifest_path": comp.get("manifest_path"),
            "comparison_status": comp.get("status"),
            "consensus_status": cons.get("status"),
            "consensus_genes_file": cons.get("source_file"),
            "consensus_summary_file": cons.get("summary_source_file"),
        })
    provenance = {
        "schema": "gene_lookup_provenance_v1",
        "method_order": list(registry_specs.keys()),
        "ci_definitions": ci_definitions,
        "models": model_provenance,
        "consensus_manifests": consensus_manifest_sources,
        "families_manifest": families_info.get("manifest_file"),
        "panels_manifest": panels_info.get("manifest_file"),
        "annotation_source": ann.get("source_file"),
        "source_files": list(source_files),
    }

    summary_report_path = results_abs / "reports" / "summary_report.html"
    summary_report_url = (
        _rel_url(out_abs, summary_report_path)
        if summary_report_path.exists() and summary_report_path.stat().st_size > 0
        else None
    )
    data = {
        "schema_version": GENE_LOOKUP_SCHEMA_VERSION,
        "generated_at": created,
        "organism": {
            "profile_key": organism.get("profile_key"),
            "code": organism.get("code"),
            "name": organism.get("name"),
            "kingdom": organism.get("kingdom"),
            "taxid": organism.get("taxid"),
            "legacy": organism.get("legacy"),
            "ensembl": organism.get("ensembl"),
        },
        "results_dir": _rel_display(results_abs, root),
        "out_dir": _rel_display(out_abs, root),
        "summary_report_url": summary_report_url,
        "annotation": {
            "status": ann.get("status"),
            "reason": ann.get("reason"),
            "source_file": ann.get("source_file"),
            "n_rows": ann.get("n_rows"),
            "optional_columns": ann.get("optional_columns") or [],
            "duplicate_gene_ids": ann.get("duplicate_gene_ids") or 0,
        },
        "annotation_coverage": ann_cov,
        "wgcna": {
            "status": wgcna_info.get("status"),
            "reason": wgcna_info.get("reason"),
            "source_file": wgcna_info.get("source_file"),
            "source_url": wgcna_info.get("source_url"),
            "manifest_status": wgcna_info.get("manifest_status"),
            "n_genes": wgcna_info.get("n_genes"),
        },
        "families": families_block,
        "panels": panels_block,
        "provenance": provenance,
        "consensus": consensus_block,
        "models": models_json,
        "genes": genes_json,
    }

    # ---- write structured outputs -------------------------------------------
    def _write_report_tsv(path, columns, rows):
        if redaction_ctx.enabled:
            rows = redaction_ctx.redact_obj(rows)
        return _write_tsv(path, columns, rows)

    _write_report_tsv(out_abs / "gene_index.tsv", GENE_INDEX_COLUMNS, gene_index_rows)
    _write_report_tsv(out_abs / "gene_aliases.tsv", GENE_ALIAS_COLUMNS, alias_rows)
    _write_report_tsv(out_abs / "gene_annotations.tsv", GENE_ANNOTATION_COLUMNS, gene_annotation_rows)
    _write_report_tsv(out_abs / "gene_de.tsv", GENE_DE_COLUMNS, de_rows)
    _write_report_tsv(out_abs / "gene_method_agreement.tsv", GENE_AGREEMENT_COLUMNS, method_agreement_rows)
    _write_report_tsv(out_abs / "method_agreement_overview.tsv", METHOD_AGREEMENT_COLUMNS, comparison_overview_rows)
    _write_report_tsv(out_abs / "gene_consensus.tsv", GENE_CONSENSUS_COLUMNS, gene_consensus_rows)
    _write_report_tsv(out_abs / "gene_model_status.tsv", MODEL_STATUS_COLUMNS, model_status_rows)
    _write_report_tsv(out_abs / "de_method_status.tsv", DE_METHOD_STATUS_COLUMNS, de_method_status_rows)
    _write_report_tsv(out_abs / "gene_expression_summary.tsv", EXPRESSION_SUMMARY_COLUMNS, expression_summary_rows)
    _write_report_tsv(out_abs / "gene_wgcna.tsv", WGCNA_COLUMNS, gene_wgcna_rows)
    _write_report_tsv(out_abs / "gene_families.tsv", GENE_FAMILY_COLUMNS, gene_families_rows)
    _write_report_tsv(
        out_abs / "gene_panel_membership.tsv", GENE_PANEL_MEMBERSHIP_COLUMNS, gene_panel_rows
    )
    _write_report_tsv(out_abs / "gene_external_links.tsv", EXTERNAL_LINK_COLUMNS, external_link_rows)
    if redaction_ctx.enabled:
        data = redaction_ctx.redact_obj(data)
    _atomic_write_json(out_abs / "gene_lookup_data.json", data)

    output_files = [
        "gene_index.tsv",
        "gene_aliases.tsv",
        "gene_annotations.tsv",
        "gene_de.tsv",
        "gene_method_agreement.tsv",
        "method_agreement_overview.tsv",
        "gene_consensus.tsv",
        "gene_model_status.tsv",
        "de_method_status.tsv",
        "gene_expression_summary.tsv",
        "gene_wgcna.tsv",
        "gene_families.tsv",
        "gene_panel_membership.tsv",
        "gene_external_links.tsv",
        "gene_lookup_data.json",
    ]

    missing_sources = [
        s.get("role") for s in source_files
        if s.get("status") not in ("ok", "annotated")
    ]
    status = "ok" if genes else "empty"
    manifest = {
        "step": "gene_lookup",
        "schema_version": GENE_LOOKUP_SCHEMA_VERSION,
        "status": status,
        "status_detail": (
            "ok" if not missing_sources
            else "ok (with explicit unavailable/missing sources: " + ", ".join(
                str(x) for x in missing_sources if x
            ) + ")"
        ),
        "created": created,
        "locale": locale,
        "locale_version": catalog_version(locale),
        "locale_catalog": catalog_relpath(locale),
        "localization": locale_metadata(locale),
        "organism": organism.get("code"),
        "organism_profile_key": organism.get("profile_key"),
        "organism_name": organism.get("name"),
        "models": model_entries,
        "n_models": len(model_entries),
        "n_genes": len(genes),
        "n_annotated_genes": sum(
            1 for g in genes.values()
            if g.get("annotation_status") == "annotated"
            or g.get("annotation_status") == "annotated (partial)"
        ),
        "n_genes_with_any_de": sum(1 for g in genes.values() if g.get("de")),
        "n_genes_with_expression": sum(1 for g in genes.values() if g.get("expression")),
        "n_genes_with_wgcna": len(gene_wgcna_rows),
        "n_genes_with_families": sum(1 for g in genes.values() if g.get("families")),
        "n_family_membership_rows": len(gene_families_rows),
        "n_genes_with_panels": sum(1 for g in genes.values() if g.get("panels")),
        "n_panel_membership_rows": len(gene_panel_rows),
        "n_external_links_available": sum(
            1 for r in external_link_rows if r.get("status") == "available"
        ),
        "annotation": {
            "status": ann.get("status"),
            "source_file": ann.get("source_file"),
            "n_rows": ann.get("n_rows"),
            "optional_columns": ann.get("optional_columns") or [],
        },
        "annotation_coverage": {
            "status": ann_cov.get("status"),
            "source_file": ann_cov.get("source_file"),
        },
        "wgcna": {
            "status": wgcna_info.get("status"),
            "source_file": wgcna_info.get("source_file"),
            "n_genes": wgcna_info.get("n_genes"),
        },
        "families": {
            "status": families_info.get("status"),
            "status_detail": families_info.get("status_detail"),
            "reason": families_info.get("reason"),
            "source_file": families_info.get("manifest_file"),
            "manifest_file": families_info.get("manifest_file"),
            "manifest_status": families_info.get("manifest_status"),
            "default_source": families_info.get("default_source"),
            "sources": families_info.get("sources") or [],
            "n_genes": int(families_info.get("n_genes_mapped") or 0),
            "n_genes_mapped": int(families_info.get("n_genes_mapped") or 0),
            "n_memberships": int(families_info.get("n_memberships") or 0),
            "n_families": int(families_info.get("n_families") or 0),
            "n_unmapped_memberships": int(
                families_info.get("n_unmapped_memberships") or 0
            ),
        },
        "panels": {
            "status": panels_info.get("status"),
            "status_detail": panels_info.get("status_detail"),
            "reason": panels_info.get("reason"),
            "source_file": panels_info.get("manifest_file"),
            "manifest_file": panels_info.get("manifest_file"),
            "manifest_status": panels_info.get("manifest_status"),
            "panels": list(panels_info.get("panels") or []),
            "source_files": panels_block["source_files"],
            "n_genes": int(panels_info.get("n_genes_mapped") or 0),
            "n_genes_mapped": int(panels_info.get("n_genes_mapped") or 0),
            "n_memberships": int(panels_info.get("n_memberships") or 0),
            "n_panels": int(panels_info.get("n_panels") or 0),
            "n_unmapped_memberships": int(
                panels_info.get("n_unmapped_memberships") or 0
            ),
            "warnings": list(panels_info.get("warnings") or []),
        },
        "provenance": provenance,
        "consensus": consensus_block,
        "expression_embedding": {
            "max_values": embed_state.get("max_values"),
            "values_embedded": embed_state.get("values_embedded"),
            "embedded_models": embed_state.get("embedded_models") or [],
            "status": (
                "embedded" if embed_state.get("values_embedded", 0) > 0
                else "not embedded (cap=0 or no values)"
            ),
        },
        "model_status": [
            {
                "slug": r.get("model_slug"),
                "name": r.get("model_name"),
                "manifest_status": r.get("manifest_status"),
                "status": r.get("status"),
                "model_class": r.get("model_class"),
                "de_status": r.get("de_status"),
                "expression_status": r.get("expression_status"),
                "comparison_status": r.get("comparison_status"),
                "consensus_status": r.get("consensus_status"),
            }
            for r in model_status_rows
        ],
        "counts": {
            "n_de_rows": len(de_rows),
            "n_alias_rows": len(alias_rows),
            "n_method_agreement_rows": len(method_agreement_rows),
            "n_comparison_pairs": len([r for r in comparison_overview_rows if r.get("pair_id")]),
            "n_gene_consensus_rows": len(gene_consensus_rows),
            "n_expression_summary_rows": len(expression_summary_rows),
            "n_family_membership_rows": len(gene_families_rows),
            "n_panel_membership_rows": len(gene_panel_rows),
            "n_external_link_rows": len(external_link_rows),
        },
        "source_files": source_files,
        "warnings": warnings,
        "files": [],
        "file_sizes": {},
    }
    n_genes_json = len(genes_json)
    n_chunks = (
        (n_genes_json + _EMBEDDED_CHUNK_GENES - 1) // _EMBEDDED_CHUNK_GENES
        if n_genes_json else 0
    )
    static_rows_shown = (
        min(n_genes_json, max_static_table_rows) if max_static_table_rows else 0
    )
    external_chunk_files = (
        [f"gene_lookup_chunks/gene_chunk_{i:05d}.js" for i in range(n_chunks)]
        if split_files else []
    )
    external_files = (["gene_lookup_embedded.js"] + external_chunk_files) if split_files else []
    manifest["payload"] = {
        "mode": "split_files" if split_files else "inline_chunks",
        "embedded_format": "chunked-compact-v1",
        "chunk_size_genes": int(_EMBEDDED_CHUNK_GENES),
        "chunk_count": n_chunks,
        "embedded_numeric_significant_digits": int(_EMBEDDED_SIG_DIGITS),
        "numeric_values_rounded": True,
        "exact_data_file": "gene_lookup_data.json",
        "inline_main_payload": not split_files,
        "inline_chunks": not split_files and n_chunks > 0,
        "external_chunk_files": external_chunk_files,
        "external_main_file": "gene_lookup_embedded.js" if split_files else None,
        "html_embeds_full_payload": False,
    }
    manifest["limits"] = {
        "max_embedded_expression_values": int(embed_state.get("max_values") or 0),
        "max_static_table_rows": int(max_static_table_rows),
        "embedded_chunk_genes": int(_EMBEDDED_CHUNK_GENES),
        "embedded_significant_digits": int(_EMBEDDED_SIG_DIGITS),
        "static_table_rows_total": n_genes_json,
        "static_table_rows_shown": static_rows_shown,
        "static_table_truncated": n_genes_json > static_rows_shown,
        "expression_values_embedded": int(embed_state.get("values_embedded") or 0),
        "expression_embedding_status": manifest["expression_embedding"].get("status"),
        "max_search_results": int(DEFAULT_MAX_SEARCH_RESULTS),
        "max_bulk_items": int(DEFAULT_MAX_BULK_ITEMS),
        "max_bulk_candidates_per_item": int(DEFAULT_MAX_BULK_CANDIDATES),
        "max_selection_genes": int(DEFAULT_MAX_SELECTED_GENES),
    }
    manifest["search"] = {
        "syntax_version": SEARCH_QUERY_SYNTAX_VERSION,
        "docs": "docs/gene_search.md",
        "default_combination": "AND",
        "or_keyword": "OR (uppercase; lower precedence than implicit AND)",
        "and_keyword": "AND (uppercase; optional explicit AND)",
        "facets": list(SEARCH_FACETS),
        "threshold_facets": list(SEARCH_THRESHOLD_FACETS),
        "comparison_operators": ["<", "<=", ">", ">=", "="],
        "consensus_statuses": list(CONSENSUS_SEARCH_STATUSES),
        "directions": list(DIRECTION_SEARCH_VALUES),
        "quoted_values_and_escapes": True,
        "max_results": int(DEFAULT_MAX_SEARCH_RESULTS),
        "max_bulk_items": int(DEFAULT_MAX_BULK_ITEMS),
        "max_bulk_candidates_per_item": int(DEFAULT_MAX_BULK_CANDIDATES),
        "max_selection_genes": int(DEFAULT_MAX_SELECTED_GENES),
        "selection_tsv_filename": "gene_lookup_selection.tsv",
        "selection_ids_filename": "gene_lookup_selection_ids.txt",
        "bulk_tsv_filename": "gene_lookup_bulk_results.tsv",
        "selection_tsv_columns": list(GENE_SELECTION_COLUMNS),
        "truncation_policy": (
            "Search results are capped by max_results with explicit total_matches/"
            "shown_matches/truncated fields; bulk lists are capped by max_bulk_items "
            "and per-item candidate lists by max_bulk_candidates_per_item; no silent "
            "truncation."
        ),
        "html_search_index": {
            "format": "compact-facets-v1",
            "embedded_values": "rounded to embedded_significant_digits (exact values in gene_lookup_data.json/TSV)",
            "includes": ["model/method DE log2FC,padj,pvalue,statistic", "per-model consensus status/counts"],
        },
        "evaluation_semantics": (
            "AND terms must all match; OR groups are alternatives. Free-text terms "
            "use search_genes disambiguation. model:/method: facets restrict active "
            "models/methods; threshold and direction terms match when at least one "
            "active model/method record satisfies them; direction:none means no "
            "active record with finite log2FC. consensus terms match any active "
            "model consensus record; consensus:>=k/N requires n_methods_available=N "
            "and n_methods_significant>=k."
        ),
    }
    manifest["truncation"] = {
        "static_gene_table": {
            "total_rows": n_genes_json,
            "shown_rows": static_rows_shown,
            "omitted_rows": max(0, n_genes_json - static_rows_shown),
            "cap": int(max_static_table_rows),
            "truncated": n_genes_json > static_rows_shown,
            "full_data_file": "gene_index.tsv",
        },
        "expression_embedding": {
            "cap_values": int(embed_state.get("max_values") or 0),
            "values_embedded": int(embed_state.get("values_embedded") or 0),
            "embedded_models": list(embed_state.get("embedded_models") or []),
            "status": manifest["expression_embedding"].get("status"),
            "truncated": int(embed_state.get("max_values") or 0) == 0
            or bool(manifest["expression_embedding"].get("status") != "embedded"
                    and embed_state.get("values_embedded")),
            "note": "Per-model sample_level_embedded/status fields in gene_lookup_data.json "
                    "and gene_lookup.html show whether values exceeded the cap.",
        },
        "numeric_rounding": {
            "embedded_significant_digits": int(_EMBEDDED_SIG_DIGITS),
            "exact_data_file": "gene_lookup_data.json",
            "truncated": False,
            "note": "HTML display values are rounded; exact values remain in JSON/TSV.",
        },
        "any_truncated": bool(
            n_genes_json > static_rows_shown
            or (int(embed_state.get("max_values") or 0) == 0
                and n_genes_json > 0)
        ),
    }
    # Render HTML after manifest summary exists (it embeds status/provenance).
    manifest["files"] = output_files + ["gene_lookup.html"] + external_files
    if redaction_ctx.enabled:
        manifest = redaction_ctx.redact_obj(manifest)
    html_doc = render_gene_lookup_html(
        data, manifest, max_static_rows=max_static_table_rows,
        out_dir=out_abs, split_files=split_files, locale=locale,
    )
    if redaction_ctx.enabled:
        html_doc = redaction_ctx.redact_html(html_doc)
    _atomic_write_text(out_abs / "gene_lookup.html", html_doc)
    sizes = {}
    for rel in manifest["files"]:
        fp = out_abs / rel
        sizes[rel] = fp.stat().st_size
    manifest["file_sizes"] = sizes
    manifest["redaction"] = redaction_ctx.metadata()
    _atomic_write_json(out_abs / "gene_lookup.manifest.json", manifest)
    return manifest, data


# ---------------------------------------------------------------------------
# CLI entry points
# ---------------------------------------------------------------------------
def main(argv=None):
    import argparse
    import base64
    import yaml

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", required=True)
    parser.add_argument("--config", default=None)
    parser.add_argument("--results-dir", default="results")
    parser.add_argument("--out-dir", default=None)
    parser.add_argument("--organism-b64", default=None)
    parser.add_argument("--models-b64", default=None)
    parser.add_argument(
        "--max-embedded-expression-values",
        type=int, default=DEFAULT_MAX_EMBEDDED_EXPRESSION_VALUES,
    )
    parser.add_argument(
        "--split-files", action="store_true",
        help="Stage embedded payload/chunks as separate gene_lookup*.js files "
             "(file:// compatible) instead of inlining them in HTML",
    )
    parser.add_argument("--locale", default=None,
                        help="UI/report language: en (default) or ru")
    parser.add_argument("--redaction-b64", default=None,
                        help="Base64 JSON redaction config wrapper (from Snakemake)")
    parser.add_argument("--redact", action="store_true",
                        help="Enable sensitive-metadata redaction for report copies")
    parser.add_argument("--share", action="store_true",
                        help="Alias for --redact (shareable report mode)")
    args = parser.parse_args(argv)
    root = Path(args.root).resolve()
    config_path = Path(args.config) if args.config else root / "config" / "config.yaml"
    if not config_path.is_absolute():
        config_path = root / config_path
    cfg = {}
    if config_path.exists():
        loaded = yaml.safe_load(config_path.read_text(encoding="utf-8")) or {}
        if isinstance(loaded, dict):
            cfg = loaded
    organism = None
    if args.organism_b64:
        organism = json.loads(base64.b64decode(args.organism_b64).decode("utf-8"))
    else:
        try:
            scripts_dir = str(root / "workflow" / "scripts")
            if scripts_dir not in sys.path:
                sys.path.insert(0, scripts_dir)
            from analysis_plan import resolve_organism_profile
            organism = resolve_organism_profile(cfg, root)
        except Exception as exc:
            print(f"warning: cannot resolve organism profile: {exc}", file=sys.stderr)
            organism = {"code": cfg.get("species")}
    models = None
    if args.models_b64:
        models = json.loads(base64.b64decode(args.models_b64).decode("utf-8"))
    elif cfg.get("models"):
        models = cfg.get("models")
    results_dir = args.results_dir or cfg.get("results_dir", "results") or "results"
    out_dir = args.out_dir
    if not out_dir:
        results_abs = Path(str(results_dir))
        if not results_abs.is_absolute():
            results_abs = root / results_abs
        out_dir = results_abs / "gene_lookup"
    redaction_wrapper = None
    if args.redaction_b64:
        try:
            redaction_wrapper = json.loads(
                base64.b64decode(args.redaction_b64.encode("ascii")).decode("utf-8")
            )
        except Exception as exc:
            print(f"error: cannot decode --redaction-b64: {exc}", file=sys.stderr)
            return 1
    manifest, _data = generate_gene_lookup(
        root=root,
        results_dir=results_dir,
        out_dir=out_dir,
        config=cfg,
        organism=organism,
        models=models,
        max_embedded_expression_values=args.max_embedded_expression_values,
        split_files=args.split_files,
        locale=resolve_locale(cfg, args.locale),
        redaction=redaction_wrapper,
        redact=args.redact,
        share=args.share,
    )
    print(
        f"Gene lookup: status={manifest['status']}; genes={manifest['n_genes']}; "
        f"models={len(manifest['models'])}; files={len(manifest['files'])}; "
        f"out={out_dir}"
    )
    for w in manifest.get("warnings") or []:
        print(f"warning [{w.get('code')}] {w.get('target')}: {w.get('message')}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
