"""Thematic gene-panel Excel/TSV exports for RTrans (opt-in step).

The step aggregates already existing, manifest-declared results into compact
filterable workbooks (one workbook per panel) with:

* ``README``          definitions, thresholds, caveats and usage hints;
* ``Genes``           panel membership, evidence, annotation and family;
* ``DE_significant``  gene x model rows significant by at least one method;
* ``DE_full``         full panel gene x model matrix (bounded by Excel limits);
* ``Model_summary``   per-model counts and top relevant enrichment terms;
* ``Enrichment``      FGSEA/ORA rows for panel-relevant terms + leading edge;
* ``Cross_model_top`` genes ranked by cross-model recurrence;
* ``Gene_families``   organism family membership and other members;
* ``Sources``          provenance, parameters, checksums and row counts.

Inputs are read strictly from active manifest-declared tables:

* per-model ``modern/modern_de.manifest.json`` and declared DE/FGSEA files;
* optional per-model ``enrichplot/enrichplot.manifest.json`` and ORA files;
* optional ``gene_families/gene_families.manifest.json`` and declared TSVs;
* the organism annotation table (normally the annotation cache);
* configured custom gene-set TERM2GENE files (or explicit CLI paths).

Built-in panels (``cell_wall``, ``lignin``, ``phenylpropanoid``) are
versioned biological candidate filters (annotation keywords + GO + InterPro);
they are not proof of gene function.  Orthogroup IDs are homology context, not
function names, and ``diamond_self_clusters`` are within-organism paralog
clusters rather than cross-species orthogroups.

Missing values are written as explicit ``NA`` (never zero-filled).  A
per-method significance check is ``finite padj < padj_threshold`` AND
``finite |log2FC| >= lfc_threshold``.  Consensus categories are exact counts of
significant methods among the three inferential methods:

* ``all3``      = 3 significant methods;
* ``majority2`` = exactly 2 significant methods;
* ``any``       = exactly 1 significant method;
* ``none``      = 0 significant methods.

Boolean helpers ``is_any``, ``is_majority2`` (>= 2) and ``is_all3`` are also
provided for Excel filtering.  Directions are relative to the contrast
numerator: positive log2FC means higher in numerator vs denominator.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import os
import re
import shutil
import sys
from collections import Counter, OrderedDict, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import quote

try:  # Keep module importable for config validation without xlsxwriter.
    import xlsxwriter
except ImportError:  # pragma: no cover - dependency error path
    xlsxwriter = None

from rtrans_core.hashing import sha256_file
from rtrans_core.io import atomic_write_json
from rtrans_core.paths import display_path
from de_method_registry import consumer_method_keys, method_specs as _de_method_specs
from i18n import locale_metadata, normalize_locale, resolve_locale, t as _tr

SCHEMA_VERSION = 1
STEP_NAME = "gene_panels"
MANIFEST_FILENAME = "gene_panels.manifest.json"
BUILTIN_PANELS_VERSION = 1
DEFAULT_PADJ_THRESHOLD = 0.05
DEFAULT_LFC_THRESHOLD = 1.0
DEFAULT_MAX_EXCEL_ROWS = 800000
EXCEL_MAX_ROWS = 1048576
SMALL_TABLE_LIMIT = 5000

# Canonical three-method consensus subset defined in de_method_registry.json
# (issue #75): keys, labels and output files are not maintained here.
_PANEL_METHOD_SPECS = _de_method_specs()
METHODS = tuple(
    (
        key,
        str(_PANEL_METHOD_SPECS[key]["label"]),
        str(_PANEL_METHOD_SPECS[key]["output_file"]),
    )
    for key in consumer_method_keys("gene_panels")
)
METHOD_KEYS = tuple(m[0] for m in METHODS)
_PRIMARY_METHOD_KEY = METHOD_KEYS[0] if METHOD_KEYS else None
CONSENSUS_STATUSES = (
    "robust_consensus", "direction_conflict", "method_disagreement",
    "not_significant", "insufficient_methods", "disabled",
    "not_applicable", "not_available",
)
CONSENSUS_RULE = (
    "Per gene, each available inferential method is significant when finite padj < "
    "gene_panels.padj_threshold AND finite |log2FC| >= gene_panels.lfc_threshold. "
    "Let N = number of available inferential methods and k = de_comparison.consensus.min_methods "
    "(default 2). Status precedence: not_applicable for descriptive two-sample models; "
    "not_available for unavailable models; disabled if de_comparison.consensus.enabled=false; "
    "insufficient_methods if N < k; direction_conflict if at least one significant up and "
    "one significant down method; robust_consensus if at least k significant methods in one "
    "direction and no significant opposite-direction method; not_significant if no method is "
    "significant; else method_disagreement. consensus_direction is up/down for "
    "robust_consensus, mixed for direction_conflict and none otherwise. Legacy consensus "
    "labels keep all3=3, majority2=2, any=1, none=0 significant methods."
)
CONSENSUS_POLICY_DEFAULT_ENABLED = True
CONSENSUS_POLICY_DEFAULT_MIN_METHODS = 2

MISSING_TOKENS = {"", "NA", "NAN", "N/A", "NULL", "NONE", "INF", "-INF", "+INF"}

# ---------------------------------------------------------------------------
# Versioned built-in panel presets (candidate filters, not function calls)
# ---------------------------------------------------------------------------
_CELL_WALL_GO = [
    "GO:0006075", "GO:0003843", "GO:0016998", "GO:0042546", "GO:0042545",
    "GO:0030244", "GO:0010215", "GO:0016760", "GO:0010330", "GO:0044042",
    "GO:0030570", "GO:0045488", "GO:0030599", "GO:0046910", "GO:0009664",
    "GO:0071669", "GO:0004650", "GO:0047262", "GO:2001006", "GO:0005199",
    "GO:0009044", "GO:0045492", "GO:0045493", "GO:0010411", "GO:0016762",
    "GO:0046556", "GO:0004565",
]
_CELL_WALL_INTERPRO = [
    "IPR005150", "IPR027934", "IPR044297", "IPR026899", "IPR058851",
    "IPR039431", "IPR023175", "IPR002963", "IPR007117", "IPR036749",
    "IPR007118", "IPR007112", "IPR016455", "IPR010713", "IPR004938",
    "IPR000743", "IPR039279", "IPR000070", "IPR018040", "IPR033131",
    "IPR006501", "IPR034086", "IPR051955", "IPR002022", "IPR007524",
    "IPR045032", "IPR012334", "IPR011050", "IPR024535", "IPR029413",
    "IPR029411", "IPR010325", "IPR004963", "IPR052437", "IPR044689",
    "IPR029993", "IPR063226", "IPR060640", "IPR009424", "IPR044702",
    "IPR039281", "IPR044959", "IPR039346", "IPR044981", "IPR052806",
    "IPR033254", "IPR044654", "IPR045003", "IPR052421", "IPR006706",
    "IPR051582", "IPR051308", "IPR000490", "IPR044965", "IPR008264",
    "IPR000757", "IPR044791", "IPR005200", "IPR055235", "IPR036195",
    "IPR010720", "IPR016518", "IPR049053", "IPR001701", "IPR018221",
    "IPR007657", "IPR049625", "IPR004263",
]
_CELL_WALL_PATTERNS = [
    r"(?<!bacterial )cell wall", r"cell-wall", r"cellulose synthase",
    r"expansin", r"xyloglucan", r"pectinesterase", r"pectin lyase",
    r"pectate lyase", r"polygalacturonase", r"rhamnogalacturon",
    r"arabinogalactan", r"fasciclin", r"extensin", r"callose synthase",
    r"glucan synthase", r"glycosyltransferase 61", r"GAUT",
    r"galacturonosyltransferase",
    r"glucomannan 4-beta-mannosyltransferase",
    r"galactan beta-1,4-galactosyltransferase", r"exostosin",
    r"endoglucanase", r"cellulase", r"alpha-L-arabinofuranosidase",
    r"beta-D-xylosidase", r"pectinacetylesterase", r"pectin methylesterase",
    r"hemicellulose", r"xylan synthase", r"xylan biosynthetic", r"glucanase",
    r"proline-rich cell wall", r"structural constituent of cell wall",
    r"cell wall organization", r"cell wall biogenesis",
    r"cell wall modification", r"cell wall macromolecule",
    r"cell wall polysaccharide",
]

_LIGNIN_GO = ["GO:0046274", "GO:0009809"]
_LIGNIN_INTERPRO = [
    "IPR017761", "IPR034288", "IPR034285", "IPR034289", "IPR000823",
    "IPR002016", "IPR019793", "IPR019794", "IPR033905", "IPR004265",
    "IPR009606", "IPR052222", "IPR047109", "IPR012967", "IPR045312",
    "IPR005922", "IPR023144", "IPR022313",
]
_LIGNIN_PATTERNS = [
    r"laccase", r"plant peroxidase", r"class III peroxidase",
    r"secretory peroxidase", r"peroxidases heam-ligand binding site",
    r"(?<!Allene oxide cyclase/)dirigent protein", r"DESIGUAL",
    r"modifying wall lignin", r"cinnamyl alcohol dehydrogenase",
    r"cinnamyl-alcohol dehydrogenase", r"caffeic acid 3-O-methyltransferase",
    r"caffeic acid O-methyltransferase", r"caffeic acid 3-o-methyltransferase",
    r"caffeoyl-CoA O-methyltransferase", r"caffeoyl CoA O-methyltransferase",
    r"O-methyltransferase ZRP4", r"phenylcoumaran benzylic ether reductase",
    r"phenylalanine ammonia-lyase", r"phenylalanine ammonia lyase",
    r"trans-cinnamate 4-monooxygenase", r"cinnamate 4-monooxygenase",
    r"cinnamate 4-hydroxylase", r"4-coumarate--CoA ligase",
    r"4-coumarate-CoA ligase", r"4-Coumarate-CoA Ligase",
    r"cinnamoyl-CoA reductase", r"cinnamoyl CoA reductase",
    r"ferulate 5-hydroxylase", r"ferulate-5-hydroxylase",
    r"coniferyl aldehyde 5-hydroxylase",
    r"shikimate O-hydroxycinnamoyltransferase",
    r"quinate O-hydroxycinnamoyltransferase", r"p-coumarate 3-hydroxylase",
    r"coumarate 3-hydroxylase", r"CYP98A", r"caffeoylshikimate esterase",
]

_PHENYLPROPANOID_GO = [
    "GO:0046274", "GO:0009809", "GO:0009813", "GO:0045430", "GO:0016841",
    "GO:0004106", "GO:0004107", "GO:0004764", "GO:0019632", "GO:0003866",
]
_PHENYLPROPANOID_INTERPRO = [
    "IPR005922", "IPR023144", "IPR022313", "IPR012967", "IPR047109",
    "IPR004265", "IPR009606", "IPR052222", "IPR045312", "IPR017761",
    "IPR034288", "IPR034285", "IPR034289", "IPR000823", "IPR002016",
    "IPR019793", "IPR019794", "IPR033905", "IPR016087", "IPR036298",
    "IPR016088", "IPR016089", "IPR044164", "IPR044191", "IPR018088",
    "IPR012328", "IPR001099", "IPR050608", "IPR006264", "IPR023193",
    "IPR000453", "IPR035904", "IPR020541", "IPR011342", "IPR022893",
    "IPR013708", "IPR023000", "IPR031322",
]
_PHENYLPROPANOID_EXTRA_PATTERNS = [
    r"chalcone synthase", r"chalcone isomerase",
    r"chalcone/stilbene synthase", r"flavonoid reductase",
    r"dihydroflavonol reductase", r"flavanone", r"dihydroflavonol",
    r"flavonol synthase", r"anthocyanidin", r"anthocyanin",
    r"leucoanthocyanidin", r"isoflavone", r"isoflavonoid", r"pterocarpan",
    r"stilbene synthase",
]
_PHENYLPROPANOID_PATTERNS = _LIGNIN_PATTERNS + _PHENYLPROPANOID_EXTRA_PATTERNS

BUILTIN_PANELS = OrderedDict(
    [
        (
            "cell_wall",
            {
                "id": "cell_wall",
                "label": "Cell wall biogenesis and remodeling",
                "description": (
                    "Plant cell-wall polysaccharide synthesis/remodeling, "
                    "structural proteins and pectin/hemicellulose/cellulose "
                    "machinery (candidate filter based on annotation keywords, "
                    "GO and InterPro terms)."
                ),
                "annotation_regex": _CELL_WALL_PATTERNS,
                "go_terms": _CELL_WALL_GO,
                "interpro_terms": _CELL_WALL_INTERPRO,
                "explicit_genes": [],
                "enrichment_term_regex": _CELL_WALL_PATTERNS,
            },
        ),
        (
            "lignin",
            {
                "id": "lignin",
                "label": "Lignin and monolignol pathway",
                "description": (
                    "Monolignol biosynthesis (PAL/C4H/4CL/HCT/C3H/CCoAOMT/"
                    "CCR/CAD/COMT/F5H), oxidative polymerization (laccases, "
                    "class III peroxidases), dirigent/DESIGUAL and related "
                    "lignin proteins (candidate filter)."
                ),
                "annotation_regex": _LIGNIN_PATTERNS,
                "go_terms": _LIGNIN_GO,
                "interpro_terms": _LIGNIN_INTERPRO,
                "explicit_genes": [],
                "enrichment_term_regex": _LIGNIN_PATTERNS,
            },
        ),
        (
            "phenylpropanoid",
            {
                "id": "phenylpropanoid",
                "label": "Phenylpropanoid and flavonoid pathway",
                "description": (
                    "Broader phenylpropanoid/flavonoid pathway including "
                    "lignin/monolignol genes, chalcone synthase/isomerase, "
                    "flavonoid reductases and related shikimate/quinate "
                    "precursor enzymes (candidate filter)."
                ),
                "annotation_regex": _PHENYLPROPANOID_PATTERNS,
                "go_terms": _PHENYLPROPANOID_GO,
                "interpro_terms": _PHENYLPROPANOID_INTERPRO,
                "explicit_genes": [],
                "enrichment_term_regex": (
                    _PHENYLPROPANOID_PATTERNS
                    + [r"flavonoid", r"chalcone", r"lignin", r"cinnam",
                       r"phenylpropan", r"shikimate", r"chorismate"]
                ),
            },
        ),
    ]
)

SHEET_NAMES = (
    "README", "Genes", "DE_significant", "DE_full", "Model_summary",
    "Enrichment", "Cross_model_top", "Gene_families", "Sources",
)

TSV_FILES = (
    "genes", "de_significant", "de_full", "model_summary", "enrichment",
    "cross_model_top", "families", "sources",
)


# ---------------------------------------------------------------------------
# Small generic helpers
# ---------------------------------------------------------------------------
def _now_iso():
    return datetime.now(timezone.utc).replace(microsecond=0).isoformat()


def _clean_str(value):
    if value is None:
        return None
    if isinstance(value, float) and not math.isfinite(value):
        return None
    s = str(value).strip().strip('"')
    return s if s and s.upper() not in MISSING_TOKENS else None


def _parse_float(value):
    if value is None:
        return None
    if isinstance(value, (int, float)) and not isinstance(value, bool):
        v = float(value)
        return v if math.isfinite(v) else None
    s = str(value).strip().strip('"')
    if s.upper() in MISSING_TOKENS:
        return None
    try:
        v = float(s)
    except (TypeError, ValueError):
        return None
    return v if math.isfinite(v) else None


def _as_list(value):
    if value is None:
        return []
    if isinstance(value, str):
        s = value.strip()
        if not s:
            return []
        parts = [p.strip() for p in re.split(r"[,;\s]+", s) if p.strip()]
        return parts
    if isinstance(value, (list, tuple)):
        out = []
        for item in value:
            if item is None:
                continue
            s = str(item).strip()
            if s:
                out.append(s)
        return out
    return [str(value).strip()]


def _unique_ordered(items):
    out = []
    seen = set()
    for item in items:
        if item not in seen:
            seen.add(item)
            out.append(item)
    return out


def _pattern_list(value, field):
    if value is None:
        return []
    if isinstance(value, str):
        raw = [value]
    elif isinstance(value, (list, tuple)):
        raw = list(value)
    else:
        raise ValueError(f"`{field}` must be a regular-expression string or list")
    out = []
    for item in raw:
        if not isinstance(item, str) or not item.strip():
            raise ValueError(f"`{field}` entries must be non-empty strings")
        try:
            re.compile(item)
        except re.error as exc:
            raise ValueError(f"`{field}` contains invalid regex {item!r}: {exc}") from exc
        out.append(item)
    return out


def _term_list(value, field):
    if value is None:
        return []
    if isinstance(value, str):
        raw = _as_list(value)
    elif isinstance(value, (list, tuple)):
        raw = list(value)
    else:
        raise ValueError(f"`{field}` must be a list of strings")
    out = []
    for item in raw:
        if not isinstance(item, str) or not item.strip():
            raise ValueError(f"`{field}` entries must be non-empty strings")
        out.append(item.strip())
    return _unique_ordered(out)


def _normalize_panel(panel_id, raw, base=None):
    if not re.match(r"^[a-z0-9_]+$", str(panel_id)):
        raise ValueError(
            f"gene panel id must match ^[a-z0-9_]+$: {panel_id!r}"
        )
    if raw is None:
        raw = {}
    if not isinstance(raw, dict):
        raise ValueError(f"`gene_panels.panels.{panel_id}` must be a mapping")
    allowed = {
        "id", "label", "description", "annotation_regex", "go_terms",
        "interpro_terms", "explicit_genes", "enrichment_term_regex",
    }
    unknown = sorted(set(raw) - allowed)
    if unknown:
        raise ValueError(
            f"unknown key(s) in `gene_panels.panels.{panel_id}`: "
            + ", ".join(unknown)
        )
    merged = dict(base or {})
    merged["id"] = panel_id
    for key, value in raw.items():
        if key == "id":
            continue
        merged[key] = value
    label = merged.get("label") or panel_id
    if not isinstance(label, str) or not label.strip():
        raise ValueError(f"`gene_panels.panels.{panel_id}.label` must be a non-empty string")
    description = merged.get("description") or ""
    if not isinstance(description, str):
        raise ValueError(f"`gene_panels.panels.{panel_id}.description` must be a string")
    annotation_regex = _pattern_list(
        merged.get("annotation_regex"), f"gene_panels.panels.{panel_id}.annotation_regex"
    )
    enrichment_regex = _pattern_list(
        merged.get("enrichment_term_regex"),
        f"gene_panels.panels.{panel_id}.enrichment_term_regex",
    )
    if not enrichment_regex:
        enrichment_regex = list(annotation_regex)
    go_terms = _term_list(
        merged.get("go_terms"), f"gene_panels.panels.{panel_id}.go_terms"
    )
    interpro_terms = _term_list(
        merged.get("interpro_terms"),
        f"gene_panels.panels.{panel_id}.interpro_terms",
    )
    explicit_genes = _term_list(
        merged.get("explicit_genes"),
        f"gene_panels.panels.{panel_id}.explicit_genes",
    )
    return {
        "id": panel_id,
        "label": label.strip(),
        "description": description.strip(),
        "annotation_regex": annotation_regex,
        "go_terms": go_terms,
        "interpro_terms": interpro_terms,
        "explicit_genes": explicit_genes,
        "enrichment_term_regex": enrichment_regex,
    }


def normalize_gene_panels_config(raw):
    """Validate and normalize the optional ``gene_panels:`` config section.

    Returns a dictionary with thresholds, built-in panel selection, active
    resolved panel definitions (ordered) and output flags.  Raises
    ``ValueError`` with actionable messages for invalid values.
    """
    if raw is None:
        raw = {}
    if not isinstance(raw, dict):
        raise ValueError("`gene_panels` must be a mapping")
    allowed = {
        "enabled", "padj_threshold", "lfc_threshold", "builtin_panels",
        "panels", "include_self_clusters", "include_full_matrix",
        "max_excel_rows",
    }
    unknown = sorted(set(raw) - allowed)
    if unknown:
        raise ValueError(
            "unknown `gene_panels` configuration key(s): " + ", ".join(unknown)
        )
    enabled = raw.get("enabled", None)
    if enabled is not None and not isinstance(enabled, bool):
        raise ValueError("`gene_panels.enabled` must be a boolean or null")
    padj = raw.get("padj_threshold", DEFAULT_PADJ_THRESHOLD)
    if isinstance(padj, bool) or not isinstance(padj, (int, float)) or not math.isfinite(padj):
        raise ValueError("`gene_panels.padj_threshold` must be a finite number")
    if padj < 0 or padj > 1:
        raise ValueError("`gene_panels.padj_threshold` must be between 0 and 1")
    lfc = raw.get("lfc_threshold", DEFAULT_LFC_THRESHOLD)
    if isinstance(lfc, bool) or not isinstance(lfc, (int, float)) or not math.isfinite(lfc):
        raise ValueError("`gene_panels.lfc_threshold` must be a finite number")
    if lfc < 0:
        raise ValueError("`gene_panels.lfc_threshold` must be >= 0")
    builtin_raw = raw.get("builtin_panels", list(BUILTIN_PANELS))
    if isinstance(builtin_raw, str):
        builtin_raw = _as_list(builtin_raw)
    if not isinstance(builtin_raw, (list, tuple)):
        raise ValueError("`gene_panels.builtin_panels` must be a list of built-in ids")
    builtin_panels = []
    for item in builtin_raw:
        if not isinstance(item, str) or item not in BUILTIN_PANELS:
            raise ValueError(
                "`gene_panels.builtin_panels` contains unknown id "
                f"{item!r}; known: {', '.join(BUILTIN_PANELS)}"
            )
        if item not in builtin_panels:
            builtin_panels.append(item)
    custom = raw.get("panels", {}) or {}
    if not isinstance(custom, dict):
        raise ValueError("`gene_panels.panels` must be a mapping of panel id -> definition")
    include_self = raw.get("include_self_clusters", False)
    if not isinstance(include_self, bool):
        raise ValueError("`gene_panels.include_self_clusters` must be a boolean")
    include_full = raw.get("include_full_matrix", True)
    if not isinstance(include_full, bool):
        raise ValueError("`gene_panels.include_full_matrix` must be a boolean")
    max_rows = raw.get("max_excel_rows", DEFAULT_MAX_EXCEL_ROWS)
    if isinstance(max_rows, bool) or not isinstance(max_rows, int) or max_rows < 1:
        raise ValueError("`gene_panels.max_excel_rows` must be a positive integer")
    active_ids = list(builtin_panels)
    for pid in custom:
        if pid not in active_ids:
            active_ids.append(pid)
    panels = OrderedDict()
    for pid in active_ids:
        base = BUILTIN_PANELS.get(pid)
        override = custom.get(pid)
        if base is None and override is None:
            continue
        panels[pid] = _normalize_panel(pid, override, base=base)
    if not panels:
        raise ValueError("`gene_panels` has no active panels")
    return {
        "enabled": enabled,
        "padj_threshold": float(padj),
        "lfc_threshold": float(lfc),
        "builtin_panels": builtin_panels,
        "panels": panels,
        "include_self_clusters": include_self,
        "include_full_matrix": include_full,
        "max_excel_rows": int(max_rows),
    }


def _panel_consensus_policy(cfg, padj_threshold, lfc_threshold):
    """Resolve the panel consensus policy (k/enabled) from de_comparison.consensus.

    Panel per-method significance always uses gene_panels.padj_threshold and
    gene_panels.lfc_threshold (the values recorded in thresholds); explicit
    de_comparison.consensus thresholds are reported if they differ instead of
    being silently mixed.
    """
    dc = cfg.get("de_comparison") if isinstance(cfg, dict) else None
    dc = dc if isinstance(dc, dict) else {}
    raw = dc.get("consensus")
    raw = raw if isinstance(raw, dict) else {}
    enabled = raw.get("enabled", CONSENSUS_POLICY_DEFAULT_ENABLED)
    if not isinstance(enabled, bool):
        raise ValueError("`de_comparison.consensus.enabled` must be a boolean")
    k = raw.get("min_methods", CONSENSUS_POLICY_DEFAULT_MIN_METHODS)
    if isinstance(k, bool) or not isinstance(k, int) or k < 1:
        raise ValueError("`de_comparison.consensus.min_methods` must be an integer >= 1")
    explicit_padj = raw.get("padj_cutoff")
    explicit_lfc = raw.get("lfc_cutoff")
    if explicit_padj is not None:
        if (
            isinstance(explicit_padj, bool)
            or not isinstance(explicit_padj, (int, float))
            or not math.isfinite(explicit_padj)
            or explicit_padj <= 0
            or explicit_padj > 1
        ):
            raise ValueError(
                "`de_comparison.consensus.padj_cutoff` must be a finite number in (0, 1]"
            )
    if explicit_lfc is not None:
        if (
            isinstance(explicit_lfc, bool)
            or not isinstance(explicit_lfc, (int, float))
            or not math.isfinite(explicit_lfc)
            or explicit_lfc <= 0
        ):
            raise ValueError("`de_comparison.consensus.lfc_cutoff` must be a finite number > 0")
    threshold_differences = []
    if explicit_padj is not None and float(explicit_padj) != float(padj_threshold):
        threshold_differences.append(
            f"padj_cutoff={explicit_padj} (gene_panels uses {padj_threshold})"
        )
    if explicit_lfc is not None and float(explicit_lfc) != float(lfc_threshold):
        threshold_differences.append(
            f"lfc_cutoff={explicit_lfc} (gene_panels uses {lfc_threshold})"
        )
    threshold_warning = None
    if threshold_differences:
        threshold_warning = (
            "de_comparison.consensus threshold override differs from gene_panels "
            "thresholds and is not applied to panel columns (panel thresholds are "
            "authoritative): " + "; ".join(threshold_differences)
        )
    return {
        "enabled": enabled,
        "min_methods": int(k),
        "rule": CONSENSUS_RULE,
        "thresholds_source": "gene_panels.padj_threshold/lfc_threshold",
        "padj_threshold": float(padj_threshold),
        "lfc_threshold": float(lfc_threshold),
        "de_comparison_consensus_padj_cutoff": explicit_padj,
        "de_comparison_consensus_lfc_cutoff": explicit_lfc,
        "threshold_override_ignored": bool(threshold_differences),
        "threshold_warning": threshold_warning,
        "statuses": list(CONSENSUS_STATUSES),
    }


def panel_output_files(panel_id, include_workbook=True):
    prefix = f"{panel_id}_"
    files = []
    if include_workbook:
        files.append(f"{panel_id}.xlsx")
    for suffix in TSV_FILES:
        ext = ".tsv.gz" if suffix == "de_full" else ".tsv"
        files.append(f"{prefix}{suffix}{ext}")
    return files


def configured_panel_output_files(cfg):
    """Return expected panel output files for an analysis config (best effort)."""
    raw = cfg.get("gene_panels") if isinstance(cfg, dict) else {}
    try:
        options = normalize_gene_panels_config(raw)
    except ValueError:
        return []
    files = [MANIFEST_FILENAME, "README.txt"]
    for pid in options["panels"]:
        files.extend(panel_output_files(pid, include_workbook=True))
    return files


# ---------------------------------------------------------------------------
# Readers
# ---------------------------------------------------------------------------
def load_config_yaml(path):
    import yaml
    with open(path, "r", encoding="utf-8") as fh:
        data = yaml.safe_load(fh) or {}
    if not isinstance(data, dict):
        raise ValueError(f"config file must contain a YAML mapping: {path}")
    return data


def _read_json(path):
    with open(path, "r", encoding="utf-8-sig") as fh:
        return json.load(fh)


def _manifest_files(manifest):
    raw = manifest.get("files") if isinstance(manifest, dict) else None
    if isinstance(raw, dict):
        raw = list(raw.values())
    if not isinstance(raw, list):
        return []
    out = []
    for item in raw:
        s = _clean_str(item)
        if s and s not in out:
            out.append(s)
    return out


def _resolve_path(root, value):
    p = Path(str(value))
    return p if p.is_absolute() else Path(root) / p


def _find_declared(manifest, candidates):
    declared = _manifest_files(manifest)
    for candidate in candidates:
        if candidate and candidate in declared:
            return candidate
    for candidate in candidates:
        base = Path(str(candidate)).name
        for rel in declared:
            if Path(rel).name == base:
                return rel
    return None


def _read_tsv_rows(path, columns=None):
    path = Path(path)
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        header = reader.fieldnames or []
        if columns:
            missing = [c for c in columns if c not in header]
            if missing:
                raise ValueError(
                    f"{path}: missing required column(s): {', '.join(missing)}"
                )
        rows = list(reader)
    return header, rows


def resolve_models(results_dir, config=None, models=None):
    """Resolve configured/discovered models with metadata and manifest paths."""
    results_dir = Path(results_dir)
    raw_models = []
    if models:
        raw_models = list(models)
    elif isinstance(config, dict) and isinstance(config.get("models"), list):
        raw_models = list(config["models"])
    else:
        plan_path = results_dir / "analysis_plan.json"
        if plan_path.is_file():
            try:
                plan = _read_json(plan_path)
                raw_models = list(plan.get("models") or [])
            except Exception:
                raw_models = []
    if not raw_models:
        seen = []
        models_dir = results_dir / "models"
        if models_dir.is_dir():
            for manifest in sorted(models_dir.glob("*/modern/modern_de.manifest.json")):
                slug = manifest.parents[1].name
                try:
                    m = _read_json(manifest)
                except Exception:
                    m = {}
                seen.append({
                    "slug": slug,
                    "name": m.get("model") or slug,
                    "contrast": m.get("contrast"),
                })
        raw_models = seen
    resolved = []
    seen = set()
    for item in raw_models:
        if not isinstance(item, dict):
            continue
        slug = _clean_str(item.get("slug")) or _clean_str(item.get("name"))
        if not slug or slug in seen:
            continue
        seen.add(slug)
        name = _clean_str(item.get("name")) or slug
        manifest_path = results_dir / "models" / slug / "modern" / "modern_de.manifest.json"
        manifest = None
        if manifest_path.is_file():
            try:
                manifest = _read_json(manifest_path)
            except Exception:
                manifest = None
        contrast = item.get("contrast")
        if not isinstance(contrast, dict) and isinstance(manifest, dict):
            contrast = manifest.get("contrast")
        if not isinstance(contrast, dict):
            contrast = {}
        factor = _clean_str(contrast.get("factor")) or ""
        numerator = _clean_str(contrast.get("numerator")) or ""
        denominator = _clean_str(contrast.get("denominator")) or ""
        effect = None
        if isinstance(manifest, dict):
            effect = _clean_str(manifest.get("effect_description"))
        if not effect and factor and numerator and denominator:
            effect = f"{factor}: {numerator} vs {denominator}"
        if not effect and numerator and denominator:
            effect = f"{numerator} vs {denominator}"
        if "_" in name:
            group = name.split("_", 1)[0]
        elif " " in name:
            group = name.split(" ", 1)[0]
        else:
            group = name
        resolved.append({
            "slug": slug,
            "name": name,
            "group": group,
            "contrast": {
                "factor": factor,
                "numerator": numerator,
                "denominator": denominator,
            },
            "effect_description": effect or "",
            "manifest_path": manifest_path,
            "manifest": manifest,
            "config": dict(item),
        })
    return resolved


def find_annotation_path(root, results_dir, config=None, explicit=None, organism=None):
    candidates = []
    if explicit:
        candidates.append(_resolve_path(root, explicit))
    if isinstance(organism, str):
        pass
    cfg = config if isinstance(config, dict) else {}
    org = cfg.get("organism") if isinstance(cfg.get("organism"), dict) else {}
    if isinstance(org.get("annotation_tsv"), str) and org["annotation_tsv"].strip():
        candidates.append(_resolve_path(root, org["annotation_tsv"]))
    if isinstance(org.get("annotation_table"), str) and org["annotation_table"].strip():
        candidates.append(_resolve_path(root, org["annotation_table"]))
    code = _clean_str(org.get("code"))
    if code:
        candidates.append(Path(root) / "resources" / "annotation_cache" / code / "annotation.tsv")
    candidates.append(Path(results_dir) / "gene_lookup" / "gene_annotations.tsv")
    for p in candidates:
        if p.is_file():
            return p
    return candidates[0] if candidates else None


def load_annotations(path):
    annotations = OrderedDict()
    warnings = []
    if not path or not Path(path).is_file():
        return annotations, warnings
    with open(path, "r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        header = reader.fieldnames or []
        if "gene_id" not in header:
            raise ValueError(f"annotation table has no gene_id column: {path}")
        for row in reader:
            gid = _clean_str(row.get("gene_id"))
            if not gid:
                continue
            rec = {
                "gene_id": gid,
                "symbol": _clean_str(row.get("symbol")) or gid,
                "description": _clean_str(row.get("description")) or "",
                "biotype": _clean_str(row.get("biotype")) or "",
                "entrez": _clean_str(row.get("entrez")) or "",
                "aliases": _clean_str(row.get("aliases")) or "",
                "uniprot": _clean_str(row.get("uniprot")) or "",
            }
            if gid in annotations:
                warnings.append(f"duplicate gene_id in annotation table ignored: {gid}")
                continue
            annotations[gid] = rec
    return annotations, warnings


def _parse_gene_set_file(path, *, entry_id, gene_col, term_col, name_col,
                         ns_col, filter_col=None, filter_values=None,
                         default_namespace=None):
    path = Path(path)
    opener = gzip.open if str(path).endswith(".gz") else open
    by_gene = defaultdict(set)
    term_names = {}
    term_namespaces = {}
    n_rows = 0
    with opener(path, "rt", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        header = reader.fieldnames or []
        if gene_col not in header or term_col not in header:
            # Fallback: first two columns as gene/term.
            fh.seek(0)
            raw = csv.reader(fh, delimiter="\t")
            rows = list(raw)
            if not rows:
                return by_gene, term_names, term_namespaces, 0
            cols = rows[0]
            gi = cols.index(gene_col) if gene_col in cols else 0
            ti = cols.index(term_col) if term_col in cols else 1
            ni = cols.index(name_col) if name_col in cols else None
            nsi = cols.index(ns_col) if ns_col in cols else None
            for row in rows[1:]:
                if len(row) <= max(gi, ti):
                    continue
                gid = _clean_str(row[gi])
                tid = _clean_str(row[ti])
                if not gid or not tid:
                    continue
                by_gene[gid].add(tid)
                if ni is not None and ni < len(row):
                    term_names.setdefault(tid, _clean_str(row[ni]) or tid)
                ns = _clean_str(row[nsi]) if nsi is not None and nsi < len(row) else default_namespace
                if ns:
                    term_namespaces.setdefault(tid, ns)
                n_rows += 1
            return by_gene, term_names, term_namespaces, n_rows
        filters = set(filter_values or [])
        for row in reader:
            if filter_col and filters:
                val = _clean_str(row.get(filter_col))
                if val not in filters:
                    continue
            gid = _clean_str(row.get(gene_col))
            tid = _clean_str(row.get(term_col))
            if not gid or not tid:
                continue
            by_gene[gid].add(tid)
            if name_col and row.get(name_col):
                term_names.setdefault(tid, _clean_str(row.get(name_col)) or tid)
            ns = _clean_str(row.get(ns_col)) if ns_col else None
            if ns:
                term_namespaces.setdefault(tid, ns)
            n_rows += 1
    return by_gene, term_names, term_namespaces, n_rows


def load_genes_file(path):
    """Read selected gene IDs from a gene_lookup selection TSV/first column/list.

    Accepted formats:
      * TSV with a ``gene_id`` (or ``gene``/``id``) header column; that column is
        used (the UI selection export has ``gene_id`` first);
      * any tab-separated file without a recognized header: first column;
      * plain text with one gene ID per line.

    Blank lines and ``#`` comments are ignored; duplicates are counted and
    dropped preserving first-seen order. Missing/empty files raise ValueError.
    """
    p = Path(path)
    if not p.is_file():
        raise ValueError(f"--genes-file not found: {p}")
    try:
        text = p.read_text(encoding="utf-8-sig")
    except Exception as exc:
        raise ValueError(f"cannot read --genes-file {p}: {exc}") from exc
    lines = text.splitlines()
    genes = []
    seen = set()
    header = None
    column_index = 0
    n_empty = 0
    n_duplicates = 0
    n_rows = 0
    started = False
    header_keys = {"gene_id", "geneid", "gene", "id"}
    for raw in lines:
        if not raw.strip() or raw.lstrip().startswith("#"):
            continue
        cells = raw.split("\t")
        if not started:
            started = True
            norm_cells = [c.strip().lower() for c in cells]
            match_idx = next(
                (i for i, c in enumerate(norm_cells) if c in header_keys), None
            )
            if len(cells) > 1 and match_idx is not None:
                header = [c.strip() for c in cells]
                column_index = match_idx
                continue
            if len(cells) == 1 and norm_cells[0] in header_keys:
                header = [cells[0].strip()]
                column_index = 0
                continue
        n_rows += 1
        value = cells[column_index].strip() if column_index < len(cells) else ""
        if not value:
            n_empty += 1
            continue
        if value in seen:
            n_duplicates += 1
            continue
        seen.add(value)
        genes.append(value)
    if not genes:
        raise ValueError(
            f"--genes-file {p} contains no gene IDs"
            + (f" (header={header}, column_index={column_index})" if header else "")
        )
    return {
        "path": str(p),
        "genes": genes,
        "n_genes": len(genes),
        "n_rows": n_rows,
        "n_empty": n_empty,
        "n_duplicates": n_duplicates,
        "header": header,
        "column_index": column_index,
        "sha256": sha256_file(p),
        "size_bytes": p.stat().st_size,
    }


def _gene_lookup_panel_url(out_dir, results_dir, panel_id):
    """Relative URL from gene_panels output dir to filtered gene_lookup page."""
    gl_html = Path(results_dir) / "gene_lookup" / "gene_lookup.html"
    try:
        rel = os.path.relpath(str(gl_html), str(out_dir))
    except Exception:
        rel = "../gene_lookup/gene_lookup.html"
    rel = rel.replace("\\", "/")
    return f"{rel}?query={quote('panel:' + str(panel_id), safe='')}"


def load_gene_sets(root, results_dir, config=None, explicit_go=None,
                   explicit_interpro=None):
    """Load GO/InterPro membership from configured custom sets or cache.

    Returns (gene_to_terms, term_to_genes, term_names, term_namespaces,
    sources, warnings).  ``sources`` entries record path/collection/rows.
    """
    cfg = config if isinstance(config, dict) else {}
    org = cfg.get("organism") if isinstance(cfg.get("organism"), dict) else {}
    gene_to_terms = defaultdict(set)
    term_to_genes = defaultdict(set)
    term_names = {}
    term_namespaces = {}
    sources = []
    warnings = []
    seen_specs = set()

    def add_source(path, entry_id, *, gene_col="gene_id", term_col="term_id",
                   name_col="term_name", ns_col="namespace",
                   filter_col=None, filter_values=None, namespace=None):
        path = Path(path)
        key = (
            str(path.resolve()) if path.exists() else str(path),
            entry_id, gene_col, term_col, filter_col,
            tuple(filter_values or []), namespace,
        )
        if key in seen_specs:
            return
        seen_specs.add(key)
        if not path.is_file():
            warnings.append(f"gene-set source file missing: {path}")
            return
        try:
            by_gene, names, nss, n_rows = _parse_gene_set_file(
                path, entry_id=entry_id, gene_col=gene_col, term_col=term_col,
                name_col=name_col, ns_col=ns_col, filter_col=filter_col,
                filter_values=filter_values, default_namespace=namespace,
            )
        except Exception as exc:
            warnings.append(f"gene-set source {path} could not be parsed: {exc}")
            return
        for gid, terms in by_gene.items():
            gene_to_terms[gid].update(terms)
            for tid in terms:
                term_to_genes[tid].add(gid)
        term_names.update(names)
        term_namespaces.update(nss)
        sources.append({
            "path": path,
            "collection": entry_id,
            "n_rows": n_rows,
            "n_terms": len({t for ts in by_gene.values() for t in ts}),
        })

    custom = org.get("custom_gene_sets")
    entries = []
    if isinstance(custom, list):
        entries = [e for e in custom if isinstance(e, dict)]
    elif isinstance(custom, dict):
        entries = [custom]
    for entry in entries:
        raw_path = entry.get("path")
        if not isinstance(raw_path, str) or not raw_path.strip():
            continue
        if raw_path.startswith(("http://", "https://")):
            continue
        p = _resolve_path(root, raw_path)
        filter_values = entry.get("filter_values")
        if isinstance(filter_values, str):
            filter_values = [filter_values]
        add_source(
            p,
            str(entry.get("id") or entry.get("label") or p.stem),
            gene_col=str(entry.get("gene_id_column") or "gene_id"),
            term_col=str(entry.get("term_id_column") or "term_id"),
            name_col=str(entry.get("term_name_column") or "term_name"),
            ns_col=str(entry.get("namespace_column") or "namespace"),
            filter_col=entry.get("filter_column"),
            filter_values=filter_values,
            namespace=entry.get("namespace"),
        )

    # Explicit CLI files (simple TERM2GENE with standard columns).
    if explicit_go and Path(explicit_go).is_file():
        add_source(explicit_go, "cli_go", namespace="BP")
    elif explicit_go:
        warnings.append(f"explicit GO gene-set file missing: {explicit_go}")
    if explicit_interpro and Path(explicit_interpro).is_file():
        add_source(explicit_interpro, "cli_interpro", namespace="interpro")
    elif explicit_interpro:
        warnings.append(f"explicit InterPro gene-set file missing: {explicit_interpro}")

    # Cache fallback if no configured/explicit sources provided.
    if not sources:
        code = _clean_str(org.get("code"))
        sets_dir = Path(root) / "resources" / "annotation_cache" / str(code) / "sets" if code else None
        if sets_dir and sets_dir.is_dir():
            for path in sorted(sets_dir.glob("*.tsv*")):
                name = path.name.lower()
                if "go" in name or "interpro" in name or "ipr" in name:
                    coll = path.name
                    for suffix in (".tsv.gz", ".tsv"):
                        if coll.endswith(suffix):
                            coll = coll[: -len(suffix)]
                            break
                    add_source(path, coll)
        if not sources:
            warnings.append(
                "no GO/InterPro gene-set table was configured or found; "
                "panels rely on annotation keywords/explicit genes only"
            )
    return (
        dict(gene_to_terms), dict(term_to_genes), term_names,
        term_namespaces, sources, warnings,
    )


# ---------------------------------------------------------------------------
# Panel selection
# ---------------------------------------------------------------------------
def select_panel_genes(panel, annotations, gene_to_terms, term_names):
    """Return OrderedDict gene_id -> evidence record for one panel."""
    patterns = panel.get("annotation_regex") or []
    regex = re.compile("|".join(patterns), re.I) if patterns else None
    go_terms = set(panel.get("go_terms") or [])
    interpro_terms = set(panel.get("interpro_terms") or [])
    explicit = set(panel.get("explicit_genes") or [])
    universe = set(annotations) | set(gene_to_terms) | explicit
    selected = OrderedDict()
    for gid in sorted(universe):
        ann = annotations.get(gid) or {
            "gene_id": gid,
            "symbol": gid,
            "description": "",
            "biotype": "",
            "entrez": "",
            "aliases": "",
            "uniprot": "",
        }
        matched_go = []
        matched_ipr = []
        for tid in sorted(gene_to_terms.get(gid, ())):
            if tid in go_terms:
                matched_go.append(tid)
            if tid in interpro_terms:
                matched_ipr.append(tid)
        keywords = []
        if regex is not None:
            desc = ann.get("description") or ""
            for m in regex.finditer(desc):
                val = m.group(0).strip()
                if val and val not in keywords:
                    keywords.append(val)
        matched_by = []
        if keywords:
            matched_by.append("annotation")
        if matched_go:
            matched_by.append("GO")
        if matched_ipr:
            matched_by.append("InterPro")
        if gid in explicit:
            matched_by.append("explicit")
        if not matched_by:
            continue
        rec = dict(ann)
        rec.update({
            "gene_id": gid,
            "matched_by": ";".join(matched_by),
            "matched_keywords": ";".join(keywords),
            "matched_go_terms": ";".join(matched_go),
            "matched_interpro_terms": ";".join(matched_ipr),
            "explicit": gid in explicit,
        })
        selected[gid] = rec
    return selected


# ---------------------------------------------------------------------------
# DE / enrichment / family loading
# ---------------------------------------------------------------------------
def _read_de_table(path, gene_set, method_key):
    """Read one DE table, keeping only genes in ``gene_set``.

    Returns dict gene_id -> (log2fc, padj) and metadata/warnings.
    """
    path = Path(path)
    warnings = []
    if not path.is_file():
        return {}, [f"declared DE table missing: {path}"]
    with open(path, "r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        try:
            header = next(reader)
        except StopIteration:
            return {}, [f"DE table is empty: {path}"]
        header = [str(h).strip().strip('"') for h in header]
        if "gene_id" not in header:
            return {}, [f"DE table has no gene_id column: {path.name}"]
        gi = header.index("gene_id")
        reg_spec = _PANEL_METHOD_SPECS.get(method_key, {})
        effect_candidates = list(
            reg_spec.get("effect_columns") or [reg_spec.get("effect_column", "log2FC")]
        )
        padj_candidates = list(reg_spec.get("padj_columns") or ["padj"])
        effect_col = next((c for c in effect_candidates if c in header), None)
        padj_col = next((c for c in padj_candidates + ["FDR", "fdr", "qvalue"] if c in header), None)
        if effect_col is None:
            return {}, [f"DE table {path.name} has no log2FC column"]
        ei = header.index(effect_col)
        pi = header.index(padj_col) if padj_col else None
        data = {}
        for row in reader:
            if len(row) <= gi:
                continue
            gid = _clean_str(row[gi])
            if gid not in gene_set:
                continue
            lfc = _parse_float(row[ei]) if ei < len(row) else None
            padj = _parse_float(row[pi]) if pi is not None and pi < len(row) else None
            data[gid] = (lfc, padj)
    if not data:
        warnings.append(
            f"DE table {path.name} has no rows for panel genes (check gene IDs)"
        )
    return data, warnings


def load_model_de(models, results_dir, union_genes):
    """Load all configured/discovered models' DE tables for union genes."""
    results_dir = Path(results_dir)
    union_genes = set(union_genes)
    loaded = []
    warnings = []
    for order, model in enumerate(models):
        entry = dict(model)
        manifest = model.get("manifest")
        slug = model["slug"]
        manifest_dir = results_dir / "models" / slug / "modern"
        de = {key: {} for key in METHOD_KEYS}
        available = []
        files_info = {}
        model_warnings = []
        if not isinstance(manifest, dict):
            model_warnings.append(
                f"modern_de.manifest.json missing for model {slug}; all DE values NA"
            )
        else:
            for method_key, _label, default_name in METHODS:
                candidates = []
                reg_spec = _PANEL_METHOD_SPECS.get(method_key, {})
                if reg_spec.get("family") == "deseq2":
                    out = _clean_str(manifest.get("deseq2_output_file"))
                    if out:
                        candidates.append(out)
                candidates.append(default_name)
                rel = _find_declared(manifest, candidates)
                if not rel:
                    model_warnings.append(
                        f"{slug}: method {method_key} not declared in modern_de.manifest.json"
                    )
                    continue
                path = manifest_dir / rel
                data, w = _read_de_table(path, union_genes, method_key)
                model_warnings.extend(f"{slug}: {msg}" for msg in w)
                if data:
                    de[method_key] = data
                    available.append(method_key)
                files_info[method_key] = str(path)
        # Descriptive / unavailable models remain in the matrix with NA rows.
        if available:
            model_class = "inferential"
            status = "ok" if len(available) == len(METHOD_KEYS) else "partial"
        elif isinstance(manifest, dict) and str(manifest.get("method") or "").startswith("two_sample"):
            model_class = "descriptive"
            status = "descriptive_no_pvalues"
        else:
            model_class = "unavailable"
            status = "unavailable"
        entry.update({
            "order": order,
            "de": de,
            "methods_available": available,
            "files": files_info,
            "model_class": model_class,
            "status": status,
            "warnings": model_warnings,
        })
        loaded.append(entry)
        warnings.extend(model_warnings)
    return loaded, warnings


def _collection_from_filename(name, prefix):
    base = Path(str(name)).stem
    if base.startswith(prefix + "_"):
        return base[len(prefix) + 1:]
    if base.startswith(prefix):
        return base[len(prefix):].lstrip("_")
    return base


def _parse_leading_edge(value):
    if not value:
        return []
    if isinstance(value, list):
        return [str(v).strip() for v in value if str(v).strip()]
    s = str(value).strip()
    if not s or s.upper() in MISSING_TOKENS:
        return []
    parts = re.split(r"[;/,]", s)
    return [p.strip() for p in parts if p.strip()]


def _relevant_term(term_id, term_name, term_ids, regex):
    if term_id and term_id in term_ids:
        return True
    if regex is not None and term_name and regex.search(str(term_name)):
        return True
    return False


def load_model_enrichment(loaded_models, results_dir, panel, panel_genes):
    """Load FGSEA/ORA rows for panel-relevant terms across all models."""
    results_dir = Path(results_dir)
    term_ids = set(panel.get("go_terms") or []) | set(panel.get("interpro_terms") or [])
    patterns = panel.get("enrichment_term_regex") or []
    regex = re.compile("|".join(patterns), re.I) if patterns else None
    rows = []
    warnings = []
    model_counts = {}
    for model in loaded_models:
        slug = model["slug"]
        model_name = model["name"]
        group = model["group"]
        manifest = model.get("manifest")
        if not isinstance(manifest, dict):
            continue
        manifest_dir = results_dir / "models" / slug / "modern"
        n_fgsea = 0
        for rel in _manifest_files(manifest):
            if not Path(rel).name.startswith("fgsea_") or not rel.endswith(".tsv"):
                continue
            path = manifest_dir / rel
            if not path.is_file():
                warnings.append(f"declared FGSEA table missing: {path}")
                continue
            collection = _collection_from_filename(rel, "fgsea")
            try:
                with open(path, "r", encoding="utf-8-sig", newline="") as fh:
                    reader = csv.DictReader(fh, delimiter="\t")
                    header = reader.fieldnames or []
                    if "pathway" not in header:
                        warnings.append(f"FGSEA table has no pathway column: {path.name}")
                        continue
                    for row in reader:
                        tid = _clean_str(row.get("pathway"))
                        tname = _clean_str(row.get("pathway_name")) or tid
                        if not _relevant_term(tid, tname, term_ids, regex):
                            continue
                        le = _parse_leading_edge(row.get("leadingEdge"))
                        le_panel = [g for g in le if g in panel_genes]
                        padj = _parse_float(row.get("padj"))
                        nes = _parse_float(row.get("NES"))
                        direction = "up" if (nes is not None and nes > 0) else (
                            "down" if (nes is not None and nes < 0) else "NA"
                        )
                        rows.append({
                            "model_slug": slug,
                            "model_name": model_name,
                            "group": group,
                            "enrichment_type": "FGSEA",
                            "collection": collection,
                            "term_id": tid or "",
                            "term_name": tname or "",
                            "direction": direction,
                            "n_genes": _clean_str(row.get("size")) or "",
                            "pvalue": _parse_float(row.get("pval")),
                            "padj": padj,
                            "p_adjust": None,
                            "qvalue": None,
                            "ES": _parse_float(row.get("ES")),
                            "NES": nes,
                            "log2err": _parse_float(row.get("log2err")),
                            "fold_enrichment": None,
                            "gene_ratio": None,
                            "bg_ratio": None,
                            "count": None,
                            "leading_edge": ";".join(le),
                            "n_panel_genes_in_leading_edge": len(le_panel),
                            "panel_genes_in_leading_edge": ";".join(le_panel),
                            "_order": model["order"],
                        })
                        n_fgsea += 1
            except Exception as exc:
                warnings.append(f"FGSEA table {path} could not be read: {exc}")
        # ORA from enrichplot manifest (optional).
        n_ora = 0
        ep_manifest_path = results_dir / "models" / slug / "enrichplot" / "enrichplot.manifest.json"
        if ep_manifest_path.is_file():
            try:
                ep_manifest = _read_json(ep_manifest_path)
            except Exception:
                ep_manifest = None
            if isinstance(ep_manifest, dict):
                ep_dir = ep_manifest_path.parent
                for rel in _manifest_files(ep_manifest):
                    if not Path(rel).name.startswith("ora_") or not rel.endswith(".tsv"):
                        continue
                    path = ep_dir / rel
                    if not path.is_file():
                        warnings.append(f"declared ORA table missing: {path}")
                        continue
                    collection = _collection_from_filename(rel, "ora")
                    try:
                        with open(path, "r", encoding="utf-8-sig", newline="") as fh:
                            reader = csv.DictReader(fh, delimiter="\t")
                            header = reader.fieldnames or []
                            if "ID" not in header and "term_id" not in header:
                                continue
                            for row in reader:
                                tid = _clean_str(row.get("ID") or row.get("term_id"))
                                tname = _clean_str(row.get("Description") or row.get("term_name")) or tid
                                if not _relevant_term(tid, tname, term_ids, regex):
                                    continue
                                le = _parse_leading_edge(
                                    row.get("geneID") or row.get("leadingEdge")
                                )
                                le_panel = [g for g in le if g in panel_genes]
                                rows.append({
                                    "model_slug": slug,
                                    "model_name": model_name,
                                    "group": group,
                                    "enrichment_type": "ORA",
                                    "collection": collection,
                                    "term_id": tid or "",
                                    "term_name": tname or "",
                                    "direction": "both",
                                    "n_genes": _clean_str(row.get("Count")) or "",
                                    "pvalue": _parse_float(row.get("pvalue")),
                                    "padj": _parse_float(row.get("p.adjust")),
                                    "p_adjust": _parse_float(row.get("p.adjust")),
                                    "qvalue": _parse_float(row.get("qvalue")),
                                    "ES": None,
                                    "NES": None,
                                    "log2err": None,
                                    "fold_enrichment": _parse_float(row.get("FoldEnrichment")),
                                    "gene_ratio": _clean_str(row.get("GeneRatio")) or "",
                                    "bg_ratio": _clean_str(row.get("BgRatio")) or "",
                                    "count": _parse_float(row.get("Count")),
                                    "leading_edge": ";".join(le),
                                    "n_panel_genes_in_leading_edge": len(le_panel),
                                    "panel_genes_in_leading_edge": ";".join(le_panel),
                                    "_order": model["order"],
                                })
                                n_ora += 1
                    except Exception as exc:
                        warnings.append(f"ORA table {path} could not be read: {exc}")
        model_counts[slug] = {"fgsea_rows": n_fgsea, "ora_rows": n_ora}
    rows.sort(key=lambda r: (
        r["_order"], 0 if r["enrichment_type"] == "FGSEA" else 1,
        0 if r["padj"] is not None else 1,
        r["padj"] if r["padj"] is not None else 1e9,
        -(abs(r["NES"]) if r["NES"] is not None else 0.0),
        r["collection"], r["term_id"],
    ))
    for r in rows:
        r.pop("_order", None)
    return rows, model_counts, warnings


def load_families(results_dir, include_self_clusters=False):
    """Load manifest-declared gene_families membership tables."""
    results_dir = Path(results_dir)
    manifest_path = results_dir / "gene_families" / "gene_families.manifest.json"
    info = {
        "available": False,
        "manifest_path": manifest_path,
        "membership_path": None,
        "index_path": None,
        "memberships_by_gene": defaultdict(list),
        "members_by_family": defaultdict(list),
        "family_index": {},
        "sources": [],
        "warnings": [],
    }
    if not manifest_path.is_file():
        info["warnings"].append(
            "gene_families/gene_families.manifest.json not found; "
            "Gene_families sheet contains explicit NA placeholders"
        )
        return info
    try:
        manifest = _read_json(manifest_path)
    except Exception as exc:
        info["warnings"].append(f"cannot parse gene_families manifest: {exc}")
        return info
    membership_rel = _find_declared(manifest, ["gene_families.tsv"])
    index_rel = _find_declared(manifest, ["family_index.tsv"])
    if not membership_rel:
        info["warnings"].append(
            "gene_families.manifest.json does not declare gene_families.tsv"
        )
        return info
    membership_path = manifest_path.parent / membership_rel
    if not membership_path.is_file():
        info["warnings"].append(f"declared gene_families table missing: {membership_path}")
        return info
    try:
        header, rows = _read_tsv_rows(
            membership_path,
            columns=["family_id", "family_source", "gene_id"],
        )
    except Exception as exc:
        info["warnings"].append(f"cannot read gene_families table: {exc}")
        return info
    allowed_rows = []
    for row in rows:
        source = _clean_str(row.get("family_source")) or ""
        if not include_self_clusters and source == "diamond_self_clusters":
            continue
        gid = _clean_str(row.get("gene_id"))
        fid = _clean_str(row.get("family_id"))
        if not gid or not fid:
            continue
        key = (source, fid)
        rec = {
            "gene_id": gid,
            "family_id": fid,
            "family_name": _clean_str(row.get("family_name")) or fid,
            "family_source": source,
            "family_source_version": _clean_str(row.get("family_source_version")) or "",
            "gene_symbol": _clean_str(row.get("gene_symbol")) or gid,
        }
        info["memberships_by_gene"][gid].append(rec)
        if gid not in info["members_by_family"][key]:
            info["members_by_family"][key].append(gid)
        if key not in {(m["family_source"], m["family_id"]) for m in allowed_rows}:
            allowed_rows.append({"family_source": source, "family_id": fid})
    info["available"] = True
    info["membership_path"] = membership_path
    if index_rel:
        index_path = manifest_path.parent / index_rel
        info["index_path"] = index_path if index_path.is_file() else None
    sources = manifest.get("sources") or []
    info["sources"] = [s for s in sources if isinstance(s, dict)]
    return info


# ---------------------------------------------------------------------------
# Row builders
# ---------------------------------------------------------------------------
DE_METADATA_COLUMNS = [
    "gene_id", "symbol", "description", "model_slug", "model_name", "group",
    "model_class", "contrast_factor", "numerator", "denominator",
    "effect_description", "methods_available", "n_methods_available",
    "n_methods_sig", "consensus", "is_any", "is_majority2", "is_all3",
    "consensus_status", "consensus_direction", "consensus_min_methods",
    "n_methods_agreeing", "is_robust_consensus", "is_all_available",
    "direction", "direction_primary",
    *[
        col
        for key in METHOD_KEYS
        for col in (f"log2FC_{key}", f"padj_{key}", f"sig_{key}")
    ],
    "min_padj_sig", "max_abs_log2fc_sig",
]
DE_COLUMNS = DE_METADATA_COLUMNS


def _legacy_consensus_label(n_sig, n_available):
    if n_sig <= 0:
        return "none"
    if n_sig == 1:
        return "any"
    if n_sig == 2:
        return "majority2"
    if n_sig == 3:
        return "all3"
    if n_available > 0 and n_sig >= n_available:
        return "all_available"
    return "majority"


def _build_de_row(gene_rec, model, padj_threshold, lfc_threshold,
                  consensus_policy=None):
    gid = gene_rec["gene_id"]
    de = model["de"]
    if not isinstance(consensus_policy, dict):
        consensus_policy = {
            "enabled": CONSENSUS_POLICY_DEFAULT_ENABLED,
            "min_methods": CONSENSUS_POLICY_DEFAULT_MIN_METHODS,
        }
    method_values = {}
    n_sig = 0
    up_sig = 0
    down_sig = 0
    sig_padjs = []
    sig_abs_lfcs = []
    primary_direction = "none"
    primary_lfc = None
    for method_key, _label, _default in METHODS:
        lfc, padj = de.get(method_key, {}).get(gid, (None, None))
        is_sig = (
            padj is not None and lfc is not None
            and math.isfinite(padj) and math.isfinite(lfc)
            and padj < padj_threshold and abs(lfc) >= lfc_threshold
        )
        if is_sig:
            n_sig += 1
            sig_padjs.append(padj)
            sig_abs_lfcs.append(abs(lfc))
            if lfc > 0:
                up_sig += 1
            elif lfc < 0:
                down_sig += 1
        if method_key == _PRIMARY_METHOD_KEY:
            primary_lfc = lfc
        elif primary_lfc is None and lfc is not None:
            primary_lfc = lfc
        method_values[method_key] = {"log2FC": lfc, "padj": padj, "sig": is_sig}
    if primary_lfc is not None:
        primary_direction = "up" if primary_lfc > 0 else ("down" if primary_lfc < 0 else "none")
    n_available = len(model.get("methods_available") or [])
    consensus = _legacy_consensus_label(n_sig, n_available)
    if n_sig == 0:
        direction = "none"
    elif up_sig > down_sig:
        direction = "up"
    elif down_sig > up_sig:
        direction = "down"
    else:
        direction = "mixed"
    enabled = bool(consensus_policy.get("enabled", True))
    k = int(consensus_policy.get("min_methods", CONSENSUS_POLICY_DEFAULT_MIN_METHODS))
    model_class = model.get("model_class")
    if model_class == "descriptive":
        consensus_status = "not_applicable"
        consensus_direction = "none"
    elif model_class != "inferential":
        consensus_status = "not_available"
        consensus_direction = "none"
    elif not enabled:
        consensus_status = "disabled"
        consensus_direction = "none"
    elif n_available < k:
        consensus_status = "insufficient_methods"
        consensus_direction = "none"
    elif up_sig > 0 and down_sig > 0:
        consensus_status = "direction_conflict"
        consensus_direction = "mixed"
    elif n_sig >= k:
        consensus_status = "robust_consensus"
        consensus_direction = "up" if up_sig >= down_sig else "down"
    elif n_sig == 0:
        consensus_status = "not_significant"
        consensus_direction = "none"
    else:
        consensus_status = "method_disagreement"
        consensus_direction = "none"
    n_agreeing = max(up_sig, down_sig)
    contrast = model.get("contrast") or {}
    row = {
        "gene_id": gid,
        "symbol": gene_rec.get("symbol") or gid,
        "description": gene_rec.get("description") or "",
        "model_slug": model["slug"],
        "model_name": model["name"],
        "group": model.get("group") or "",
        "model_class": model.get("model_class") or "",
        "contrast_factor": contrast.get("factor") or "",
        "numerator": contrast.get("numerator") or "",
        "denominator": contrast.get("denominator") or "",
        "effect_description": model.get("effect_description") or "",
        "methods_available": ";".join(model.get("methods_available") or []),
        "n_methods_available": n_available,
        "n_methods_sig": n_sig,
        "consensus": consensus,
        "is_any": n_sig >= 1,
        "is_majority2": n_sig >= 2,
        "is_all3": n_sig == 3,
        "consensus_status": consensus_status,
        "consensus_direction": consensus_direction,
        "consensus_min_methods": k,
        "n_methods_agreeing": n_agreeing,
        "is_robust_consensus": consensus_status == "robust_consensus",
        "is_all_available": n_available > 0 and n_sig == n_available,
        "direction": direction,
        "direction_primary": primary_direction,
        "min_padj_sig": min(sig_padjs) if sig_padjs else None,
        "max_abs_log2fc_sig": max(sig_abs_lfcs) if sig_abs_lfcs else None,
    }
    for method_key, _label, _default in METHODS:
        vals = method_values[method_key]
        row[f"log2FC_{method_key}"] = vals["log2FC"]
        row[f"padj_{method_key}"] = vals["padj"]
        row[f"sig_{method_key}"] = vals["sig"]
    return row


def build_panel_gene_rows(panel_id, selected, membership_by_gene, all_panel_ids):
    rows = []
    for gid, rec in selected.items():
        row = dict(rec)
        for pid in all_panel_ids:
            row[f"in_{pid}"] = gid in membership_by_gene.get(pid, set())
        row["panel_categories"] = ";".join(
            pid for pid in all_panel_ids if gid in membership_by_gene.get(pid, set())
        )
        rows.append(row)
    return rows


def _format_float(value, digits=15):
    if value is None:
        return "NA"
    if isinstance(value, bool):
        return "TRUE" if value else "FALSE"
    if isinstance(value, float):
        if not math.isfinite(value):
            return "NA"
        return format(value, f".{digits}g")
    return str(value)


def _excel_value(value):
    if value is None:
        return "NA"
    if isinstance(value, bool):
        return value
    if isinstance(value, float):
        if not math.isfinite(value):
            return "NA"
        return value
    return value


def _row_values(row, columns):
    if isinstance(row, dict):
        return [row.get(c) for c in columns]
    return list(row)


def _tsv_cell(value):
    if value is None:
        return "NA"
    if isinstance(value, bool):
        return "TRUE" if value else "FALSE"
    if isinstance(value, float):
        return _format_float(value)
    return str(value)


def _write_tsv(path, columns, rows, *, gz=False):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    opener = gzip.open if gz else open
    if gz:
        fh = opener(path, "wt", encoding="utf-8", newline="\n")
    else:
        fh = opener(path, "w", encoding="utf-8", newline="")
    try:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(columns)
        for row in rows:
            writer.writerow([_tsv_cell(v) for v in _row_values(row, columns)])
    finally:
        fh.close()
    return path


# ---------------------------------------------------------------------------
# Excel helpers
# ---------------------------------------------------------------------------
_COLOR_HEADER = "#1F4E78"
_COLOR_UP = "#FCE4D6"
_COLOR_DOWN = "#DDEBF7"
_COLOR_ALL3 = "#C6EFCE"
_COLOR_MAJ2 = "#E2EFDA"
_COLOR_ANY = "#FFF2CC"
_COLOR_NONE = "#F2F2F2"


def _xlsx_available():
    if xlsxwriter is None:
        raise RuntimeError(
            "xlsxwriter is required for gene_panels Excel workbooks; "
            "install it in the RTrans environment"
        )


def _excel_format_for_column(wb, col):
    low = col.lower()
    if low.startswith("padj") or low in ("pvalue", "p.adjust", "min_padj_sig"):
        return wb.add_format({"num_format": "0.00E+00"})
    if low.startswith("log2fc") or low in (
        "nes", "es", "fold_enrichment", "max_abs_log2fc_sig", "zscore",
    ):
        return wb.add_format({"num_format": "0.000"})
    if low in ("n_genes", "count", "n_methods_sig", "n_methods_available"):
        return wb.add_format({"num_format": "0"})
    return None


def _column_width(col):
    low = col.lower()
    if low in ("description", "effect_description", "leading_edge",
               "other_members_organism", "panel_genes_in_leading_edge"):
        return 55
    if low in ("matched_keywords", "matched_go_terms", "matched_interpro_terms",
               "panel_categories", "top_models_majority2", "top_fgsea_terms",
               "top_ora_terms", "term_name", "value", "path", "note"):
        return 42
    if low in ("gene_id", "symbol", "model_slug", "model_name", "family_id",
               "term_id", "family_source", "group"):
        return 20
    return 14


def _write_readme_sheet(wb, panel, meta, warnings, locale="en"):
    locale = normalize_locale(locale)
    ws = wb.add_worksheet("README")
    ws.set_column(0, 0, 125)
    wrap = wb.add_format({"text_wrap": True, "valign": "top"})
    title = wb.add_format({"bold": True, "font_size": 14, "font_color": _COLOR_HEADER})
    h2 = wb.add_format({"bold": True, "font_size": 11, "font_color": _COLOR_HEADER})
    def tr(key, **kw):
        return _tr(locale, key, **kw)
    de_full_state = tr(
        "gp.de_full_included" if meta["de_full_included"] else "gp.de_full_excluded"
    )
    lines = [
        ("title", f"RTrans gene panel: {panel['label']} ({panel['id']})"),
        ("p", panel.get("description") or ""),
        ("h", tr("gp.h.build")),
        ("p", tr(
            "gp.p.build",
            created=meta["created"], n_models=meta["n_models"], n_genes=meta["n_genes"],
            n_de_significant=meta["n_de_significant"], n_de_full=meta["n_de_full"],
            de_full_state=de_full_state, max_excel_rows=meta["max_excel_rows"],
        )),
        ("h", tr("gp.h.thresholds")),
        ("p", tr(
            "gp.p.thresholds", padj=meta["padj_threshold"], lfc=meta["lfc_threshold"]
        )),
        ("p", tr("gp.p.consensus")),
        ("p", tr(
            "gp.p.consensus_status",
            k=meta.get("consensus_min_methods", CONSENSUS_POLICY_DEFAULT_MIN_METHODS),
            enabled=("true" if meta.get("consensus_enabled", True) else "false"),
            thresholds_source=meta.get(
                "consensus_thresholds_source", "gene_panels.padj_threshold/lfc_threshold"
            ),
        )),
        ("h", tr("gp.h.direction")),
        ("p", tr("gp.p.direction")),
        ("h", tr("gp.h.sheets")),
        ("p", tr("gp.p.sheets")),
        ("h", tr("gp.h.filter")),
        ("p", tr("gp.p.filter")),
        ("h", tr("gp.h.limits")),
        ("p", tr("gp.p.limits")),
    ]
    if meta.get("gene_lookup_url"):
        lines.append(("p", tr("gp.gene_lookup_url", url=meta["gene_lookup_url"])))
    if meta.get("selection_source"):
        sel = meta["selection_source"]
        lines.append((
            "p",
            tr("gp.p.selection") + " Selection source: "
            + str(sel.get("display_path") or sel.get("path") or "")
            + f" (n_genes={sel.get('n_genes')}, sha256={sel.get('sha256')})",
        ))
    for kind, text in lines:
        if kind == "title":
            ws.write_row(0, 0, [text], title)
            ws.set_row(0, 22)
            row = 2
        elif kind == "h":
            ws.write_row(row, 0, [text], h2)
            row += 1
        else:
            ws.write_row(row, 0, [text], wrap)
            # approximate wrapped height
            ws.set_row(row, max(16, min(180, 15 * (len(text) // 115 + 1))))
            row += 1
    if warnings:
        ws.write_row(row + 1, 0, [tr("gp.warnings")], h2)
        row += 2
        for warning in warnings:
            ws.write_row(row, 0, [str(warning)], wrap)
            row += 1
    return ws


def _write_table_sheet(wb, name, columns, rows, *, table=True):
    """Write a filterable sheet (header, rows, autofilter, frozen header).

    XlsxWriter does not support ``add_table()`` in ``constant_memory`` mode
    (which is required for large DE_full matrices), so all sheets use a
    consistent header + Excel autofilter + frozen header layout.  This is the
    functional equivalent for filtering/sorting and works for any row count.
    """
    ws = wb.add_worksheet(name)
    columns = list(columns)
    rows = list(rows)
    return _write_sheet_body(wb, ws, columns, iter(rows), len(rows))


def _write_sheet_body(wb, ws, columns, row_iter, n_rows):
    columns = list(columns)
    n_rows = int(n_rows)
    ncols = len(columns)
    header_fmt = wb.add_format({
        "bold": True, "font_color": "#FFFFFF", "bg_color": _COLOR_HEADER,
        "border": 1, "text_wrap": True, "valign": "vcenter",
    })
    for idx, col in enumerate(columns):
        ws.set_column(idx, idx, _column_width(col))
    ws.write_row(0, 0, columns, header_fmt)
    for r_idx, row in enumerate(row_iter, start=1):
        vals = [_excel_value(v) for v in _row_values(row, columns)]
        ws.write_row(r_idx, 0, vals)
    last = max(1, n_rows)
    ws.autofilter(0, 0, last, max(0, ncols - 1))
    ws.freeze_panes(1, 0)
    low_cols = {c.lower(): idx for idx, c in enumerate(columns)}
    if "consensus" in low_cols:
        cidx = low_cols["consensus"]
        for val, color in (
            ("all3", _COLOR_ALL3), ("majority2", _COLOR_MAJ2),
            ("any", _COLOR_ANY), ("none", _COLOR_NONE),
        ):
            fmt = wb.add_format({"bg_color": color})
            ws.conditional_format(
                1, cidx, last, cidx,
                {"type": "text", "criteria": "containing", "value": val, "format": fmt},
            )
    if "direction" in low_cols:
        cidx = low_cols["direction"]
        for val, color in (("up", _COLOR_UP), ("down", _COLOR_DOWN)):
            fmt = wb.add_format({"bg_color": color})
            ws.conditional_format(
                1, cidx, last, cidx,
                {"type": "cell", "criteria": "==", "value": val, "format": fmt},
            )
    if "consensus_status" in low_cols:
        cidx = low_cols["consensus_status"]
        for val, color in (
            ("robust_consensus", _COLOR_ALL3),
            ("direction_conflict", "#FFC7CE"),
            ("method_disagreement", _COLOR_ANY),
            ("not_significant", _COLOR_NONE),
            ("insufficient_methods", _COLOR_NONE),
            ("disabled", _COLOR_NONE),
        ):
            fmt = wb.add_format({"bg_color": color})
            ws.conditional_format(
                1, cidx, last, cidx,
                {"type": "text", "criteria": "containing", "value": val, "format": fmt},
            )
    return ws


def _write_streaming_sheet(wb, name, columns, row_iter, n_rows, *, freeze=True):
    """Write a potentially large sheet in constant-memory-friendly style."""
    ws = wb.add_worksheet(name)
    return _write_sheet_body(wb, ws, columns, row_iter, n_rows)


# ---------------------------------------------------------------------------
# Summary / family / provenance builders
# ---------------------------------------------------------------------------
def build_family_rows(panel_id, selected, families_info, panel_categories):
    rows = []
    available = families_info.get("available")
    for gid in selected:
        cats = panel_categories.get(gid) or panel_id
        memberships = families_info.get("memberships_by_gene", {}).get(gid, [])
        if not available:
            rows.append({
                "gene_id": gid,
                "symbol": selected[gid].get("symbol") or gid,
                "panel_categories": cats,
                "family_source": None,
                "family_id": None,
                "family_name": None,
                "family_source_version": None,
                "n_members_organism": 0,
                "n_panel_members": 0,
                "other_members_organism": None,
                "other_panel_members": None,
                "family_status": "unavailable",
            })
            continue
        if not memberships:
            rows.append({
                "gene_id": gid,
                "symbol": selected[gid].get("symbol") or gid,
                "panel_categories": cats,
                "family_source": None,
                "family_id": None,
                "family_name": None,
                "family_source_version": None,
                "n_members_organism": 0,
                "n_panel_members": 0,
                "other_members_organism": None,
                "other_panel_members": None,
                "family_status": "no_family_in_selected_sources",
            })
            continue
        for mem in memberships:
            key = (mem.get("family_source") or "", mem.get("family_id") or "")
            members = list(families_info.get("members_by_family", {}).get(key, []))
            others = [m for m in members if m != gid]
            other_panel = [m for m in members if m != gid and m in selected]
            other_text = ";".join(others[:200])
            if len(others) > 200:
                other_text += f";...(+{len(others) - 200})"
            rows.append({
                "gene_id": gid,
                "symbol": selected[gid].get("symbol") or gid,
                "panel_categories": cats,
                "family_source": mem.get("family_source"),
                "family_id": mem.get("family_id"),
                "family_name": mem.get("family_name"),
                "family_source_version": mem.get("family_source_version"),
                "n_members_organism": len(members),
                "n_panel_members": len([m for m in members if m in selected]),
                "other_members_organism": other_text or None,
                "other_panel_members": ";".join(other_panel) if other_panel else None,
                "family_status": "ok",
            })
    return rows


def _format_enrichment_brief(rows, enrichment_type, limit=3):
    subset = [r for r in rows if r.get("enrichment_type") == enrichment_type]
    subset.sort(key=lambda r: (
        0 if r.get("padj") is not None else 1,
        r.get("padj") if r.get("padj") is not None else 1e9,
        -(abs(r.get("NES") or 0.0)),
        r.get("term_id") or "",
    ))
    out = []
    for r in subset[:limit]:
        if enrichment_type == "FGSEA":
            detail = (
                f"padj={_format_float(r.get('padj'), 3)};"
                f"NES={_format_float(r.get('NES'), 3)}"
            )
        else:
            detail = (
                f"padj={_format_float(r.get('padj'), 3)};"
                f"FE={_format_float(r.get('fold_enrichment'), 3)}"
            )
        out.append(f"{r.get('term_id')}:{r.get('term_name')} ({detail})")
    return "; ".join(out)


def build_model_summary_rows(panel_id, selected, loaded_models, agg_by_model,
                             enrichment_rows, panel_membership):
    enrich_by_model = defaultdict(list)
    for row in enrichment_rows:
        enrich_by_model[row.get("model_slug")].append(row)
    rows = []
    for model in loaded_models:
        slug = model["slug"]
        agg = agg_by_model.get(slug, {})
        enrich = enrich_by_model.get(slug, [])
        cats = agg.get("category_counts_majority2", {})
        contrast = model.get("contrast") or {}
        rows.append({
            "model_slug": slug,
            "model_name": model["name"],
            "group": model.get("group") or "",
            "model_class": model.get("model_class") or "",
            "status": model.get("status") or "",
            "design_formula": model.get("design_formula") or "",
            "contrast_factor": contrast.get("factor") or "",
            "numerator": contrast.get("numerator") or "",
            "denominator": contrast.get("denominator") or "",
            "effect_description": model.get("effect_description") or "",
            "methods_available": ";".join(model.get("methods_available") or []),
            "n_methods_available": len(model.get("methods_available") or []),
            "n_panel_genes": len(selected),
            "n_panel_genes_with_de": agg.get("n_with_de", 0),
            "n_sig_any": agg.get("n_any", 0),
            "n_up_any": agg.get("up_any", 0),
            "n_down_any": agg.get("down_any", 0),
            "n_sig_majority2": agg.get("n_majority2", 0),
            "n_up_majority2": agg.get("up_majority2", 0),
            "n_down_majority2": agg.get("down_majority2", 0),
            "n_sig_all3": agg.get("n_all3", 0),
            "n_up_all3": agg.get("up_all3", 0),
            "n_down_all3": agg.get("down_all3", 0),
            "n_robust_consensus": agg.get("n_robust_consensus", 0),
            "n_up_robust_consensus": agg.get("up_robust_consensus", 0),
            "n_down_robust_consensus": agg.get("down_robust_consensus", 0),
            "n_direction_conflict": agg.get("n_direction_conflict", 0),
            "n_method_disagreement": agg.get("n_method_disagreement", 0),
            "n_sig_majority2_cell_wall": cats.get("cell_wall", 0),
            "n_sig_majority2_lignin": cats.get("lignin", 0),
            "n_sig_majority2_phenylpropanoid": cats.get("phenylpropanoid", 0),
            "category_counts_majority2": ";".join(
                f"{k}:{v}" for k, v in sorted(cats.items()) if v
            ),
            "n_fgsea_terms": len([r for r in enrich if r.get("enrichment_type") == "FGSEA"]),
            "n_fgsea_padj_lt_0.05": len([
                r for r in enrich
                if r.get("enrichment_type") == "FGSEA"
                and r.get("padj") is not None and r["padj"] < 0.05
            ]),
            "n_ora_terms": len([r for r in enrich if r.get("enrichment_type") == "ORA"]),
            "n_ora_padj_lt_0.05": len([
                r for r in enrich
                if r.get("enrichment_type") == "ORA"
                and r.get("padj") is not None and r["padj"] < 0.05
            ]),
            "top_fgsea_terms": _format_enrichment_brief(enrich, "FGSEA"),
            "top_ora_terms": _format_enrichment_brief(enrich, "ORA"),
        })
    return rows


def build_cross_model_rows(selected, stats_by_gene, families_info, panel_categories,
                           active_panel_ids):
    rows = []
    for gid, rec in selected.items():
        st = stats_by_gene.get(gid, {})
        memberships = families_info.get("memberships_by_gene", {}).get(gid, [])
        fam_sources = _unique_ordered([m.get("family_source") for m in memberships if m.get("family_source")])
        fam_ids = _unique_ordered([m.get("family_id") for m in memberships if m.get("family_id")])
        n_any = st.get("n_any", 0)
        n_maj = st.get("n_majority2", 0)
        n_all = st.get("n_all3", 0)
        up_maj = st.get("up_majority2", 0)
        down_maj = st.get("down_majority2", 0)
        if n_maj == 0:
            dom_maj = "none"
        elif up_maj > down_maj:
            dom_maj = "up"
        elif down_maj > up_maj:
            dom_maj = "down"
        else:
            dom_maj = "mixed"
        up_any = st.get("up_any", 0)
        down_any = st.get("down_any", 0)
        if n_any == 0:
            dom_any = "none"
        elif up_any > down_any:
            dom_any = "up"
        elif down_any > up_any:
            dom_any = "down"
        else:
            dom_any = "mixed"
        models_maj = sorted(
            st.get("models_majority2", []),
            key=lambda x: (
                -x.get("n_methods_sig", 0),
                0 if x.get("min_padj") is not None else 1,
                x.get("min_padj") if x.get("min_padj") is not None else 1e9,
                x.get("order", 0),
            ),
        )
        top_models = ";".join(
            f"{m['slug']}({m.get('direction', 'none')})" for m in models_maj[:10]
        )
        group_counts = st.get("group_counts_majority2", Counter())
        group_text = ";".join(
            f"{g}:up{vals.get('up', 0)}/down{vals.get('down', 0)}/other{vals.get('other', 0)}"
            for g, vals in sorted(group_counts.items())
        )
        rows.append({
            "rank": 0,
            "gene_id": gid,
            "symbol": rec.get("symbol") or gid,
            "description": rec.get("description") or "",
            "panel_categories": panel_categories.get(gid) or "",
            "matched_by": rec.get("matched_by") or "",
            "family_source": ";".join(fam_sources) if fam_sources else None,
            "family_id": ";".join(fam_ids) if fam_ids else None,
            "n_models_any": n_any,
            "n_models_majority2": n_maj,
            "n_models_all3": n_all,
            "n_models_up_any": up_any,
            "n_models_down_any": down_any,
            "n_models_up_majority2": up_maj,
            "n_models_down_majority2": down_maj,
            "n_models_up_all3": st.get("up_all3", 0),
            "n_models_down_all3": st.get("down_all3", 0),
            "n_models_robust_consensus": st.get("n_robust_consensus", 0),
            "n_models_up_robust_consensus": st.get("up_robust", 0),
            "n_models_down_robust_consensus": st.get("down_robust", 0),
            "n_models_direction_conflict": st.get("n_direction_conflict", 0),
            "n_models_method_disagreement": st.get("n_method_disagreement", 0),
            "dominant_direction_majority2": dom_maj,
            "dominant_direction_any": dom_any,
            "min_padj_sig": st.get("min_padj_sig"),
            "max_abs_log2fc_sig": st.get("max_abs_log2fc_sig"),
            "top_models_majority2": top_models or None,
            "group_counts_majority2": group_text or None,
        })
    rows.sort(key=lambda r: (
        -r["n_models_majority2"], -r["n_models_all3"], -r["n_models_any"],
        0 if r["min_padj_sig"] is not None else 1,
        r["min_padj_sig"] if r["min_padj_sig"] is not None else 1e9,
        r["gene_id"],
    ))
    for idx, row in enumerate(rows, start=1):
        row["rank"] = idx
    return rows


def _source_record(root, role, path, note="", model_slug=None):
    p = Path(path) if path else None
    exists = bool(p and p.is_file())
    rec = {
        "role": role,
        "path": display_path(p, root) if p else None,
        "sha256": sha256_file(p) if exists else None,
        "size_bytes": p.stat().st_size if exists else None,
        "model_slug": model_slug,
        "note": note,
    }
    return rec


def build_sources_rows(panel, meta, panel_options, input_records, counts, warnings):
    rows = []

    def add(section, key, value=None, path=None, sha256=None, size_bytes=None, note=None):
        rows.append({
            "section": section,
            "key": key,
            "value": value,
            "path": path,
            "sha256": sha256,
            "size_bytes": size_bytes,
            "note": note,
        })

    add("meta", "step", STEP_NAME)
    add("meta", "panel_id", panel["id"])
    add("meta", "panel_label", panel.get("label"))
    add("meta", "builtin_panels_version", BUILTIN_PANELS_VERSION)
    add("meta", "schema_version", SCHEMA_VERSION)
    add("meta", "generated_at", meta.get("created"))
    add("meta", "python_version", sys.version.split()[0])
    try:
        add("meta", "xlsxwriter_version", xlsxwriter.__version__ if xlsxwriter else None)
    except Exception:
        add("meta", "xlsxwriter_version", None)
    add("parameter", "padj_threshold", panel_options.get("padj_threshold"))
    add("parameter", "lfc_threshold", panel_options.get("lfc_threshold"))
    cons_policy = panel_options.get("_consensus_policy") or {}
    add("parameter", "consensus_enabled", cons_policy.get("enabled"))
    add("parameter", "consensus_min_methods", cons_policy.get("min_methods"))
    add("parameter", "consensus_thresholds_source", cons_policy.get("thresholds_source"))
    add("parameter", "consensus_rule", cons_policy.get("rule"))
    add("parameter", "include_self_clusters", panel_options.get("include_self_clusters"))
    add("parameter", "include_full_matrix", panel_options.get("include_full_matrix"))
    add("parameter", "max_excel_rows", panel_options.get("max_excel_rows"))
    add("parameter", "n_models", meta.get("n_models"))
    add("parameter", "n_genes", meta.get("n_genes"))
    add("parameter", "annotation_regex", " | ".join(panel.get("annotation_regex") or []))
    add("parameter", "go_terms", ",".join(panel.get("go_terms") or []))
    add("parameter", "interpro_terms", ",".join(panel.get("interpro_terms") or []))
    add("parameter", "explicit_genes", ",".join(panel.get("explicit_genes") or []))
    for key, value in sorted(counts.items()):
        add("count", key, value)
    for warning in warnings:
        add("warning", warning.get("code"), warning.get("message"))
    for rec in input_records:
        add(
            "source", rec.get("role"), path=rec.get("path"),
            sha256=rec.get("sha256"), size_bytes=rec.get("size_bytes"),
            note=(rec.get("note") or "") + (
                f" [model={rec.get('model_slug')}]" if rec.get("model_slug") else ""
            ),
        )
    return rows


SOURCES_COLUMNS = [
    "section", "key", "value", "path", "sha256", "size_bytes", "note",
]
FAMILY_COLUMNS = [
    "gene_id", "symbol", "panel_categories", "family_source", "family_id",
    "family_name", "family_source_version", "n_members_organism",
    "n_panel_members", "other_members_organism", "other_panel_members",
    "family_status",
]
ENRICHMENT_COLUMNS = [
    "model_slug", "model_name", "group", "enrichment_type", "collection",
    "term_id", "term_name", "direction", "n_genes", "pvalue", "padj",
    "p_adjust", "qvalue", "ES", "NES", "log2err", "fold_enrichment",
    "gene_ratio", "bg_ratio", "count", "leading_edge",
    "n_panel_genes_in_leading_edge", "panel_genes_in_leading_edge",
]
MODEL_SUMMARY_COLUMNS = [
    "model_slug", "model_name", "group", "model_class", "status",
    "design_formula", "contrast_factor", "numerator", "denominator",
    "effect_description", "methods_available", "n_methods_available",
    "n_panel_genes", "n_panel_genes_with_de", "n_sig_any", "n_up_any",
    "n_down_any", "n_sig_majority2", "n_up_majority2", "n_down_majority2",
    "n_sig_all3", "n_up_all3", "n_down_all3",
    "n_robust_consensus", "n_up_robust_consensus", "n_down_robust_consensus",
    "n_direction_conflict", "n_method_disagreement",
    "n_sig_majority2_cell_wall", "n_sig_majority2_lignin",
    "n_sig_majority2_phenylpropanoid", "category_counts_majority2",
    "n_fgsea_terms", "n_fgsea_padj_lt_0.05", "n_ora_terms",
    "n_ora_padj_lt_0.05", "top_fgsea_terms", "top_ora_terms",
]
CROSS_MODEL_COLUMNS = [
    "rank", "gene_id", "symbol", "description", "panel_categories",
    "matched_by", "family_source", "family_id", "n_models_any",
    "n_models_majority2", "n_models_all3", "n_models_up_any",
    "n_models_down_any", "n_models_up_majority2", "n_models_down_majority2",
    "n_models_up_all3", "n_models_down_all3",
    "n_models_robust_consensus", "n_models_up_robust_consensus",
    "n_models_down_robust_consensus", "n_models_direction_conflict",
    "n_models_method_disagreement",
    "dominant_direction_majority2", "dominant_direction_any",
    "min_padj_sig", "max_abs_log2fc_sig", "top_models_majority2",
    "group_counts_majority2",
]


def _update_stats(stats, row, model):
    gid = row["gene_id"]
    st = stats.setdefault(gid, {
        "n_any": 0, "n_majority2": 0, "n_all3": 0,
        "n_robust_consensus": 0, "n_direction_conflict": 0,
        "n_method_disagreement": 0,
        "up_any": 0, "down_any": 0,
        "up_majority2": 0, "down_majority2": 0,
        "up_all3": 0, "down_all3": 0,
        "up_robust": 0, "down_robust": 0,
        "min_padj_sig": None, "max_abs_log2fc_sig": None,
        "models_majority2": [],
        "group_counts_majority2": Counter(),
    })
    cons_status = row.get("consensus_status")
    if cons_status == "robust_consensus":
        st["n_robust_consensus"] += 1
        if row.get("consensus_direction") == "up":
            st["up_robust"] += 1
        elif row.get("consensus_direction") == "down":
            st["down_robust"] += 1
    elif cons_status == "direction_conflict":
        st["n_direction_conflict"] += 1
    elif cons_status == "method_disagreement":
        st["n_method_disagreement"] += 1
    n_sig = row["n_methods_sig"]
    if n_sig == 0:
        return
    direction = row["direction"]
    st["n_any"] += 1
    if direction == "up":
        st["up_any"] += 1
    elif direction == "down":
        st["down_any"] += 1
    if row["min_padj_sig"] is not None:
        if st["min_padj_sig"] is None or row["min_padj_sig"] < st["min_padj_sig"]:
            st["min_padj_sig"] = row["min_padj_sig"]
    if row["max_abs_log2fc_sig"] is not None:
        if st["max_abs_log2fc_sig"] is None or row["max_abs_log2fc_sig"] > st["max_abs_log2fc_sig"]:
            st["max_abs_log2fc_sig"] = row["max_abs_log2fc_sig"]
    if row["is_majority2"]:
        st["n_majority2"] += 1
        if direction == "up":
            st["up_majority2"] += 1
        elif direction == "down":
            st["down_majority2"] += 1
        st["models_majority2"].append({
            "order": model["order"],
            "slug": model["slug"],
            "direction": direction,
            "n_methods_sig": n_sig,
            "min_padj": row["min_padj_sig"],
        })
        gvals = st["group_counts_majority2"].setdefault(
            model.get("group") or "", {"up": 0, "down": 0, "other": 0}
        )
        if direction == "up":
            gvals["up"] += 1
        elif direction == "down":
            gvals["down"] += 1
        else:
            gvals["other"] += 1
    if row["is_all3"]:
        st["n_all3"] += 1
        if direction == "up":
            st["up_all3"] += 1
        elif direction == "down":
            st["down_all3"] += 1


def _update_model_agg(agg, row, model, membership_by_gene, active_panel_ids):
    slug = model["slug"]
    a = agg.setdefault(slug, {
        "n_with_de": 0, "n_any": 0, "up_any": 0, "down_any": 0,
        "n_majority2": 0, "up_majority2": 0, "down_majority2": 0,
        "n_all3": 0, "up_all3": 0, "down_all3": 0,
        "n_robust_consensus": 0, "up_robust_consensus": 0,
        "down_robust_consensus": 0,
        "n_direction_conflict": 0, "n_method_disagreement": 0,
        "category_counts_majority2": Counter(),
    })
    if any(row.get(f"log2FC_{k}") is not None and row.get(f"padj_{k}") is not None
           for k in METHOD_KEYS):
        a["n_with_de"] += 1
    cons_status = row.get("consensus_status")
    if cons_status == "robust_consensus":
        a["n_robust_consensus"] += 1
        if row.get("consensus_direction") == "up":
            a["up_robust_consensus"] += 1
        elif row.get("consensus_direction") == "down":
            a["down_robust_consensus"] += 1
    elif cons_status == "direction_conflict":
        a["n_direction_conflict"] += 1
    elif cons_status == "method_disagreement":
        a["n_method_disagreement"] += 1
    n_sig = row["n_methods_sig"]
    if n_sig == 0:
        return
    direction = row["direction"]
    a["n_any"] += 1
    if direction == "up":
        a["up_any"] += 1
    elif direction == "down":
        a["down_any"] += 1
    if row["is_majority2"]:
        a["n_majority2"] += 1
        if direction == "up":
            a["up_majority2"] += 1
        elif direction == "down":
            a["down_majority2"] += 1
        gid = row["gene_id"]
        for pid in active_panel_ids:
            if gid in membership_by_gene.get(pid, set()):
                a["category_counts_majority2"][pid] += 1
    if row["is_all3"]:
        a["n_all3"] += 1
        if direction == "up":
            a["up_all3"] += 1
        elif direction == "down":
            a["down_all3"] += 1


def _gene_columns(active_panel_ids):
    cols = [
        "gene_id", "symbol", "description", "biotype", "entrez", "aliases",
        "uniprot",
    ]
    cols.extend(f"in_{pid}" for pid in active_panel_ids)
    cols.extend([
        "panel_categories", "matched_by", "matched_keywords",
        "matched_go_terms", "matched_interpro_terms", "explicit",
        "family_source", "family_id", "n_models_any", "n_models_majority2",
        "n_models_all3", "n_models_robust_consensus",
        "n_models_direction_conflict", "n_models_method_disagreement",
        "top_models_majority2", "dominant_direction_majority2",
        "dominant_direction_any",
    ])
    return cols


def _build_gene_table_rows(selected, active_panel_ids, panel_categories,
                           stats, families_info, membership_by_gene=None):
    columns = _gene_columns(active_panel_ids)
    membership = membership_by_gene or {}
    rows = []
    for gid, rec in selected.items():
        st = stats.get(gid, {})
        memberships = families_info.get("memberships_by_gene", {}).get(gid, [])
        fam_sources = _unique_ordered([m.get("family_source") for m in memberships if m.get("family_source")])
        fam_ids = _unique_ordered([m.get("family_id") for m in memberships if m.get("family_id")])
        n_any = st.get("n_any", 0)
        n_maj = st.get("n_majority2", 0)
        up_maj = st.get("up_majority2", 0)
        down_maj = st.get("down_majority2", 0)
        if n_maj == 0:
            dom_maj = "none"
        elif up_maj > down_maj:
            dom_maj = "up"
        elif down_maj > up_maj:
            dom_maj = "down"
        else:
            dom_maj = "mixed"
        up_any = st.get("up_any", 0)
        down_any = st.get("down_any", 0)
        dom_any = (
            "none" if n_any == 0 else
            "up" if up_any > down_any else
            "down" if down_any > up_any else "mixed"
        )
        models_maj = sorted(
            st.get("models_majority2", []),
            key=lambda x: (
                -x.get("n_methods_sig", 0),
                0 if x.get("min_padj") is not None else 1,
                x.get("min_padj") if x.get("min_padj") is not None else 1e9,
                x.get("order", 0),
            ),
        )
        row = {
            "gene_id": gid,
            "symbol": rec.get("symbol") or gid,
            "description": rec.get("description") or "",
            "biotype": rec.get("biotype") or "",
            "entrez": rec.get("entrez") or "",
            "aliases": rec.get("aliases") or "",
            "uniprot": rec.get("uniprot") or "",
            "panel_categories": ";".join(
                pid for pid in active_panel_ids
                if gid in membership.get(pid, set())
            ),
            "matched_by": rec.get("matched_by") or "",
            "matched_keywords": rec.get("matched_keywords") or "",
            "matched_go_terms": rec.get("matched_go_terms") or "",
            "matched_interpro_terms": rec.get("matched_interpro_terms") or "",
            "explicit": bool(rec.get("explicit")),
            "family_source": ";".join(fam_sources) if fam_sources else None,
            "family_id": ";".join(fam_ids) if fam_ids else None,
            "n_models_any": n_any,
            "n_models_majority2": n_maj,
            "n_models_all3": st.get("n_all3", 0),
            "n_models_robust_consensus": st.get("n_robust_consensus", 0),
            "n_models_direction_conflict": st.get("n_direction_conflict", 0),
            "n_models_method_disagreement": st.get("n_method_disagreement", 0),
            "top_models_majority2": ";".join(
                f"{m['slug']}({m.get('direction', 'none')})" for m in models_maj[:10]
            ) or None,
            "dominant_direction_majority2": dom_maj,
            "dominant_direction_any": dom_any,
        }
        for pid in active_panel_ids:
            row[f"in_{pid}"] = gid in membership.get(pid, set())
        rows.append(row)
    return columns, rows


def _build_panel_outputs(*, root, out_dir, panel, selected, active_panel_ids,
                         membership_by_gene, selected_by_panel, loaded_models,
                         families_info, options, input_records, base_warnings,
                         locale="en"):
    pid = panel["id"]
    created = _now_iso()
    warnings = list(base_warnings)
    panel_categories = {
        gid: ";".join(p for p in active_panel_ids if gid in membership_by_gene.get(p, set()))
        for gid in selected
    }
    enrichment_rows, enrich_counts, enrich_warnings = load_model_enrichment(
        loaded_models, Path(options["_results_dir"]), panel, set(selected),
    )
    for msg in enrich_warnings:
        warnings.append({"code": "enrichment_warning", "severity": "warning", "message": msg})
    stats = {}
    agg_by_model = {}
    sig_rows = []
    de_full_count = 0
    full_path = out_dir / f"{pid}_de_full.tsv.gz"
    consensus_policy = options.get("_consensus_policy") or {
        "enabled": CONSENSUS_POLICY_DEFAULT_ENABLED,
        "min_methods": CONSENSUS_POLICY_DEFAULT_MIN_METHODS,
    }
    # First pass: stream full DE TSV, collect significant rows and cross-model stats.
    with gzip.open(full_path, "wt", encoding="utf-8", newline="\n") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(DE_COLUMNS)
        for model in loaded_models:
            for gid, rec in selected.items():
                row = _build_de_row(
                    rec, model, options["padj_threshold"], options["lfc_threshold"],
                    consensus_policy=consensus_policy,
                )
                writer.writerow([_tsv_cell(row.get(c)) for c in DE_COLUMNS])
                de_full_count += 1
                _update_stats(stats, row, model)
                _update_model_agg(agg_by_model, row, model, membership_by_gene, active_panel_ids)
                if row["n_methods_sig"] >= 1:
                    sig_rows.append(row)
    model_order = {m["slug"]: m["order"] for m in loaded_models}
    sig_rows.sort(key=lambda r: (
        model_order.get(r["model_slug"], 0), -r["n_methods_sig"],
        0 if r["min_padj_sig"] is not None else 1,
        r["min_padj_sig"] if r["min_padj_sig"] is not None else 1e9,
        r["gene_id"],
    ))
    gene_columns, gene_rows = _build_gene_table_rows(
        selected, active_panel_ids, panel_categories, stats, families_info,
        membership_by_gene=membership_by_gene,
    )
    cross_rows = build_cross_model_rows(
        selected, stats, families_info, panel_categories, active_panel_ids
    )
    model_rows = build_model_summary_rows(
        pid, selected, loaded_models, agg_by_model, enrichment_rows, membership_by_gene
    )
    family_rows = build_family_rows(pid, selected, families_info, panel_categories)
    # Full-matrix Excel sheet decision.
    include_full = bool(options.get("include_full_matrix", True))
    full_rows_with_header = de_full_count + 1
    if include_full and (
        de_full_count > options["max_excel_rows"] or full_rows_with_header > EXCEL_MAX_ROWS
    ):
        include_full = False
        warnings.append({
            "code": "de_full_sheet_skipped_row_limit",
            "severity": "warning",
            "message": (
                f"panel {pid}: DE_full Excel sheet skipped ({de_full_count} rows > "
                f"max_excel_rows={options['max_excel_rows']} or Excel limit); "
                f"full matrix remains available in {pid}_de_full.tsv.gz"
            ),
            "details": {"panel": pid, "n_rows": de_full_count},
        })
    if not options.get("include_full_matrix", True):
        warnings.append({
            "code": "de_full_sheet_disabled",
            "severity": "info",
            "message": (
                f"panel {pid}: DE_full Excel sheet disabled by config; "
                f"full matrix written to {pid}_de_full.tsv.gz"
            ),
        })
    counts = {
        "Genes": len(gene_rows),
        "DE_significant": len(sig_rows),
        "DE_full": de_full_count,
        "Model_summary": len(model_rows),
        "Enrichment": len(enrichment_rows),
        "Cross_model_top": len(cross_rows),
        "Gene_families": len(family_rows),
    }
    meta = {
        "created": created,
        "n_models": len(loaded_models),
        "n_genes": len(selected),
        "n_de_significant": len(sig_rows),
        "n_de_full": de_full_count,
        "de_full_included": include_full,
        "max_excel_rows": options["max_excel_rows"],
        "padj_threshold": options["padj_threshold"],
        "lfc_threshold": options["lfc_threshold"],
        "consensus_enabled": consensus_policy.get("enabled", True),
        "consensus_min_methods": consensus_policy.get(
            "min_methods", CONSENSUS_POLICY_DEFAULT_MIN_METHODS
        ),
        "consensus_thresholds_source": consensus_policy.get(
            "thresholds_source", "gene_panels.padj_threshold/lfc_threshold"
        ),
        "method_labels": [label for _key, label, _file in METHODS],
        "gene_lookup_url": _gene_lookup_panel_url(
            out_dir, options.get("_results_dir") or "results", pid
        ),
    }
    if options.get("_selection_source"):
        meta["selection_source"] = dict(options["_selection_source"])
    panel_info_consensus = {
        "enabled": meta["consensus_enabled"],
        "min_methods": meta["consensus_min_methods"],
        "thresholds_source": meta["consensus_thresholds_source"],
        "rule": CONSENSUS_RULE,
    }
    source_rows = build_sources_rows(
        panel, meta, options, input_records, counts, warnings
    )
    # Write remaining TSV tables.
    tsv_paths = {
        "genes": out_dir / f"{pid}_genes.tsv",
        "de_significant": out_dir / f"{pid}_de_significant.tsv",
        "de_full": full_path,
        "model_summary": out_dir / f"{pid}_model_summary.tsv",
        "enrichment": out_dir / f"{pid}_enrichment.tsv",
        "cross_model_top": out_dir / f"{pid}_cross_model_top.tsv",
        "families": out_dir / f"{pid}_families.tsv",
        "sources": out_dir / f"{pid}_sources.tsv",
    }
    _write_tsv(tsv_paths["genes"], gene_columns, gene_rows)
    _write_tsv(tsv_paths["de_significant"], DE_COLUMNS, sig_rows)
    _write_tsv(tsv_paths["model_summary"], MODEL_SUMMARY_COLUMNS, model_rows)
    _write_tsv(tsv_paths["enrichment"], ENRICHMENT_COLUMNS, enrichment_rows)
    _write_tsv(tsv_paths["cross_model_top"], CROSS_MODEL_COLUMNS, cross_rows)
    _write_tsv(tsv_paths["families"], FAMILY_COLUMNS, family_rows)
    _write_tsv(tsv_paths["sources"], SOURCES_COLUMNS, source_rows)
    # Write workbook.
    _xlsx_available()
    wb_path = out_dir / f"{pid}.xlsx"
    wb = xlsxwriter.Workbook(str(wb_path), {"constant_memory": True})
    try:
        wb.set_properties({
            "title": f"RTrans gene panel: {panel['label']} ({pid})",
            "subject": "Thematic gene panel DE/enrichment/family export",
            "author": "RTrans",
            "comments": "Generated from manifest-declared RTrans results",
        })
        _write_readme_sheet(wb, panel, meta, [w["message"] for w in warnings],
                            locale=locale)
        # Genes (small table).
        _write_table_sheet(wb, "Genes", gene_columns, gene_rows)
        # DE_significant: table if small, streaming otherwise.
        if len(sig_rows) + 1 <= SMALL_TABLE_LIMIT:
            _write_table_sheet(wb, "DE_significant", DE_COLUMNS, sig_rows)
        else:
            _write_streaming_sheet(
                wb, "DE_significant", DE_COLUMNS, iter(sig_rows), len(sig_rows)
            )
        if include_full:
            def _full_iter():
                for model in loaded_models:
                    for gid, rec in selected.items():
                        yield _build_de_row(
                            rec, model, options["padj_threshold"], options["lfc_threshold"],
                            consensus_policy=consensus_policy,
                        )

            _write_streaming_sheet(
                wb, "DE_full", DE_COLUMNS, _full_iter(), de_full_count
            )
        _write_table_sheet(wb, "Model_summary", MODEL_SUMMARY_COLUMNS, model_rows)
        _write_table_sheet(wb, "Enrichment", ENRICHMENT_COLUMNS, enrichment_rows)
        _write_table_sheet(wb, "Cross_model_top", CROSS_MODEL_COLUMNS, cross_rows)
        _write_table_sheet(wb, "Gene_families", FAMILY_COLUMNS, family_rows)
        _write_table_sheet(wb, "Sources", SOURCES_COLUMNS, source_rows)
    finally:
        wb.close()
    sheets = ["README", "Genes", "DE_significant"]
    if include_full:
        sheets.append("DE_full")
    sheets.extend([
        "Model_summary", "Enrichment", "Cross_model_top", "Gene_families", "Sources",
    ])
    panel_info = {
        "id": pid,
        "label": panel["label"],
        "description": panel.get("description") or "",
        "n_genes": len(selected),
        "n_models": len(loaded_models),
        "n_de_significant": len(sig_rows),
        "n_de_full": de_full_count,
        "de_full_sheet_included": include_full,
        "sheets": sheets,
        "counts": counts,
        "enrichment_rows_by_type": enrich_counts,
        "consensus": panel_info_consensus,
        "gene_lookup_url": meta.get("gene_lookup_url"),
        "warnings": warnings,
    }
    if meta.get("selection_source"):
        sel = meta["selection_source"]
        panel_info["selection_source"] = {
            "path": sel.get("path"),
            "sha256": sel.get("sha256"),
            "size_bytes": sel.get("size_bytes"),
            "n_genes": sel.get("n_genes"),
            "n_duplicates": sel.get("n_duplicates"),
            "n_empty": sel.get("n_empty"),
            "header": sel.get("header"),
            "column_index": sel.get("column_index"),
        }
    return panel_info, warnings


# ---------------------------------------------------------------------------
# Top-level generator
# ---------------------------------------------------------------------------
def generate_gene_panels(root, results_dir, *, out_dir=None, config=None,
                         config_path=None, options=None, models=None,
                         panel_ids=None, extra_panels=None,
                         annotation_path=None, go_tsv=None, interpro_tsv=None,
                         clean=True, locale=None, selection_file=None):
    """Generate gene-panel workbooks/TSVs/manifest and return (manifest, out_dir)."""
    root = Path(root).resolve()
    results_dir = Path(results_dir)
    if not results_dir.is_absolute():
        results_dir = root / results_dir
    results_dir = results_dir.resolve()
    out_dir = Path(out_dir) if out_dir is not None else results_dir / "gene_panels"
    if not out_dir.is_absolute():
        out_dir = root / out_dir
    out_dir = out_dir.resolve()
    cfg = dict(config) if isinstance(config, dict) else (
        load_config_yaml(config_path) if config_path else {}
    )
    locale = resolve_locale(cfg, explicit=locale)
    raw_options = dict(cfg.get("gene_panels") or {}) if isinstance(cfg.get("gene_panels"), dict) else {}
    if options:
        if not isinstance(options, dict):
            raise ValueError("gene_panels options must be a mapping")
        raw_options.update(options)
    if extra_panels:
        merged = dict(raw_options.get("panels") or {})
        merged.update(extra_panels)
        raw_options["panels"] = merged
    norm = normalize_gene_panels_config(raw_options)
    active_panels = norm["panels"]
    active_ids = list(active_panels)
    output_ids = list(active_ids)
    if panel_ids is not None:
        requested = [str(p) for p in panel_ids]
        unknown = [p for p in requested if p not in active_panels]
        if unknown:
            raise ValueError(
                "unknown gene panel id(s): " + ", ".join(unknown) + "; active: " + ", ".join(active_ids)
            )
        output_ids = [p for p in active_ids if p in requested]
        if not output_ids:
            raise ValueError("no gene panels selected for output")
    warnings = []

    def warn(code, message, details=None, severity="warning"):
        entry = {"code": code, "severity": severity, "message": message}
        if details:
            entry["details"] = details
        warnings.append(entry)

    selection_info = None
    if selection_file:
        selection_info = load_genes_file(selection_file)
        selection_info["source_path"] = selection_info["path"]
        selection_info["display_path"] = display_path(selection_info["path"], root)
        selection_info["path"] = selection_info["display_path"]

    models_resolved = resolve_models(results_dir, cfg, models)
    for m in models_resolved:
        m["design_formula"] = ""
        if isinstance(m.get("manifest"), dict):
            m["design_formula"] = (
                _clean_str(m["manifest"].get("design_formula_used"))
                or _clean_str(m["manifest"].get("design_formula"))
                or _clean_str((m.get("config") or {}).get("formula"))
                or ""
            )
        elif isinstance(m.get("config"), dict):
            m["design_formula"] = _clean_str(m["config"].get("formula")) or ""
    if not models_resolved:
        warn("no_models", "no configured or discovered models found")
    ann_path = find_annotation_path(root, results_dir, cfg, explicit=annotation_path)
    annotations, ann_warn = load_annotations(ann_path)
    for msg in ann_warn:
        warn("annotation_warning", msg)
    if not annotations:
        warn(
            "annotation_unavailable",
            "organism annotation table was not found; panel selection relies on "
            "GO/InterPro terms and explicit genes",
        )
    if selection_info:
        missing_sel = [
            g for g in selection_info["genes"] if g not in annotations
        ]
        if missing_sel:
            warn(
                "selection_genes_missing_from_annotation",
                (
                    f"{len(missing_sel)} selected gene ID(s) from selection file are "
                    "absent from the annotation table; kept as explicit genes with "
                    "explicit NA annotation fields: " + ", ".join(missing_sel[:10])
                ),
                details={"n_missing": len(missing_sel), "genes": missing_sel[:50]},
            )
    (gene_to_terms, _term_to_genes, term_names, _term_ns,
     gs_sources, gs_warn) = load_gene_sets(
        root, results_dir, cfg, explicit_go=go_tsv, explicit_interpro=interpro_tsv
    )
    for msg in gs_warn:
        warn("gene_sets_warning", msg)
    selected_by_panel = OrderedDict()
    for pid, panel in active_panels.items():
        selected_by_panel[pid] = select_panel_genes(panel, annotations, gene_to_terms, term_names)
    membership_by_gene = {pid: set(sel) for pid, sel in selected_by_panel.items()}
    union_genes = set()
    for s in membership_by_gene.values():
        union_genes.update(s)
    loaded_models, de_warn = load_model_de(models_resolved, results_dir, union_genes)
    for msg in de_warn:
        warn("de_input_warning", msg)
    families_info = load_families(
        results_dir, include_self_clusters=norm["include_self_clusters"]
    )
    for msg in families_info.get("warnings") or []:
        warn("gene_families_warning", msg)
    # Provenance inputs (hashes of manifests/top-level tables, not every large DE file).
    input_records = []
    if config_path:
        cp = Path(config_path)
        if cp.is_file():
            input_records.append(_source_record(root, "config", cp, note="base/effective config file"))
    plan_path = results_dir / "analysis_plan.json"
    if plan_path.is_file():
        input_records.append(_source_record(root, "analysis_plan", plan_path))
    if selection_info:
        input_records.append(_source_record(
            root, "gene_selection_file", selection_info.get("source_path"),
            note=(
                f"n_genes={selection_info['n_genes']}; "
                f"n_duplicates={selection_info['n_duplicates']}; "
                f"header={selection_info.get('header')}; "
                f"column_index={selection_info.get('column_index')}"
            ),
        ))
    if ann_path and Path(ann_path).is_file():
        input_records.append(_source_record(root, "annotation", ann_path))
    for src in gs_sources:
        input_records.append(_source_record(
            root, "gene_sets", src["path"], note=f"collection={src.get('collection')}"
        ))
    if families_info.get("manifest_path") and Path(families_info["manifest_path"]).is_file():
        input_records.append(_source_record(
            root, "gene_families_manifest", families_info["manifest_path"]
        ))
        if families_info.get("membership_path"):
            input_records.append(_source_record(
                root, "gene_families", families_info["membership_path"]
            ))
    for model in loaded_models:
        mp = model.get("manifest_path")
        if mp and Path(mp).is_file():
            input_records.append(_source_record(
                root, "modern_de_manifest", mp, model_slug=model["slug"]
            ))
        ep = results_dir / "models" / model["slug"] / "enrichplot" / "enrichplot.manifest.json"
        if ep.is_file():
            input_records.append(_source_record(
                root, "enrichplot_manifest", ep, model_slug=model["slug"]
            ))
    # Output directory is managed as a whole (stale files would fail check_results).
    if clean and out_dir.exists():
        for child in sorted(out_dir.iterdir(), key=lambda x: x.name):
            if child.is_dir():
                shutil.rmtree(child)
            else:
                child.unlink()
    out_dir.mkdir(parents=True, exist_ok=True)
    consensus_policy = _panel_consensus_policy(
        cfg, norm["padj_threshold"], norm["lfc_threshold"]
    )
    if consensus_policy.get("threshold_warning"):
        warn(
            "consensus_thresholds_ignored",
            consensus_policy["threshold_warning"],
            details={
                "thresholds_source": consensus_policy["thresholds_source"],
                "panel_padj_threshold": norm["padj_threshold"],
                "panel_lfc_threshold": norm["lfc_threshold"],
                "de_comparison_consensus_padj_cutoff": consensus_policy.get(
                    "de_comparison_consensus_padj_cutoff"
                ),
                "de_comparison_consensus_lfc_cutoff": consensus_policy.get(
                    "de_comparison_consensus_lfc_cutoff"
                ),
            },
            severity="info",
        )
    panel_options = {
        "padj_threshold": norm["padj_threshold"],
        "lfc_threshold": norm["lfc_threshold"],
        "include_self_clusters": norm["include_self_clusters"],
        "include_full_matrix": norm["include_full_matrix"],
        "max_excel_rows": norm["max_excel_rows"],
        "_results_dir": str(results_dir),
        "_consensus_policy": consensus_policy,
    }
    if selection_info:
        panel_options["_selection_source"] = selection_info
    panels_manifest = OrderedDict()
    all_files = []
    for pid in output_ids:
        panel = active_panels[pid]
        selected = selected_by_panel[pid]
        # Attach model design metadata to loaded models once.
        for lm in loaded_models:
            orig = next((m for m in models_resolved if m["slug"] == lm["slug"]), {})
            if not lm.get("design_formula"):
                lm["design_formula"] = orig.get("design_formula") or ""
        info, pwarn = _build_panel_outputs(
            root=root,
            out_dir=out_dir,
            panel=panel,
            selected=selected,
            active_panel_ids=active_ids,
            membership_by_gene=membership_by_gene,
            selected_by_panel=selected_by_panel,
            loaded_models=loaded_models,
            families_info=families_info,
            options=panel_options,
            input_records=input_records,
            base_warnings=[],
            locale=locale,
        )
        panels_manifest[pid] = info
        warnings.extend(pwarn)
        all_files.extend(panel_output_files(pid, include_workbook=True))
    # Deduplicate warnings, keep order.
    seen_w = set()
    uniq_warnings = []
    for w in warnings:
        key = (w.get("code"), w.get("message"))
        if key not in seen_w:
            seen_w.add(key)
            uniq_warnings.append(w)
    warnings = uniq_warnings
    # Update per-panel warning lists to include global warnings relevant to all panels.
    for pid in panels_manifest:
        existing = panels_manifest[pid].get("warnings") or []
        merged = list(existing)
        keys = {(w.get("code"), w.get("message")) for w in merged}
        for w in warnings:
            key = (w.get("code"), w.get("message"))
            if key not in keys and w.get("code") not in (
                "de_full_sheet_skipped_row_limit", "de_full_sheet_disabled",
            ):
                merged.append(w)
        panels_manifest[pid]["warnings"] = merged
    # Write a small README next to workbooks for scripts/users.
    readme_lines = [
        "RTrans gene panels output",
        f"Generated: {_now_iso()}",
        "",
        "Workbooks (one per panel): <panel>.xlsx",
        "TSV tables: <panel>_genes.tsv, <panel>_de_significant.tsv,",
        "  <panel>_de_full.tsv.gz, <panel>_model_summary.tsv, <panel>_enrichment.tsv,",
        "  <panel>_cross_model_top.tsv, <panel>_families.tsv, <panel>_sources.tsv",
        "",
        "Thresholds: padj < {p}; |log2FC| >= {l}; legacy consensus labels:",
        "all3=3, majority2=2, any=1, none=0 significant methods.",
        "Methods: " + ", ".join(label for _k, label, _f in METHODS) + ".",
        "General consensus_status uses de_comparison.consensus.min_methods k = "
        + str(consensus_policy["min_methods"])
        + " (enabled=" + str(bool(consensus_policy["enabled"])).lower()
        + "); statuses: robust_consensus, direction_conflict, method_disagreement,"
        + " not_significant, insufficient_methods (thresholds source: "
        + consensus_policy["thresholds_source"] + ").",
        "Consensus across methods on the same samples measures estimator sensitivity,",
        "not independent validation.",
        "Directions are relative to contrast numerator. Missing values are explicit NA.",
        "Panels are candidate filters (annotation/GO/InterPro), not function proof.",
        "",
        "Panels:",
    ]
    for pid, info in panels_manifest.items():
        readme_lines.append(
            f"- {pid}: {info['label']}; genes={info['n_genes']}; "
            f"models={info['n_models']}; DE_significant={info['n_de_significant']}; "
            f"DE_full={info['n_de_full']}; DE_full_sheet={info['de_full_sheet_included']}; "
            f"gene_lookup={info.get('gene_lookup_url')}"
        )
    if selection_info:
        readme_lines.extend([
            "",
            "Selected genes source:",
            f"- file: {selection_info['display_path']}",
            f"- n_genes={selection_info['n_genes']}; n_duplicates={selection_info['n_duplicates']}; "
            f"n_empty={selection_info['n_empty']}; header={selection_info.get('header')}; "
            f"column_index={selection_info.get('column_index')}; sha256={selection_info['sha256']}",
        ])
    readme_path = out_dir / "README.txt"
    readme_text = "\n".join(readme_lines).replace("{p}", str(norm["padj_threshold"])).replace("{l}", str(norm["lfc_threshold"])) + "\n"
    with open(readme_path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(readme_text)
    all_files.append(readme_path.name)
    file_sizes = {}
    for rel in sorted(set(all_files)):
        fp = out_dir / rel
        if fp.is_file():
            file_sizes[rel] = fp.stat().st_size
        else:
            warn("output_missing", f"expected output not found after generation: {rel}")
    locale_meta = locale_metadata(locale)
    manifest = {
        "schema_version": SCHEMA_VERSION,
        "step": STEP_NAME,
        "status": "ok",
        "locale": locale_meta["locale"],
        "locale_version": locale_meta["locale_version"],
        "locale_catalog": locale_meta["locale_catalog"],
        "localization": locale_meta,
        "status_detail": "ok",
        "created": _now_iso(),
        "organism": cfg.get("organism") if isinstance(cfg.get("organism"), dict) else {},
        "builtin_panels_version": BUILTIN_PANELS_VERSION,
        "thresholds": {
            "padj_threshold": norm["padj_threshold"],
            "lfc_threshold": norm["lfc_threshold"],
            "consensus": CONSENSUS_RULE,
            "consensus_min_methods": consensus_policy["min_methods"],
            "consensus_enabled": consensus_policy["enabled"],
            "consensus_thresholds_source": consensus_policy["thresholds_source"],
            "legacy_consensus_labels": (
                "all3=3 significant methods; majority2=2; any=1; none=0; "
                "all_available when >3 methods all significant; majority otherwise"
            ),
        },
        "consensus": consensus_policy,
        "methods": [
            {"key": key, "label": label, "output_file": filename}
            for key, label, filename in METHODS
        ],
        "options": {
            "padj_threshold": norm["padj_threshold"],
            "lfc_threshold": norm["lfc_threshold"],
            "builtin_panels": norm["builtin_panels"],
            "panel_ids": output_ids,
            "include_self_clusters": norm["include_self_clusters"],
            "include_full_matrix": norm["include_full_matrix"],
            "max_excel_rows": norm["max_excel_rows"],
            "consensus_min_methods": consensus_policy["min_methods"],
            "consensus_enabled": consensus_policy["enabled"],
        },
        "n_models": len(loaded_models),
        "models": [
            {"slug": m["slug"], "name": m["name"], "group": m.get("group"),
             "status": m.get("status"), "model_class": m.get("model_class"),
             "methods_available": m.get("methods_available")}
            for m in loaded_models
        ],
        "n_panels": len(panels_manifest),
        "panels": panels_manifest,
        "files": sorted(set(all_files)),
        "file_sizes": file_sizes,
        "inputs": {
            "annotation": display_path(ann_path, root) if ann_path else None,
            "annotation_exists": bool(ann_path and Path(ann_path).is_file()),
            "selection_file": (
                selection_info["display_path"] if selection_info else None
            ),
            "selection": (
                {
                    "file": selection_info["display_path"],
                    "sha256": selection_info["sha256"],
                    "size_bytes": selection_info["size_bytes"],
                    "n_genes": selection_info["n_genes"],
                    "n_rows": selection_info["n_rows"],
                    "n_duplicates": selection_info["n_duplicates"],
                    "n_empty": selection_info["n_empty"],
                    "header": selection_info.get("header"),
                    "column_index": selection_info.get("column_index"),
                    "genes": list(selection_info["genes"]),
                }
                if selection_info else None
            ),
            "gene_set_sources": [
                {"path": display_path(s["path"], root), "collection": s.get("collection"),
                 "n_rows": s.get("n_rows"), "n_terms": s.get("n_terms")}
                for s in gs_sources
            ],
            "families": {
                "available": bool(families_info.get("available")),
                "manifest": display_path(families_info.get("manifest_path"), root)
                if families_info.get("manifest_path") else None,
                "membership": display_path(families_info.get("membership_path"), root)
                if families_info.get("membership_path") else None,
            },
            "provenance_sources": input_records,
        },
        "links": {
            "gene_lookup_html": (
                _gene_lookup_panel_url(out_dir, results_dir, output_ids[0]).split("?")[0]
                if output_ids else None
            ),
            "panel_gene_lookup_urls": {
                pid: info.get("gene_lookup_url")
                for pid, info in panels_manifest.items()
            },
        },
        "selection": (
            {
                "file": selection_info["display_path"],
                "sha256": selection_info["sha256"],
                "n_genes": selection_info["n_genes"],
                "n_duplicates": selection_info["n_duplicates"],
                "n_empty": selection_info["n_empty"],
                "header": selection_info.get("header"),
                "column_index": selection_info.get("column_index"),
                "genes": list(selection_info["genes"]),
            }
            if selection_info else None
        ),
        "warnings": warnings,
        "fallbacks": [],
    }
    atomic_write_json(out_dir / MANIFEST_FILENAME, manifest)
    return manifest, out_dir


# ---------------------------------------------------------------------------
# CLI entry point (bin/rtrans-gene-panel)
# ---------------------------------------------------------------------------
def _cli_parser():
    ap = argparse.ArgumentParser(
        description=(
            "Build thematic RTrans gene-panel Excel workbooks + TSVs from "
            "manifest-declared DE/enrichment/gene-family results."
        )
    )
    ap.add_argument("--root", default=None, help="RTrans project root (default: repository containing this package)")
    ap.add_argument("--results", default="results", help="results directory (default: results)")
    ap.add_argument("--config", default=None, help="config.yaml (models, organism annotation/gene sets, gene_panels options)")
    ap.add_argument("--out", default=None, help="output directory (default: <results>/gene_panels)")
    ap.add_argument("--panel", action="append", default=[],
                    help="panel id to build (built-in or configured); repeatable")
    ap.add_argument("--all-builtin", action="store_true",
                    help="build all built-in panels (cell_wall, lignin, phenylpropanoid)")
    ap.add_argument("--list-builtin", action="store_true",
                    help="print built-in panel ids/labels and exit")
    ap.add_argument("--annotation", default=None, help="explicit annotation TSV path")
    ap.add_argument("--go-tsv", default=None, help="explicit GO TERM2GENE TSV (gene_id, term_id, ...)")
    ap.add_argument("--interpro-tsv", default=None, help="explicit InterPro TERM2GENE TSV")
    ap.add_argument("--annotation-regex", action="append", default=[],
                    help="ad-hoc panel annotation regex (repeatable)")
    ap.add_argument("--go-terms", default=None, help="comma-separated GO term ids for ad-hoc panel")
    ap.add_argument("--interpro-terms", default=None, help="comma-separated InterPro term ids for ad-hoc panel")
    ap.add_argument("--genes", default=None, help="comma-separated explicit gene ids for ad-hoc panel")
    ap.add_argument(
        "--genes-file", default=None,
        help=(
            "path to gene IDs file for an ad-hoc panel: gene_lookup selection TSV "
            "(gene_id column/first column), first tab column, or one ID per line"
        ),
    )
    ap.add_argument("--padj-threshold", type=float, default=None)
    ap.add_argument("--lfc-threshold", type=float, default=None)
    ap.add_argument("--include-self-clusters", action="store_true",
                    help="include diamond_self_clusters in Gene_families")
    ap.add_argument("--no-full-matrix", action="store_true",
                    help="omit DE_full Excel sheet (TSV.gz is always written)")
    ap.add_argument("--models", default=None, help="comma-separated model slugs to include")
    ap.add_argument("--locale", default=None,
                    help="UI/report language: en (default) or ru")
    return ap


def _main(argv=None):
    args = _cli_parser().parse_args(argv)
    if args.list_builtin:
        payload = [
            {
                "id": pid,
                "label": panel["label"],
                "description": panel["description"],
                "go_terms": len(panel.get("go_terms") or []),
                "interpro_terms": len(panel.get("interpro_terms") or []),
                "annotation_patterns": len(panel.get("annotation_regex") or []),
            }
            for pid, panel in BUILTIN_PANELS.items()
        ]
        print(json.dumps(payload, ensure_ascii=False, indent=2))
        return 0
    root = Path(args.root).resolve() if args.root else Path(__file__).resolve().parents[2]
    cfg = load_config_yaml(args.config) if args.config else {}
    extra_panels = {}
    adhoc_panel_id = None
    selection_info = None
    if args.genes_file:
        try:
            selection_info = load_genes_file(args.genes_file)
        except ValueError as exc:
            print(f"error: {exc}", file=sys.stderr)
            return 2
    if any([args.annotation_regex, args.go_terms, args.interpro_terms, args.genes,
            args.genes_file]):
        adhoc_panel_id = args.panel[0] if args.panel else "custom"
        explicit_genes = _as_list(args.genes)
        if selection_info:
            for gid in selection_info["genes"]:
                if gid not in explicit_genes:
                    explicit_genes.append(gid)
        extra_panels[adhoc_panel_id] = {
            "label": f"Custom panel {adhoc_panel_id}",
            "annotation_regex": args.annotation_regex or [],
            "go_terms": _as_list(args.go_terms),
            "interpro_terms": _as_list(args.interpro_terms),
            "explicit_genes": explicit_genes,
        }
    options = {}
    if args.padj_threshold is not None:
        options["padj_threshold"] = args.padj_threshold
    if args.lfc_threshold is not None:
        options["lfc_threshold"] = args.lfc_threshold
    if args.include_self_clusters:
        options["include_self_clusters"] = True
    if args.no_full_matrix:
        options["include_full_matrix"] = False
    if adhoc_panel_id:
        # Make sure the custom panel is active even if builtin_panels is empty.
        existing_panels = dict((cfg.get("gene_panels") or {}).get("panels") or {})
        existing_panels.update(extra_panels)
        options["panels"] = existing_panels
        extra_panels = None
    panel_ids = None
    if args.all_builtin:
        panel_ids = list(BUILTIN_PANELS)
        if adhoc_panel_id:
            panel_ids.append(adhoc_panel_id)
    elif args.panel:
        panel_ids = list(dict.fromkeys(args.panel))
    elif not cfg.get("gene_panels"):
        print(
            "error: specify --panel, --all-builtin, or provide a config with gene_panels panels",
            file=sys.stderr,
        )
        return 2
    models = None
    if args.models:
        wanted = set(_as_list(args.models))
        models = [m for m in (cfg.get("models") or []) if m.get("slug") in wanted]
        if not models:
            # fallback: let resolver discover all, then filter by slug
            models = None
    try:
        manifest, out_dir = generate_gene_panels(
            root=root,
            results_dir=args.results,
            out_dir=args.out,
            config=cfg or None,
            config_path=args.config,
            options=options or None,
            models=models,
            panel_ids=panel_ids,
            extra_panels=extra_panels,
            annotation_path=args.annotation,
            go_tsv=args.go_tsv,
            interpro_tsv=args.interpro_tsv,
            clean=True,
            locale=args.locale,
            selection_file=args.genes_file,
        )
    except Exception as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1
    print(json.dumps({
        "status": manifest.get("status"),
        "manifest": str(out_dir / MANIFEST_FILENAME),
        "panels": {
            pid: {
                "n_genes": info.get("n_genes"),
                "n_models": info.get("n_models"),
                "n_de_significant": info.get("n_de_significant"),
                "n_de_full": info.get("n_de_full"),
                "workbook": str(out_dir / f"{pid}.xlsx"),
            }
            for pid, info in (manifest.get("panels") or {}).items()
        },
        "warnings": len(manifest.get("warnings") or []),
    }, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(_main())

