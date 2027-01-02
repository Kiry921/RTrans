#!/usr/bin/env python3
"""Convert a legacy RTrans Excel parameter workbook into Snakemake config files.

Produces in --out-dir:
  config.yaml          - high-level workflow configuration (models, counts, steps)
  params.tsv           - flattened "Basic parameters" + "Advanced parameters"
  samples.tsv          - "Sample setup" sheet
  annotations.tsv      - "Heatmaps annotation" sheet
  wgcna_groups.tsv     - "WGCNA groups" sheet (if present)
  analyses_groups.tsv  - "Analyses groups" sheet (long format: group, model)

The legacy Excel workbook is still accepted as input by the workflow during the
hybrid migration phase (Prepare() reads custom sheets from it), but the Snakemake
DAG itself is driven by config.yaml produced here.
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import openpyxl
import pandas as pd
import yaml

_SCRIPTS_DIR = Path(__file__).resolve().parent.parent / "workflow" / "scripts"
if str(_SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPTS_DIR))
from analysis_plan import (  # noqa: E402
    PLAN_FILENAME,
    PLAN_SCHEMA_VERSION,
    build_analysis_plan,
    find_profile_key,
    load_organism_profiles,
    resolve_modern_gene_sets,
    resolve_organism_profile,
    write_analysis_plan,
)
from config_validation import file_sha256, model_list_signature  # noqa: E402
from step_registry import (  # noqa: E402
    PRESET_NAMES,
    STEP_DEFAULTS,
    TOP_LEVEL_FLAG_SPECS,
)

TRUE_VALUES = {"true", "yes", "1", "y", "t"}
FALSE_VALUES = {"false", "no", "0", "n", "f"}

# Workbook "Advanced parameters" labels mapped to legacy steps.* flags.
LEGACY_TOP_FLAG_LABELS = (
    ("de", "Perform DE analysis", True),
    ("heatmaps", "Create heatmaps", True),
    ("indetails", "Perform inDetails analysis", True),
    ("kegg_viz", "Perform KEGG pathway visualization", True),
)
LEGACY_ENRICHMENT_FLAG_LABELS = (
    ("go_classic", "Perform classic GO enrichment", True),
    ("go_trends", "Perform trends GO enrichment", True),
    ("topgo", "Perform topGO enrichment", True),
    ("kegg_classic", "Perform KEGG classic enrichment", True),
    ("kegg_trends", "Perform KEGG trends enrichment", True),
    ("reactome_classic", "Perform Reactome classic enrichment", True),
    ("reactome_trends", "Perform Reactome trends enrichment", True),
    ("disease_ontology_classic", "Perform Disease Ontology classic enrichment", True),
    ("disease_ontology_trends", "Perform Disease Ontology trends enrichment", True),
    ("wikipathways_classic", "Perform WikiPathways classic enrichment", True),
    ("disgenet_classic", "Perform DisGeNET classic enrichment", True),
    ("disgenet_trends", "Perform DisGeNET trends enrichment", True),
    ("ncg_classic", "Perform Network of Cancer Genes classic enrichment", True),
    ("ncg_trends", "Perform Network of Cancer Genes trends enrichment", True),
)
LEGACY_PROFILE_FLAG_LABELS = (
    ("go", "Create GO-centric expression profiles", False),
    ("go_enriched", "Create GO-centric expression profiles for enriched terms", False),
    ("topgo", "Create topGO-centric expression profiles", True),
    ("topgo_enriched", "Create topGO-centric expression profiles for enriched terms", False),
    ("kegg", "Create KEGG-centric expression profiles", True),
    ("reactome", "Create Reactome-centric expression profiles", True),
)
LEGACY_SUMMARY_FLAG_LABEL = ("summaries", "Create summary reports", True)
# Modern/report/global flags are non-legacy top-level registry steps; the
# converter enables them explicitly for preset-less backwards-compatible output.
CONVERTER_MODERN_FLAGS = tuple(
    spec.id for spec in TOP_LEVEL_FLAG_SPECS if spec.kind in ("modern", "report", "global")
)


def to_bool(value, default=False):
    if value is None:
        return default
    if isinstance(value, bool):
        return value
    if isinstance(value, (int, float)):
        return bool(value)
    s = str(value).strip().lower()
    if s in TRUE_VALUES:
        return True
    if s in FALSE_VALUES:
        return False
    if s in ("", "na", "none"):
        return default
    return default


def clean_text(value):
    if value is None:
        return ""
    return str(value).replace("\u00a0", " ").strip()


TRANSLIT = {
    "а": "a", "б": "b", "в": "v", "г": "g", "д": "d", "е": "e", "ё": "e",
    "ж": "zh", "з": "z", "и": "i", "й": "y", "к": "k", "л": "l", "м": "m",
    "н": "n", "о": "o", "п": "p", "р": "r", "с": "s", "т": "t", "у": "u",
    "ф": "f", "х": "h", "ц": "ts", "ч": "ch", "ш": "sh", "щ": "sch",
    "ъ": "", "ы": "y", "ь": "", "э": "e", "ю": "yu", "я": "ya",
}


def slugify(text):
    text = str(text).lower()
    text = "".join(TRANSLIT.get(ch, ch) for ch in text)
    text = re.sub(r"[^a-z0-9]+", "_", text).strip("_")
    text = re.sub(r"_+", "_", text)
    return text or "model"


def unique_slugs(names):
    seen = {}
    slugs = []
    for name in names:
        base = slugify(name)
        slug = base
        idx = 2
        while slug in seen:
            slug = f"{base}_{idx}"
            idx += 1
        seen[slug] = name
        slugs.append(slug)
    return slugs


def sheet_rows(ws):
    return [list(row) for row in ws.iter_rows(values_only=True)]


def transpose_key_value(rows):
    pairs = []
    for row in rows:
        if not row:
            continue
        key = clean_text(row[0]) if len(row) > 0 else ""
        if not key or key.startswith("#"):
            continue
        value = row[1] if len(row) > 1 else None
        # Skip description-only/header lines: rows where key is known header text
        pairs.append((key, value))
    return pairs


def read_kv_sheet(ws):
    """Read key/value sheet (Basic/Advanced parameters)."""
    return transpose_key_value(sheet_rows(ws))


def read_table_sheet(ws):
    """Read a matrix sheet the way legacy readxl code does.

    Comments: rows whose first cell starts with '#', columns whose header starts
    with '#'. Completely empty columns/rows are dropped.
    """
    rows = sheet_rows(ws)
    if not rows:
        return pd.DataFrame()
    header = [clean_text(v) if v is not None else "" for v in rows[0]]
    ncols = len(header)
    records = []
    for row in rows[1:]:
        row = list(row) + [None] * (ncols - len(row))
        first = clean_text(row[0]) if row[0] is not None else ""
        if first.startswith("#"):
            continue
        if all(v is None or clean_text(v) == "" for v in row):
            continue
        records.append(row[:ncols])
    df = pd.DataFrame(records, columns=header)
    # remove columns with empty header or commented header
    keep_cols = [c for c in df.columns if c and not c.startswith("#")]
    df = df[keep_cols]
    # drop all-empty columns
    df = df.loc[:, ~df.apply(lambda col: col.isna().all())]
    df = df.loc[~df.apply(lambda r: r.isna().all(), axis=1)]
    return df


def read_multiset_sheet(ws):
    """Read 'Analyses groups' sheet: each column is a group of model names."""
    rows = sheet_rows(ws)
    if not rows:
        return {}
    header = [clean_text(v) if v is not None else "" for v in rows[0]]
    groups = {}
    for ci, name in enumerate(header):
        if not name or name.startswith("#"):
            continue
        items = []
        for row in rows[1:]:
            if ci >= len(row):
                continue
            val = row[ci]
            if val is None:
                continue
            s = clean_text(val)
            if not s or s.startswith("#"):
                continue
            items.append(s)
        if items:
            groups[name] = items
    return groups


def find_key(pairs, *names, default=None):
    lookup = {k.lower(): v for k, v in pairs}
    for name in names:
        if name.lower() in lookup:
            return lookup[name.lower()]
    return default


def has_key(pairs, *names):
    lookup = {str(k).lower() for k, _ in pairs}
    return any(str(name).lower() in lookup for name in names)


def _excel_column_letter(index):
    """Return an Excel column letter for a zero-based index (0 -> A)."""
    n = int(index) + 1
    letters = ""
    while n > 0:
        n, rem = divmod(n - 1, 26)
        letters = chr(65 + rem) + letters
    return letters


def parse_scalar_value(value, *, sheet=None, row=None, column=None, cell=None):
    """Parse a cell value from the optional Organism sheet (YAML-ish scalars).

    Invalid YAML syntax in a cell is an explicit error with sheet/row/column/cell
    location and a concrete hint instead of a silent fallback to plain text.
    """
    if value is None:
        return None
    if isinstance(value, (bool, int, float)):
        return value
    s = str(value).strip()
    if not s:
        return None
    try:
        return yaml.safe_load(s)
    except Exception as exc:
        loc_parts = []
        if sheet:
            loc_parts.append(f"sheet={sheet!r}")
        if row is not None:
            loc_parts.append(f"row={row}")
        if column is not None:
            loc_parts.append(f"column={column!r}")
        if cell:
            loc_parts.append(f"cell={cell}")
        loc = f" [{'; '.join(loc_parts)}]" if loc_parts else ""
        raise ValueError(
            f"invalid YAML/imported cell value{loc}: {value!r} is not valid YAML "
            f"({exc}); expected a YAML scalar/list/mapping; hint: quote plain text "
            "or fix brackets/quotes/colons in the workbook cell"
        ) from exc


def nest_dotted_keys(flat):
    """Turn {'ensembl.local_path': 'x'} into {'ensembl': {'local_path': 'x'}}."""
    out = {}
    for key, value in flat.items():
        parts = [p for p in str(key).split(".") if p]
        if not parts:
            continue
        cur = out
        for part in parts[:-1]:
            nxt = cur.get(part)
            if not isinstance(nxt, dict):
                nxt = {}
                cur[part] = nxt
            cur = nxt
        cur[parts[-1]] = value
    return out


# Organism profile helpers are provided by workflow/scripts/analysis_plan.py
# (single source of truth shared with Snakemake, reports and check_results).


DESIGN_HEADER_ALIASES = {
    "model": "model", "model_name": "model", "name": "model", "slug": "model",
    "formula": "formula", "design_formula": "formula",
    "coefficient": "coefficient", "coefficient_name": "coefficient", "coef": "coefficient",
    "contrast": "contrast",
    "contrast_factor": "contrast_factor", "factor": "contrast_factor",
    "contrast_numerator": "contrast_numerator", "numerator": "contrast_numerator",
    "contrast_denominator": "contrast_denominator", "denominator": "contrast_denominator",
    "reference_levels": "reference_levels", "reference_level": "reference_levels",
    "reference": "reference_levels",
    "paired": "paired", "paired_model": "paired",
}


def parse_bool_cell(value, label, *, sheet=None, row=None, column=None, cell=None):
    s = clean_text(value)
    if not s:
        return None
    low = s.lower()
    if low in TRUE_VALUES:
        return True
    if low in FALSE_VALUES:
        return False
    loc_parts = []
    if sheet:
        loc_parts.append(f"sheet={sheet!r}")
    if row is not None:
        loc_parts.append(f"row={row}")
    if column is not None:
        loc_parts.append(f"column={column!r}")
    if cell:
        loc_parts.append(f"cell={cell}")
    loc = f" [{'; '.join(loc_parts)}]" if loc_parts else ""
    allowed = sorted(TRUE_VALUES | FALSE_VALUES)
    raise ValueError(
        f"{label}{loc}: expected boolean true/false (got {value!r}); "
        f"expected one of {allowed}; hint: use true/false (or yes/no, 1/0) "
        "in the workbook cell or leave it blank"
    )


def read_paired_config(basic_pairs, sample_columns):
    """Optional paired/repeated-measures config from Basic parameters.

    Recognised keys (case-insensitive): `paired subject column`,
    `paired condition column`, `paired design`, `paired subject effect`.
    Returns None when no paired options are configured.
    """
    subject_col = clean_text(find_key(
        basic_pairs, "paired subject column", "paired.subject_column",
        "paired.subject.column", default=""))
    cond_col = clean_text(find_key(
        basic_pairs, "paired condition column", "paired.condition_column",
        "paired.condition.column", default=""))
    design_val = clean_text(find_key(
        basic_pairs, "paired design", "paired.design", default=""))
    effect_val = clean_text(find_key(
        basic_pairs, "paired subject effect", "paired.subject_effect", default=""))
    if not subject_col:
        if cond_col or design_val or effect_val:
            raise ValueError(
                "Paired options require 'paired subject column' "
                "(paired.subject_column) in Basic parameters"
            )
        return None
    cols = [str(c) for c in sample_columns]
    if subject_col not in cols:
        raise ValueError(
            f"paired subject column {subject_col!r} not found in Sample setup "
            f"columns: {cols}"
        )
    out = {"subject_column": subject_col}
    if cond_col:
        if cond_col not in cols:
            raise ValueError(
                f"paired condition column {cond_col!r} not found in Sample setup "
                f"columns: {cols}"
            )
        out["condition_column"] = cond_col
    if design_val:
        d = design_val.lower()
        if d not in ("auto", "paired", "repeated_measures"):
            raise ValueError(
                "paired design must be one of auto, paired, repeated_measures "
                f"(got {design_val!r})"
            )
        out["design"] = d
    if effect_val:
        e = effect_val.lower()
        if e != "fixed":
            raise ValueError(
                "paired subject effect must be 'fixed'; random/correlated "
                "blocking effects are not supported"
            )
        out["subject_effect"] = e
    return out


def _norm_header(value):
    return re.sub(r"[^a-z0-9]+", "_", clean_text(value).lower()).strip("_")


def parse_reference_levels_value(text, model_name=""):
    """Parse 'Predictor=level; Predictor2=level2' or a YAML/JSON mapping."""
    s = clean_text(text)
    if not s:
        return None
    if s.startswith("{"):
        try:
            obj = yaml.safe_load(s)
        except Exception as exc:
            raise ValueError(f"Model design ({model_name}): invalid reference_levels mapping: {exc}")
        if not isinstance(obj, dict) or not obj:
            raise ValueError(f"Model design ({model_name}): reference_levels must be a non-empty mapping")
        out = {}
        for key, value in obj.items():
            kk = clean_text(key)
            vv = clean_text(value)
            if not kk or not vv:
                raise ValueError(f"Model design ({model_name}): empty predictor/level in reference_levels")
            out[kk] = vv
        return out
    out = {}
    for part in re.split(r"[;\n]+", s):
        part = part.strip()
        if not part:
            continue
        if "=" not in part:
            raise ValueError(
                f"Model design ({model_name}): reference_levels must look like "
                f"'Predictor=level; Predictor2=level2' (got {part!r})"
            )
        key, value = part.split("=", 1)
        key = clean_text(key)
        value = clean_text(value)
        if not key or not value:
            raise ValueError(f"Model design ({model_name}): empty predictor/level in reference_levels")
        out[key] = value
    return out or None


def parse_contrast_value(text, model_name=""):
    """Parse contrast as YAML/JSON mapping {factor, numerator, denominator} or 3-item list."""
    s = clean_text(text)
    if not s:
        return None
    try:
        obj = yaml.safe_load(s)
    except Exception as exc:
        raise ValueError(f"Model design ({model_name}): invalid contrast specification: {exc}")
    if isinstance(obj, dict):
        if set(obj.keys()) != {"factor", "numerator", "denominator"}:
            raise ValueError(
                f"Model design ({model_name}): contrast mapping must have exactly keys "
                "factor, numerator, denominator"
            )
        out = {k: clean_text(obj[k]) for k in ("factor", "numerator", "denominator")}
    elif isinstance(obj, (list, tuple)) and len(obj) == 3:
        out = {
            "factor": clean_text(obj[0]),
            "numerator": clean_text(obj[1]),
            "denominator": clean_text(obj[2]),
        }
    else:
        raise ValueError(
            f"Model design ({model_name}): contrast must be a mapping "
            f"{{factor, numerator, denominator}} or a 3-item list (got {s!r})"
        )
    if not all(out.values()):
        raise ValueError(f"Model design ({model_name}): contrast factor/numerator/denominator must be non-empty")
    return out


def read_model_design_sheet(wb, models, slugs):
    """Optional sheet 'Model design': explicit formula/coefficient/contrast/reference_levels.

    Columns (case/space/underscore-insensitive):
      model | formula | coefficient | contrast |
      contrast_factor, contrast_numerator, contrast_denominator |
      reference_levels
    Rows whose first cell starts with '#' are comments.
    """
    if "Model design" not in wb.sheetnames:
        return {}
    ws = wb["Model design"]
    rows = [list(r) for r in ws.iter_rows(values_only=True)]
    header_map = {}
    header = None
    records = []
    for row_number, raw in enumerate(rows, start=1):
        vals = [clean_text(v) for v in raw]
        if not any(vals):
            continue
        if vals[0].startswith("#"):
            continue
        if header is None:
            header = vals
            for idx, h in enumerate(header):
                canon = DESIGN_HEADER_ALIASES.get(_norm_header(h))
                if canon:
                    if canon in header_map:
                        raise ValueError(
                            f"Model design: duplicate column for {canon!r} "
                            f"[sheet='Model design'; row={row_number}; "
                            f"column={_excel_column_letter(idx)!r}]; "
                            "hint: keep a single column for each model design field"
                        )
                    header_map[canon] = idx
            if "model" not in header_map:
                raise ValueError(
                    "Model design sheet must contain a 'model' (or 'model name') column "
                    f"[sheet='Model design'; row={row_number}]; hint: add a header column "
                    "'model' naming the configured model"
                )
            continue
        rec = {canon: (vals[idx] if idx < len(vals) else "") for canon, idx in header_map.items()}
        rec["model"] = clean_text(rec.get("model", ""))
        if rec["model"]:
            records.append((rec, row_number))

    slug_to_name = {str(s): str(n) for n, s in zip(models, slugs)}
    name_set = {str(n) for n in models}
    out = {}
    for rec, row_number in records:
        ref = rec["model"]
        model_col = header_map.get("model", 0)
        model_cell = f"{_excel_column_letter(model_col)}{row_number}"
        if ref in name_set:
            name = ref
        elif ref in slug_to_name:
            name = slug_to_name[ref]
        else:
            raise ValueError(
                f"Model design: model {ref!r} is not in the configured model list "
                f"[sheet='Model design'; row={row_number}; column='model'; "
                f"cell={model_cell}] (got {ref!r}); expected one of configured models: "
                f"{', '.join(str(n) for n in models)}; hint: use an exact model name or slug "
                "from models[].name/models[].slug in config.yaml"
            )
        if name in out:
            raise ValueError(
                f"Model design: duplicate rows for model {name!r} "
                f"[sheet='Model design'; row={row_number}; column='model'; cell={model_cell}]; "
                "hint: keep one row per model in the Model design sheet"
            )
        entry = {}
        formula = clean_text(rec.get("formula", ""))
        if formula:
            entry["formula"] = formula
        coefficient = clean_text(rec.get("coefficient", ""))
        contrast_text = clean_text(rec.get("contrast", ""))
        cf = clean_text(rec.get("contrast_factor", ""))
        cn = clean_text(rec.get("contrast_numerator", ""))
        cd = clean_text(rec.get("contrast_denominator", ""))
        contrast = None
        if contrast_text:
            if cf or cn or cd:
                raise ValueError(
                    f"Model design ({name}): use either 'contrast' or "
                    "contrast_factor/contrast_numerator/contrast_denominator columns, not both"
                )
            contrast = parse_contrast_value(contrast_text, name)
        elif cf or cn or cd:
            if not (cf and cn and cd):
                raise ValueError(
                    f"Model design ({name}): contrast_factor, contrast_numerator and "
                    "contrast_denominator must be filled together"
                )
            contrast = {"factor": cf, "numerator": cn, "denominator": cd}
        if coefficient and contrast is not None:
            raise ValueError(f"Model design ({name}): specify either coefficient or contrast, not both")
        if coefficient:
            entry["coefficient"] = coefficient
        if contrast is not None:
            entry["contrast"] = contrast
        refs = parse_reference_levels_value(rec.get("reference_levels", ""), name)
        if refs:
            entry["reference_levels"] = refs
        paired_text = clean_text(rec.get("paired", ""))
        if paired_text:
            paired_col = header_map.get("paired")
            paired_cell = (
                f"{_excel_column_letter(paired_col)}{row_number}"
                if paired_col is not None else None
            )
            entry["paired"] = parse_bool_cell(
                paired_text,
                f"Model design ({name}): paired",
                sheet="Model design",
                row=row_number,
                column="paired",
                cell=paired_cell,
            )
        if entry:
            out[name] = entry
    return out


def read_organism_sheet(wb):
    """Optional sheet 'Organism' with key/value profile overrides (dotted keys)."""
    if "Organism" not in wb.sheetnames:
        return {}, {}
    ws = wb["Organism"]
    flat = {}
    for row_number, row in enumerate(ws.iter_rows(values_only=True), start=1):
        if not row or row[0] is None:
            continue
        key = clean_text(row[0])
        if not key or key.startswith("#"):
            continue
        if key.lower() in ("parameter", "key", "option"):
            continue
        val = parse_scalar_value(
            row[1] if len(row) > 1 else None,
            sheet="Organism",
            row=row_number,
            column="B",
            cell=f"B{row_number}",
        )
        if val is not None:
            flat[key] = val
    meta_keys = {"profile", "extends"}
    top = {k: v for k, v in flat.items() if k in meta_keys}
    nested_input = {k: v for k, v in flat.items() if k not in meta_keys}
    return top, nest_dotted_keys(nested_input)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("xlsx", type=Path, help="RTrans.parameters.xlsx workbook")
    ap.add_argument("--out-dir", type=Path, default=Path("config"))
    ap.add_argument("--species", default=None, help="Override species")
    ap.add_argument("--organism", default=None,
                    help="Organism profile key/alias from workflow/organisms.yaml "
                         "(defaults to the species value; e.g. human, mouse, arabidopsis, "
                         "medicago, linum, amaranthus, aspergillus, yeast)")
    ap.add_argument("--counts-dir", default=None, help="Override counts dir")
    ap.add_argument("--results-dir", default=None, help="Override results dir")
    ap.add_argument("--rel-paths", action="store_true",
                    help="Write paths in config relative to project root (default)")
    ap.add_argument("--preset", choices=PRESET_NAMES, default=None,
                    help="Write `preset: <name>` expanded from step_registry and "
                         "emit only explicit workbook step overrides "
                         "(explicit steps.* flags remain authoritative)")
    args = ap.parse_args()

    wb = openpyxl.load_workbook(args.xlsx, data_only=True)
    out = args.out_dir
    out.mkdir(parents=True, exist_ok=True)
    # Config paths for files written next to config.yaml: keep the familiar
    # "config/..." form when --out-dir config is used, otherwise write paths
    # relative to the current directory (or absolute if outside).
    out_abs = out.resolve()
    try:
        out_rel = out_abs.relative_to(Path.cwd().resolve()).as_posix()
    except ValueError:
        out_rel = str(out_abs).replace("\\", "/")
    if out_rel in ("", "."):
        out_rel = ""

    # --- parameters -------------------------------------------------------
    basic = read_kv_sheet(wb["Basic parameters"]) if "Basic parameters" in wb.sheetnames else []
    advanced = read_kv_sheet(wb["Advanced parameters"]) if "Advanced parameters" in wb.sheetnames else []
    if not basic and "Parameters" in wb.sheetnames:
        basic = read_kv_sheet(wb["Parameters"])

    params_rows = []
    for source, pairs in (("basic", basic), ("advanced", advanced)):
        for key, value in pairs:
            params_rows.append({"source": source, "variable": key, "value": "" if value is None else str(value).strip()})
    pd.DataFrame(params_rows, columns=["source", "variable", "value"]).to_csv(
        out / "params.tsv", sep="\t", index=False)

    basic_pairs = basic
    adv_pairs = advanced

    species = args.species or clean_text(find_key(basic_pairs, "Species", default="human"))
    counts_dir = args.counts_dir or clean_text(find_key(basic_pairs, "counts dir", default="counts_data"))
    counts_suffix = clean_text(find_key(basic_pairs, "counts suffix", default=".txt"))
    counts_table = clean_text(find_key(basic_pairs, "read counts table", default=""))
    results_dir = args.results_dir or clean_text(find_key(basic_pairs, "results dir", default="results"))
    if results_dir in ("", "."):
        results_dir = "results"
    models_raw = clean_text(find_key(basic_pairs, "Models to Test", default="{auto}"))

    # --- sample setup -----------------------------------------------------
    samples = read_table_sheet(wb["Sample setup"]) if "Sample setup" in wb.sheetnames else pd.DataFrame()
    samples.to_csv(out / "samples.tsv", sep="\t", index=False)
    try:
        paired_cfg = read_paired_config(basic_pairs, list(samples.columns))
    except ValueError as exc:
        sys.exit(f"error: {args.xlsx}: {exc}")

    annotations = pd.DataFrame()
    if "Heatmaps annotation" in wb.sheetnames:
        annotations = read_table_sheet(wb["Heatmaps annotation"])
        annotations.to_csv(out / "annotations.tsv", sep="\t", index=False)

    wgcna_df = pd.DataFrame()
    wgcna_groups_path = None
    if "WGCNA groups" in wb.sheetnames:
        wgcna_df = read_table_sheet(wb["WGCNA groups"])
        if not wgcna_df.empty:
            wgcna_df.to_csv(out / "wgcna_groups.tsv", sep="\t", index=False)
            wgcna_groups_path = f"{out_rel}/wgcna_groups.tsv" if out_rel else "wgcna_groups.tsv"

    analyses_groups = {}
    if "Analyses groups" in wb.sheetnames:
        analyses_groups = read_multiset_sheet(wb["Analyses groups"])
        long_rows = [{"group": g, "model": m} for g, ms in analyses_groups.items() for m in ms]
        pd.DataFrame(long_rows, columns=["group", "model"]).to_csv(
            out / "analyses_groups.tsv", sep="\t", index=False)

    # --- resolve organism profile (new organisms / custom genomes) -----------
    repo_root = Path(__file__).resolve().parent.parent
    profiles = load_organism_profiles(repo_root)
    try:
        organism_top, organism_overrides = read_organism_sheet(wb)
    except ValueError as exc:
        sys.exit(f"error: {args.xlsx}: {exc}")
    explicit_profile = args.organism or organism_top.get("profile") or organism_top.get("extends")
    if explicit_profile is not None:
        explicit_profile = str(explicit_profile).strip() or None
    requested = explicit_profile or species
    matched_key = find_profile_key(profiles, requested)
    known = ", ".join(sorted(profiles))
    if explicit_profile and not matched_key:
        sys.exit(f"error: explicit organism profile {explicit_profile!r} is not defined in "
                 f"workflow/organisms.yaml. Known profiles: {known}")
    if not matched_key:
        sys.exit(f"error: cannot resolve organism profile for species {species!r}. "
                 f"Pass --organism <profile> or add an 'Organism' sheet with `profile` "
                 f"(for a new genome: profile=custom + annotation overrides). Known profiles: {known}")
    profile_key = matched_key
    if organism_overrides:
        organism_config = {"profile": profile_key}
        organism_config.update(organism_overrides)
    else:
        organism_config = profile_key
    try:
        profile = resolve_organism_profile(
            {"species": species, "organism": organism_config}, repo_root
        )
    except ValueError as exc:
        sys.exit(f"error: {exc}")
    profile_key = profile.get("profile_key") or profile_key
    legacy_enabled = bool(profile.get("legacy", True))

    # --- resolve model list -------------------------------------------------
    predictors = [c for c in samples.columns if c not in ("Sample names", "File names", "")]
    vs_predictors = [c for c in predictors if "_vs_" in c]
    if models_raw in ("{auto}", "auto", ""):
        # New-organism sheets commonly contain metadata/QC columns next to
        # contrast indicator columns.  When any column name contains "_vs_",
        # auto-selection uses only those analysis columns; legacy sheets
        # without "_vs_" keep the old behaviour (all predictor columns).
        if vs_predictors:
            selection_mode = "auto_vs"
            models = list(vs_predictors)
            skipped = [c for c in predictors if c not in vs_predictors]
            print(f"info: auto models: using {len(vs_predictors)} columns containing '_vs_'; "
                  f"non-analysis columns excluded: {skipped}", file=sys.stderr)
        else:
            selection_mode = "auto_all"
            models = list(predictors)
    else:
        selection_mode = "explicit"
        models = []
        # legacy accepts comma/semicolon separated lists and quoted model strings
        for part in re.split(r"[;,]", models_raw):
            part = part.strip().strip('"').strip()
            if part:
                models.append(part)
        for m in models:
            if m not in predictors:
                print(f"warning: model {m!r} is not a predictor column in Sample setup", file=sys.stderr)
    # models from analyses groups are appended only if present as columns
    for grp, ms in analyses_groups.items():
        for m in ms:
            if m in predictors and m not in models:
                models.append(m)
    models = list(dict.fromkeys(models))
    selected_predictors = [m for m in models if m in predictors]
    excluded_predictors = [c for c in predictors if c not in selected_predictors]
    model_selection = {
        "mode": selection_mode,
        "selected": selected_predictors,
        "excluded": excluded_predictors,
    }
    if selection_mode == "auto_vs":
        print(f"info: auto models selected predictors: {selected_predictors}; "
              f"excluded predictors: {excluded_predictors}", file=sys.stderr)
    slugs = unique_slugs(models)

    # --- optional model design sheet (explicit formula/coefficient/contrast) ---
    try:
        model_design = read_model_design_sheet(wb, models, slugs)
    except ValueError as exc:
        sys.exit(f"error: {args.xlsx}: {exc}")

    # --- step flags (derived from Advanced parameters) ---------------------
    def flag(name, default=True):
        return to_bool(find_key(adv_pairs, name, default=default), default)

    def explicit_legacy_step_overrides():
        """Legacy flags explicitly present in the workbook Advanced sheet."""
        overrides = {}
        for key, label, default in LEGACY_TOP_FLAG_LABELS:
            if has_key(adv_pairs, label):
                overrides[key] = flag(label, default)
        enrichment = {}
        for key, label, default in LEGACY_ENRICHMENT_FLAG_LABELS:
            if has_key(adv_pairs, label):
                enrichment[key] = flag(label, default)
        if enrichment:
            overrides["enrichment"] = enrichment
        profiles = {}
        for key, label, default in LEGACY_PROFILE_FLAG_LABELS:
            if has_key(adv_pairs, label):
                profiles[key] = flag(label, default)
        if profiles:
            overrides["expression_profiles"] = profiles
        key, label, default = LEGACY_SUMMARY_FLAG_LABEL
        if has_key(adv_pairs, label):
            overrides[key] = flag(label, default)
        return overrides

    if args.preset:
        # A named preset expands from step_registry; only workbook flags that
        # are explicitly present remain as authoritative per-step overrides.
        steps = {}
        if legacy_enabled:
            steps.update(explicit_legacy_step_overrides())
        if not wgcna_df.empty:
            steps["wgcna"] = True
    elif legacy_enabled:
        steps = {"prepare": True}
        for key, label, default in LEGACY_TOP_FLAG_LABELS:
            steps[key] = flag(label, default)
        steps["enrichment"] = {
            key: flag(label, default)
            for key, label, default in LEGACY_ENRICHMENT_FLAG_LABELS
        }
        steps["expression_profiles"] = {
            key: flag(label, default)
            for key, label, default in LEGACY_PROFILE_FLAG_LABELS
        }
        key, label, default = LEGACY_SUMMARY_FLAG_LABEL
        steps[key] = flag(label, default)
        steps["wgcna"] = not wgcna_df.empty
        for key in CONVERTER_MODERN_FLAGS:
            steps[key] = STEP_DEFAULTS.get(key, True)
    else:
        # New organism profiles (plants/fungi/yeast/custom) use only the modern
        # Snakemake stack; legacy RTrans steps are not applicable.  WGCNA works
        # for any organism when the workbook has a "WGCNA groups" sheet.
        steps = {
            "prepare": False,
            "de": False,
            "heatmaps": False,
            "indetails": False,
            "kegg_viz": False,
            "enrichment": {},
            "expression_profiles": {},
            "summaries": False,
            "wgcna": not wgcna_df.empty,
        }
        for key in CONVERTER_MODERN_FLAGS:
            steps[key] = STEP_DEFAULTS.get(key, True)

    # Gene set collections via the shared analysis_plan resolver: MSigDB
    # Hallmark for legacy animal profiles, profile collections otherwise.
    if legacy_enabled and bool(profile.get("msigdb", True)):
        requested_gene_sets = ["H"]
    else:
        raw_gs = profile.get("gene_sets", []) or []
        if isinstance(raw_gs, str):
            raw_gs = [g.strip() for g in raw_gs.split(",") if g.strip()]
        requested_gene_sets = [str(g) for g in raw_gs]
    gene_sets = resolve_modern_gene_sets(
        {"modern_de": {"gene_sets": requested_gene_sets}}, profile
    )

    if not legacy_enabled and profile_key == "custom":
        has_custom_source = bool(
            isinstance(organism_config, dict) and (
                organism_config.get("ensembl") or organism_config.get("annotation_tsv") or
                organism_config.get("annotation_table")
            )
        )
        if not has_custom_source:
            print("warning: organism profile 'custom' has no annotation source overrides; "
                  "add an 'Organism' sheet with ensembl.local_path / annotation_tsv "
                  "(see examples/RTrans.parameters.organisms.xlsx)", file=sys.stderr)

    samples_cfg_path = f"{out_rel}/samples.tsv" if out_rel else "samples.tsv"
    params_cfg_path = f"{out_rel}/params.tsv" if out_rel else "params.tsv"
    annotations_cfg_path = (f"{out_rel}/annotations.tsv" if out_rel else "annotations.tsv") if not annotations.empty else None
    analyses_groups_cfg_path = (f"{out_rel}/analyses_groups.tsv" if out_rel else "analyses_groups.tsv") if analyses_groups else None

    # Consistency metadata: allows Snakefile/check_config to detect drift when
    # the Excel workbook or generated TSV tables are edited after conversion.
    consistency_files = {
        "samples": {"path": samples_cfg_path,
                    "sha256": file_sha256(out / "samples.tsv", normalize_newlines=True)},
        "params": {"path": params_cfg_path,
                   "sha256": file_sha256(out / "params.tsv", normalize_newlines=True)},
    }
    if annotations_cfg_path:
        consistency_files["annotations"] = {
            "path": annotations_cfg_path,
            "sha256": file_sha256(out / "annotations.tsv", normalize_newlines=True)}
    if analyses_groups_cfg_path:
        consistency_files["analyses_groups"] = {
            "path": analyses_groups_cfg_path,
            "sha256": file_sha256(out / "analyses_groups.tsv", normalize_newlines=True)}
    if wgcna_groups_path:
        consistency_files["wgcna_groups"] = {
            "path": wgcna_groups_path,
            "sha256": file_sha256(out / "wgcna_groups.tsv", normalize_newlines=True)}
    model_entries = []
    for n, s in zip(models, slugs):
        entry = {"name": n, "slug": s}
        entry.update(model_design.get(n, {}))
        model_entries.append(entry)
    try:
        xlsx_cfg_path = args.xlsx.resolve().relative_to(repo_root.resolve()).as_posix()
    except ValueError:
        xlsx_cfg_path = str(args.xlsx.resolve()).replace("\\", "/")
    consistency = {
        "converter": "rtrans-params-to-yaml.py",
        "parameters_file_sha256": file_sha256(args.xlsx),
        "models_sha256": model_list_signature(model_entries),
        "model_selection": model_selection,
        "files": consistency_files,
    }

    config = {
        "species": species,
        "organism": organism_config,
        "results_dir": results_dir,
        "parameters_file": xlsx_cfg_path,
        "counts": {
            "dir": counts_dir,
            "suffix": counts_suffix,
            "table": counts_table or None,
            "fractional_policy": "reject",
            "cache": "auto",
            "cache_auto_max_bytes": 1048576,
        },
        "samples": samples_cfg_path,
        "annotations": annotations_cfg_path,
        "wgcna_groups": wgcna_groups_path,
        "analyses_groups": analyses_groups_cfg_path,
        "models": model_entries,
        **({"paired": paired_cfg} if paired_cfg else {}),
        **({"preset": args.preset} if args.preset else {}),
        "steps": steps,
        "modern_de": {
            "features": ["deseq2", "limma_voom", "limma_trend", "fgsea", "ssgsea", "gsva", "plots"],
            "gene_sets": gene_sets,
        },
        "cross_model": {
            "padj_threshold": 0.05,
            "lfc_threshold": 1.0,
            "top_genes": 50,
            "max_intersections": 20,
            "min_common_genes": 10,
            "similarity_method": "spearman",
            "cluster_correlation_threshold": 0.5,
            "gene_cluster_k": 4,
        },
        "dashboard": {
            "padj_threshold": 0.05,
            "lfc_threshold": 1.0,
            "max_volcano_points": 1500,
            "max_heatmap_genes": 40,
            "max_geneset_heatmap_rows": 40,
            "max_table_rows": 3000,
        },
        "gene_families": {
            "sources": "auto",
            "refresh": False,
        },
        "overview": {
            "padj_threshold": 0.05,
            "lfc_threshold": 1.0,
            "min_models": 2,
            "max_gene_findings": 200,
            "max_family_findings": 100,
            "max_qc_findings": 200,
            "max_families_embedded": 2000,
            "max_family_members_embedded": 50000,
        },
        "de_excel": {
            "top_n": [5000, 1000, 100, 50],
            "padj_threshold": 0.05,
            "lfc_threshold": 1.0,
            "max_genes": None,
            "max_models": None,
        },
        "wikipathways": {
            "gmt_file": "resources/wikipathways/wikipathways-current.gmt",
        },
        "resources": {
            "de_threads": 1,
            "enrichment_threads": 1,
            "wgcna_threads": 4,
        },
        "consistency": consistency,
    }

    # Build the shared analysis plan for the generated config (single source
    # of truth for flags/dependencies/expected outputs) and write a conversion
    # snapshot next to config.yaml; Snakemake exports the effective runtime
    # plan to <results_dir>/analysis_plan.json.
    try:
        analysis_plan = build_analysis_plan(config, repo_root)
    except ValueError as exc:
        sys.exit(f"error: {exc}")

    with open(out / "config.yaml", "w", encoding="utf-8") as fh:
        fh.write("# Generated by bin/rtrans-params-to-yaml.py from "
                 f"{args.xlsx.as_posix()}\n")
        fh.write("# Model design fields (formula/coefficient/contrast/reference_levels) and\n")
        fh.write("# workflow options may be edited here; if the Excel workbook or generated TSV\n")
        fh.write("# tables change, re-run the converter (see `consistency` below).\n")
        yaml.safe_dump(config, fh, sort_keys=False, allow_unicode=True)
    write_analysis_plan(out / PLAN_FILENAME, analysis_plan)

    print(f"Wrote {out / 'config.yaml'} ({len(models)} models)")
    if args.preset:
        print(
            f"Applied step preset: {args.preset} "
            "(explicit workbook Advanced-parameter/WGCNA flags override the preset)"
        )
    print(f"Wrote {out / PLAN_FILENAME} (analysis_plan schema v{PLAN_SCHEMA_VERSION})")
    print(f"Wrote {out / 'params.tsv'} ({len(params_rows)} rows)")
    print(f"Wrote {out / 'samples.tsv'} ({len(samples)} samples)")
    if wgcna_groups_path:
        print(f"Wrote {out / 'wgcna_groups.tsv'} ({len(wgcna_df)} samples)")


if __name__ == "__main__":
    main()
