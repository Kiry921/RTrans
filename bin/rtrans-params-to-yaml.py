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
from config_validation import file_sha256, model_list_signature

TRUE_VALUES = {"true", "yes", "1", "y", "t"}
FALSE_VALUES = {"false", "no", "0", "n", "f"}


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


def parse_scalar_value(value):
    """Parse a cell value from the optional Organism sheet (YAML-ish scalars)."""
    if value is None:
        return None
    if isinstance(value, (bool, int, float)):
        return value
    s = str(value).strip()
    if not s:
        return None
    try:
        return yaml.safe_load(s)
    except Exception:
        return s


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


def deep_merge_dict(base, override):
    if override is None:
        return base
    if base is None:
        return override
    if isinstance(base, dict) and isinstance(override, dict):
        out = dict(base)
        for k, v in override.items():
            out[k] = deep_merge_dict(out.get(k), v) if k in out else v
        return out
    return override


def load_organism_profiles():
    pf = Path(__file__).resolve().parent.parent / "workflow" / "organisms.yaml"
    if not pf.exists():
        return {}
    data = yaml.safe_load(pf.read_text(encoding="utf-8")) or {}
    return data.get("profiles", data)


def find_profile_key(profiles, key):
    if not key:
        return None
    k = str(key).strip().lower()
    if k in profiles:
        return k
    for name, prof in profiles.items():
        aliases = [name] + [str(a) for a in (prof.get("aliases") or [])]
        if k in [a.strip().lower() for a in aliases]:
            return name
    for name, prof in profiles.items():
        if str(prof.get("code", "")).strip().lower() == k:
            return name
    return None


def read_organism_sheet(wb):
    """Optional sheet 'Organism' with key/value profile overrides (dotted keys)."""
    if "Organism" not in wb.sheetnames:
        return {}, {}
    ws = wb["Organism"]
    flat = {}
    for row in ws.iter_rows(values_only=True):
        if not row or row[0] is None:
            continue
        key = clean_text(row[0])
        if not key or key.startswith("#"):
            continue
        if key.lower() in ("parameter", "key", "option"):
            continue
        val = parse_scalar_value(row[1] if len(row) > 1 else None)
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
    profiles = load_organism_profiles()
    organism_top, organism_overrides = read_organism_sheet(wb)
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
    profile = deep_merge_dict(profiles.get(matched_key, {}), organism_overrides)
    if organism_overrides:
        organism_config = {"profile": profile_key}
        organism_config.update(organism_overrides)
    else:
        organism_config = profile_key
    legacy_enabled = bool(profile.get("legacy", True)) if profile else True

    # --- resolve model list -------------------------------------------------
    predictors = [c for c in samples.columns if c not in ("Sample names", "File names", "")]
    vs_predictors = [c for c in predictors if "_vs_" in c]
    if models_raw in ("{auto}", "auto", ""):
        # New-organism sheets commonly contain metadata/QC columns next to
        # contrast indicator columns.  When any column name contains "_vs_",
        # auto-selection uses only those analysis columns; legacy sheets
        # without "_vs_" keep the old behaviour (all predictor columns).
        if vs_predictors:
            models = list(vs_predictors)
            skipped = [c for c in predictors if c not in vs_predictors]
            print(f"info: auto models: using {len(vs_predictors)} columns containing '_vs_'; "
                  f"non-analysis columns excluded: {skipped}", file=sys.stderr)
        else:
            models = list(predictors)
    else:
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
    slugs = unique_slugs(models)

    # --- step flags (derived from Advanced parameters) ---------------------
    def flag(name, default=True):
        return to_bool(find_key(adv_pairs, name, default=default), default)

    if legacy_enabled:
        steps = {
            "prepare": True,
            "de": flag("Perform DE analysis", True),
            "heatmaps": flag("Create heatmaps", True),
            "indetails": flag("Perform inDetails analysis", True),
            "kegg_viz": flag("Perform KEGG pathway visualization", True),
            "enrichment": {
                "go_classic": flag("Perform classic GO enrichment", True),
                "go_trends": flag("Perform trends GO enrichment", True),
                "topgo": flag("Perform topGO enrichment", True),
                "kegg_classic": flag("Perform KEGG classic enrichment", True),
                "kegg_trends": flag("Perform KEGG trends enrichment", True),
                "reactome_classic": flag("Perform Reactome classic enrichment", True),
                "reactome_trends": flag("Perform Reactome trends enrichment", True),
                "disease_ontology_classic": flag("Perform Disease Ontology classic enrichment", True),
                "disease_ontology_trends": flag("Perform Disease Ontology trends enrichment", True),
                "wikipathways_classic": flag("Perform WikiPathways classic enrichment", True),
                "disgenet_classic": flag("Perform DisGeNET classic enrichment", True),
                "disgenet_trends": flag("Perform DisGeNET trends enrichment", True),
                "ncg_classic": flag("Perform Network of Cancer Genes classic enrichment", True),
                "ncg_trends": flag("Perform Network of Cancer Genes trends enrichment", True),
            },
            "expression_profiles": {
                "go": flag("Create GO-centric expression profiles", False),
                "go_enriched": flag("Create GO-centric expression profiles for enriched terms", False),
                "topgo": flag("Create topGO-centric expression profiles", True),
                "topgo_enriched": flag("Create topGO-centric expression profiles for enriched terms", False),
                "kegg": flag("Create KEGG-centric expression profiles", True),
                "reactome": flag("Create Reactome-centric expression profiles", True),
            },
            "summaries": flag("Create summary reports", True),
            "wgcna": not wgcna_df.empty,
            "modern_de": True,
            "enrichplot_viz": True,
            "reports": True,
        }
    else:
        # New organism profiles (plants/fungi/yeast/custom) use only the modern
        # Snakemake stack; legacy RTrans steps are not applicable.
        steps = {
            "prepare": False,
            "de": False,
            "heatmaps": False,
            "indetails": False,
            "kegg_viz": False,
            "enrichment": {},
            "expression_profiles": {},
            "summaries": False,
            "wgcna": False,
            "modern_de": True,
            "enrichplot_viz": True,
            "reports": True,
        }

    # Gene set collections: MSigDB Hallmark for legacy animal profiles,
    # organism profile collections for plants/fungi/yeast/custom profiles.
    if legacy_enabled and bool(profile.get("msigdb", True)):
        gene_sets = ["H"]
    else:
        raw_gs = profile.get("gene_sets", []) or []
        if isinstance(raw_gs, str):
            raw_gs = [g.strip() for g in raw_gs.split(",") if g.strip()]
        gene_sets = [str(g) for g in raw_gs]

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
    model_entries = [{"name": n, "slug": s} for n, s in zip(models, slugs)]
    repo_root = Path(__file__).resolve().parent.parent
    try:
        xlsx_cfg_path = args.xlsx.resolve().relative_to(repo_root.resolve()).as_posix()
    except ValueError:
        xlsx_cfg_path = str(args.xlsx.resolve()).replace("\\", "/")
    consistency = {
        "converter": "rtrans-params-to-yaml.py",
        "parameters_file_sha256": file_sha256(args.xlsx),
        "models_sha256": model_list_signature(model_entries),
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
        },
        "samples": samples_cfg_path,
        "annotations": annotations_cfg_path,
        "wgcna_groups": wgcna_groups_path,
        "analyses_groups": analyses_groups_cfg_path,
        "models": model_entries,
        "steps": steps,
        "modern_de": {
            "features": ["deseq2", "limma_voom", "limma_trend", "fgsea", "ssgsea", "gsva", "plots"],
            "gene_sets": gene_sets,
        },
        "wikipathways": {
            "gmt_file": "resources/wikipathways/wikipathways-current.gmt",
        },
        "resources": {
            "de_threads": 1,
            "enrichment_threads": 1,
            "wgcna_threads": 4,
            "mem_mb": 8000,
        },
        "consistency": consistency,
    }

    with open(out / "config.yaml", "w", encoding="utf-8") as fh:
        fh.write("# Generated by bin/rtrans-params-to-yaml.py from "
                 f"{args.xlsx.as_posix()}\n")
        fh.write("# Model design fields (formula/coefficient/contrast/reference_levels) and\n")
        fh.write("# workflow options may be edited here; if the Excel workbook or generated TSV\n")
        fh.write("# tables change, re-run the converter (see `consistency` below).\n")
        yaml.safe_dump(config, fh, sort_keys=False, allow_unicode=True)

    print(f"Wrote {out / 'config.yaml'} ({len(models)} models)")
    print(f"Wrote {out / 'params.tsv'} ({len(params_rows)} rows)")
    print(f"Wrote {out / 'samples.tsv'} ({len(samples)} samples)")
    if wgcna_groups_path:
        print(f"Wrote {out / 'wgcna_groups.tsv'} ({len(wgcna_df)} samples)")


if __name__ == "__main__":
    main()
