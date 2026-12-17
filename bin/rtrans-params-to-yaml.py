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
            wgcna_groups_path = "config/wgcna_groups.tsv"

    analyses_groups = {}
    if "Analyses groups" in wb.sheetnames:
        analyses_groups = read_multiset_sheet(wb["Analyses groups"])
        long_rows = [{"group": g, "model": m} for g, ms in analyses_groups.items() for m in ms]
        pd.DataFrame(long_rows, columns=["group", "model"]).to_csv(
            out / "analyses_groups.tsv", sep="\t", index=False)

    # --- resolve model list -------------------------------------------------
    predictors = [c for c in samples.columns if c not in ("Sample names", "File names", "")]
    if models_raw in ("{auto}", "auto", ""):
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
    # models from analyses groups are appended (legacy behaviour)
    for grp, ms in analyses_groups.items():
        for m in ms:
            if m not in models:
                models.append(m)
    models = list(dict.fromkeys(models))
    slugs = unique_slugs(models)

    # --- step flags (derived from Advanced parameters) ---------------------
    def flag(name, default=True):
        return to_bool(find_key(adv_pairs, name, default=default), default)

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

    def rel(p):
        """Return path relative to project root if it lives inside it."""
        return p

    config = {
        "species": species,
        "organism": args.organism or species,
        "results_dir": results_dir,
        "parameters_file": str(args.xlsx).replace("\\", "/"),
        "counts": {
            "dir": counts_dir,
            "suffix": counts_suffix,
            "table": counts_table or None,
        },
        "samples": "config/samples.tsv",
        "annotations": "config/annotations.tsv" if not annotations.empty else None,
        "wgcna_groups": wgcna_groups_path,
        "analyses_groups": "config/analyses_groups.tsv" if analyses_groups else None,
        "models": [{"name": n, "slug": s} for n, s in zip(models, slugs)],
        "steps": steps,
        "modern_de": {
            "features": ["deseq2", "limma_voom", "limma_trend", "fgsea", "ssgsea", "gsva", "plots"],
            "gene_sets": ["H"],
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
    }

    with open(out / "config.yaml", "w", encoding="utf-8") as fh:
        fh.write("# Generated by bin/rtrans-params-to-yaml.py from "
                 f"{args.xlsx.as_posix()}\n")
        fh.write("# Edit freely, then run `snakemake <target>`.\n")
        yaml.safe_dump(config, fh, sort_keys=False, allow_unicode=True)

    print(f"Wrote {out / 'config.yaml'} ({len(models)} models)")
    print(f"Wrote {out / 'params.tsv'} ({len(params_rows)} rows)")
    print(f"Wrote {out / 'samples.tsv'} ({len(samples)} samples)")
    if wgcna_groups_path:
        print(f"Wrote {out / 'wgcna_groups.tsv'} ({len(wgcna_df)} samples)")


if __name__ == "__main__":
    main()
