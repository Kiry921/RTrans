# Shared variables and helper functions for all rules.

import os
import re
import json

import pandas as pd

WORKFLOW_DIR = os.path.join(ROOT, "workflow")
SCRIPTS_DIR = os.path.join(WORKFLOW_DIR, "scripts")

RESULTS = config.get("results_dir", "results").rstrip("/")
LOGS = config.get("log_dir", "logs")

MODELS = config.get("models", [])
MODEL_NAMES = [m["name"] for m in MODELS]
SLUG_TO_MODEL = {m["slug"]: m["name"] for m in MODELS}
MODEL_TO_SLUG = {m["name"]: m["slug"] for m in MODELS}

wildcard_constraints:
    model = "|".join(re.escape(m["slug"]) for m in MODELS) if MODELS else r"[A-Za-z0-9_]+",
    database = r"[a-z0-9_]+",
    db = r"(go|kegg|reactome|disease_ontology|wikipathways|disgenet|ncg|topgo|topgo_enriched)",
    kind = r"(classic|trends)"


def model_dir(wildcards):
    """Directory with canonical per-model results."""
    return os.path.join(RESULTS, "models", wildcards.model)


def step_enabled(path, default=True):
    """Look up a nested boolean flag in config['steps']."""
    node = config.get("steps", {})
    for key in path.split("."):
        if not isinstance(node, dict) or key not in node:
            return default
        node = node[key]
    if node is None:
        return default
    return bool(node)


def manifest_path(slug, step_key):
    return os.path.join(RESULTS, "models", slug, step_key, f"{step_key}.manifest.json")


def enabled_models(step_path, default=True):
    if not step_enabled(step_path, default):
        return []
    return [m["slug"] for m in MODELS]


ENRICHMENT_DBS = ["go", "kegg", "reactome", "disease_ontology", "wikipathways", "disgenet", "ncg"]
PROFILE_DBS = ["go", "kegg", "reactome", "topgo", "topgo_enriched"]


def enrichment_targets(include_topgo=True):
    if not step_enabled("de", True):
        return []
    targets = []
    for m in MODELS:
        for db in ENRICHMENT_DBS:
            for kind in ("classic", "trends"):
                if step_enabled(f"enrichment.{db}_{kind}", False):
                    targets.append(manifest_path(m["slug"], f"enrichment_{db}_{kind}"))
        if include_topgo and step_enabled("enrichment.topgo", False):
            targets.append(manifest_path(m["slug"], "enrichment_topgo"))
    return targets


def profile_targets():
    if not step_enabled("de", True):
        return []
    targets = []
    for m in MODELS:
        for db in PROFILE_DBS:
            if step_enabled(f"expression_profiles.{db}", False):
                targets.append(manifest_path(m["slug"], f"profile_{db}"))
    return targets


def per_model_targets(step_key, flag_path):
    if not step_enabled(flag_path, True):
        return []
    return [manifest_path(m["slug"], step_key) for m in MODELS]


MODERN_FEATURES = ["deseq2", "limma_voom", "limma_trend", "fgsea", "gsva", "ssgsea", "plots"]


def modern_de_features():
    cfg = config.get("modern_de", {})
    feats = cfg.get("features", MODERN_FEATURES)
    if isinstance(feats, str):
        feats = [f.strip() for f in feats.split(",") if f.strip()]
    return [f for f in MODERN_FEATURES if f in feats]


def modern_de_targets():
    return [os.path.join(RESULTS, "models", m["slug"], "modern", "modern_de.manifest.json")
            for m in MODELS] if step_enabled("modern_de", True) else []


def wgcna_targets():
    if step_enabled("wgcna", False) and config.get("wgcna_groups"):
        return [os.path.join(RESULTS, "wgcna", "wgcna.manifest.json")]
    return []


def report_targets():
    if not step_enabled("reports", True):
        return []
    targets = [os.path.join(RESULTS, "models", m["slug"], "report", "model_report.html") for m in MODELS]
    targets.append(os.path.join(RESULTS, "reports", "summary_report.html"))
    return targets


def enrichplot_targets():
    if not step_enabled("enrichplot_viz", True):
        return []
    return [os.path.join(RESULTS, "models", m["slug"], "enrichplot", "enrichplot.manifest.json")
            for m in MODELS]


def modern_gene_sets():
    cfg = config.get("modern_de", {})
    gs = cfg.get("gene_sets", ["H"])
    if isinstance(gs, str):
        gs = [g.strip() for g in gs.split(",") if g.strip()]
    return gs


def sample_names():
    samples_file = config["samples"]
    samples = pd.read_csv(os.path.join(ROOT, samples_file), sep="\t", dtype=str)
    col = "Sample names"
    names = [str(x).strip() for x in samples[col].dropna().tolist()]
    return [n for n in names if n]


def counts_inputs(wildcards=None):
    """All count files referenced by the Sample setup table."""
    counts = config.get("counts", {})
    table = counts.get("table")
    if table:
        return [os.path.join(ROOT, table)]
    cdir = counts.get("dir", "counts_data")
    suffix = counts.get("suffix", ".txt")
    sep = config.get("merge_samples_separator", ",")
    files = []
    for sample in sample_names():
        parts = [p.strip() for p in sample.split(sep)] if sep and sep in sample else [sample]
        for p in parts:
            files.append(os.path.join(ROOT, cdir, p + suffix))
    return sorted(set(files))


def rscript(script, extra_args=""):
    """Shell snippet prefix to run one of the workflow R scripts."""
    return f'Rscript "{os.path.join(SCRIPTS_DIR, script)}" --root "{ROOT}" {extra_args}'


_wp_cfg = config.get("wikipathways", {}) or {}
WIKIPATHWAYS_GMT = _wp_cfg.get("gmt_file", "resources/wikipathways/wikipathways-current.gmt")
if not os.path.isabs(WIKIPATHWAYS_GMT):
    WIKIPATHWAYS_GMT = os.path.join(ROOT, WIKIPATHWAYS_GMT)


def enrichment_inputs(wildcards):
    """Inputs for rule enrichment; WikiPathways additionally needs the fresh GMT."""
    inputs = {
        "de": os.path.join(RESULTS, "models", wildcards.model, "de", "de.manifest.json"),
        "startup": os.path.join(RESULTS, "Startup.Data.rds"),
    }
    if wildcards.db == "wikipathways":
        inputs["wikipathways_gmt"] = WIKIPATHWAYS_GMT
    return inputs
