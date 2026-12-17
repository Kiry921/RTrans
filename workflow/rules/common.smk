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
