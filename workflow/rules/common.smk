# Shared variables and helper functions for all rules.

import os
import re
import sys
import json
import base64
import yaml

import pandas as pd

WORKFLOW_DIR = os.path.join(ROOT, "workflow")
SCRIPTS_DIR = os.path.join(WORKFLOW_DIR, "scripts")

if SCRIPTS_DIR not in sys.path:
    sys.path.insert(0, SCRIPTS_DIR)
from config_validation import format_validation_report, validate_workflow_config

try:
    from snakemake.exceptions import WorkflowError
except Exception:  # pragma: no cover - standalone parsing
    WorkflowError = ValueError

# Fail fast on schema violations, unknown config keys, duplicate/invalid
# models, missing predictors and drift between Excel / YAML / TSV.  When
# Snakemake merges --configfile overrides over config/config.yaml, the
# effective experiment is classified: resource-only/execution overrides still
# enforce the base consistency hashes, while replacement experiment overrides
# never apply base hashes (they use their own consistency block if present,
# otherwise the check is explicitly waived and recorded in the report).
try:
    _loaded_cfgfiles = [
        os.path.abspath(str(p)) for p in list(getattr(workflow, "configfiles", []) or [])
    ]
except Exception:
    _loaded_cfgfiles = []
try:
    VALIDATION_REPORT = validate_workflow_config(
        config,
        ROOT,
        configfiles=_loaded_cfgfiles,
        base_config_path=os.path.join(ROOT, "config", "config.yaml"),
    )
except ValueError as exc:
    raise WorkflowError(str(exc))
print(format_validation_report(VALIDATION_REPORT), file=sys.stderr)

RESULTS = config.get("results_dir", "results").rstrip("/")
LOGS = config.get("log_dir", "logs")

MODELS = config.get("models", [])
MODEL_NAMES = [m["name"] for m in MODELS]
SLUG_TO_MODEL = {m["slug"]: m["name"] for m in MODELS}
MODEL_TO_SLUG = {m["name"]: m["slug"] for m in MODELS}
MODEL_BY_SLUG = {m["slug"]: m for m in MODELS}


def model_spec_b64(slug):
    """Pass the per-model design specification (formula/coefficient/contrast/
    reference_levels) from config to the R scripts."""
    m = MODEL_BY_SLUG.get(slug, {"name": SLUG_TO_MODEL.get(slug, slug), "slug": slug})
    spec = {k: m[k] for k in ("name", "slug", "formula", "coefficient", "contrast", "reference_levels")
            if k in m and m[k] is not None}
    return base64.b64encode(json.dumps(spec, ensure_ascii=False, default=str).encode("utf-8")).decode("ascii")


def script_list(*names):
    """Workflow scripts tracked as rule inputs so code changes trigger reruns."""
    return [os.path.join(SCRIPTS_DIR, n) for n in names]


def _deep_merge(base, override):
    if override is None:
        return base
    if base is None:
        return override
    if isinstance(base, dict) and isinstance(override, dict):
        out = dict(base)
        for k, v in override.items():
            out[k] = _deep_merge(base.get(k), v) if k in base else v
        return out
    return override


def _find_profile_key(profiles, key):
    if not key:
        return None
    k = str(key).strip().lower()
    if k in profiles:
        return k
    for name, prof in profiles.items():
        aliases = [name] + list(prof.get("aliases", []) or [])
        if k in [str(a).strip().lower() for a in aliases]:
            return name
    for name, prof in profiles.items():
        if str(prof.get("code", "")).lower() == k:
            return name
    return None


def resolve_organism_profile(cfg, root):
    profiles_file = os.path.join(root, "workflow", "organisms.yaml")
    custom_file = os.path.join(root, "config", "organisms.yaml")
    if os.path.exists(custom_file):
        profiles_file = custom_file
    with open(profiles_file, "r", encoding="utf-8") as fh:
        data = yaml.safe_load(fh) or {}
    profiles = data.get("profiles", data)
    org_cfg = cfg.get("organism")
    key = None
    override = {}
    if isinstance(org_cfg, str):
        key = org_cfg.strip() or None
    elif isinstance(org_cfg, dict):
        override = dict(org_cfg)
        key = override.get("profile") or override.get("extends") or override.get("code")
        key = str(key).strip() if key is not None else None
        if not key:
            raise ValueError(
                "`organism` mapping must define `profile` (or `extends`); got keys: {}".format(
                    ", ".join(sorted(override))
                )
            )
    if key:
        # An explicitly requested profile must resolve; never silently fall back
        # to `species` (that could run a different organism than requested).
        matched = _find_profile_key(profiles, key)
        if not matched:
            raise ValueError(
                "Explicit organism profile {!r} is not defined in workflow/organisms.yaml. "
                "Known profiles: {}.".format(key, ", ".join(sorted(profiles)))
            )
    else:
        matched = _find_profile_key(profiles, cfg.get("species"))
        if not matched:
            raise ValueError(
                "Cannot resolve organism profile for species={!r}. "
                "Known profiles: {}. Set `organism:` in config/config.yaml or add a profile "
                "to workflow/organisms.yaml.".format(cfg.get("species"), ", ".join(sorted(profiles)))
            )
    prof = dict(profiles[matched])
    prof = _deep_merge(prof, {k: v for k, v in override.items() if k not in ("profile", "extends")})
    prof["profile_key"] = matched
    if not prof.get("code"):
        prof["code"] = matched
    prof["code"] = str(prof["code"]).lower()
    return prof


ORGANISM = resolve_organism_profile(config, ROOT)
ORGANISM_KEY = ORGANISM.get("profile_key", ORGANISM.get("code"))
ORGANISM_CODE = ORGANISM.get("code")
LEGACY_ENABLED = bool(ORGANISM.get("legacy", True))
ORGANISM_B64 = base64.b64encode(
    json.dumps(ORGANISM, ensure_ascii=False, default=str).encode("utf-8")
).decode("ascii")

ANNOTATION_CDIR = os.path.join(ROOT, "resources", "annotation_cache", ORGANISM_CODE)
ANNOTATION_MANIFEST = os.path.join(ANNOTATION_CDIR, "annotation.manifest.json")
ANNOTATION_COVERAGE_DIR = os.path.join(RESULTS, "annotation_coverage")
ANNOTATION_COVERAGE_MANIFEST = os.path.join(ANNOTATION_COVERAGE_DIR, "annotation_coverage.manifest.json")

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
    # Legacy steps are not applicable to non-legacy organisms (plants/fungi/etc.)
    if not LEGACY_ENABLED:
        return []
    if not step_enabled(step_path, default):
        return []
    return [m["slug"] for m in MODELS]


ENRICHMENT_DBS = ["go", "kegg", "reactome", "disease_ontology", "wikipathways", "disgenet", "ncg"]
PROFILE_DBS = ["go", "kegg", "reactome", "topgo", "topgo_enriched"]


def enrichment_targets(include_topgo=True):
    if not LEGACY_ENABLED or not step_enabled("de", True):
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
    if not LEGACY_ENABLED or not step_enabled("de", True):
        return []
    targets = []
    for m in MODELS:
        for db in PROFILE_DBS:
            if step_enabled(f"expression_profiles.{db}", False):
                targets.append(manifest_path(m["slug"], f"profile_{db}"))
    return targets


def per_model_targets(step_key, flag_path):
    if not LEGACY_ENABLED or not step_enabled(flag_path, True):
        return []
    return [manifest_path(m["slug"], step_key) for m in MODELS]


def legacy_de_manifests():
    return [manifest_path(slug, "de") for slug in enabled_models("de", True)]


def legacy_prepare_targets():
    if LEGACY_ENABLED and step_enabled("prepare", True):
        return [os.path.join(RESULTS, "prepare.manifest.json")]
    return []


def legacy_step_targets():
    """All enabled per-model legacy step manifests (used by summaries rule)."""
    if not LEGACY_ENABLED:
        return []
    targets = []
    targets += per_model_targets("heatmaps", "heatmaps")
    targets += per_model_targets("indetails", "indetails")
    targets += enrichment_targets()
    targets += per_model_targets("kegg_viz", "kegg_viz")
    targets += profile_targets()
    return targets


MODERN_FEATURES = ["deseq2", "limma_voom", "limma_trend", "fgsea", "gsva", "ssgsea", "plots"]


def modern_de_features():
    cfg = config.get("modern_de", {})
    feats = cfg.get("features", MODERN_FEATURES)
    if isinstance(feats, str):
        feats = [f.strip() for f in feats.split(",") if f.strip()]
    return [f for f in MODERN_FEATURES if f in feats]


def modern_de_targets():
    if not step_enabled("modern_de", True):
        return []
    return [os.path.join(RESULTS, "models", m["slug"], "modern", "modern_de.manifest.json")
            for m in MODELS]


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
    # enrichplot reads DE/fgsea exclusively from the active modern_de manifest;
    # without modern_de there is no valid input source, so do not schedule it
    # (incompatible configuration: enrichplot_viz requires modern_de).
    if not step_enabled("modern_de", True) or not step_enabled("enrichplot_viz", True):
        return []
    return [os.path.join(RESULTS, "models", m["slug"], "enrichplot", "enrichplot.manifest.json")
            for m in MODELS]


def modern_gene_sets():
    cfg = config.get("modern_de", {})
    gs = cfg.get("gene_sets", ["H"])
    if isinstance(gs, str):
        gs = [g.strip() for g in gs.split(",") if g.strip()]
    gs = list(gs or [])
    if not bool(ORGANISM.get("msigdb", False)):
        # MSigDB is only applicable to animal model organisms; for plants,
        # fungi and yeast use the profile's cached collections (GO, KEGG, ...).
        if gs and not set(gs).issubset({"H"}):
            return gs
        prof_gs = ORGANISM.get("gene_sets", []) or []
        return [str(g) for g in prof_gs]
    return gs


def annotation_rule_inputs(wildcards=None):
    inputs = {
        "config": os.path.join(ROOT, "config", "config.yaml"),
        "organisms": os.path.join(ROOT, "workflow", "organisms.yaml"),
        "scripts": script_list("step_annotation.R", "annotation.R", "annotation_resources.R", "common.R"),
    }
    gs = [str(g) for g in (ORGANISM.get("gene_sets", []) or [])]
    if "wikipathways" in gs:
        inputs["wp_gmt"] = WIKIPATHWAYS_GMT
    return inputs


def annotation_coverage_targets():
    if not step_enabled("annotation_coverage", True):
        return []
    return [ANNOTATION_COVERAGE_MANIFEST]


def annotation_coverage_inputs(wildcards=None):
    inputs = {
        "config": os.path.join(ROOT, "config", "config.yaml"),
        "organisms": os.path.join(ROOT, "workflow", "organisms.yaml"),
        "manifest": ANNOTATION_MANIFEST,
        "scripts": script_list("step_annotation_coverage.R", "annotation_coverage.R", "common.R"),
    }
    try:
        samples = config.get("samples")
        if samples:
            sp = str(samples)
            ap = sp if os.path.isabs(sp) else os.path.join(ROOT, sp)
            if os.path.exists(ap):
                inputs["samples"] = ap
    except Exception:
        pass
    for i, p in enumerate(counts_inputs()):
        inputs[f"counts_{i}"] = p
    return inputs


def modern_de_inputs(wildcards):
    inputs = {
        "samples": os.path.join(ROOT, config["samples"]),
        "annotation": ANNOTATION_MANIFEST,
        "scripts": script_list("step_modern_de.R", "common.R", "annotation.R", "count_io.R"),
    }
    if LEGACY_ENABLED:
        inputs["startup"] = os.path.join(RESULTS, "Startup.Data.rds")
        inputs["cpm"] = os.path.join(RESULTS, "CPMs.tsv")
    return inputs


def wikipathways_species():
    wp = ORGANISM.get("wikipathways")
    if wp:
        return str(wp)
    return config.get("species", "")


def sample_names():
    samples_file = config["samples"]
    samples = pd.read_csv(os.path.join(ROOT, samples_file), sep="\t", dtype=str)
    col = "Sample names"
    names = [str(x).strip() for x in samples[col].dropna().tolist()]
    return [n for n in names if n]


def merge_samples_separator():
    """Configured merged-sample separator (default ','; '' / null disables splitting)."""
    if "merge_samples_separator" not in config:
        return ","
    val = config.get("merge_samples_separator")
    if val is None:
        return ""
    return str(val)


def split_merged_sample(sample, separator):
    """Split a composite sample name; empty/disabled separator keeps it intact."""
    sample = str(sample)
    if not separator or separator not in sample:
        return [sample]
    return [p.strip() for p in sample.split(separator)]


def sample_count_files(sample, counts_dir=None, counts_suffix=None):
    """Count files required for one sample (DAG), matching count_io.R precedence.

    An existing direct file `<sample><suffix>` wins over merged parts split by
    `merge_samples_separator`.  If no direct file exists and the sample name
    contains the separator, the part files are required (missing parts fail
    the DAG); a disabled separator ('' / null) always requires the direct file.
    """
    counts = config.get("counts", {})
    cdir = counts_dir if counts_dir is not None else counts.get("dir", "counts_data")
    suffix = counts_suffix if counts_suffix is not None else counts.get("suffix", ".txt")
    sep = merge_samples_separator()
    direct = os.path.join(ROOT, cdir, str(sample) + suffix)
    if sep and sep in str(sample):
        parts = split_merged_sample(sample, sep)
        if any(not p for p in parts):
            return [direct]
        if os.path.exists(direct):
            return [direct]
        return [os.path.join(ROOT, cdir, p + suffix) for p in parts]
    return [direct]


def counts_inputs(wildcards=None):
    """All count files referenced by the Sample setup table."""
    counts = config.get("counts", {})
    table = counts.get("table")
    if table:
        return [os.path.join(ROOT, table)]
    files = []
    for sample in sample_names():
        files.extend(sample_count_files(sample))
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
