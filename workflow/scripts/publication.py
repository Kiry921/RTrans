#!/usr/bin/env python3
"""Generate publication materials from actual RTrans manifests and config.

Outputs (under ``<results_dir>/publication/`` by default):

* ``methods.md``            - editable Methods text generated from factual
                              config/sample/manifest data (skipped steps,
                              descriptive models and fallbacks are explicit and
                              never described as performed);
* ``methods.docx``          - DOCX export of the same structured content
                              (stdlib-only OOXML writer, no external deps);
* ``software_versions.tsv`` - component/version/source/status table using ONLY
                              recorded run_manifest/environment-lock facts
                              (missing versions are explicit, never invented);
* ``references.bib``        - BibTeX entries for tools/methods actually used;
* ``supplementary_tables/`` - sample/group summary, model design, DE methods,
                              de_comparison summary, QC summary with
                              thresholds/warnings, configured resources and
                              timings, and skipped/fallback status table;
* ``publication.manifest.json`` - files/file_sizes/status/inputs/facts for
                              ``bin/check_results.py``.

This module is independent of Snakemake so it can be shared by the rule,
``bin/check_results.py`` and standalone tests.
"""
from __future__ import annotations

import argparse
import base64
import csv
import hashlib
import json
import math
import os
import re
import sys
from pathlib import Path

import yaml

# Import sibling modules when executed as a script from workflow/scripts.
_SCRIPTS_DIR = Path(__file__).resolve().parent
if str(_SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPTS_DIR))

from analysis_plan import (  # noqa: E402
    build_analysis_plan,
    validate_analysis_plan,
)
from publication_docx import write_docx  # noqa: E402

PUBLICATION_SCHEMA_VERSION = 1
PUBLICATION_STEP = "publication"
PUBLICATION_OUTPUTS = [
    "publication/publication.manifest.json",
    "publication/methods.md",
    "publication/methods.docx",
    "publication/software_versions.tsv",
    "publication/references.bib",
    "publication/supplementary_tables/samples.tsv",
    "publication/supplementary_tables/sample_groups.tsv",
    "publication/supplementary_tables/models_design.tsv",
    "publication/supplementary_tables/de_methods.tsv",
    "publication/supplementary_tables/de_comparison.tsv",
    "publication/supplementary_tables/qc_summary.tsv",
    "publication/supplementary_tables/resources_timings.tsv",
    "publication/supplementary_tables/skipped_fallbacks.tsv",
]

# ---------------------------------------------------------------------------
# References: only actually used tools/methods are emitted.
# ---------------------------------------------------------------------------
CITATIONS = {
    "snakemake": """@article{molder2021snakemake,
  author = {M{\\"o}lder, Felix and Jablonski, Kim Philipp and Letcher, Brice and Hall, Michael B. and Tomkins-Tinch, Christopher H. and Sochat, Vanessa and Forster, Jan and Lee, Sven and Twardziok, Sven O. and K{\\"o}ster, Johannes and Nahnsen, Sven},
  title = {Sustainable data analysis with {Snakemake}},
  journal = {F1000Research},
  year = {2021},
  volume = {10},
  pages = {33},
  doi = {10.12688/f1000research.29032.2}
}""",
    "python": """@misc{python,
  author = {{Python Software Foundation}},
  title = {Python Language Reference},
  year = {2024},
  howpublished = {https://www.python.org/},
  url = {https://www.python.org/}
}""",
    "r": """@manual{rcoreteam,
  author = {{R Core Team}},
  title = {R: A Language and Environment for Statistical Computing},
  organization = {R Foundation for Statistical Computing},
  address = {Vienna, Austria},
  year = {2024},
  url = {https://www.R-project.org/}
}""",
    "quarto": """@misc{quarto,
  author = {{Posit PBC}},
  title = {Quarto: Open-source scientific and technical publishing system},
  year = {2024},
  url = {https://quarto.org/}
}""",
    "deseq2": """@article{love2014deseq2,
  author = {Love, Michael I. and Huber, Wolfgang and Anders, Simon},
  title = {Moderated estimation of fold change and dispersion for {RNA}-seq data with {DESeq2}},
  journal = {Genome Biology},
  year = {2014},
  volume = {15},
  pages = {550},
  doi = {10.1186/s13059-014-0550-8}
}""",
    "apeglm": """@article{zhu2019apeglm,
  author = {Zhu, Anqi and Ibrahim, Joseph G. and Love, Michael I.},
  title = {Heavy-tailed prior distributions for sequence count data: removing the noise and preserving large differences},
  journal = {Bioinformatics},
  year = {2019},
  volume = {35},
  number = {12},
  pages = {2084--2092},
  doi = {10.1093/bioinformatics/bty895}
}""",
    "limma": """@article{ritchie2015limma,
  author = {Ritchie, Matthew E. and Phipson, Belinda and Wu, Di and Hu, Yifang and Law, Charity W. and Shi, Wei and Smyth, Gordon K.},
  title = {limma powers differential expression analyses for {RNA}-sequencing and microarray studies},
  journal = {Nucleic Acids Research},
  year = {2015},
  volume = {43},
  number = {7},
  pages = {e47},
  doi = {10.1093/nar/gkv007}
}""",
    "edger": """@article{robinson2010edger,
  author = {Robinson, Mark D. and McCarthy, Davis J. and Smyth, Gordon K.},
  title = {edgeR: a {Bioconductor} package for differential expression analysis of digital gene expression data},
  journal = {Bioinformatics},
  year = {2010},
  volume = {26},
  number = {1},
  pages = {139--140},
  doi = {10.1093/bioinformatics/btp616}
}""",
    "fgsea": """@article{korotkevich2019fgsea,
  author = {Korotkevich, Gennady and Sukhov, Vladimir and Budin, Nikolay and Shpak, Boris and Artyomov, Maxim N. and Sergushichev, Alexey},
  title = {Fast gene set enrichment analysis},
  journal = {bioRxiv},
  year = {2019},
  pages = {060012},
  doi = {10.1101/060012}
}""",
    "gsva": """@article{hanzelmann2013gsva,
  author = {H{\\"a}nzelmann, Sonja and Castelo, Robert and Guinney, Justin},
  title = {GSVA: gene set variation analysis for microarray and {RNA}-Seq data},
  journal = {BMC Bioinformatics},
  year = {2013},
  volume = {14},
  pages = {7},
  doi = {10.1186/1471-2105-14-7}
}""",
    "wgcna": """@article{langfelder2008wgcna,
  author = {Langfelder, Peter and Horvath, Steve},
  title = {WGCNA: an {R} package for weighted correlation network analysis},
  journal = {BMC Bioinformatics},
  year = {2008},
  volume = {9},
  pages = {559},
  doi = {10.1186/1471-2105-9-559}
}""",
    "clusterprofiler": """@article{yu2012clusterprofiler,
  author = {Yu, Guangchuang and Wang, Li-Gen and Han, Yanyan and He, Qing-Yu},
  title = {clusterProfiler: an {R} package for comparing biological themes among gene clusters},
  journal = {OMICS: A Journal of Integrative Biology},
  year = {2012},
  volume = {16},
  number = {5},
  pages = {284--287},
  doi = {10.1089/omi.2011.0118}
}""",
    "reactomepa": """@article{yu2016reactomepa,
  author = {Yu, Guangchuang and He, Qing-Yu},
  title = {ReactomePA: an {R}/{Bioconductor} package for reactome pathway analysis and visualization},
  journal = {Molecular BioSystems},
  year = {2016},
  volume = {12},
  number = {2},
  pages = {477--479},
  doi = {10.1039/c5mb00663e}
}""",
    "dose": """@article{yu2015dose,
  author = {Yu, Guangchuang and Wang, Li-Gen and Yan, Guang-Ri and He, Qing-Yu},
  title = {DOSE: an {R}/{Bioconductor} package for disease ontology semantic and enrichment analysis},
  journal = {Bioinformatics},
  year = {2015},
  volume = {31},
  number = {4},
  pages = {608--609},
  doi = {10.1093/bioinformatics/btu684}
}""",
    "topgo": """@manual{alexa2017topgo,
  author = {Alexa, Adrian and Rahnenf{\\"u}hrer, J{\\"o}rg},
  title = {topGO: Enrichment Analysis for Gene Ontology},
  organization = {Bioconductor},
  year = {2017},
  note = {R package},
  url = {https://bioconductor.org/packages/topGO/}
}""",
    "pathview": """@article{luo2013pathview,
  author = {Luo, Weijun and Brouwer, Chris},
  title = {Pathview: an {R}/{Bioconductor} package for pathway-based data integration and visualization},
  journal = {Bioinformatics},
  year = {2013},
  volume = {29},
  number = {14},
  pages = {1830--1831},
  doi = {10.1093/bioinformatics/btt285}
}""",
}

# Packages credited when a method is actually present in manifests.
METHOD_PACKAGES = {
    "deseq2": [("DESeq2", "R", "differential expression")],
    "apeglm": [("apeglm", "R", "differential expression (LFC shrinkage)")],
    "limma": [
        ("limma", "R", "differential expression"),
        ("edgeR", "R", "differential expression (TMM normalization)"),
    ],
    "fgsea": [("fgsea", "R", "gene set enrichment")],
    "gsva": [("GSVA", "R", "gene set variation")],
    "wgcna": [("WGCNA", "R", "co-expression network analysis")],
    "clusterprofiler": [("clusterProfiler", "R", "enrichment analysis")],
    "enrichplot": [("enrichplot", "R", "enrichment visualization")],
    "reactomepa": [("ReactomePA", "R", "pathway enrichment")],
    "dose": [("DOSE", "R", "disease/pathway enrichment")],
    "topgo": [("topGO", "R", "GO enrichment")],
    "pathview": [("pathview", "R", "pathway visualization")],
}

METHOD_CITATIONS = {
    "limma": ["limma", "edger"],
    "clusterprofiler": ["clusterprofiler"],
}


# ---------------------------------------------------------------------------
# Small helpers
# ---------------------------------------------------------------------------
def _read_json(path):
    try:
        p = Path(path)
        if not p.exists() or not p.is_file():
            return None
        return json.loads(p.read_text(encoding="utf-8"))
    except Exception:
        return None


def _read_yaml(path):
    try:
        p = Path(path)
        if not p.exists() or not p.is_file():
            return None
        data = yaml.safe_load(p.read_text(encoding="utf-8"))
        return data if isinstance(data, dict) else None
    except Exception:
        return None


def _resolve(root, value):
    if value is None:
        return None
    s = str(value).strip()
    if not s or s.lower() == "null":
        return None
    p = Path(s)
    if not p.is_absolute():
        p = Path(root) / p
    return p


def _rel(path, root):
    try:
        p = Path(path)
        root = Path(root)
        if not p.is_absolute():
            p = root / p
        return p.resolve().relative_to(root.resolve()).as_posix()
    except Exception:
        try:
            return Path(path).as_posix().replace("\\", "/")
        except Exception:
            return str(path).replace("\\", "/")


def _sha256_file(path):
    try:
        p = Path(path)
        if not p.exists() or not p.is_file():
            return None
        h = hashlib.sha256()
        with open(p, "rb") as fh:
            for chunk in iter(lambda: fh.read(1024 * 1024), b""):
                h.update(chunk)
        return h.hexdigest()
    except Exception:
        return None


def _as_list(value):
    if value is None:
        return []
    if isinstance(value, str):
        return [value]
    if isinstance(value, dict):
        out = []
        for v in value.values():
            if isinstance(v, list):
                out.extend(str(x) for x in v)
            elif isinstance(v, dict):
                continue
            elif v is not None:
                out.append(str(v))
        return out
    if isinstance(value, (list, tuple, set)):
        out = []
        for v in value:
            if isinstance(v, (list, tuple)):
                out.extend(str(x) for x in v)
            elif v is not None:
                out.append(str(v))
        return out
    return [str(value)]


def _first_str(value, default=""):
    if value is None:
        return default
    if isinstance(value, (list, tuple)):
        for v in value:
            if v is not None and str(v).strip() != "":
                return str(v).strip()
        return default
    if isinstance(value, dict):
        return default
    s = str(value).strip()
    if s.lower() in ("null", "none"):
        return default
    return s


def _bool_str(value):
    return "true" if bool(value) else "false"


def _safe_cell(value):
    if value is None:
        return "NA"
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, (list, tuple)):
        return "; ".join(_safe_cell(v) for v in value if v is not None) or "NA"
    if isinstance(value, dict):
        return json.dumps(value, ensure_ascii=False, sort_keys=True)
    s = str(value).replace("\t", " ").replace("\r", " ").replace("\n", " ")
    s = s.strip()
    return s if s else "NA"


def _write_text(path, text):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)
    return path


def _write_json(path, payload):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + f".tmp.{os.getpid()}")
    try:
        with open(tmp, "w", encoding="utf-8", newline="\n") as fh:
            json.dump(payload, fh, ensure_ascii=False, indent=2, sort_keys=False)
            fh.write("\n")
        os.replace(tmp, path)
    finally:
        if tmp.exists():
            try:
                tmp.unlink()
            except OSError:
                pass
    return path


def _write_tsv(path, headers, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n",
                            quoting=csv.QUOTE_MINIMAL)
        writer.writerow([_safe_cell(h) for h in headers])
        for row in rows:
            if isinstance(row, dict):
                writer.writerow([_safe_cell(row.get(h)) for h in headers])
            else:
                vals = list(row) + [None] * max(0, len(headers) - len(row))
                writer.writerow([_safe_cell(v) for v in vals[:len(headers)]])
    return path


def _status_is_skipped(status):
    s = _first_str(status).lower()
    if not s:
        return False
    return (
        s.startswith("skipped") or s.startswith("not ")
        or s.startswith("empty") or s.startswith("unavailable")
        or "not performed" in s or s == "disabled"
    )


def _status_is_failed(status):
    s = _first_str(status).lower()
    return s.startswith("failed") or "failed" in s


def _model_predictors(model):
    """Predictor columns for a configured model (same intent as plan/R)."""
    if not isinstance(model, dict):
        return []
    preds = []
    contrast = model.get("contrast")
    if isinstance(contrast, dict):
        f = _first_str(contrast.get("factor"))
        if f:
            preds.append(f)
    elif isinstance(contrast, (list, tuple)) and len(contrast) >= 3:
        f = _first_str(contrast[0])
        if f:
            preds.append(f)
    formula = model.get("formula")
    if isinstance(formula, str) and formula.strip():
        f = formula.strip()
        if f.startswith("~"):
            f = f[1:].strip()
        tokens = [t.strip() for t in re.split(r"[+*:]+", f) if t.strip()]
        for tok in tokens:
            if "(" in tok or any(ch in tok for ch in "%^"):
                continue
            if re.fullmatch(r"[-+]?\d+(?:\.\d+)?", tok):
                continue
            if tok.startswith("`") and tok.endswith("`") and len(tok) >= 2:
                tok = tok[1:-1].strip()
            if tok and tok not in preds:
                preds.append(tok)
    if not preds:
        name = _first_str(model.get("name"))
        if "+" in name:
            preds = [p.strip() for p in name.split("+") if p.strip()]
        elif name:
            preds = [name]
    return preds


def _read_samples(root, config):
    cfg_path = _resolve(root, config.get("samples"))
    info = {
        "configured_path": _rel(cfg_path, root) if cfg_path else None,
        "abs_path": cfg_path,
        "available": False,
        "reason": None,
        "header": [],
        "metadata_columns": [],
        "rows": [],
        "sample_ids": [],
        "n_samples": 0,
        "error": None,
    }
    if cfg_path is None:
        info["reason"] = "samples path not configured"
        return info
    if not cfg_path.exists() or not cfg_path.is_file():
        info["reason"] = f"samples file not found: {_rel(cfg_path, root)}"
        return info
    try:
        with open(cfg_path, "r", encoding="utf-8-sig", newline="") as fh:
            reader = csv.reader(fh, delimiter="\t")
            rows = list(reader)
    except Exception as exc:
        info["reason"] = f"cannot read samples file: {exc}"
        info["error"] = str(exc)
        return info
    if not rows:
        info["reason"] = "samples file is empty"
        return info
    header = [str(h).strip() for h in rows[0]]
    sample_idx = None
    for idx, name in enumerate(header):
        if name.lower() in ("sample names", "sample name", "sample_id", "sample"):
            sample_idx = idx
            break
    if sample_idx is None:
        info["reason"] = "samples table has no 'Sample names' column"
        info["header"] = header
        return info
    meta_cols = [h for i, h in enumerate(header) if i != sample_idx and h]
    data_rows = []
    sample_ids = []
    for row in rows[1:]:
        if len(row) <= sample_idx:
            continue
        sid = str(row[sample_idx]).strip()
        if not sid:
            continue
        values = {}
        for idx, col in enumerate(header):
            if idx == sample_idx or not col:
                continue
            values[col] = str(row[idx]).strip() if idx < len(row) else ""
        data_rows.append({"sample_id": sid, **values})
        sample_ids.append(sid)
    info.update({
        "available": True,
        "header": header,
        "metadata_columns": meta_cols,
        "rows": data_rows,
        "sample_ids": sample_ids,
        "n_samples": len(sample_ids),
    })
    return info


def _is_missing_value(value):
    s = str(value).strip().lower() if value is not None else ""
    return s in ("", "na", "nan", "null", "none")


def _parse_lock_dependencies(text):
    try:
        data = yaml.safe_load(text) or {}
    except Exception:
        data = None
    out = []
    if isinstance(data, dict) and isinstance(data.get("dependencies"), list):
        for item in data["dependencies"]:
            if isinstance(item, str) and item.strip() and not item.strip().startswith("#"):
                out.append(item.strip())
            elif isinstance(item, dict):
                for k, v in item.items():
                    if isinstance(v, list):
                        for sub in v:
                            out.append(f"{k}::{sub}")
                    else:
                        out.append(f"{k}::{v}")
    return out


def _lock_lookup(deps):
    mapping = {}
    for spec in deps or []:
        s = str(spec).strip()
        if not s or s.startswith("#"):
            continue
        base = s.split()[0]
        name = re.split(r"[=<>!~ ]", base, 1)[0].lower()
        version = None
        m = re.search(r"(?:==|=|>=|<=|>|<)([^=<>!~\s]+.*)$", base)
        if m:
            version = m.group(1).strip()
        mapping[name] = {"spec": s, "version": version}
    return mapping


# ---------------------------------------------------------------------------
# Fact collection
# ---------------------------------------------------------------------------
class _MaybeDict(dict):
    pass


def collect_facts(root, config, results_dir=None, plan=None):
    root = Path(root).resolve()
    config = config if isinstance(config, dict) else {}
    if results_dir is None:
        results_dir = config.get("results_dir", "results") or "results"
    results_abs = _resolve(root, results_dir)
    if plan is None:
        try:
            plan = build_analysis_plan(config, root, allow_unresolved_organism=True)
        except ValueError:
            plan = build_analysis_plan(config, root)
    validate_analysis_plan(plan)

    facts = {
        "schema_version": PUBLICATION_SCHEMA_VERSION,
        "root": root,
        "results_dir": _rel(results_abs, root),
        "results_abs": results_abs,
        "config": config,
        "plan": plan,
        "organism": plan.get("organism") or {},
        "steps": {},
        "models": [],
        "samples": _read_samples(root, config),
        "sample_groups": [],
        "methods": [],
        "descriptive": [],
        "skipped": [],
        "fallbacks": [],
        "warnings": [],
        "used_packages": {},
        "used_citations": set(),
        "annotation_resources": None,
        "annotation_coverage": None,
        "qc": None,
        "de_comparison": [],
        "enrichplot": [],
        "cross_model": None,
        "wgcna": None,
        "legacy": {},
        "reports": {"performed": False, "files": []},
        "run_manifest": {
            "path": _rel(results_abs / "run_manifest.json", root),
            "available": False,
            "data": None,
            "reason": None,
        },
        "env_lock": {
            "path": None,
            "available": False,
            "dependencies": [],
            "reason": None,
        },
        "thresholds": {},
        "resources": config.get("resources", {}) if isinstance(config.get("resources"), dict) else {},
        "software": [],
        "references": [],
        "input_files": [],
    }

    # ---- plan steps / skip reasons -------------------------------------
    steps = plan.get("steps", {}) or {}
    for sid, st in steps.items():
        if sid == PUBLICATION_STEP:
            continue
        enabled = bool(st.get("enabled"))
        facts["steps"][sid] = {
            "enabled": enabled,
            "kind": st.get("kind"),
            "scope": st.get("scope"),
            "skip_reason": st.get("skip_reason"),
        }
        if not enabled:
            reason = st.get("skip_reason") or (plan.get("skip_reasons") or {}).get(sid) or {}
            if not isinstance(reason, dict):
                reason = {"code": "skipped", "detail": str(reason)}
            facts["skipped"].append({
                "category": "skipped",
                "scope": "analysis_plan",
                "model": "NA",
                "step": sid,
                "code": reason.get("code") or "skipped",
                "status": reason.get("code") or "skipped",
                "detail": reason.get("detail") or "",
                "source": "analysis_plan.json",
            })

    def add_fallback(code, detail, *, step="NA", model="NA", source="manifest", status="fallback"):
        key = (code, step, model, detail)
        existing = {(x["code"], x["step"], x["model"], x["detail"]) for x in facts["fallbacks"]}
        if key in existing:
            return
        facts["fallbacks"].append({
            "category": "fallback",
            "scope": "analysis",
            "model": model or "NA",
            "step": step or "NA",
            "code": code,
            "status": status,
            "detail": detail or "",
            "source": source,
        })

    def add_skip(code, detail, *, step="NA", model="NA", source="manifest",
                 category="skipped", status="skipped"):
        key = (code, step, model, detail)
        existing = {(x["code"], x["step"], x["model"], x["detail"]) for x in facts["skipped"]}
        if key in existing:
            return
        facts["skipped"].append({
            "category": category,
            "scope": "analysis",
            "model": model or "NA",
            "step": step or "NA",
            "code": code,
            "status": status,
            "detail": detail or "",
            "source": source,
        })

    def add_warning(code, detail, *, step="NA", model="NA", source="run_manifest"):
        key = (code, step, model, detail)
        existing = {(x["code"], x["step"], x["model"], x["detail"]) for x in facts["warnings"]}
        if key in existing:
            return
        facts["warnings"].append({
            "category": "warning",
            "scope": "analysis",
            "model": model or "NA",
            "step": step or "NA",
            "code": code,
            "status": "warning",
            "detail": detail or "",
            "source": source,
        })

    def use_package(name, runtime, role):
        if not name:
            return
        key = (str(name), str(runtime))
        cur = facts["used_packages"].setdefault(key, {"roles": []})
        if role and role not in cur["roles"]:
            cur["roles"].append(role)

    def use_citation(key):
        if key in CITATIONS:
            facts["used_citations"].add(key)

    def credit_method(method_key, runtime="R"):
        for cite_key in METHOD_CITATIONS.get(method_key, [method_key]):
            use_citation(cite_key)
        for pkg_name, pkg_runtime, pkg_role in METHOD_PACKAGES.get(method_key, []):
            use_package(pkg_name, runtime if runtime else pkg_runtime, pkg_role)

    # Base workflow citations / packages.  Python is used by this generator,
    # Snakemake by the workflow engine.
    use_citation("snakemake")
    use_citation("python")
    use_package("pyyaml", "Python", "workflow configuration")
    use_package("jsonschema", "Python", "configuration validation")
    use_package("snakemake", "Python", "workflow engine")

    # ---- environment lock ----------------------------------------------
    rm_opts = config.get("run_manifest") if isinstance(config.get("run_manifest"), dict) else {}
    env_rel = rm_opts.get("env_file", "workflow/envs/rtrans.yaml")
    env_path = _resolve(root, env_rel) or (root / "workflow" / "envs" / "rtrans.yaml")
    facts["env_lock"]["path"] = _rel(env_path, root)
    if env_path.exists() and env_path.is_file():
        try:
            deps = _parse_lock_dependencies(env_path.read_text(encoding="utf-8"))
            facts["env_lock"].update({
                "available": True,
                "dependencies": deps,
                "reason": None,
            })
            facts["input_files"].append(env_path)
        except Exception as exc:
            facts["env_lock"]["reason"] = f"cannot read environment lock: {exc}"
    else:
        facts["env_lock"]["reason"] = f"environment lock not found: {facts['env_lock']['path']}"

    # ---- run manifest (fresh provenance snapshot, when enabled) --------
    rm_enabled = bool(steps.get("run_manifest", {}).get("enabled", True))
    rm_abs = results_abs / "run_manifest.json"
    if rm_enabled:
        if rm_abs.exists():
            data = _read_json(rm_abs)
            if isinstance(data, dict):
                facts["run_manifest"].update({
                    "available": True,
                    "data": data,
                    "reason": None,
                })
                facts["input_files"].append(rm_abs)
            else:
                facts["run_manifest"]["reason"] = "run_manifest.json is not valid JSON"
        else:
            facts["run_manifest"]["reason"] = "run_manifest.json not found"
    else:
        facts["run_manifest"]["reason"] = "steps.run_manifest is disabled"
    rm_data = facts["run_manifest"]["data"] or {}

    # Use run manifest fallbacks/warnings (deduplicated against manifest scan).
    if isinstance(rm_data.get("fallbacks"), list):
        for item in rm_data["fallbacks"]:
            if isinstance(item, dict):
                code = _first_str(item.get("code"), "run_manifest_fallback")
                step = _first_str(item.get("source") or item.get("step"), "NA")
                model = _first_str(item.get("model"), "NA")
                detail = _first_str(item.get("message") or item.get("detail") or item.get("reason"), "")
            else:
                code, step, model, detail = "run_manifest_fallback", "NA", "NA", str(item)
            add_fallback(code, detail, step=step, model=model, source="run_manifest.fallbacks")
    if isinstance(rm_data.get("warnings"), list):
        for item in rm_data["warnings"]:
            if isinstance(item, dict):
                code = _first_str(item.get("code"), "run_manifest_warning")
                step = _first_str(item.get("source") or item.get("step"), "NA")
                model = _first_str(item.get("model"), "NA")
                detail = _first_str(item.get("message") or item.get("detail"), "")
            else:
                code, step, model, detail = "run_manifest_warning", "NA", "NA", str(item)
            add_warning(code, detail, step=step, model=model, source="run_manifest.warnings")

    # ---- configuration public facts / thresholds ------------------------
    for key in ("qc", "de_comparison", "cross_model"):
        val = config.get(key)
        if isinstance(val, dict):
            facts["thresholds"][key] = dict(val)

    # ---- annotation resources manifest ---------------------------------
    ann_cfg = config.get("organism")
    organism = facts["organism"] or {}
    ann_path = None
    ann_from_plan = (((plan.get("resources") or {}).get("annotation") or {}).get("path"))
    if ann_from_plan:
        ann_path = _resolve(root, ann_from_plan)
    elif organism.get("code"):
        ann_path = root / "resources" / "annotation_cache" / str(organism["code"]) / "annotation.manifest.json"
    ann_enabled = bool(steps.get("annotation_resources", {}).get("enabled", False))
    if ann_enabled and ann_path is not None:
        facts["input_files"].append(ann_path)
        if ann_path.exists():
            ann_manifest = _read_json(ann_path)
            if isinstance(ann_manifest, dict):
                facts["annotation_resources"] = {
                    "path": _rel(ann_path, root),
                    "available": True,
                    "manifest": ann_manifest,
                }
                cols = ann_manifest.get("collections")
                if isinstance(cols, dict):
                    for cname in sorted(cols):
                        val = cols[cname]
                        st = val.get("status") if isinstance(val, dict) else val
                        if st is None:
                            continue
                        if not str(st).lower().startswith("ok"):
                            if "fallback" in str(st).lower():
                                add_fallback(
                                    f"annotation_collection_{cname}_fallback",
                                    f"annotation collection {cname}: {st}",
                                    step="annotation_resources",
                                    source=facts["annotation_resources"]["path"],
                                )
                            else:
                                cat = "skipped" if _status_is_skipped(st) else "unavailable"
                                add_skip(
                                    f"annotation_collection_{cname}",
                                    f"annotation collection {cname}: {st}",
                                    step="annotation_resources",
                                    source=facts["annotation_resources"]["path"],
                                    category=cat,
                                    status=str(st),
                                )
                _scan_generic_fallbacks(
                    ann_manifest, "annotation_resources", "NA",
                    facts["annotation_resources"]["path"], add_fallback,
                )
            else:
                facts["annotation_resources"] = {
                    "path": _rel(ann_path, root),
                    "available": False,
                    "reason": "cannot parse annotation manifest",
                }
        else:
            facts["annotation_resources"] = {
                "path": _rel(ann_path, root),
                "available": False,
                "reason": "annotation manifest not found",
            }
    elif not ann_enabled:
        facts["annotation_resources"] = {
            "path": _rel(ann_path, root) if ann_path else None,
            "available": False,
            "reason": "annotation_resources step disabled/skipped",
        }
    else:
        facts["annotation_resources"] = {
            "path": None,
            "available": False,
            "reason": "annotation cache path unavailable",
        }

    # ---- samples/groups ------------------------------------------------
    samples = facts["samples"]
    models_cfg = plan.get("models") or config.get("models") or []
    if isinstance(models_cfg, list):
        for m in models_cfg:
            if isinstance(m, dict) and _first_str(m.get("slug")):
                facts["models"].append({
                    "name": _first_str(m.get("name"), _first_str(m.get("slug"))),
                    "slug": _first_str(m.get("slug")),
                    "config": m,
                })
    sample_lookup = {}
    if samples["available"]:
        for row in samples["rows"]:
            sample_lookup[row["sample_id"]] = row

    for model in facts["models"]:
        predictors = _model_predictors(model["config"])
        contrast = model["config"].get("contrast")
        c_num = c_den = c_factor = ""
        if isinstance(contrast, dict):
            c_factor = _first_str(contrast.get("factor"))
            c_num = _first_str(contrast.get("numerator"))
            c_den = _first_str(contrast.get("denominator"))
        elif isinstance(contrast, (list, tuple)) and len(contrast) >= 3:
            c_factor = _first_str(contrast[0])
            c_num = _first_str(contrast[1])
            c_den = _first_str(contrast[2])
        ref_levels = model["config"].get("reference_levels")
        if not isinstance(ref_levels, dict):
            ref_levels = {}
        if not predictors:
            facts["sample_groups"].append({
                "model": model["name"], "slug": model["slug"], "predictor": "NA",
                "level": "NA", "n_samples": "NA", "n_missing": "NA",
                "configured_reference_level": "not configured",
                "is_reference": "not configured",
                "contrast_numerator": c_num or "NA",
                "contrast_denominator": c_den or "NA",
                "status": "no_predictor_configured",
                "detail": "model has no explicit or derived predictor",
            })
            continue
        for pred in predictors:
            if not samples["available"]:
                facts["sample_groups"].append({
                    "model": model["name"], "slug": model["slug"], "predictor": pred,
                    "level": "NA", "n_samples": "NA", "n_missing": "NA",
                    "configured_reference_level": _first_str(ref_levels.get(pred), "not configured"),
                    "is_reference": "not configured",
                    "contrast_numerator": c_num or "NA",
                    "contrast_denominator": c_den or "NA",
                    "status": "samples_not_available",
                    "detail": samples.get("reason") or "",
                })
                continue
            if pred not in samples["metadata_columns"] and not any(
                pred in row for row in samples["rows"]
            ):
                facts["sample_groups"].append({
                    "model": model["name"], "slug": model["slug"], "predictor": pred,
                    "level": "NA", "n_samples": "NA", "n_missing": "NA",
                    "configured_reference_level": _first_str(ref_levels.get(pred), "not configured"),
                    "is_reference": "not configured",
                    "contrast_numerator": c_num or "NA",
                    "contrast_denominator": c_den or "NA",
                    "status": "predictor_not_in_samples",
                    "detail": f"column {pred!r} not found in sample table",
                })
                continue
            vals = [row.get(pred, "") for row in samples["rows"]]
            missing = sum(1 for v in vals if _is_missing_value(v))
            counts = {}
            for v in vals:
                if _is_missing_value(v):
                    continue
                key = str(v).strip()
                counts[key] = counts.get(key, 0) + 1
            configured_ref = _first_str(ref_levels.get(pred), "not configured")
            if not counts:
                facts["sample_groups"].append({
                    "model": model["name"], "slug": model["slug"], "predictor": pred,
                    "level": "NA", "n_samples": "NA", "n_missing": missing,
                    "configured_reference_level": configured_ref,
                    "is_reference": "not configured",
                    "contrast_numerator": c_num if pred == c_factor else "NA",
                    "contrast_denominator": c_den if pred == c_factor else "NA",
                    "status": "all_missing",
                    "detail": "no non-missing values for predictor",
                })
                continue
            for level in sorted(counts):
                is_ref = "not configured"
                if configured_ref != "not configured":
                    is_ref = "yes" if level == configured_ref else "no"
                facts["sample_groups"].append({
                    "model": model["name"], "slug": model["slug"], "predictor": pred,
                    "level": level, "n_samples": counts[level], "n_missing": missing,
                    "configured_reference_level": configured_ref,
                    "is_reference": is_ref,
                    "contrast_numerator": c_num if pred == c_factor else "NA",
                    "contrast_denominator": c_den if pred == c_factor else "NA",
                    "status": "ok",
                    "detail": "",
                })

    # ---- model manifests ------------------------------------------------
    model_manifests = ((plan.get("expected_outputs") or {}).get("model_manifests") or {})
    modern_enabled = bool(steps.get("modern_de", {}).get("enabled", False))
    de_comp_enabled = bool(steps.get("de_comparison", {}).get("enabled", False))
    enrichplot_enabled = bool(steps.get("enrichplot_viz", {}).get("enabled", False))
    legacy_de_enabled = bool(steps.get("de", {}).get("enabled", False))

    enriched_models = []
    for model in facts["models"]:
        slug = model["slug"]
        model_info = {
            **model,
            "modern": None,
            "modern_status": "not_checked",
            "performed": False,
            "descriptive": False,
            "de_methods": [],
            "de_comparison": None,
            "enrichplot": None,
            "n_samples_used": None,
            "effect_description": "",
            "design_formula_used": "",
            "design_formula_display": "",
            "coefficient": "",
            "contrast": "",
            "reference_levels": None,
        }
        model_map = model_manifests.get(slug) or {}
        if modern_enabled:
            rel = model_map.get("modern") or f"models/{slug}/modern/modern_de.manifest.json"
            mp = results_abs / rel
            if mp.exists():
                facts["input_files"].append(mp)
            manifest = _read_json(mp)
            if not isinstance(manifest, dict):
                model_info["modern_status"] = "missing_manifest"
                add_skip("modern_manifest_missing",
                         f"modern_de manifest missing or unreadable: {rel}",
                         step="modern_de", model=slug, source=rel,
                         category="unavailable", status="missing")
            else:
                model_info["modern"] = {
                    "path": rel,
                    "manifest": manifest,
                }
                m_status = manifest.get("status")
                model_info["n_samples_used"] = manifest.get("n_samples_used")
                model_info["effect_description"] = _first_str(manifest.get("effect_description"))
                model_info["design_formula_used"] = _first_str(manifest.get("design_formula_used"))
                model_info["design_formula_display"] = _first_str(manifest.get("design_formula"))
                model_info["coefficient"] = _first_str(manifest.get("coefficient"))
                model_info["contrast"] = manifest.get("contrast")
                model_info["reference_levels"] = manifest.get("reference_levels")
                method_field = _first_str(manifest.get("method")).lower()
                files = _manifest_files(manifest)
                files_lower = [f.replace("\\", "/").lower() for f in files]
                descriptive = (
                    method_field == "two_sample_log2fc_only"
                    or any(f.endswith("de_log2fc_only.tsv") for f in files_lower)
                )
                # Inferential method runs are only credited if actually listed
                # in the manifest files/de_methods_run (never just configured).
                de_methods_run = {x.lower() for x in _as_list(manifest.get("de_methods_run"))}
                has_deseq = (
                    "deseq2" in de_methods_run
                    or any(re.match(r"de_deseq2_(apeglm|mle)\.tsv$", f) for f in files_lower)
                    or any(f.endswith("de_deseq2.tsv") for f in files_lower)
                    or isinstance(manifest.get("deseq2_shrinkage"), dict)
                )
                has_voom = (
                    "limma_voom" in de_methods_run
                    or any(f.endswith("de_limma_voom.tsv") for f in files_lower)
                )
                has_trend = (
                    "limma_trend" in de_methods_run
                    or any(f.endswith("de_limma_trend.tsv") for f in files_lower)
                )
                if descriptive:
                    # Never credit inferential methods in two-sample mode.
                    has_deseq = has_voom = has_trend = False
                    model_info["descriptive"] = True
                    groups = manifest.get("two_sample_groups")
                    if isinstance(groups, dict):
                        group_txt = "%s vs %s" % (
                            _first_str(groups.get("numerator"), "numerator_not_recorded"),
                            _first_str(groups.get("denominator"), "denominator_not_recorded"),
                        )
                    else:
                        group_txt = "groups not recorded"
                    model_info["descriptive_detail"] = {
                        "groups": group_txt,
                        "effect_description": model_info["effect_description"],
                        "n_samples_used": manifest.get("n_samples_used"),
                        "output_file": next(
                            (f for f in files if f.replace("\\", "/").lower().endswith("de_log2fc_only.tsv")),
                            "de_log2fc_only.tsv",
                        ),
                        "collections": _collections_from_manifest(manifest),
                    }
                    facts["descriptive"].append({
                        "slug": slug,
                        "name": model["name"],
                        **model_info["descriptive_detail"],
                    })
                    add_skip(
                        "descriptive_two_sample_model",
                        f"model {slug} used descriptive two-sample log2FC-only mode "
                        f"({group_txt}); no inferential p-values were computed",
                        step="modern_de", model=slug,
                        source=rel, category="descriptive", status="descriptive",
                    )
                if _status_is_skipped(m_status) or _status_is_failed(m_status):
                    add_skip(
                        "modern_de_manifest_status",
                        f"modern_de manifest status: {m_status}",
                        step="modern_de", model=slug, source=rel,
                        category="unavailable" if _status_is_failed(m_status) else "skipped",
                        status=str(m_status),
                    )
                    model_info["modern_status"] = str(m_status)
                elif not descriptive or any(f.startswith("plots/") or f.startswith("plots\\") for f in files):
                    model_info["modern_status"] = str(m_status) if m_status else "ok"

                # DESeq2 shrinkage / fallback
                if has_deseq:
                    shrink = manifest.get("deseq2_shrinkage")
                    output_file = _first_str(manifest.get("deseq2_output_file"))
                    if not output_file:
                        for cand in ("de_deseq2_apeglm.tsv", "de_deseq2_mle.tsv"):
                            if any(f.lower().endswith(cand) for f in files_lower):
                                output_file = cand
                                break
                    applied_apeglm = False
                    is_fallback = False
                    shrink_label = ""
                    shrink_reason = ""
                    actual = ""
                    if isinstance(shrink, dict):
                        applied = bool(shrink.get("applied"))
                        fallback_flag = bool(shrink.get("fallback"))
                        actual = _first_str(shrink.get("actual") or shrink.get("estimate"))
                        method_label = _first_str(shrink.get("method_label"))
                        shrink_reason = _first_str(shrink.get("reason"))
                        applied_apeglm = applied and not fallback_flag and (
                            "apeglm" in actual.lower() or "apeglm" in method_label.lower()
                        )
                        is_fallback = fallback_flag or (not applied)
                        shrink_label = method_label
                    elif any(f.endswith("de_deseq2_apeglm.tsv") for f in files_lower):
                        applied_apeglm = True
                        actual = "apeglm"
                    elif any(f.endswith("de_deseq2_mle.tsv") for f in files_lower):
                        is_fallback = True
                        actual = "MLE"
                    method_key = "deseq2_apeglm" if applied_apeglm else "deseq2_mle"
                    label = (
                        "DESeq2 + apeglm" if applied_apeglm
                        else (shrink_label or "DESeq2 (MLE log2FoldChange; apeglm shrinkage not applied)")
                    )
                    entry = {
                        "model": model["name"], "slug": slug,
                        "method_key": method_key, "method_label": label,
                        "role": "inferential", "status": "fallback" if is_fallback else "ok",
                        "shrinkage_applied": _bool_str(applied_apeglm),
                        "fallback": _bool_str(is_fallback),
                        "output_file": output_file or "NA",
                        "detail": shrink_reason if is_fallback else "",
                        "effect_description": model_info["effect_description"],
                    }
                    model_info["de_methods"].append(entry)
                    facts["methods"].append(entry)
                    credit_method("deseq2")
                    if applied_apeglm:
                        credit_method("apeglm")
                    if is_fallback:
                        add_fallback(
                            "deseq2_shrinkage_mle",
                            "DESeq2 could not apply apeglm LFC shrinkage"
                            + (f": {shrink_reason}" if shrink_reason else "")
                            + "; unshrunken MLE log2FoldChange was used"
                            + (f" ({output_file})" if output_file else ""),
                            step="modern_de", model=slug, source=rel,
                        )
                if has_voom:
                    entry = {
                        "model": model["name"], "slug": slug,
                        "method_key": "limma_voom", "method_label": "limma-voom",
                        "role": "inferential", "status": "ok",
                        "shrinkage_applied": "false", "fallback": "false",
                        "output_file": "de_limma_voom.tsv",
                        "detail": "", "effect_description": model_info["effect_description"],
                    }
                    model_info["de_methods"].append(entry)
                    facts["methods"].append(entry)
                    credit_method("limma")
                if has_trend:
                    entry = {
                        "model": model["name"], "slug": slug,
                        "method_key": "limma_trend", "method_label": "limma-trend",
                        "role": "inferential", "status": "ok",
                        "shrinkage_applied": "false", "fallback": "false",
                        "output_file": "de_limma_trend.tsv",
                        "detail": "", "effect_description": model_info["effect_description"],
                    }
                    model_info["de_methods"].append(entry)
                    facts["methods"].append(entry)
                    credit_method("limma")

                # Gene-set outputs (only actually present files/statuses)
                collections = _collections_from_manifest(manifest)
                for coll in collections:
                    st = _first_str(coll.get("status"))
                    if st and not st.lower().startswith("ok"):
                        if "fallback" in st.lower():
                            add_fallback(
                                "geneset_collection_fallback",
                                f"{coll.get('analysis') or 'geneset'} collection "
                                f"{coll.get('collection') or '?'}: {st}",
                                step="modern_de", model=slug, source=rel,
                            )
                        else:
                            cat = "skipped" if _status_is_skipped(st) else "unavailable"
                            add_skip(
                                "geneset_collection_status",
                                f"{coll.get('analysis') or 'geneset'} collection "
                                f"{coll.get('collection') or '?'}: {st}",
                                step="modern_de", model=slug, source=rel,
                                category=cat, status=st,
                            )
                fgsea_files = [f for f in files if re.match(r"^fgsea_.*\.tsv$", f, re.I)]
                gsva_files = [f for f in files if re.match(r"^gsva_.*\.tsv$", f, re.I)]
                ssgsea_files = [f for f in files if re.match(r"^ssgsea_.*\.tsv$", f, re.I)]
                fgsea_ok = [c for c in collections
                            if _first_str(c.get("analysis")).lower() == "fgsea"
                            and _first_str(c.get("status")).lower().startswith("ok")]
                gsva_ok = [c for c in collections
                           if _first_str(c.get("analysis")).lower() == "gsva"
                           and _first_str(c.get("status")).lower().startswith("ok")]
                if descriptive:
                    # Two-sample log2FC-only mode skips gene-set analyses;
                    # never credit them even if stale files/collections exist.
                    fgsea_files, gsva_files, ssgsea_files = [], [], []
                    fgsea_ok, gsva_ok = [], []
                if fgsea_files or fgsea_ok:
                    entry = {
                        "model": model["name"], "slug": slug,
                        "method_key": "fgsea", "method_label": "fgsea",
                        "role": "gene_set_enrichment", "status": "ok",
                        "shrinkage_applied": "false", "fallback": "false",
                        "output_file": "; ".join(fgsea_files) if fgsea_files else "declared_in_manifest_collections",
                        "detail": f"collections_ok={len(fgsea_ok)}" if fgsea_ok else "",
                        "effect_description": model_info["effect_description"],
                    }
                    model_info["de_methods"].append(entry)
                    facts["methods"].append(entry)
                    credit_method("fgsea")
                if gsva_files or gsva_ok:
                    entry = {
                        "model": model["name"], "slug": slug,
                        "method_key": "gsva", "method_label": "GSVA",
                        "role": "gene_set_variation", "status": "ok",
                        "shrinkage_applied": "false", "fallback": "false",
                        "output_file": "; ".join(gsva_files) if gsva_files else "declared_in_manifest_collections",
                        "detail": f"collections_ok={len(gsva_ok)}" if gsva_ok else "",
                        "effect_description": model_info["effect_description"],
                    }
                    model_info["de_methods"].append(entry)
                    facts["methods"].append(entry)
                    credit_method("gsva")
                if ssgsea_files:
                    model_info.setdefault("ssgsea_files", ssgsea_files)
                    entry = {
                        "model": model["name"], "slug": slug,
                        "method_key": "ssgsea", "method_label": "ssGSEA",
                        "role": "gene_set_variation", "status": "ok",
                        "shrinkage_applied": "false", "fallback": "false",
                        "output_file": "; ".join(ssgsea_files),
                        "detail": "",
                        "effect_description": model_info["effect_description"],
                    }
                    model_info["de_methods"].append(entry)
                    facts["methods"].append(entry)
                    credit_method("gsva")
                if any(f.startswith("plots/") or f.startswith("plots\\") for f in files):
                    use_package("ggplot2", "R", "diagnostic plots")
                cv = manifest.get("counts_validation")
                if isinstance(cv, dict):
                    frac = cv.get("fractional_counts")
                    if isinstance(frac, dict) and int(frac.get("n_values") or frac.get("n_affected") or 0) > 0:
                        add_warning(
                            "fractional_counts",
                            f"model {slug}: fractional counts policy={frac.get('policy')}, "
                            f"n_values={frac.get('n_values')}",
                            step="modern_de", model=slug, source=rel,
                        )
                cache_info = manifest.get("counts_cache")
                if isinstance(cache_info, dict) and _first_str(cache_info.get("status")).lower() == "fallback":
                    add_fallback(
                        "counts_cache_fallback",
                        f"model {slug}: validated counts cache fallback: "
                        f"{_first_str(cache_info.get('reason'), 'reason not recorded')}",
                        step="modern_de", model=slug, source=rel,
                    )
                if cache_info is not None and isinstance(cache_info, dict):
                    model_info["counts_cache"] = cache_info
                if isinstance(manifest.get("legacy_cpm_alignment"), (dict, str)) and manifest.get("legacy_cpm_alignment"):
                    add_warning(
                        "legacy_cpm_alignment",
                        f"model {slug}: legacy Prepare CPMs.tsv aligned with raw counts",
                        step="modern_de", model=slug, source=rel,
                    )
                _scan_generic_fallbacks(
                    manifest, "modern_de", slug, rel, add_fallback,
                )
                # Gene-set collection statuses for skipped collections
                # were added above from manifest collections.
                if not descriptive and not has_deseq and not has_voom and not has_trend:
                    if _first_str(manifest.get("features")) or manifest.get("features"):
                        add_skip(
                            "no_de_method_outputs",
                            f"model {slug}: no DE method output tables listed in manifest",
                            step="modern_de", model=slug, source=rel,
                            category="unavailable", status="no_outputs",
                        )
                model_info["performed"] = bool(
                    not descriptive and (has_deseq or has_voom or has_trend)
                )
        else:
            reason = (plan.get("skip_reasons") or {}).get("modern_de") or {}
            model_info["modern_status"] = "skipped"
            # Plan skip for modern_de already recorded; no model methods credited.

        # Legacy DE manifest (only if enabled)
        if legacy_de_enabled:
            rel = model_map.get("de") or f"models/{slug}/de/de.manifest.json"
            mp = results_abs / rel
            if mp.exists():
                facts["input_files"].append(mp)
            manifest = _read_json(mp)
            if isinstance(manifest, dict):
                st = _first_str(manifest.get("status"))
                files = _manifest_files(manifest)
                performed = (not _status_is_skipped(st) and not _status_is_failed(st)
                             and (bool(files) or "de_results.tsv" in files))
                if performed:
                    pkg = _first_str(manifest.get("de_package"), "").lower()
                    main_test = _first_str(manifest.get("main_test"), "")
                    method_key = ""
                    if "deseq" in pkg:
                        method_key = "deseq2"
                    elif "edger" in pkg:
                        method_key = "edger"
                    elif "limma" in pkg:
                        method_key = "limma"
                    if method_key:
                        credit_method(method_key)
                    facts["legacy"].setdefault("de", []).append({
                        "model": model["name"], "slug": slug,
                        "de_package": _first_str(manifest.get("de_package"), "not recorded"),
                        "main_test": main_test or "not recorded",
                        "analysis_name": _first_str(manifest.get("analysis_name"), ""),
                        "output_files": "; ".join(files) if files else "NA",
                    })
                    model_info["legacy_de"] = facts["legacy"]["de"][-1]
                else:
                    add_skip("legacy_de_manifest_status",
                             f"legacy de manifest status={st or 'empty'}",
                             step="de", model=slug, source=rel,
                             category="skipped", status=st or "empty")
            elif mp.exists() is False:
                add_skip("legacy_de_manifest_missing",
                         f"legacy de manifest missing: {rel}",
                         step="de", model=slug, source=rel,
                         category="unavailable", status="missing")

        # de_comparison manifest per model
        if de_comp_enabled:
            rel = model_map.get("de_comparison") or f"models/{slug}/de_comparison/de_comparison.manifest.json"
            mp = results_abs / rel
            if mp.exists():
                facts["input_files"].append(mp)
            manifest = _read_json(mp)
            if isinstance(manifest, dict):
                st_txt = _first_str(manifest.get("status"))
                st_code = _first_str(manifest.get("status_code"))
                performed = bool(manifest.get("comparison_performed")) and not (
                    _status_is_skipped(st_code) or _status_is_failed(st_code)
                )
                entry = {
                    "slug": slug, "model": model["name"], "path": rel,
                    "status": st_txt or st_code or "not recorded",
                    "status_code": st_code or "not recorded",
                    "comparison_performed": _bool_str(manifest.get("comparison_performed")),
                    "usable_methods": "; ".join(_as_list(manifest.get("usable_methods"))) or "NA",
                    "missing_methods": "; ".join(_as_list(manifest.get("missing_methods"))) or "NA",
                    "n_methods_usable": manifest.get("n_methods_usable"),
                    "n_methods_candidates": manifest.get("n_methods_candidates"),
                    "thresholds": manifest.get("thresholds"),
                    "effect_description": _first_str(manifest.get("effect_description")),
                    "detail": _first_str(manifest.get("status_reason")),
                }
                facts["de_comparison"].append(entry)
                model_info["de_comparison"] = entry
                if not performed:
                    add_skip("de_comparison_not_performed",
                             f"model {slug}: de_comparison not performed ({st_txt or st_code})",
                             step="de_comparison", model=slug, source=rel,
                             category="skipped" if _status_is_skipped(st_code or st_txt) else "unavailable",
                             status=st_code or st_txt or "not_performed")
                _scan_generic_fallbacks(manifest, "de_comparison", slug, rel, add_fallback)
            elif mp.exists() is False:
                add_skip("de_comparison_manifest_missing",
                         f"de_comparison manifest missing: {rel}",
                         step="de_comparison", model=slug, source=rel,
                         category="unavailable", status="missing")
        else:
            # plan skip already recorded for de_comparison globally
            pass

        # enrichplot manifest per model
        if enrichplot_enabled:
            rel = model_map.get("enrichplot") or f"models/{slug}/enrichplot/enrichplot.manifest.json"
            mp = results_abs / rel
            if mp.exists():
                facts["input_files"].append(mp)
            manifest = _read_json(mp)
            if isinstance(manifest, dict):
                st = _first_str(manifest.get("status"))
                files = _manifest_files(manifest)
                skip_reason = _first_str(manifest.get("skip_reason"))
                performed = (
                    not _status_is_skipped(st) and not _status_is_failed(st)
                    and bool(files)
                )
                entry = {
                    "slug": slug, "model": model["name"], "path": rel,
                    "status": st or "not recorded",
                    "skip_reason": skip_reason,
                    "de_method_key": _first_str(manifest.get("de_method_key")),
                    "de_method": _first_str(manifest.get("de_method")),
                    "gene_sets": "; ".join(_as_list(manifest.get("gene_sets"))) or "NA",
                    "padj_cutoff": manifest.get("padj_cutoff"),
                    "lfc_cutoff": manifest.get("lfc_cutoff"),
                    "min_ora_genes": manifest.get("min_ora_genes"),
                    "n_significant_strict": manifest.get("n_significant_strict"),
                    "ora": manifest.get("ora"),
                    "gsea_status": _first_str(manifest.get("gsea_status")),
                    "fgsea_used": _as_list(manifest.get("fgsea_used")),
                    "files": files,
                }
                facts["enrichplot"].append(entry)
                model_info["enrichplot"] = entry
                if performed:
                    credit_method("clusterprofiler")
                    use_package("enrichplot", "R", "enrichment visualization")
                    ora = manifest.get("ora")
                    ora_rows = _records(ora)
                    for row in ora_rows:
                        st_ora = _first_str(row.get("status"))
                        db = _first_str(row.get("database")).lower()
                        if st_ora and not st_ora.lower().startswith("ok"):
                            cat = "skipped" if _status_is_skipped(st_ora) else "unavailable"
                            add_skip("ora_status",
                                     f"model {slug}: ORA {row.get('database')}: {st_ora}",
                                     step="enrichplot_viz", model=slug, source=rel,
                                     category=cat, status=st_ora)
                            continue
                        if db and "reactome" in db:
                            credit_method("reactomepa")
                        if db and any(x in db for x in ("do", "dose", "disgenet", "disease")):
                            credit_method("dose")
                else:
                    add_skip("enrichplot_not_performed",
                             f"model {slug}: enrichplot status={st or 'no files'}"
                             + (f" ({skip_reason})" if skip_reason else ""),
                             step="enrichplot_viz", model=slug, source=rel,
                             category="skipped" if _status_is_skipped(st) else "unavailable",
                             status=st or "not_performed")
                _scan_generic_fallbacks(manifest, "enrichplot_viz", slug, rel, add_fallback)
            elif mp.exists() is False:
                add_skip("enrichplot_manifest_missing",
                         f"enrichplot manifest missing: {rel}",
                         step="enrichplot_viz", model=slug, source=rel,
                         category="unavailable", status="missing")
        enriched_models.append(model_info)
    facts["models"] = enriched_models

    # ---- global step manifests (only when enabled; never stale disabled) -
    # QC
    if steps.get("qc", {}).get("enabled"):
        qp = results_abs / "qc" / "qc.manifest.json"
        if qp.exists():
            facts["input_files"].append(qp)
            qm = _read_json(qp)
            if isinstance(qm, dict):
                q_status = _first_str(qm.get("status"))
                performed = not (_status_is_skipped(q_status) or _status_is_failed(q_status))
                facts["qc"] = {
                    "path": _rel(qp, root), "available": True,
                    "performed": performed, "manifest": qm,
                }
                if not performed:
                    add_skip("qc_manifest_status", f"QC manifest status: {q_status}",
                             step="qc", source=_rel(qp, root),
                             category="skipped", status=q_status)
                if isinstance(qm.get("thresholds"), dict):
                    facts["thresholds"]["qc_manifest"] = qm["thresholds"]
                if isinstance(qm.get("counts_cache"), dict) and _first_str(
                    qm["counts_cache"].get("status")
                ).lower() == "fallback":
                    add_fallback(
                        "counts_cache_fallback",
                        f"QC validated counts cache fallback: "
                        f"{_first_str(qm['counts_cache'].get('reason'), 'reason not recorded')}",
                        step="qc", source=_rel(qp, root),
                    )
                _scan_generic_fallbacks(qm, "qc", "NA", _rel(qp, root), add_fallback)
            else:
                facts["qc"] = {"path": _rel(qp, root), "available": False,
                               "performed": False, "reason": "unreadable QC manifest"}
        else:
            facts["qc"] = {"path": _rel(qp, root), "available": False,
                           "performed": False, "reason": "QC manifest missing"}
            add_skip("qc_manifest_missing", f"QC manifest missing: {_rel(qp, root)}",
                     step="qc", source=_rel(qp, root),
                     category="unavailable", status="missing")
    else:
        facts["qc"] = {"available": False, "performed": False,
                       "reason": "steps.qc disabled/skipped"}

    # annotation coverage
    if steps.get("annotation_coverage", {}).get("enabled"):
        cp = results_abs / "annotation_coverage" / "annotation_coverage.manifest.json"
        if cp.exists():
            facts["input_files"].append(cp)
            cm = _read_json(cp)
            if isinstance(cm, dict):
                c_status = _first_str(cm.get("status"))
                performed = not (_status_is_skipped(c_status) or _status_is_failed(c_status))
                facts["annotation_coverage"] = {
                    "path": _rel(cp, root), "available": True,
                    "performed": performed, "manifest": cm,
                }
                if not performed:
                    add_skip("annotation_coverage_status",
                             f"annotation_coverage status={c_status or 'not recorded'}",
                             step="annotation_coverage", source=_rel(cp, root),
                             category="unavailable", status=c_status or "not_performed")
                unav = _as_list(cm.get("unavailable_sources"))
                for item in unav:
                    add_skip("annotation_source_unavailable",
                             f"annotation coverage source/collection unavailable: {item}",
                             step="annotation_coverage", source=_rel(cp, root),
                             category="unavailable", status="unavailable")
                _scan_generic_fallbacks(cm, "annotation_coverage", "NA",
                                        _rel(cp, root), add_fallback)
            else:
                facts["annotation_coverage"] = {
                    "path": _rel(cp, root), "available": False,
                    "performed": False, "reason": "unreadable manifest"}
        else:
            facts["annotation_coverage"] = {
                "path": _rel(cp, root), "available": False,
                "performed": False, "reason": "manifest missing"}
            add_skip("annotation_coverage_manifest_missing",
                     f"annotation_coverage manifest missing: {_rel(cp, root)}",
                     step="annotation_coverage", source=_rel(cp, root),
                     category="unavailable", status="missing")
    else:
        facts["annotation_coverage"] = {
            "available": False, "performed": False,
            "reason": "steps.annotation_coverage disabled/skipped"}

    # cross_model
    if steps.get("cross_model", {}).get("enabled"):
        xp = results_abs / "cross_model" / "cross_model.manifest.json"
        if xp.exists():
            facts["input_files"].append(xp)
            xm = _read_json(xp)
            if isinstance(xm, dict):
                x_status = _first_str(xm.get("status"))
                performed = not (_status_is_skipped(x_status) or _status_is_failed(x_status))
                facts["cross_model"] = {
                    "path": _rel(xp, root), "available": True,
                    "performed": performed, "manifest": xm,
                }
                if not performed:
                    add_skip("cross_model_status",
                             f"cross_model status={x_status or 'not recorded'}",
                             step="cross_model", source=_rel(xp, root),
                             category="skipped" if _status_is_skipped(x_status) else "unavailable",
                             status=x_status or "not_performed")
                _scan_generic_fallbacks(xm, "cross_model", "NA", _rel(xp, root), add_fallback)
            else:
                facts["cross_model"] = {"path": _rel(xp, root), "available": False,
                                        "performed": False, "reason": "unreadable manifest"}
        else:
            facts["cross_model"] = {"path": _rel(xp, root), "available": False,
                                    "performed": False, "reason": "manifest missing"}
            add_skip("cross_model_manifest_missing",
                     f"cross_model manifest missing: {_rel(xp, root)}",
                     step="cross_model", source=_rel(xp, root),
                     category="unavailable", status="missing")
    else:
        facts["cross_model"] = {"available": False, "performed": False,
                                "reason": "steps.cross_model disabled/skipped"}

    # wgcna
    if steps.get("wgcna", {}).get("enabled"):
        wp = results_abs / "wgcna" / "wgcna.manifest.json"
        if wp.exists():
            facts["input_files"].append(wp)
            wm = _read_json(wp)
            if isinstance(wm, dict):
                w_status = _first_str(wm.get("status"))
                files = _manifest_files(wm)
                performed = (
                    not _status_is_skipped(w_status) and not _status_is_failed(w_status)
                    and bool(files)
                )
                facts["wgcna"] = {
                    "path": _rel(wp, root), "available": True,
                    "performed": performed, "manifest": wm,
                }
                if performed:
                    credit_method("wgcna")
                else:
                    add_skip("wgcna_not_performed",
                             f"wgcna status={w_status or 'no files'}"
                             + (f" ({_first_str(wm.get('reason'))})" if wm.get("reason") else ""),
                             step="wgcna", source=_rel(wp, root),
                             category="skipped" if _status_is_skipped(w_status) else "unavailable",
                             status=w_status or "not_performed")
                if isinstance(wm.get("counts_cache"), dict) and _first_str(
                    wm["counts_cache"].get("status")
                ).lower() == "fallback":
                    add_fallback(
                        "counts_cache_fallback",
                        f"WGCNA validated counts cache fallback: "
                        f"{_first_str(wm['counts_cache'].get('reason'), 'reason not recorded')}",
                        step="wgcna", source=_rel(wp, root),
                    )
                _scan_generic_fallbacks(wm, "wgcna", "NA", _rel(wp, root), add_fallback)
            else:
                facts["wgcna"] = {"path": _rel(wp, root), "available": False,
                                  "performed": False, "reason": "unreadable manifest"}
        else:
            facts["wgcna"] = {"path": _rel(wp, root), "available": False,
                              "performed": False, "reason": "manifest missing"}
            add_skip("wgcna_manifest_missing",
                     f"wgcna manifest missing: {_rel(wp, root)}",
                     step="wgcna", source=_rel(wp, root),
                     category="unavailable", status="missing")
    else:
        facts["wgcna"] = {"available": False, "performed": False,
                          "reason": "steps.wgcna disabled/skipped"}

    # Other legacy global/per-model steps (only if enabled & manifest exists)
    legacy_global = ["prepare", "summaries"]
    for sid in legacy_global:
        if not steps.get(sid, {}).get("enabled"):
            continue
        rel = ("prepare.manifest.json" if sid == "prepare"
               else "summaries/summaries.manifest.json")
        mp = results_abs / rel
        if not mp.exists():
            add_skip(f"{sid}_manifest_missing", f"{sid} manifest missing: {rel}",
                     step=sid, source=rel, category="unavailable", status="missing")
            continue
        facts["input_files"].append(mp)
        m = _read_json(mp)
        if not isinstance(m, dict):
            add_skip(f"{sid}_manifest_unreadable", f"{sid} manifest unreadable: {rel}",
                     step=sid, source=rel, category="unavailable", status="unreadable")
            continue
        st = _first_str(m.get("status"))
        files = _manifest_files(m)
        performed = not _status_is_skipped(st) and not _status_is_failed(st) and bool(files or sid == "prepare")
        facts["legacy"][sid] = {
            "path": rel, "performed": performed, "status": st or "ok",
            "manifest": m,
        }
        if not performed:
            add_skip(f"{sid}_status", f"{sid} status={st or 'empty'}",
                     step=sid, source=rel, category="skipped", status=st or "empty")
        _scan_generic_fallbacks(m, sid, "NA", rel, add_fallback)

    for m in facts["models"]:
        slug = m["slug"]
        model_map = model_manifests.get(slug) or {}
        for sid in ("heatmaps", "indetails", "kegg_viz"):
            if not steps.get(sid, {}).get("enabled"):
                continue
            rel = model_map.get(sid) or f"models/{slug}/{sid}/{sid}.manifest.json"
            mp = results_abs / rel
            if not mp.exists():
                add_skip(f"{sid}_manifest_missing", f"{sid} manifest missing: {rel}",
                         step=sid, model=slug, source=rel,
                         category="unavailable", status="missing")
                continue
            facts["input_files"].append(mp)
            man = _read_json(mp)
            if not isinstance(man, dict):
                add_skip(f"{sid}_manifest_unreadable", f"{sid} manifest unreadable: {rel}",
                         step=sid, model=slug, source=rel,
                         category="unavailable", status="unreadable")
                continue
            st = _first_str(man.get("status"))
            files = _manifest_files(man)
            performed = not _status_is_skipped(st) and not _status_is_failed(st) and bool(files)
            facts["legacy"].setdefault(sid, []).append({
                "slug": slug, "model": m["name"], "path": rel,
                "performed": performed, "status": st or "ok",
                "files": files,
            })
            if performed:
                if sid == "kegg_viz":
                    credit_method("pathview")
            else:
                add_skip(f"{sid}_status", f"{sid} status={st or 'empty'}",
                         step=sid, model=slug, source=rel,
                         category="skipped", status=st or "empty")
            _scan_generic_fallbacks(man, sid, slug, rel, add_fallback)

        # Legacy enrichment / expression profile manifests
        for sid in list(steps):
            if not (sid.startswith("enrichment_") or sid.startswith("profile_")):
                continue
            if not steps.get(sid, {}).get("enabled"):
                continue
            rel = model_map.get(sid) or f"models/{slug}/{sid}/{sid}.manifest.json"
            mp = results_abs / rel
            if not mp.exists():
                add_skip(f"{sid}_manifest_missing", f"{sid} manifest missing: {rel}",
                         step=sid, model=slug, source=rel,
                         category="unavailable", status="missing")
                continue
            facts["input_files"].append(mp)
            man = _read_json(mp)
            if not isinstance(man, dict):
                continue
            st = _first_str(man.get("status"))
            files = _manifest_files(man)
            performed = not _status_is_skipped(st) and not _status_is_failed(st) and bool(files)
            facts["legacy"].setdefault(sid, []).append({
                "slug": slug, "model": m["name"], "path": rel,
                "performed": performed, "status": st or "ok",
                "files": files,
            })
            if performed:
                credit_method("clusterprofiler")
                if "reactome" in sid:
                    credit_method("reactomepa")
                if "disease_ontology" in sid or "disgenet" in sid:
                    credit_method("dose")
                if "topgo" in sid:
                    credit_method("topgo")
            else:
                add_skip(f"{sid}_status", f"{sid} status={st or 'empty'}",
                         step=sid, model=slug, source=rel,
                         category="skipped", status=st or "empty")
            _scan_generic_fallbacks(man, sid, slug, rel, add_fallback)

    # reports (only verbally mention Quarto if reports actually generated)
    if steps.get("reports", {}).get("enabled"):
        report_paths = [
            results_abs / "models" / m["slug"] / "report" / "model_report.html"
            for m in facts["models"]
        ] + [results_abs / "reports" / "summary_report.html"]
        existing = [p for p in report_paths if p.exists() and p.is_file()
                    and p.stat().st_size > 0]
        facts["reports"]["performed"] = bool(existing)
        facts["reports"]["files"] = [_rel(p, root) for p in existing]
        if existing:
            facts["used_citations"].add("quarto")
        else:
            # Not a skipped step (reports enabled), but no outputs available.
            add_skip("reports_outputs_unavailable",
                     "reports step is enabled but no report HTML outputs were found",
                     step="reports", source="results/reports",
                     category="unavailable", status="missing")

    # Use R citation when any R-based step was actually observed.
    r_used = bool(
        facts["methods"] or facts["descriptive"]
        or any(v.get("performed") for v in facts["legacy"].values() if isinstance(v, dict))
        or any(isinstance(v, list) and any(x.get("performed") for x in v if isinstance(x, dict))
               for v in facts["legacy"].values())
        or (facts.get("qc") or {}).get("performed")
        or (facts.get("annotation_coverage") or {}).get("performed")
        or (facts.get("cross_model") or {}).get("performed")
        or (facts.get("wgcna") or {}).get("performed")
        or any(x.get("performed") for x in facts.get("enrichplot") or [])
    )
    if r_used:
        use_citation("r")

    # ---- software versions + references --------------------------------
    facts["software"] = _build_software_rows(facts)
    facts["references"] = _build_bibtex(facts["used_citations"])
    facts["skipped_all"] = facts["skipped"] + facts["fallbacks"] + facts["warnings"]
    return facts


def _records(value):
    if isinstance(value, list):
        return [v for v in value if isinstance(v, dict)]
    if isinstance(value, dict):
        if all(isinstance(v, dict) for v in value.values()):
            return list(value.values())
        return [value] if value else []
    return []


def _manifest_files(manifest):
    if not isinstance(manifest, dict):
        return []
    files = manifest.get("files")
    if files is None:
        files = manifest.get("created_files")
    return [str(f).replace("\\", "/") for f in _as_list(files) if str(f).strip()]


def _collections_from_manifest(manifest):
    if not isinstance(manifest, dict):
        return []
    cols = manifest.get("collections")
    return _records(cols)


def _scan_generic_fallbacks(manifest, step, model, source, add_fallback):
    if not isinstance(manifest, dict):
        return
    for key, value in manifest.items():
        lk = str(key).lower()
        if lk.endswith("fallback") and lk != "fallback":
            truthy = False
            if isinstance(value, bool):
                truthy = value
            elif isinstance(value, (str, list, dict)):
                truthy = bool(value) and str(value).strip().lower() not in ("false", "none", "null", "0")
            if truthy:
                add_fallback(
                    str(key),
                    f"{step}: {key}={value}",
                    step=step, model=model, source=source,
                )
        elif lk == "fallback":
            if value is True or (isinstance(value, str) and value.strip()
                                 and value.strip().lower() not in ("false", "none")):
                add_fallback(
                    "manifest_fallback",
                    f"{step}: fallback={value}",
                    step=step, model=model, source=source,
                )


def _collect_version_sources(facts):
    """Return structured version lookups from run_manifest + env lock."""
    rm = facts["run_manifest"].get("data") or {}
    package_versions = rm.get("package_versions") if isinstance(rm.get("package_versions"), dict) else {}
    environment = rm.get("environment") if isinstance(rm.get("environment"), dict) else {}
    runtime = environment.get("runtime") if isinstance(environment.get("runtime"), dict) else {}
    py_versions = package_versions.get("python")
    if not isinstance(py_versions, dict):
        py_versions = runtime.get("python_packages") if isinstance(runtime.get("python_packages"), dict) else {}
    r_versions = package_versions.get("r")
    if not isinstance(r_versions, dict):
        r_wrap = runtime.get("r_packages")
        if isinstance(r_wrap, dict) and isinstance(r_wrap.get("packages"), dict):
            r_versions = r_wrap.get("packages")
        elif isinstance(r_wrap, dict):
            r_versions = r_wrap
        else:
            r_versions = {}
    env_deps = []
    lock = environment.get("lock") if isinstance(environment.get("lock"), dict) else {}
    if isinstance(lock.get("dependencies"), list):
        env_deps = list(lock["dependencies"])
    elif facts["env_lock"].get("available"):
        env_deps = list(facts["env_lock"].get("dependencies") or [])
    return {
        "rm": rm,
        "runtime": runtime,
        "py_versions": py_versions,
        "r_versions": r_versions,
        "env_deps": env_deps,
        "lock": lock,
    }


def _lookup_version_entry(mapping, component):
    """Find a version entry in a recorded package mapping."""
    if not isinstance(mapping, dict):
        return None
    candidates = [component]
    low = component.lower()
    candidates += [k for k in mapping if str(k).lower() == low]
    # Normalize hyphens/dots for Bioconductor/conda names.
    norm = re.sub(r"[^a-z0-9]+", "", low)
    candidates += [k for k in mapping if re.sub(r"[^a-z0-9]+", "", str(k).lower()) == norm]
    for key in dict.fromkeys(candidates):
        if key in mapping:
            return key, mapping[key]
    return None


def _entry_to_version(value):
    if isinstance(value, dict):
        status = _first_str(value.get("status"), "")
        version = value.get("version")
        reason = _first_str(value.get("reason"), "")
        if version is None or str(version).strip() == "":
            version_txt = "not available" if status in ("not_installed", "unavailable") else "not recorded"
        else:
            version_txt = str(version).strip()
        if status in ("", None):
            status = "available" if version_txt not in ("not available", "not recorded") else "not_recorded"
        return version_txt, status.lower().replace(" ", "_"), reason
    if value is None:
        return "not recorded", "not_recorded", ""
    if isinstance(value, (int, float)) and not isinstance(value, bool):
        return str(value), "available", ""
    s = str(value).strip()
    if not s or s.lower() in ("none", "null", "na", "nan"):
        return "not recorded", "not_recorded", ""
    return s, "available", ""


def _lock_version(env_deps, component, runtime):
    """Resolve a component in the environment-lock dependency specs."""
    deps = _lock_lookup(env_deps)
    low = component.lower()
    candidates = []
    if component == "Python":
        candidates = ["python"]
    elif component == "R":
        candidates = ["r-base", "r"]
    elif component == "Snakemake":
        candidates = ["snakemake-minimal", "snakemake"]
    elif component == "Quarto":
        candidates = ["quarto"]
    elif runtime == "R":
        candidates = [
            f"r-{low}", f"bioconductor-{low}", low,
            f"bioconductor-{re.sub(r'[.]', '', low)}",
        ]
    else:
        candidates = [low, f"python-{low}"]
    for cand in candidates:
        if cand in deps:
            hit = deps[cand]
            spec = hit["spec"]
            ver = hit.get("version")
            if ver:
                return ver, "declared_in_env_lock", f"env lock dependency: {spec}"
            return "not pinned", "declared_unpinned", f"env lock dependency: {spec}"
    return None


def _build_software_rows(facts):
    src = _collect_version_sources(facts)
    rm = src["rm"]
    runtime = src["runtime"]
    py_versions = src["py_versions"]
    r_versions = src["r_versions"]
    env_deps = src["env_deps"]
    lock_path = facts["env_lock"].get("path") or "workflow/envs/rtrans.yaml"
    rm_path = facts["run_manifest"].get("path")

    def make_row(component, role, *, runtime_kind=None, source_hint=None,
                 actual_entry=None, detail_extra="", fallback_kind=None):
        version_txt = "not recorded"
        status = "not_recorded"
        source = "not available"
        detail = detail_extra
        if runtime_kind == "py_runtime":
            py = runtime.get("python") if isinstance(runtime.get("python"), dict) else {}
            if py:
                version_txt = _first_str(py.get("version"), "not recorded")
                status = _first_str(py.get("status"), "available").lower()
                source = f"run_manifest.json: environment.runtime.python ({rm_path})"
                if py.get("reason"):
                    detail = _first_str(py.get("reason"))
            elif env_deps:
                lv = _lock_version(env_deps, "Python", "Python")
                if lv:
                    version_txt, status, lock_detail = lv
                    source = (f"env_lock:{lock_path}" if facts["env_lock"].get("available")
                              else f"run_manifest.json:environment.lock ({rm_path})")
                    detail = f"{detail}; {lock_detail}" if detail else lock_detail
        elif runtime_kind == "r_runtime":
            r_info = runtime.get("r") if isinstance(runtime.get("r"), dict) else {}
            if r_info:
                version_txt = _first_str(r_info.get("version"), "not available" if r_info.get("status") in ("unavailable", "not_collected") else "not recorded")
                status = _first_str(r_info.get("status"), "available").lower()
                source = f"run_manifest.json: environment.runtime.r ({rm_path})"
                if r_info.get("reason"):
                    detail = _first_str(r_info.get("reason"))
            elif env_deps:
                lv = _lock_version(env_deps, "R", "R")
                if lv:
                    version_txt, status, lock_detail = lv
                    source = (f"env_lock:{lock_path}" if facts["env_lock"].get("available")
                              else f"run_manifest.json:environment.lock ({rm_path})")
                    detail = f"{detail}; {lock_detail}" if detail else lock_detail
        elif fallback_kind == "quarto":
            if rm and isinstance(rm.get("quarto"), dict):
                version_txt, status, reason = _entry_to_version(rm["quarto"])
                source = f"run_manifest.json ({rm_path})"
                if reason:
                    detail = reason
            elif env_deps:
                lv = _lock_version(env_deps, "Quarto", "Quarto")
                if lv:
                    version_txt, status, lock_detail = lv
                    source = (f"env_lock:{lock_path}" if facts["env_lock"].get("available")
                              else f"run_manifest.json:environment.lock ({rm_path})")
                    detail = f"{detail}; {lock_detail}" if detail else lock_detail
        elif runtime_kind in ("python_pkg", "r_pkg"):
            mapping = py_versions if runtime_kind == "python_pkg" else r_versions
            hit = _lookup_version_entry(mapping, component)
            if hit:
                hit_key, value = hit
                version_txt, status, reason = _entry_to_version(value)
                source = (f"run_manifest.json: package_versions."
                          f"{'python' if runtime_kind == 'python_pkg' else 'r'}.{hit_key} ({rm_path})")
                if reason:
                    detail = f"{detail}; {reason}" if detail else reason
            elif env_deps:
                lv = _lock_version(env_deps, component,
                                   "R" if runtime_kind == "r_pkg" else "Python")
                if lv:
                    version_txt, status, lock_detail = lv
                    source = (f"env_lock:{lock_path}" if facts["env_lock"].get("available")
                              else f"run_manifest.json:environment.lock ({rm_path})")
                    detail = f"{detail}; {lock_detail}" if detail else lock_detail
        else:
            if actual_entry:
                version_txt, status, reason = actual_entry
        if source_hint and source == "not available":
            source = source_hint
        if not version_txt:
            version_txt = "not recorded"
        return {
            "component": component,
            "role": role,
            "version": version_txt,
            "source": source,
            "status": status,
            "detail": detail or "",
        }

    rows = []
    # Runtime tooling actually involved in the workflow.
    rows.append(make_row("Python", "runtime", runtime_kind="py_runtime"))
    if any(c in facts["used_citations"] for c in ("r", "deseq2", "limma", "wgcna",
                                                   "fgsea", "gsva", "clusterprofiler",
                                                   "reactomepa", "dose", "topgo",
                                                   "pathview")):
        rows.append(make_row("R", "runtime", runtime_kind="r_runtime"))
    rows.append(make_row("Snakemake", "workflow engine", runtime_kind="python_pkg"))
    if "quarto" in facts["used_citations"]:
        rows.append(make_row("Quarto", "report rendering", fallback_kind="quarto"))
    # Packages credited by actually executed analyses.
    for (pkg, runtime_kind), info in sorted(facts["used_packages"].items()):
        if pkg == "snakemake":
            continue  # already emitted as workflow engine above
        role = "; ".join(sorted(set(info.get("roles") or []))) or "workflow"
        kind = "r_pkg" if str(runtime_kind).lower().startswith("r") else "python_pkg"
        rows.append(make_row(pkg, role, runtime_kind=kind))
    # Organism / annotation / resource provenance (never invented versions).
    organism = facts.get("organism") or {}
    org_profile = (facts["plan"].get("resources") or {}).get("organism_profiles") or {}
    rows.append({
        "component": "organism_profile",
        "role": "organism/annotation",
        "version": _first_str(organism.get("profile_key") or organism.get("code"), "not recorded"),
        "source": "analysis_plan.json: resources.organism_profiles",
        "status": "resolved" if not organism.get("unresolved") else "unresolved",
        "detail": (
            f"name={_first_str(organism.get('name'), 'NA')}; "
            f"code={_first_str(organism.get('code'), 'NA')}; "
            f"kingdom={_first_str(organism.get('kingdom'), 'NA')}; "
            f"legacy={_bool_str(organism.get('legacy', True))}; "
            f"sha256={_first_str(org_profile.get('sha256'), 'not recorded')}"
        ),
    })
    ann = facts.get("annotation_resources") or {}
    if ann.get("available") and isinstance(ann.get("manifest"), dict):
        man = ann["manifest"]
        created = _first_str(man.get("created") or man.get("generated"), "not recorded")
        rows.append({
            "component": "annotation_cache",
            "role": "annotation",
            "version": created,
            "source": f"annotation manifest: {ann.get('path')}",
            "status": "available",
            "detail": (
                f"n_genes={_first_str(man.get('n_genes'), 'NA')}; "
                f"n_genes_with_symbol={_first_str(man.get('n_genes_with_symbol'), 'NA')}; "
                f"collections={','.join(sorted((man.get('collections') or {}).keys())) if isinstance(man.get('collections'), dict) else 'NA'}"
            ),
        })
        orgdb = organism.get("orgdb") if isinstance(organism.get("orgdb"), dict) else {}
        orgdb_pkg = _first_str(orgdb.get("package"))
        if orgdb_pkg:
            rows.append(make_row(orgdb_pkg, "annotation package", runtime_kind="r_pkg"))
    elif ann:
        rows.append({
            "component": "annotation_cache",
            "role": "annotation",
            "version": "not available",
            "source": "annotation_resources",
            "status": "unavailable",
            "detail": _first_str(ann.get("reason"), "annotation manifest not available"),
        })
    wp_meta = ((facts["plan"].get("resources") or {}).get("wikipathways") or {})
    if steps_enabled(facts, "wikipathways_gmt"):
        meta = wp_meta.get("meta") if isinstance(wp_meta.get("meta"), dict) else {}
        ver = _first_str(meta.get("version") or meta.get("created") or meta.get("fetched"),
                         "not recorded")
        rows.append({
            "component": "wikipathways_gmt",
            "role": "annotation resource",
            "version": ver,
            "source": f"analysis_plan.json: resources.wikipathways ({_first_str(wp_meta.get('gmt_file'), 'not available')})",
            "status": "available" if wp_meta.get("exists") else "not_available",
            "detail": (
                f"meta_exists={_bool_str(wp_meta.get('meta_exists'))}; "
                f"sha256={_first_str(wp_meta.get('sha256'), 'not recorded')}"
            ),
        })
    # Environment lock provenance row (always factual if file exists).
    lock_sha = _sha256_file(_resolve(facts["root"], facts["env_lock"].get("path")))
    rows.append({
        "component": "environment_lock",
        "role": "environment provenance",
        "version": (lock_sha[:12] if lock_sha else "not recorded"),
        "source": f"env_lock:{lock_path}",
        "status": "available" if lock_sha else "not_available",
        "detail": _first_str(facts["env_lock"].get("reason"), "sha256 prefix of environment lock" if lock_sha else ""),
    })
    # Deduplicate by (component, role) preserving order.
    seen = set()
    out = []
    for row in rows:
        key = (row["component"], row["role"])
        if key in seen:
            continue
        seen.add(key)
        out.append(row)
    return out


def steps_enabled(facts, sid):
    return bool(((facts.get("plan") or {}).get("steps") or {}).get(sid, {}).get("enabled"))


def _build_bibtex(used_citations):
    keys = sorted(k for k in used_citations if k in CITATIONS)
    if not keys:
        return ""
    return "\n\n".join(CITATIONS[k] for k in keys) + "\n"


# ---------------------------------------------------------------------------
# Methods content (structured blocks shared by Markdown and DOCX)
# ---------------------------------------------------------------------------
def _fmt(value, default="not recorded"):
    if value is None:
        return default
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, (list, tuple)):
        vals = [_fmt(v, "") for v in value]
        vals = [v for v in vals if v]
        return "; ".join(vals) if vals else default
    if isinstance(value, dict):
        if not value:
            return default
        return "; ".join(f"{k}={_fmt(v, '')}" for k, v in value.items())
    s = str(value).strip()
    return s if s else default


def _threshold_text(thresholds):
    if not isinstance(thresholds, dict) or not thresholds:
        return "not recorded"
    return "; ".join(f"{k}={_fmt(v)}" for k, v in sorted(thresholds.items()))


def build_methods_blocks(facts):
    blocks = []
    plan = facts["plan"]
    organism = facts.get("organism") or {}
    samples = facts["samples"]
    models = facts["models"]

    def para(text):
        blocks.append({"type": "paragraph", "text": text})

    def heading(text, level=2):
        blocks.append({"type": "heading", "level": level, "text": text})

    def bullets(items):
        items = [str(x) for x in items if str(x).strip()]
        if items:
            blocks.append({"type": "bullet", "items": items})

    def table(headers, rows):
        if rows:
            blocks.append({"type": "table", "headers": headers, "rows": rows})

    blocks.append({"type": "heading", "level": 1, "text": "Methods"})
    para(
        "This editable draft was generated automatically from the effective "
        "configuration, sample table, step manifests and provenance available "
        "at run time. Only analyses recorded as performed are described as "
        "performed; skipped steps, descriptive models and fallbacks are "
        "reported explicitly. Values not present in the recorded manifests or "
        "environment lock are marked as not recorded rather than invented."
    )

    # ---- Study design and samples --------------------------------------
    heading("Study design and samples")
    profile_name = _first_str(organism.get("name"), "not recorded")
    profile_code = _first_str(organism.get("code"), "not recorded")
    profile_key = _first_str(organism.get("profile_key"), "unresolved")
    species = _first_str(plan.get("species") or facts["config"].get("species"), "not recorded")
    para(
        f"Species: {species}. Organism profile: {profile_name} "
        f"(profile={profile_key}, code={profile_code}, "
        f"kingdom={_first_str(organism.get('kingdom'), 'not recorded')}, "
        f"legacy_pipeline_applicable={_fmt(bool(organism.get('legacy', True)))})."
    )
    if organism.get("unresolved"):
        para("Warning: the organism/species profile could not be resolved; only "
             "explicitly recorded facts are reported.")
    if samples.get("available"):
        para(
            f"The sample table contained {samples['n_samples']} sample(s)"
            + (f" with metadata columns: {', '.join(samples['metadata_columns'])}." if samples["metadata_columns"] else ".")
            + f" {len(models)} configured model(s) were evaluated."
        )
    else:
        para(
            f"The sample table was not available ({samples.get('reason') or 'unknown reason'}); "
            f"sample counts are not recorded. {len(models)} configured model(s) were present in the configuration."
        )
    if models:
        rows = []
        for m in models:
            # model status summary
            if m.get("descriptive"):
                status = "descriptive two-sample"
            elif m.get("performed"):
                status = "inferential DE performed"
            elif m.get("modern_status") in ("missing_manifest", "skipped"):
                status = m["modern_status"].replace("_", " ")
            else:
                status = str(m.get("modern_status") or "not performed")
            cfg = m.get("config") or {}
            design_parts = []
            if _first_str(m.get("design_formula_used")):
                design_parts.append(f"used: {m['design_formula_used']}")
            elif _first_str(m.get("design_formula_display")):
                design_parts.append(f"reported: {m['design_formula_display']}")
            elif cfg.get("formula"):
                design_parts.append(f"configured: {cfg.get('formula')}")
            else:
                design_parts.append("derived from model name/predictors")
            if _first_str(m.get("coefficient")) or cfg.get("coefficient"):
                design_parts.append(f"coefficient={_first_str(m.get('coefficient') or cfg.get('coefficient'))}")
            if m.get("contrast") or cfg.get("contrast"):
                design_parts.append(f"contrast={_fmt(m.get('contrast') or cfg.get('contrast'))}")
            refs = cfg.get("reference_levels")
            if isinstance(refs, dict) and refs:
                design_parts.append("reference_levels=" + _fmt(refs))
            elif isinstance(m.get("reference_levels"), dict) and m["reference_levels"]:
                design_parts.append("reference_levels=" + _fmt(m["reference_levels"]))
            else:
                design_parts.append("reference_levels=not configured")
            rows.append([
                m["name"], m["slug"], status, "; ".join(design_parts),
                _first_str(m.get("effect_description"), "not recorded"),
            ])
        table(["model", "slug", "status", "design", "effect_description"], rows)
    groups = facts.get("sample_groups") or []
    if groups:
        para(
            "Sample counts per configured model predictor are recorded in "
            "`supplementary_tables/sample_groups.tsv` and the sample metadata "
            "in `supplementary_tables/samples.tsv`."
        )

    # ---- Annotation resources -----------------------------------------
    ann = facts.get("annotation_resources") or {}
    heading("Organism annotation resources")
    if ann.get("available"):
        man = ann.get("manifest") or {}
        para(
            f"Cached organism annotation was available at `{ann.get('path')}` "
            f"with { _fmt(man.get('n_genes')) } annotated gene(s) "
            f"({ _fmt(man.get('n_genes_with_symbol')) } with symbol, "
            f"{ _fmt(man.get('n_genes_with_entrez')) } with Entrez ID)."
        )
        cols = man.get("collections") if isinstance(man.get("collections"), dict) else {}
        ok_cols = []
        bad_cols = []
        for name in sorted(cols):
            val = cols[name]
            st = val.get("status") if isinstance(val, dict) else val
            if st is None:
                continue
            if str(st).lower().startswith("ok"):
                ok_cols.append(f"{name} ({_fmt(val.get('n_terms') if isinstance(val, dict) else None, 'n/a')} terms)")
            else:
                bad_cols.append(f"{name}: {st}")
        if ok_cols:
            para("Annotation gene-set collections recorded as available: " + "; ".join(ok_cols) + ".")
        if bad_cols:
            para("Annotation collections with skipped/unavailable status are listed under skipped/fallbacks: " + "; ".join(bad_cols) + ".")
    elif ann.get("reason"):
        para(f"No annotation resource manifest was available: {ann.get('reason')}.")
    else:
        para("No annotation resource manifest was available.")

    # ---- Differential expression ---------------------------------------
    heading("Differential expression analysis")
    inferential_models = [m for m in models if m.get("performed") and m.get("de_methods")]
    if inferential_models:
        para(
            "Inferential differential expression results were recorded for "
            f"{len(inferential_models)} model(s). Method calls were read from "
            "the recorded manifests and output tables."
        )
        for m in inferential_models:
            heading(f"{m['name']} ({m['slug']})", level=3)
            detail_bits = []
            if m.get("effect_description"):
                detail_bits.append(f"effect: {m['effect_description']}")
            if m.get("design_formula_used") or m.get("design_formula_display"):
                detail_bits.append(
                    "design formula: "
                    + (m.get("design_formula_used") or m.get("design_formula_display"))
                )
            if m.get("coefficient"):
                detail_bits.append(f"coefficient: {m['coefficient']}")
            if m.get("contrast"):
                detail_bits.append(f"contrast: {_fmt(m['contrast'])}")
            if m.get("n_samples_used") is not None:
                detail_bits.append(f"samples used: {m['n_samples_used']}")
            cfg_refs = (m.get("config") or {}).get("reference_levels")
            if not (isinstance(cfg_refs, dict) and cfg_refs):
                cfg_refs = m.get("reference_levels")
            if isinstance(cfg_refs, dict) and cfg_refs:
                detail_bits.append(f"reference levels: {_fmt(cfg_refs)}")
            if detail_bits:
                para("; ".join(detail_bits) + ".")
            method_lines = []
            for meth in m["de_methods"]:
                key = meth.get("method_key")
                if key in ("deseq2_apeglm", "deseq2_mle"):
                    if key == "deseq2_apeglm":
                        method_lines.append(
                            "DESeq2 (negative-binomial GLM with Wald test) was used with "
                            f"apeglm LFC shrinkage applied; output `{meth.get('output_file')}`."
                        )
                    else:
                        method_lines.append(
                            "DESeq2 was used with unshrunken MLE log2 fold changes "
                            "(apeglm shrinkage was requested but not applied; this is "
                            f"recorded as a fallback: {_fmt(meth.get('detail'), 'reason not recorded')}); "
                            f"output `{meth.get('output_file')}`."
                        )
                elif key == "limma_voom":
                    method_lines.append(
                        "limma-voom was used (TMM normalization with edgeR and voom "
                        f"precision weights); output `{meth.get('output_file')}`."
                    )
                elif key == "limma_trend":
                    method_lines.append(
                        "limma-trend was used on log2-CPM values with empirical Bayes "
                        f"moderation; output `{meth.get('output_file')}`."
                    )
                elif key == "fgsea":
                    method_lines.append(
                        "fgsea gene set enrichment was run"
                        + (f" ({meth.get('detail')})" if meth.get("detail") else "")
                        + f"; output `{meth.get('output_file')}`."
                    )
                elif key == "gsva":
                    method_lines.append(
                        "GSVA gene set variation scores were computed"
                        + (f" ({meth.get('detail')})" if meth.get("detail") else "")
                        + f"; output `{meth.get('output_file')}`."
                    )
                elif key == "ssgsea":
                    method_lines.append(
                        f"ssGSEA gene set variation scores were computed; output `{meth.get('output_file')}`."
                    )
            bullets(method_lines)
        de_rows = []
        for meth in facts["methods"]:
            de_rows.append([
                meth.get("model"), meth.get("slug"), meth.get("method_key"),
                meth.get("method_label"), meth.get("role"), meth.get("status"),
                meth.get("fallback"), meth.get("output_file"), meth.get("detail"),
            ])
        table(["model", "slug", "method_key", "method", "role", "status",
               "fallback", "output_file", "detail"], de_rows)
    else:
        para("No inferential differential expression analysis was recorded in the available manifests.")
        table(["model", "slug", "method_key", "method", "role", "status",
               "fallback", "output_file", "detail"], [])

    # ---- Descriptive two-sample models ---------------------------------
    if facts.get("descriptive"):
        heading("Descriptive two-sample models")
        para(
            "The following models had fewer than three samples with complete "
            "predictor values and were analysed in descriptive two-sample mode. "
            "Only descriptive log2 fold changes (difference of group mean "
            "log2-CPM) were computed; no inferential p-values or adjusted "
            "p-values were produced, and inferential/pathway methods were not "
            "applicable to these models."
        )
        items = []
        for d in facts["descriptive"]:
            items.append(
                f"{d.get('name')} ({d.get('slug')}): groups {d.get('groups')}; "
                f"samples used={_fmt(d.get('n_samples_used'))}; "
                f"effect={_fmt(d.get('effect_description'), 'descriptive log2FC')}; "
                f"output `{_fmt(d.get('output_file'), 'de_log2fc_only.tsv')}`."
            )
        bullets(items)

    # ---- Gene set / pathway / enrichment -------------------------------
    heading("Gene set and pathway analyses")
    enrich_entries = [e for e in facts.get("enrichplot") or [] if e.get("status")
                      and not _status_is_skipped(e.get("status"))
                      and not _status_is_failed(e.get("status"))
                      and e.get("files")]
    gene_set_methods = [m for m in facts["methods"]
                        if m.get("method_key") in ("fgsea", "gsva", "ssgsea")]
    legacy_enrich = []
    for sid, val in (facts.get("legacy") or {}).items():
        if not (sid.startswith("enrichment_") or sid.startswith("profile_")):
            continue
        if isinstance(val, list):
            if any(x.get("performed") for x in val):
                legacy_enrich.append(sid)
        elif isinstance(val, dict) and val.get("performed"):
            legacy_enrich.append(sid)
    if gene_set_methods or enrich_entries or legacy_enrich:
        if gene_set_methods:
            by_model = {}
            for m in gene_set_methods:
                by_model.setdefault(f"{m.get('model')} ({m.get('slug')})", []).append(m)
            for label, items in by_model.items():
                lines = []
                for it in items:
                    if it["method_key"] == "fgsea":
                        lines.append(
                            "fgsea enrichment was run"
                            + (f" ({it.get('detail')})" if it.get("detail") else "")
                            + f"; output `{it.get('output_file')}`."
                        )
                    elif it["method_key"] == "gsva":
                        lines.append(
                            "GSVA scores were computed"
                            + (f" ({it.get('detail')})" if it.get("detail") else "")
                            + f"; output `{it.get('output_file')}`."
                        )
                    elif it["method_key"] == "ssgsea":
                        lines.append(
                            f"ssGSEA scores were computed; output `{it.get('output_file')}`."
                        )
                heading(label, level=3)
                bullets(lines)
        if enrich_entries:
            para(
                "Over-representation analysis (ORA) and enrichment visualisation "
                "were performed with clusterProfiler/enrichplot from the "
                "manifest-declared DE table(s):"
            )
            items = []
            for e in enrich_entries:
                bits = [
                    f"{e.get('model')} ({e.get('slug')})",
                    f"DE source={_fmt(e.get('de_method'), 'not recorded')}",
                    f"gene sets={_fmt(e.get('gene_sets'))}",
                    f"padj_cutoff={_fmt(e.get('padj_cutoff'))}",
                    f"lfc_cutoff={_fmt(e.get('lfc_cutoff'))}",
                    f"min_ora_genes={_fmt(e.get('min_ora_genes'))}",
                    f"significant_input_genes={_fmt(e.get('n_significant_strict'))}",
                ]
                ora_rows = _records(e.get("ora"))
                ok_db = []
                for row in ora_rows:
                    if _first_str(row.get("status")).lower().startswith("ok"):
                        ok_db.append(f"{_first_str(row.get('database'))} ({_fmt(row.get('n_terms'))} terms)")
                if ok_db:
                    bits.append("ORA databases=" + ", ".join(ok_db))
                if e.get("gsea_status"):
                    bits.append(f"GSEA plotting status={e.get('gsea_status')}")
                items.append("; ".join(bits) + ".")
            bullets(items)
        if legacy_enrich:
            bullets([
                f"Legacy enrichment/expression-profile step `{sid}` produced recorded output files."
                for sid in sorted(set(legacy_enrich))
            ])
    else:
        para("No gene set or pathway analysis was recorded in the available manifests.")

    # ---- QC / annotation coverage --------------------------------------
    heading("Quality control and annotation coverage")
    qc = facts.get("qc") or {}
    if qc.get("performed"):
        qm = qc.get("manifest") or {}
        qbits = [
            f"samples total={_fmt(qm.get('n_samples_total'))}",
            f"samples preserved={_fmt(qm.get('n_samples_preserved'))}",
            f"samples flagged={_fmt(qm.get('n_samples_flagged'))}",
            f"genes={_fmt(qm.get('n_genes'))}",
            f"warning_count={_fmt(qm.get('warning_count'))}",
        ]
        if isinstance(qm.get("warnings_by_code"), dict) and qm["warnings_by_code"]:
            qbits.append("warnings_by_code=" + _fmt(qm["warnings_by_code"]))
        para(
            "Experiment QC and model design diagnostics were performed: "
            + "; ".join(qbits) + "."
        )
        th = qm.get("thresholds") or facts["thresholds"].get("qc_manifest")
        if th:
            para("QC thresholds: " + _threshold_text(th) + ".")
        status_bits = []
        for key in ("pca_status", "mds_status", "correlation_status",
                    "clustering_status", "design_status"):
            if key in qm and qm.get(key) is not None:
                status_bits.append(f"{key}={_fmt(qm.get(key))}")
        if status_bits:
            para("QC component statuses: " + "; ".join(status_bits) + ".")
    elif qc.get("available") or facts["steps"].get("qc", {}).get("enabled"):
        para("QC results were not recorded as performed: "
             + _fmt(qc.get("reason") or "QC manifest unavailable") + ".")
    else:
        para("QC was not performed (step disabled or skipped).")

    cov = facts.get("annotation_coverage") or {}
    if cov.get("performed"):
        cm = cov.get("manifest") or {}
        bits = [
            f"annotation genes={_fmt(cm.get('n_annotation_genes'))}",
            f"input universe status={_fmt(cm.get('input_universe_status'))}",
            f"input universe genes={_fmt(cm.get('input_universe_genes'))}",
            f"set size range={_fmt(cm.get('min_set_size'))}-{_fmt(cm.get('max_set_size'))}",
        ]
        unav = _as_list(cm.get("unavailable_sources"))
        if unav:
            bits.append("unavailable sources=" + "; ".join(unav))
        para("Annotation coverage assessment was performed: " + "; ".join(bits) + ".")
    elif cov.get("available") or facts["steps"].get("annotation_coverage", {}).get("enabled"):
        para("Annotation coverage results were not recorded as performed: "
             + _fmt(cov.get("reason") or "annotation coverage manifest unavailable") + ".")
    else:
        para("Annotation coverage assessment was not performed (step disabled or skipped).")

    # ---- WGCNA / cross_model / de_comparison / legacy ------------------
    wg = facts.get("wgcna") or {}
    if wg.get("performed"):
        heading("Weighted gene co-expression network analysis (WGCNA)")
        wm = wg.get("manifest") or {}
        bits = [
            f"input genes={_fmt(wm.get('n_input_genes'))}",
            f"selected genes={_fmt(wm.get('n_selected_genes'))}",
            f"max_genes={_fmt(wm.get('max_genes'))}",
            f"soft_power={_fmt(wm.get('soft_power'))}",
            f"min_module_size={_fmt(wm.get('min_module_size'))}",
            f"merge_cut_height={_fmt(wm.get('merge_cut_height'))}",
            f"modules={_fmt(wm.get('n_modules'))}",
            f"traits={_fmt(wm.get('traits'))}",
            f"scale_free_r2={_fmt(wm.get('scale_free_r2'))}",
        ]
        para(
            "WGCNA was performed on the recorded selected genes and traits ("
            + "; ".join(bits) + ")."
        )

    xm = facts.get("cross_model") or {}
    if xm.get("performed"):
        heading("Cross-model comparison")
        m = xm.get("manifest") or {}
        bits = [
            f"models configured={_fmt(m.get('n_models_configured'))}",
            f"inferential={_fmt(m.get('n_models_inferential'))}",
            f"descriptive={_fmt(m.get('n_models_descriptive'))}",
            f"unavailable={_fmt(m.get('n_models_unavailable'))}",
            f"gene_set_status={_fmt(m.get('geneset_status'))}",
            f"descriptive_separated={_fmt(m.get('descriptive_separated'))}",
        ]
        para(
            "A study-wide cross-model comparison was performed ("
            + "; ".join(bits) + "). Inferential and descriptive two-sample "
            "models were kept in separate matrices, plots and intersections."
        )
        th = m.get("thresholds") or facts["thresholds"].get("cross_model")
        if th:
            para("Cross-model thresholds/options: " + _threshold_text(th) + ".")

    dc_entries = [e for e in facts.get("de_comparison") or []
                  if e.get("comparison_performed") == "true"]
    if dc_entries:
        heading("Per-model DE method comparison")
        para(
            "Within-model agreement between available DE methods was compared "
            "using the configured thresholds. This agreement check is not an "
            "independent validation of either method."
        )
        items = []
        for e in dc_entries:
            items.append(
                f"{e.get('model')} ({e.get('slug')}): usable_methods="
                f"{e.get('usable_methods')}; missing_methods={e.get('missing_methods')}; "
                f"thresholds={_fmt(e.get('thresholds'))}; "
                f"effect={_fmt(e.get('effect_description'), 'not recorded')}."
            )
        bullets(items)

    # Legacy performed steps description
    legacy_bits = []
    for sid in ("prepare", "summaries"):
        val = (facts.get("legacy") or {}).get(sid)
        if isinstance(val, dict) and val.get("performed"):
            legacy_bits.append(f"legacy step `{sid}` produced recorded outputs")
    legacy_de = (facts.get("legacy") or {}).get("de") or []
    if legacy_de:
        for e in legacy_de:
            legacy_bits.append(
                f"legacy DE for {e.get('model')} ({e.get('slug')}) used "
                f"package={e.get('de_package')}, main_test={e.get('main_test')}"
            )
    for sid in ("heatmaps", "indetails", "kegg_viz"):
        val = (facts.get("legacy") or {}).get(sid)
        if isinstance(val, list):
            perf = [x for x in val if x.get("performed")]
            if perf:
                legacy_bits.append(
                    f"legacy step `{sid}` produced outputs for {len(perf)} model(s)"
                )
    if legacy_bits:
        heading("Legacy pipeline analyses")
        bullets([x + "." for x in legacy_bits])

    # ---- Software and resources ---------------------------------------
    heading("Software, resources and provenance")
    rm = facts.get("run_manifest") or {}
    if rm.get("available") and isinstance(rm.get("data"), dict):
        rm_data = rm["data"]
        git = rm_data.get("git") if isinstance(rm_data.get("git"), dict) else {}
        para(
            f"Provenance was recorded in `{rm.get('path')}` (run_id="
            f"{_fmt(rm_data.get('run_id'))}, status={_fmt(rm_data.get('status'))}, "
            f"git_sha={_fmt(git.get('sha'))}, dirty={_fmt(git.get('dirty'))})."
        )
        timings = rm_data.get("timings")
        if isinstance(timings, dict) and timings:
            simple = {k: v for k, v in timings.items()
                      if isinstance(v, (str, int, float, bool)) or v is None}
            if simple:
                para("Recorded run timings: " + _fmt(simple) + ".")
    else:
        para(
            f"`{rm.get('path')}` was not available "
            f"({_fmt(rm.get('reason'), 'not recorded')}); software versions "
            "were taken from the environment lock where possible and otherwise "
            "marked as not recorded."
        )
    res_cfg = facts.get("resources") or {}
    if res_cfg:
        disabled_steps = {
            sid for sid, st in (facts.get("steps") or {}).items()
            if not st.get("enabled")
        }
        res_items = {}
        for key, val in res_cfg.items():
            prefix = ""
            for suffix in ("_threads", "_mem_mb"):
                if key.endswith(suffix):
                    prefix = key[:-len(suffix)]
                    break
            if prefix == "enrichment":
                if not any(sid.startswith("enrichment_") and st.get("enabled")
                           for sid, st in (facts.get("steps") or {}).items()):
                    continue
            elif prefix == "annotation":
                if not ((facts.get("steps") or {}).get("annotation_resources") or {}).get("enabled"):
                    continue
            elif prefix and prefix in disabled_steps:
                continue
            res_items[key] = val
        if res_items:
            para("Configured workflow resources: " + _threshold_text(res_items) + ".")
    # Mention key versions only if available (never invent).
    key_rows = [r for r in facts.get("software") or []
                if r.get("component") in ("Python", "R", "Snakemake", "Quarto")]
    if key_rows:
        para(
            "Runtime/tool versions: "
            + "; ".join(
                f"{r['component']}={r['version']} ({r['status']})" for r in key_rows
            )
            + ". Full component versions, sources and statuses are in "
            "`software_versions.tsv`."
        )
    else:
        para("Software versions are recorded in `software_versions.tsv`.")
    para(
        "BibTeX references for the tools and methods actually used are in "
        "`references.bib`. Supplementary source tables are in "
        "`supplementary_tables/`."
    )

    # ---- Fallbacks and deviations --------------------------------------
    heading("Fallbacks and deviations")
    if facts.get("fallbacks"):
        bullets([
            f"[{f.get('code')}] {f.get('step')}"
            + (f" / model {f.get('model')}" if f.get("model") not in (None, "NA", "") else "")
            + f": {_fmt(f.get('detail'), 'no detail recorded')} "
            f"(source: {f.get('source')})."
            for f in facts["fallbacks"]
        ])
    else:
        para("No fallbacks were recorded in the available manifests or run manifest.")

    # ---- Skipped / not performed ---------------------------------------
    heading("Skipped or not performed analyses")
    skip_entries = list(facts.get("skipped") or [])
    if skip_entries:
        items = []
        for s in skip_entries:
            scope_parts = []
            if s.get("step") not in (None, "NA", ""):
                scope_parts.append(f"step `{s.get('step')}`")
            if s.get("model") not in (None, "NA", ""):
                scope_parts.append(f"model `{s.get('model')}`")
            scope = ", ".join(scope_parts) or "analysis"
            items.append(
                f"Not performed — {scope}: {s.get('code')} "
                f"({_fmt(s.get('status'))}; {_fmt(s.get('detail'), 'no detail recorded')})."
            )
        bullets(items)
    else:
        para("No skipped or not performed analyses were recorded.")
    if facts.get("warnings"):
        para(
            f"{len(facts['warnings'])} warning(s) were recorded; details are "
            "listed in `supplementary_tables/skipped_fallbacks.tsv`."
        )
    return blocks


def render_markdown(blocks):
    lines = []
    for block in blocks or []:
        kind = block.get("type")
        if kind == "heading":
            level = max(1, min(int(block.get("level", 1) or 1), 6))
            lines.append("#" * level + " " + str(block.get("text", "")))
            lines.append("")
        elif kind == "paragraph":
            text = str(block.get("text", "")).strip()
            if text:
                lines.append(text)
                lines.append("")
        elif kind == "bullet":
            items = block.get("items")
            if items is None:
                items = [block.get("text", "")]
            for item in items:
                lines.append(f"- {item}")
            if items:
                lines.append("")
        elif kind == "table":
            headers = [str(h) for h in (block.get("headers") or [])]
            rows = list(block.get("rows") or [])
            if not headers or not rows:
                continue
            lines.append("| " + " | ".join(
                h.replace("|", "\\|").replace("\n", " ") for h in headers
            ) + " |")
            lines.append("| " + " | ".join("---" for _ in headers) + " |")
            for row in rows:
                vals = list(row) if isinstance(row, (list, tuple)) else [row]
                vals = (vals + [""] * len(headers))[:len(headers)]
                lines.append("| " + " | ".join(
                    str(v).replace("|", "\\|").replace("\r", " ").replace("\n", " ")
                    for v in vals
                ) + " |")
            lines.append("")
    return "\n".join(lines).rstrip() + "\n"


# ---------------------------------------------------------------------------
# Supplementary tables
# ---------------------------------------------------------------------------
def _supplementary_tables(facts):
    tables = {}
    samples = facts["samples"]
    if samples.get("available"):
        headers = ["sample_id"] + list(samples.get("metadata_columns") or [])
        rows = []
        for r in samples["rows"]:
            rows.append([r.get("sample_id")] + [r.get(c, "") for c in samples["metadata_columns"]])
        tables["supplementary_tables/samples.tsv"] = (headers, rows)
    else:
        tables["supplementary_tables/samples.tsv"] = (
            ["sample_id", "status", "detail"],
            [["", "not_available", samples.get("reason") or "samples table unavailable"]],
        )

    tables["supplementary_tables/sample_groups.tsv"] = (
        ["model", "slug", "predictor", "level", "n_samples", "n_missing",
         "configured_reference_level", "is_reference", "contrast_numerator",
         "contrast_denominator", "status", "detail"],
        [
            [
                r.get("model"), r.get("slug"), r.get("predictor"), r.get("level"),
                r.get("n_samples"), r.get("n_missing"),
                r.get("configured_reference_level"), r.get("is_reference"),
                r.get("contrast_numerator"), r.get("contrast_denominator"),
                r.get("status"), r.get("detail"),
            ]
            for r in facts.get("sample_groups") or []
        ],
    )

    model_rows = []
    for m in facts["models"]:
        cfg = m.get("config") or {}
        if m.get("descriptive"):
            status = "descriptive_two_sample"
        elif m.get("performed"):
            status = "inferential_de_performed"
        elif m.get("modern_status") == "missing_manifest":
            status = "not_available"
        elif m.get("modern_status") == "skipped":
            reason = (facts["plan"].get("skip_reasons") or {}).get("modern_de") or {}
            status = f"skipped:{_first_str(reason.get('code'), 'skipped')}"
        else:
            status = _first_str(m.get("modern_status"), "not_performed")
        model_rows.append([
            m["name"], m["slug"], status,
            _first_str((m.get("modern") or {}).get("path"), "NA"),
            _first_str(cfg.get("formula"), "not configured"),
            _first_str(m.get("design_formula_display"), "not recorded"),
            _first_str(m.get("design_formula_used"), "not recorded"),
            _first_str(m.get("coefficient") or cfg.get("coefficient"), "not configured"),
            _fmt(m.get("contrast") or cfg.get("contrast"), "not configured"),
            _fmt(m.get("reference_levels") or cfg.get("reference_levels"), "not configured"),
            m.get("n_samples_used") if m.get("n_samples_used") is not None else "NA",
            _first_str(m.get("effect_description"), "NA"),
        ])
    tables["supplementary_tables/models_design.tsv"] = (
        ["model", "slug", "status", "manifest", "configured_formula",
         "manifest_design_formula", "design_formula_used", "coefficient",
         "contrast", "reference_levels", "n_samples_used", "effect_description"],
        model_rows,
    )

    de_rows = []
    for meth in facts.get("methods") or []:
        de_rows.append([
            meth.get("model"), meth.get("slug"), meth.get("method_key"),
            meth.get("method_label"), meth.get("role"), meth.get("status"),
            meth.get("shrinkage_applied"), meth.get("fallback"),
            meth.get("output_file"), meth.get("effect_description"), meth.get("detail"),
        ])
    # Explicit not-run rows for models without any credited methods so missing
    # data is never represented as zeros.
    models_with_methods = {r[1] for r in de_rows}
    for m in facts["models"]:
        if m["slug"] in models_with_methods:
            continue
        status = "descriptive_two_sample" if m.get("descriptive") else (
            "not_available" if m.get("modern_status") == "missing_manifest"
            else "skipped_or_not_performed"
        )
        de_rows.append([
            m["name"], m["slug"], "not_performed", "not applicable / not performed",
            "none", status, "false", "false", "NA", "NA",
            "no DE method output tables were recorded for this model",
        ])
    tables["supplementary_tables/de_methods.tsv"] = (
        ["model", "slug", "method_key", "method", "role", "status",
         "shrinkage_applied", "fallback", "output_file", "effect_description",
         "detail"],
        de_rows,
    )

    dc_rows = []
    for e in facts.get("de_comparison") or []:
        dc_rows.append([
            e.get("model"), e.get("slug"), e.get("status"), e.get("status_code"),
            e.get("comparison_performed"), e.get("usable_methods"),
            e.get("missing_methods"), e.get("n_methods_usable"),
            e.get("n_methods_candidates"), _fmt(e.get("thresholds")),
            e.get("effect_description"), e.get("detail"), e.get("path"),
        ])
    if not dc_rows:
        reason = ((facts["plan"].get("skip_reasons") or {}).get("de_comparison") or {})
        dc_rows.append([
            "NA", "NA", "not_available", "not_performed", "false", "NA", "NA",
            "NA", "NA", "NA", "NA",
            _first_str(reason.get("detail"), "de_comparison manifest/results not available"),
            "NA",
        ])
    tables["supplementary_tables/de_comparison.tsv"] = (
        ["model", "slug", "status", "status_code", "comparison_performed",
         "usable_methods", "missing_methods", "n_methods_usable",
         "n_methods_candidates", "thresholds", "effect_description", "detail",
         "manifest"],
        dc_rows,
    )

    qc = facts.get("qc") or {}
    qm = qc.get("manifest") if isinstance(qc.get("manifest"), dict) else {}
    if qc.get("performed") and qm:
        tables["supplementary_tables/qc_summary.tsv"] = (
            ["status", "n_samples_total", "n_samples_preserved", "n_samples_flagged",
             "n_genes", "n_variable_genes", "n_genes_selected", "design_models",
             "warning_count", "warnings_by_code", "thresholds",
             "pca_status", "mds_status", "correlation_status", "clustering_status",
             "design_status", "counts_cache_status", "source"],
            [[
                _first_str(qm.get("status"), "ok"),
                qm.get("n_samples_total"), qm.get("n_samples_preserved"),
                qm.get("n_samples_flagged"), qm.get("n_genes"),
                qm.get("n_variable_genes"), qm.get("n_genes_selected"),
                qm.get("design_models"), qm.get("warning_count"),
                _fmt(qm.get("warnings_by_code")), _fmt(qm.get("thresholds")),
                qm.get("pca_status"), qm.get("mds_status"),
                qm.get("correlation_status"), qm.get("clustering_status"),
                _fmt(qm.get("design_status")),
                _fmt((qm.get("counts_cache") or {}).get("status")
                     if isinstance(qm.get("counts_cache"), dict) else None),
                qc.get("path"),
            ]],
        )
    else:
        tables["supplementary_tables/qc_summary.tsv"] = (
            ["status", "n_samples_total", "n_samples_preserved", "n_samples_flagged",
             "n_genes", "n_variable_genes", "n_genes_selected", "design_models",
             "warning_count", "warnings_by_code", "thresholds",
             "pca_status", "mds_status", "correlation_status", "clustering_status",
             "design_status", "counts_cache_status", "source"],
            [["not_available", "NA", "NA", "NA", "NA", "NA", "NA", "NA", "NA",
              "NA", "NA", "NA", "NA", "NA", "NA", "NA", "NA",
              _first_str(qc.get("reason"), "QC results not recorded")]],
        )

    # Resources / timings table
    rows = []
    for key, val in sorted((facts.get("resources") or {}).items()):
        rows.append(["configured_resource", key, _fmt(val), "ok",
                     "config.resources"])
    cfg_thresholds = facts.get("thresholds") or {}
    for key, val in sorted(cfg_thresholds.items()):
        rows.append(["threshold", key, _fmt(val), "recorded",
                     f"config/manifest:{key}"])
    for comp in facts.get("software") or []:
        rows.append([
            "software", comp.get("component"), comp.get("version"),
            comp.get("status"), comp.get("source"),
        ])
    rm = (facts.get("run_manifest") or {}).get("data") or {}
    timings = rm.get("timings") if isinstance(rm, dict) else None
    if isinstance(timings, dict):
        for key, val in sorted(timings.items()):
            if isinstance(val, (dict, list)):
                val_txt = _fmt(val)
            else:
                val_txt = _fmt(val)
            rows.append(["timing", key, val_txt, "recorded",
                         f"run_manifest.json:{facts['run_manifest'].get('path')}"])
    if not isinstance(timings, dict) or not timings:
        rows.append(["timing", "run_timings", "not available", "not_recorded",
                     _first_str(facts["run_manifest"].get("reason"),
                                "timings not recorded")])
    env_runtime = ((rm.get("environment") or {}).get("runtime") or {}) if isinstance(rm, dict) else {}
    for key in ("python", "r"):
        info = env_runtime.get(key) if isinstance(env_runtime, dict) else None
        if isinstance(info, dict):
            rows.append(["runtime", key, _fmt(info.get("version")),
                         _first_str(info.get("status"), "recorded"),
                         "run_manifest.json:environment.runtime"])
    if facts.get("env_lock", {}).get("available"):
        rows.append([
            "environment_lock", "dependencies",
            f"{len(facts['env_lock'].get('dependencies') or [])} entries",
            "available", facts["env_lock"].get("path"),
        ])
    tables["supplementary_tables/resources_timings.tsv"] = (
        ["category", "key", "value", "status", "source"], rows,
    )

    # Skipped / descriptive / fallback / warning table
    rows = []
    for entry in (facts.get("skipped") or []) + (facts.get("fallbacks") or []) + (facts.get("warnings") or []):
        rows.append([
            entry.get("category"), entry.get("scope"), entry.get("model"),
            entry.get("step"), entry.get("code"), entry.get("status"),
            entry.get("detail"), entry.get("source"),
        ])
    tables["supplementary_tables/skipped_fallbacks.tsv"] = (
        ["category", "scope", "model", "step", "code", "status", "detail", "source"],
        rows,
    )
    return tables


# ---------------------------------------------------------------------------
# Manifest / writer
# ---------------------------------------------------------------------------
def _manifest_inputs(facts):
    root = facts["root"]
    entries = {}
    candidates = list(facts.get("input_files") or [])
    for cfg_key in ("samples",):
        p = _resolve(root, facts["config"].get(cfg_key))
        if p:
            candidates.append(p)
    cfg_path = root / "config" / "config.yaml"
    if cfg_path.exists():
        candidates.append(cfg_path)
    prof_path = ((facts["plan"].get("profile_source") or {}).get("path"))
    if prof_path:
        p = _resolve(root, prof_path)
        if p:
            candidates.append(p)
    seen = set()
    for p in candidates:
        if p is None:
            continue
        rel = _rel(p, root)
        if rel in seen:
            continue
        seen.add(rel)
        entries[rel] = {
            "path": rel,
            "exists": bool(p.exists() and p.is_file()),
            "sha256": _sha256_file(p),
        }
    return entries


def write_publication_outputs(root, config=None, results_dir=None, out_dir=None,
                              plan=None, config_path=None):
    """Generate all publication outputs + manifest. Returns manifest dict."""
    root = Path(root).resolve()
    config = config if isinstance(config, dict) else {}
    if results_dir is None:
        results_dir = config.get("results_dir", "results") or "results"
    results_abs = _resolve(root, results_dir)
    if out_dir is None:
        out_abs = results_abs / "publication"
    else:
        out_abs = _resolve(root, out_dir)
    out_abs.mkdir(parents=True, exist_ok=True)
    # Publish only the canonical publication file set; remove stale known
    # outputs (and the supplementary_tables directory) from earlier configs.
    if out_abs.name == "publication":
        for child in list(out_abs.iterdir()):
            try:
                if child.is_dir():
                    import shutil
                    shutil.rmtree(child)
                else:
                    child.unlink()
            except OSError:
                pass
    else:
        for rel in PUBLICATION_OUTPUTS:
            sub = rel[len("publication/"):] if rel.startswith("publication/") else rel
            if sub == "publication.manifest.json":
                continue
            target = out_abs / sub
            if target.is_dir():
                try:
                    import shutil
                    shutil.rmtree(target)
                except OSError:
                    pass
            elif target.exists():
                try:
                    target.unlink()
                except OSError:
                    pass

    facts = collect_facts(root, config, results_dir=results_dir, plan=plan)
    if config_path is not None:
        cp = Path(config_path)
        if cp.exists() and cp.is_file():
            facts.setdefault("input_files", []).append(cp)

    blocks = build_methods_blocks(facts)
    methods_md = render_markdown(blocks)
    _write_text(out_abs / "methods.md", methods_md)
    write_docx(out_abs / "methods.docx", blocks)

    software = facts.get("software") or []
    _write_tsv(
        out_abs / "software_versions.tsv",
        ["component", "role", "version", "source", "status", "detail"],
        [[r.get("component"), r.get("role"), r.get("version"), r.get("source"),
          r.get("status"), r.get("detail")] for r in software],
    )

    bib_text = facts.get("references") or ""
    _write_text(out_abs / "references.bib", bib_text)

    tables = _supplementary_tables(facts)
    for rel, (headers, rows) in tables.items():
        _write_tsv(out_abs / rel, headers, rows)

    # Manifest file list excludes the manifest itself (check_results contract).
    output_rels = [rel for rel in PUBLICATION_OUTPUTS if rel != "publication/publication.manifest.json"]
    files = []
    file_sizes = {}
    for rel in sorted(output_rels):
        sub = rel[len("publication/"):] if rel.startswith("publication/") else rel
        p = out_abs / sub
        files.append(sub)
        file_sizes[sub] = int(p.stat().st_size) if p.exists() else 0

    skip_counts = {}
    for s in facts.get("skipped") or []:
        code = str(s.get("code") or "skipped")
        skip_counts[code] = skip_counts.get(code, 0) + 1
    fallback_counts = {}
    for f in facts.get("fallbacks") or []:
        code = str(f.get("code") or "fallback")
        fallback_counts[code] = fallback_counts.get(code, 0) + 1

    manifest = {
        "schema_version": PUBLICATION_SCHEMA_VERSION,
        "step": PUBLICATION_STEP,
        "model": None,
        "status": "ok",
        "files": files,
        "file_sizes": file_sizes,
        "inputs": _manifest_inputs(facts),
        "facts": {
            "organism": {
                "profile_key": (facts.get("organism") or {}).get("profile_key"),
                "code": (facts.get("organism") or {}).get("code"),
                "name": (facts.get("organism") or {}).get("name"),
                "unresolved": bool((facts.get("organism") or {}).get("unresolved")),
            },
            "n_models_configured": len(facts.get("models") or []),
            "n_samples": (facts.get("samples") or {}).get("n_samples"),
            "samples_available": bool((facts.get("samples") or {}).get("available")),
            "steps_enabled": [sid for sid, st in (facts.get("steps") or {}).items()
                              if st.get("enabled")],
            "steps_skipped": skip_counts,
            "methods_used": sorted({
                m.get("method_key") for m in (facts.get("methods") or [])
                if m.get("method_key")
            }),
            "descriptive_models": [d.get("slug") for d in (facts.get("descriptive") or [])],
            "fallbacks": fallback_counts,
            "warnings_count": len(facts.get("warnings") or []),
            "references": sorted(facts.get("used_citations") or []),
            "software_components": [r.get("component") for r in software],
            "run_manifest_available": bool((facts.get("run_manifest") or {}).get("available")),
            "env_lock_available": bool((facts.get("env_lock") or {}).get("available")),
        },
    }
    _write_json(out_abs / "publication.manifest.json", manifest)
    return manifest


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def main(argv=None):
    ap = argparse.ArgumentParser(
        description="Generate publication Methods/DOCX, software versions, "
                    "BibTeX references and supplementary tables from manifests"
    )
    ap.add_argument("--root", default=None, help="Project root (default: repository root)")
    ap.add_argument("--config", default=None, help="Config YAML (default: <root>/config/config.yaml)")
    ap.add_argument(
        "--config-b64",
        default=None,
        help="Base64-encoded JSON of the effective merged config (preferred over --config contents)",
    )
    ap.add_argument("--results-dir", default=None, help="Results directory")
    ap.add_argument("--out-dir", default=None, help="Output directory (default: <results_dir>/publication)")
    ap.add_argument("--plan", default=None, help="Optional analysis_plan.json path")
    args = ap.parse_args(argv)

    root = Path(args.root).resolve() if args.root else Path(__file__).resolve().parents[2]
    config = {}
    config_path = None
    if args.config:
        config_path = _resolve(root, args.config)
        if not config_path or not config_path.exists():
            print(f"error: config not found: {args.config}", file=sys.stderr)
            return 1
    if args.config_b64:
        try:
            decoded = json.loads(base64.b64decode(args.config_b64).decode("utf-8"))
        except Exception as exc:
            print(f"error: cannot parse --config-b64: {exc}", file=sys.stderr)
            return 1
        if not isinstance(decoded, dict):
            print("error: --config-b64 must decode to a JSON object", file=sys.stderr)
            return 1
        config = decoded
    elif args.config:
        data = _read_yaml(config_path)
        if data is None:
            print(f"error: cannot parse config: {config_path}", file=sys.stderr)
            return 1
        config = data
    else:
        default_cfg = root / "config" / "config.yaml"
        if default_cfg.exists():
            config_path = default_cfg
            config = _read_yaml(default_cfg) or {}
    plan = None
    if args.plan:
        plan_path = _resolve(root, args.plan)
        if plan_path and plan_path.exists():
            plan = _read_json(plan_path)
        if plan is None:
            print(f"error: cannot read analysis plan: {args.plan}", file=sys.stderr)
            return 1
    try:
        manifest = write_publication_outputs(
            root,
            config=config,
            results_dir=args.results_dir,
            out_dir=args.out_dir,
            plan=plan,
            config_path=config_path,
        )
    except Exception as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1
    out_abs = _resolve(root, args.out_dir) if args.out_dir else (
        _resolve(root, args.results_dir or config.get("results_dir", "results")) / "publication"
    )
    print(f"Wrote publication outputs ({len(manifest.get('files') or [])} files) in {out_abs}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
