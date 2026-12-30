"""Software-version/version-source reporting from recorded facts."""

from __future__ import annotations

import re

from .citations import CITATIONS
from .helpers import _bool_str, _first_str, _lock_lookup, _resolve, _sha256_file


def _collect_version_sources(facts):
    """Return structured version lookups from run_manifest + env lock."""
    rm = facts["run_manifest"].get("data") or {}
    package_versions = (
        rm.get("package_versions") if isinstance(rm.get("package_versions"), dict) else {}
    )
    environment = rm.get("environment") if isinstance(rm.get("environment"), dict) else {}
    runtime = environment.get("runtime") if isinstance(environment.get("runtime"), dict) else {}
    py_versions = package_versions.get("python")
    if not isinstance(py_versions, dict):
        py_versions = (
            runtime.get("python_packages")
            if isinstance(runtime.get("python_packages"), dict)
            else {}
        )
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
            version_txt = (
                "not available" if status in ("not_installed", "unavailable") else "not recorded"
            )
        else:
            version_txt = str(version).strip()
        if status in ("", None):
            status = (
                "available"
                if version_txt not in ("not available", "not recorded")
                else "not_recorded"
            )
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
            f"r-{low}",
            f"bioconductor-{low}",
            low,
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

    def make_row(
        component,
        role,
        *,
        runtime_kind=None,
        source_hint=None,
        actual_entry=None,
        detail_extra="",
        fallback_kind=None,
    ):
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
                    source = (
                        f"env_lock:{lock_path}"
                        if facts["env_lock"].get("available")
                        else f"run_manifest.json:environment.lock ({rm_path})"
                    )
                    detail = f"{detail}; {lock_detail}" if detail else lock_detail
        elif runtime_kind == "r_runtime":
            r_info = runtime.get("r") if isinstance(runtime.get("r"), dict) else {}
            if r_info:
                version_txt = _first_str(
                    r_info.get("version"),
                    "not available"
                    if r_info.get("status") in ("unavailable", "not_collected")
                    else "not recorded",
                )
                status = _first_str(r_info.get("status"), "available").lower()
                source = f"run_manifest.json: environment.runtime.r ({rm_path})"
                if r_info.get("reason"):
                    detail = _first_str(r_info.get("reason"))
            elif env_deps:
                lv = _lock_version(env_deps, "R", "R")
                if lv:
                    version_txt, status, lock_detail = lv
                    source = (
                        f"env_lock:{lock_path}"
                        if facts["env_lock"].get("available")
                        else f"run_manifest.json:environment.lock ({rm_path})"
                    )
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
                    source = (
                        f"env_lock:{lock_path}"
                        if facts["env_lock"].get("available")
                        else f"run_manifest.json:environment.lock ({rm_path})"
                    )
                    detail = f"{detail}; {lock_detail}" if detail else lock_detail
        elif runtime_kind in ("python_pkg", "r_pkg"):
            mapping = py_versions if runtime_kind == "python_pkg" else r_versions
            hit = _lookup_version_entry(mapping, component)
            if hit:
                hit_key, value = hit
                version_txt, status, reason = _entry_to_version(value)
                source = (
                    f"run_manifest.json: package_versions."
                    f"{'python' if runtime_kind == 'python_pkg' else 'r'}.{hit_key} ({rm_path})"
                )
                if reason:
                    detail = f"{detail}; {reason}" if detail else reason
            elif env_deps:
                lv = _lock_version(
                    env_deps, component, "R" if runtime_kind == "r_pkg" else "Python"
                )
                if lv:
                    version_txt, status, lock_detail = lv
                    source = (
                        f"env_lock:{lock_path}"
                        if facts["env_lock"].get("available")
                        else f"run_manifest.json:environment.lock ({rm_path})"
                    )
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
    if any(
        c in facts["used_citations"]
        for c in (
            "r",
            "deseq2",
            "limma",
            "wgcna",
            "fgsea",
            "gsva",
            "clusterprofiler",
            "reactomepa",
            "dose",
            "topgo",
            "pathview",
        )
    ):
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
    rows.append(
        {
            "component": "organism_profile",
            "role": "organism/annotation",
            "version": _first_str(
                organism.get("profile_key") or organism.get("code"), "not recorded"
            ),
            "source": "analysis_plan.json: resources.organism_profiles",
            "status": "resolved" if not organism.get("unresolved") else "unresolved",
            "detail": (
                f"name={_first_str(organism.get('name'), 'NA')}; "
                f"code={_first_str(organism.get('code'), 'NA')}; "
                f"kingdom={_first_str(organism.get('kingdom'), 'NA')}; "
                f"legacy={_bool_str(organism.get('legacy', True))}; "
                f"sha256={_first_str(org_profile.get('sha256'), 'not recorded')}"
            ),
        }
    )
    ann = facts.get("annotation_resources") or {}
    if ann.get("available") and isinstance(ann.get("manifest"), dict):
        man = ann["manifest"]
        created = _first_str(man.get("created") or man.get("generated"), "not recorded")
        rows.append(
            {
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
            }
        )
        orgdb = organism.get("orgdb") if isinstance(organism.get("orgdb"), dict) else {}
        orgdb_pkg = _first_str(orgdb.get("package"))
        if orgdb_pkg:
            rows.append(make_row(orgdb_pkg, "annotation package", runtime_kind="r_pkg"))
    elif ann:
        rows.append(
            {
                "component": "annotation_cache",
                "role": "annotation",
                "version": "not available",
                "source": "annotation_resources",
                "status": "unavailable",
                "detail": _first_str(ann.get("reason"), "annotation manifest not available"),
            }
        )
    wp_meta = (facts["plan"].get("resources") or {}).get("wikipathways") or {}
    if steps_enabled(facts, "wikipathways_gmt"):
        meta = wp_meta.get("meta") if isinstance(wp_meta.get("meta"), dict) else {}
        ver = _first_str(
            meta.get("version") or meta.get("created") or meta.get("fetched"), "not recorded"
        )
        rows.append(
            {
                "component": "wikipathways_gmt",
                "role": "annotation resource",
                "version": ver,
                "source": f"analysis_plan.json: resources.wikipathways ({_first_str(wp_meta.get('gmt_file'), 'not available')})",
                "status": "available" if wp_meta.get("exists") else "not_available",
                "detail": (
                    f"meta_exists={_bool_str(wp_meta.get('meta_exists'))}; "
                    f"sha256={_first_str(wp_meta.get('sha256'), 'not recorded')}"
                ),
            }
        )
    # Environment lock provenance row (always factual if file exists).
    lock_sha = _sha256_file(_resolve(facts["root"], facts["env_lock"].get("path")))
    rows.append(
        {
            "component": "environment_lock",
            "role": "environment provenance",
            "version": (lock_sha[:12] if lock_sha else "not recorded"),
            "source": f"env_lock:{lock_path}",
            "status": "available" if lock_sha else "not_available",
            "detail": _first_str(
                facts["env_lock"].get("reason"),
                "sha256 prefix of environment lock" if lock_sha else "",
            ),
        }
    )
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
