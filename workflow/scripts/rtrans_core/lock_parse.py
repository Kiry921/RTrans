"""Conda environment/lock dependency parsing shared by manifests/publication."""

from __future__ import annotations

import json

import yaml


def parse_conda_lock_dependencies(text: str, *, dict_format: str = "json") -> list:
    """Parse conda environment YAML dependencies into a display list.

    ``dict_format='json'`` preserves non-string mappings as canonical JSON
    (run_manifest provenance); ``dict_format='colon'`` flattens mapping entries
    into ``key::value`` strings (publication software-version facts).
    """
    try:
        data = yaml.safe_load(text) or {}
    except Exception:
        data = None
    if isinstance(data, dict):
        deps = data.get("dependencies", [])
        out = []
        if isinstance(deps, list):
            for item in deps:
                if isinstance(item, str):
                    s = item.strip()
                    if s and not s.startswith("#"):
                        out.append(s)
                elif isinstance(item, dict):
                    if dict_format == "colon":
                        for key, value in item.items():
                            if isinstance(value, list):
                                for sub in value:
                                    out.append(f"{key}::{sub}")
                            else:
                                out.append(f"{key}::{value}")
                    else:
                        out.append(json.dumps(item, ensure_ascii=False, sort_keys=True))
        if out:
            return out
    out = []
    for line in text.splitlines():
        s = line.strip()
        if not s or s.startswith("#") or s.endswith(":"):
            continue
        if s.startswith("- "):
            out.append(s[2:].strip())
    return out
