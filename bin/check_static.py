#!/usr/bin/env python3
"""Static YAML/JSON-schema validation for RTrans configuration files (#31).

Validates that every tracked workflow/example YAML file parses cleanly, that
YAML mappings do not contain duplicate keys, that the config JSON schema is
itself valid, and that the repository ``config/config.yaml`` passes the
schema validation path.  Lightweight and dependency-only on PyYAML/jsonschema.

Usage:
  python bin/check_static.py [--json]

Exit code 1 on any syntax/schema error.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parent.parent

YAML_GLOBS = (
    ".github/workflows/*.yml",
    ".github/workflows/*.yaml",
    "config/*.yaml",
    "workflow/organisms.yaml",
    "workflow/envs/*.yaml",
    "workflow/schemas/*.yaml",
    "examples/**/*.yaml",
    "examples/**/*.yml",
)


class _UniqueKeyLoader(yaml.SafeLoader):
    """SafeLoader that rejects duplicate mapping keys."""


def _construct_mapping(loader, node, deep=False):
    mapping = {}
    for key_node, value_node in node.value:
        key = loader.construct_object(key_node, deep=deep)
        if key in mapping:
            raise yaml.constructor.ConstructorError(
                "while constructing a mapping",
                node.start_mark,
                f"found duplicate key {key!r}",
                key_node.start_mark,
            )
        mapping[key] = loader.construct_object(value_node, deep=deep)
    return mapping


_UniqueKeyLoader.add_constructor(yaml.resolver.BaseResolver.DEFAULT_MAPPING_TAG, _construct_mapping)


def _iter_yaml_files() -> list[Path]:
    files: set[Path] = set()
    for pattern in YAML_GLOBS:
        for path in ROOT.glob(pattern):
            if path.is_file():
                files.add(path.resolve())
    return sorted(files)


def check_static() -> dict:
    errors: list[str] = []
    files = _iter_yaml_files()
    parsed: dict[str, object] = {}
    for path in files:
        rel = path.relative_to(ROOT).as_posix()
        try:
            with open(path, encoding="utf-8") as fh:
                parsed[rel] = yaml.load(fh, Loader=_UniqueKeyLoader)
        except Exception as exc:
            errors.append(f"{rel}: YAML parse error: {exc}")

    schema_checked = False
    schema_path = ROOT / "workflow" / "schemas" / "config.schema.yaml"
    if schema_path.is_file():
        try:
            import jsonschema

            schema = yaml.safe_load(schema_path.read_text(encoding="utf-8"))
            validator_cls = jsonschema.validators.validator_for(schema)
            validator_cls.check_schema(schema)
            schema_checked = True
        except Exception as exc:
            errors.append(f"workflow/schemas/config.schema.yaml: invalid JSON schema: {exc}")
    else:
        errors.append("workflow/schemas/config.schema.yaml is missing")

    config_paths = [ROOT / "config" / "config.yaml"]
    config_paths.extend(sorted(ROOT.glob("examples/metadata/*/config.yaml")))
    config_paths.extend(sorted(ROOT.glob("examples/*/config.yaml")))
    for config_path in config_paths:
        rel = config_path.relative_to(ROOT).as_posix()
        if rel not in parsed:
            continue
        try:
            sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
            from config_validation import validate_schema

            validate_schema(parsed[rel], ROOT)
        except Exception as exc:
            errors.append(f"{rel}: schema validation failed: {exc}")

    return {
        "ok": not errors,
        "yaml_files": [p.relative_to(ROOT).as_posix() for p in files],
        "yaml_file_count": len(files),
        "schema_checked": schema_checked,
        "errors": errors,
    }


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--json", action="store_true", help="print JSON summary")
    args = ap.parse_args(argv)
    result = check_static()
    if args.json:
        print(json.dumps(result, ensure_ascii=False, indent=2, sort_keys=True))
    elif result["ok"]:
        print(
            "OK: {n} YAML files parsed without duplicate keys; config schema valid.".format(
                n=result["yaml_file_count"]
            )
        )
    else:
        print(
            f"FAILED: static YAML/schema validation found {len(result['errors'])} issue(s):",
            file=sys.stderr,
        )
        for err in result["errors"]:
            print(f"  - {err}", file=sys.stderr)
    return 0 if result["ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
