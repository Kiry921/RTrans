#!/usr/bin/env python3
"""Generate the configuration reference from the JSON Schema (issue #49).

The reference in ``docs/configuration_reference.md`` is generated from
``workflow/schemas/config.schema.yaml`` so it cannot drift from the schema.
The output is deterministic (schema property order, LF line endings).

Usage:
  python bin/gen_config_reference.py              # regenerate the reference
  python bin/gen_config_reference.py --check      # fail if it is missing/stale
  python bin/gen_config_reference.py --out PATH   # write to another path

Exit code 1 on ``--check`` when the reference is missing or differs from the
rendered schema.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any

import yaml

ROOT = Path(__file__).resolve().parent.parent
DEFAULT_SCHEMA = ROOT / "workflow" / "schemas" / "config.schema.yaml"
DEFAULT_OUT = ROOT / "docs" / "configuration_reference.md"
SCHEMA_REL = "workflow/schemas/config.schema.yaml"
OUT_REL = "docs/configuration_reference.md"


def load_schema(path: Path = DEFAULT_SCHEMA) -> dict[str, Any]:
    data = yaml.safe_load(path.read_text(encoding="utf-8"))
    if not isinstance(data, dict):
        raise ValueError(f"{path}: configuration schema must be a mapping")
    return data


def _normalize_text(value: Any) -> str:
    return " ".join(str(value).split())


def _format_value(value: Any) -> str:
    return json.dumps(value, ensure_ascii=False, sort_keys=True)


def _format_types(prop: dict[str, Any]) -> str:
    raw = prop.get("type")
    if isinstance(raw, list):
        types = [str(t) for t in raw]
    elif raw is not None:
        types = [str(raw)]
    elif "oneOf" in prop:
        types = ["oneOf"]
    elif "properties" in prop:
        types = ["object"]
    elif "items" in prop:
        types = ["array"]
    else:
        types = ["any"]
    return " | ".join(f"`{t}`" for t in types)


def _constraint_items(prop: dict[str, Any]) -> list[str]:
    items: list[str] = []
    for key in (
        "enum",
        "const",
        "minimum",
        "maximum",
        "exclusiveMinimum",
        "exclusiveMaximum",
        "minLength",
        "maxLength",
        "pattern",
        "minItems",
        "maxItems",
        "uniqueItems",
        "minProperties",
        "maxProperties",
        "format",
    ):
        if key in prop:
            value = prop[key]
            if key == "enum" and isinstance(value, list):
                rendered = ", ".join(f"`{_format_value(v)}`" for v in value)
            elif isinstance(value, bool):
                rendered = "true" if value else "false"
            elif isinstance(value, (list, dict)):
                rendered = f"`{_format_value(value)}`"
            else:
                rendered = f"`{value}`"
            items.append(f"{key}: {rendered}")
    if "additionalProperties" in prop:
        value = prop["additionalProperties"]
        if value is True:
            items.append("additionalProperties: allowed")
        elif value is False:
            items.append("additionalProperties: not allowed")
        elif isinstance(value, dict):
            items.append(f"additionalProperties schema: `{_format_value(value)}`")
    if isinstance(prop.get("required"), list) and prop["required"]:
        req = ", ".join(f"`{_format_value(v)}`" for v in prop["required"])
        items.append(f"required: {req}")
    return items


class _Renderer:
    def __init__(self) -> None:
        self.lines: list[str] = []

    def heading(self, level: int, title: str) -> None:
        self.lines.append(f"{'#' * min(level, 6)} {title}")
        self.lines.append("")

    def paragraph(self, text: str) -> None:
        self.lines.append(text)
        self.lines.append("")

    def _render_variants(self, path: str, prop: dict[str, Any], level: int) -> None:
        variants = prop.get("oneOf")
        if not isinstance(variants, list):
            return
        self.lines.append(f"`{path}` accepts one of the following variants:")
        self.lines.append("")
        child_props: list[tuple[str, dict[str, Any]]] = []
        for index, variant in enumerate(variants, start=1):
            if not isinstance(variant, dict):
                continue
            desc = [f"type {_format_types(variant)}"]
            constraints = _constraint_items(variant)
            if constraints:
                desc.append("; ".join(constraints))
            if "items" in variant and isinstance(variant["items"], dict):
                desc.append(f"items type {_format_types(variant['items'])}")
            self.lines.append(f"{index}. " + " — ".join(desc))
            if isinstance(variant.get("properties"), dict):
                for name, child in variant["properties"].items():
                    if isinstance(child, dict):
                        child_props.append((name, child))
        self.lines.append("")
        for name, child in child_props:
            self.render_property(f"{path}.{name}", child, level + 1)

    def render_property(
        self,
        path: str,
        prop: dict[str, Any],
        level: int,
        *,
        required: bool | None = None,
    ) -> None:
        if not isinstance(prop, dict):
            return
        self.heading(level, f"`{path}`")
        if required is not None:
            self.lines.append(f"- **Required:** {'yes' if required else 'no'}")
        self.lines.append(f"- **Type:** {_format_types(prop)}")
        if "default" in prop:
            self.lines.append(f"- **Default:** `{_format_value(prop['default'])}`")
        constraints = _constraint_items(prop)
        if constraints:
            self.lines.append("- **Constraints:** " + "; ".join(constraints))
        description = prop.get("description")
        if description:
            self.lines.append(f"- **Description:** {_normalize_text(description)}")
        if "items" in prop and isinstance(prop["items"], dict):
            items = prop["items"]
            items_type = _format_types(items)
            if "enum" in items:
                enum_values = ", ".join(f"`{_format_value(v)}`" for v in items.get("enum", []))
                self.lines.append(f"- **Array items:** {items_type} (enum: {enum_values})")
            else:
                self.lines.append(f"- **Array items:** {items_type}")
            if items.get("description"):
                self.lines.append(
                    f"- **Item description:** {_normalize_text(items['description'])}"
                )
            if items.get("minimum") is not None:
                self.lines.append(f"- **Item minimum:** `{items['minimum']}`")
        self.lines.append("")

        self._render_variants(path, prop, level)

        if isinstance(prop.get("properties"), dict):
            for name, child in prop["properties"].items():
                child_required = None
                if isinstance(prop.get("required"), list):
                    child_required = name in prop["required"]
                child_path = f"{path}.{name}" if path else str(name)
                self.render_property(child_path, child, level + 1, required=child_required)

        items = prop.get("items")
        if isinstance(items, dict):
            if isinstance(items.get("properties"), dict):
                child_required_names = items.get("required") or []
                for name, child in items["properties"].items():
                    child_path = f"{path}[].{name}"
                    self.render_property(
                        child_path,
                        child,
                        level + 1,
                        required=name in child_required_names,
                    )
            if isinstance(items.get("oneOf"), list):
                self._render_variants(f"{path}[]", items, level + 1)


def render_markdown(schema: dict[str, Any]) -> str:
    """Render a JSON-Schema mapping as deterministic Markdown."""
    renderer = _Renderer()
    title = schema.get("title") or "RTrans configuration"
    renderer.heading(1, f"{title} — configuration reference")
    renderer.paragraph(
        "<!-- Generated by bin/gen_config_reference.py from "
        f"{SCHEMA_REL}. Do not edit manually. -->"
    )
    renderer.paragraph(
        "This reference is generated from the JSON Schema at "
        f"[`{SCHEMA_REL}`](../{SCHEMA_REL}) "
        f"(JSON Schema draft: `{schema.get('$schema', 'n/a')}`). "
        "Do not edit this file by hand; after changing the schema run:\n\n"
        "```bash\n"
        "python bin/gen_config_reference.py\n"
        "python bin/gen_config_reference.py --check\n"
        "```"
    )
    description = schema.get("description")
    if description:
        renderer.paragraph(f"**Schema contract:** {_normalize_text(description)}")

    props = schema.get("properties")
    if not isinstance(props, dict):
        props = {}
    top_required = schema.get("required") or []
    renderer.heading(2, "Top-level keys")
    renderer.lines.append("| Key | Required | Type | Default |")
    renderer.lines.append("| --- | --- | --- | --- |")
    for name, prop in props.items():
        if not isinstance(prop, dict):
            prop = {}
        required = "yes" if name in top_required else "no"
        type_text = _format_types(prop).replace("|", "\\|")
        default = ""
        if "default" in prop:
            default = f"`{_format_value(prop['default']).replace('|', chr(92) + '|')}`"
        renderer.lines.append(f"| `{name}` | {required} | {type_text} | {default} |")
    renderer.lines.append("")

    details: list[str] = []
    for key in (
        "additionalProperties",
        "required",
    ):
        if key in schema:
            details.append(f"- **{key}:** `{_format_value(schema[key])}`")
    if details:
        renderer.paragraph("Root schema constraints:\n\n" + "\n".join(details))

    renderer.heading(2, "Key reference")
    for name, prop in props.items():
        if not isinstance(prop, dict):
            continue
        renderer.render_property(
            str(name),
            prop,
            3,
            required=name in top_required,
        )
    return "\n".join(renderer.lines).rstrip() + "\n"


def render_reference_text(
    schema_path: Path = DEFAULT_SCHEMA,
) -> str:
    return render_markdown(load_schema(schema_path))


def _normalize_newlines(text: str) -> str:
    return text.replace("\r\n", "\n").replace("\r", "\n")


def reference_in_sync(
    schema_path: Path = DEFAULT_SCHEMA,
    out_path: Path = DEFAULT_OUT,
) -> tuple[bool, str]:
    expected = _normalize_newlines(render_reference_text(schema_path))
    if not out_path.is_file():
        return False, f"{out_path} is missing; run: python bin/gen_config_reference.py"
    actual = _normalize_newlines(out_path.read_text(encoding="utf-8"))
    if actual != expected:
        return (
            False,
            f"{out_path} is stale relative to {schema_path}; "
            "run: python bin/gen_config_reference.py",
        )
    return True, ""


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--schema", type=Path, default=DEFAULT_SCHEMA, help="config JSON Schema YAML"
    )
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT, help="output Markdown path")
    parser.add_argument(
        "--check",
        action="store_true",
        help="verify that the existing output matches the rendered schema (do not write)",
    )
    args = parser.parse_args(argv)

    schema_path = args.schema if args.schema.is_absolute() else (Path.cwd() / args.schema)
    out_path = args.out if args.out.is_absolute() else (Path.cwd() / args.out)
    if not schema_path.is_file():
        print(f"FAILED: schema not found: {schema_path}", file=sys.stderr)
        return 1
    if args.check:
        ok, message = reference_in_sync(schema_path, out_path)
        if not ok:
            print(f"FAILED: {message}", file=sys.stderr)
            return 1
        try:
            shown = out_path.resolve().relative_to(ROOT).as_posix()
        except ValueError:
            shown = str(out_path)
        print(f"OK: {shown} matches {SCHEMA_REL}.")
        return 0

    text = render_reference_text(schema_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(text, encoding="utf-8", newline="\n")
    try:
        shown = out_path.resolve().relative_to(ROOT).as_posix()
    except ValueError:
        shown = str(out_path)
    print(f"Wrote {shown} from {SCHEMA_REL}.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
