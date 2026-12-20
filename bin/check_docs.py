#!/usr/bin/env python3
"""Documentation link, example and status checks (issue #49).

Checks performed (no heavy commands, no network):
  * required documentation pages exist and are linked from ``README.md``;
  * relative Markdown links in ``README.md``, ``docs/**/*.md`` and
    ``examples/metadata/README.md`` resolve to existing files/directories and
    (when present) to existing heading anchors;
  * repository-relative example paths in inline code exist, and documented
    commands reference existing scripts/fixtures;
  * documented Snakemake targets exist as rules in ``Snakefile`` or
    ``workflow/rules/*.smk``;
  * ``docs/configuration_reference.md`` matches the generated reference from
    ``workflow/schemas/config.schema.yaml``;
  * status labels (implemented, opt-in, experimental, feasibility-only) are
    present, and issues #25/#26 are explicitly marked feasibility-only scoping
    modules that are not pipeline steps;
  * Markdown code fences are balanced, no Markdown headings are nested inside
    fenced code blocks, and required sections have a non-empty body (issue #54);
  * ``README.md`` stays concise.

Usage:
  python bin/check_docs.py [--json]

Exit code 1 when any check fails.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import re
import sys
from pathlib import Path
from typing import Any
from urllib.parse import unquote

import yaml

ROOT = Path(__file__).resolve().parent.parent

REQUIRED_PAGES = (
    "README.md",
    "docs/user_guide.md",
    "docs/ru/user_guide.md",
    "docs/configuration_reference.md",
    "docs/developer_architecture.md",
    "docs/methods_and_limitations.md",
    "docs/architecture.md",
    "docs/feasibility/README.md",
    "docs/feasibility/alternative_splicing.md",
    "docs/feasibility/multi_omics.md",
    "examples/metadata/README.md",
)

README_MUST_LINK = (
    "docs/user_guide.md",
    "docs/ru/user_guide.md",
    "docs/configuration_reference.md",
    "docs/developer_architecture.md",
    "docs/methods_and_limitations.md",
    "docs/architecture.md",
    "docs/feasibility/README.md",
    "docs/feasibility/alternative_splicing.md",
    "docs/feasibility/multi_omics.md",
    "examples/metadata/README.md",
)

STATUS_LABELS = ("implemented", "opt-in", "experimental", "feasibility-only")

REPO_PATH_PREFIXES = (
    "bin/",
    "workflow/",
    "docs/",
    "examples/",
    "tests/",
    "benchmarks/",
    "reports/",
    "config/",
    ".github/",
)

IGNORED_REPO_PATHS = {
    # Documented as generated snapshots that are intentionally not committed
    # (issue #38); the canonical runtime output is results/analysis_plan.json.
    "config/analysis_plan.json",
    # Optional local override paths documented for users (not shipped in git).
    "config/organisms.yaml",
    "config/local/",
    "config/presets/",
    # Proposed future environment from the feasibility-only splicing note.
    "workflow/envs/rtrans-splicing.yaml",
}
RUNTIME_OUTPUT_SUFFIXES = (".html", ".pdf", ".png", ".docx", ".xlsx", ".rds")

MAX_README_LINES = 600
MAX_README_BYTES = 60_000

_LINK_RE = re.compile(r"!?\[[^\]]*\]\(\s*(<[^>]+>|[^)\s]+)(?:\s+[\"'][^\"']*[\"'])?\s*\)")
_INLINE_CODE_RE = re.compile(r"`([^`\n]+)`")
_HEADING_RE = re.compile(r"^\s{0,3}(#{1,6})\s+(.*?)\s*#*\s*$")
_FENCE_OPEN_RE = re.compile(r"^ {0,3}(`{3,}|~{3,})(.*)$")
_FENCE_HEADING_RE = re.compile(r"^\s{0,3}(#{1,6})\s+\S")
_MARKDOWN_FENCE_LANGUAGES = {"markdown", "md", "mdx"}
_COMMAND_RE = re.compile(r"(?<![\w./-])(python(?:3)?|Rscript|bash|sh)\s+([^\s`\"']+)")
_SNAKEMAKE_RE = re.compile(r"(?:^|[(&;]\s*|\s)snakemake\s+([^\n#]+)")
_SNAKEMAKE_VALUE_OPTIONS = {
    "-c",
    "--cores",
    "--jobs",
    "-j",
    "-d",
    "--directory",
    "--configfile",
    "--config",
    "-C",
    "--until",
    "--forcerun",
    "-R",
    "--rerun-triggers",
    "--resources",
    "--max-threads",
    "--set-threads",
    "--set-resources",
    "--profile",
    "--scheduler",
    "--latency-wait",
    "--export-csv",
    "--report",
    "--rulegraph",
    "--dag",
}
_SNAKEMAKE_FLAG_OPTIONS = {
    "-n",
    "--dry-run",
    "--forceall",
    "-F",
    "--keep-going",
    "-k",
    "--rerun-incomplete",
    "--quiet",
    "-q",
    "--printshellcmds",
    "-p",
    "--benchmark-extended",
    "--use-conda",
    "--use-singularity",
    "--reason",
}


def _normalize_newlines(text: str) -> str:
    return text.replace("\r\n", "\n").replace("\r", "\n")


def _slugify(heading: str) -> str:
    text = heading.strip()
    text = re.sub(r"`([^`]*)`", r"\1", text)
    text = re.sub(r"\[([^\]]+)\]\([^)]*\)", r"\1", text)
    text = re.sub(r"<[^>]+>", "", text)
    text = text.lower()
    # Keep Unicode word characters, spaces and hyphens (GitHub-style slug).
    text = re.sub(r"[^\w\s-]", "", text, flags=re.UNICODE)
    text = re.sub(r"\s", "-", text.strip())
    return text


def _extract_anchors(text: str) -> set[str]:
    anchors: set[str] = set()
    counts: dict[str, int] = {}
    for line in _normalize_newlines(text).splitlines():
        match = _HEADING_RE.match(line)
        if match:
            base = _slugify(match.group(2))
            if not base:
                continue
            count = counts.get(base, 0)
            slug = base if count == 0 else f"{base}-{count}"
            counts[base] = count + 1
            anchors.add(slug)
        for anchor in re.findall(r"""<a\s+[^>]*(?:name|id)\s*=\s*["']([^"']+)["']""", line):
            anchors.add(anchor)
    return anchors


def _iter_lines_outside_fences(text: str) -> list[tuple[int, str]]:
    """Return (1-based line number, line) for lines outside fenced blocks."""
    result: list[tuple[int, str]] = []
    in_fence = False
    fence_char = ""
    for lineno, raw in enumerate(_normalize_newlines(text).splitlines(), start=1):
        stripped = raw.lstrip()
        if not in_fence:
            match = re.match(r"^(`{3,}|~{3,})", stripped)
            if match:
                in_fence = True
                fence_char = match.group(1)[0]
                continue
            result.append((lineno, raw))
        else:
            if re.match(rf"^{re.escape(fence_char)}{{3,}}\s*$", stripped):
                in_fence = False
    return result


def _check_code_fences_and_sections(
    text: str,
    rel: str,
    errors: list[str],
    stats: dict[str, Any],
) -> None:
    """Validate fenced code blocks and detect empty Markdown sections."""
    lines_outside_fences: list[tuple[int, str]] = []
    # (opening line number, fence character, fence length, language)
    open_fence: tuple[int, str, int, str] | None = None
    for lineno, raw in enumerate(_normalize_newlines(text).splitlines(), start=1):
        if open_fence is None:
            match = _FENCE_OPEN_RE.match(raw)
            if match:
                token, info = match.group(1), match.group(2).strip()
                if token.startswith("`") and "`" in info:
                    # CommonMark: a backtick fence info string cannot contain backticks.
                    lines_outside_fences.append((lineno, raw))
                    continue
                language = info.split()[0].lower() if info else ""
                open_fence = (lineno, token[0], len(token), language)
                stats["code_fences_checked"] += 1
                continue
            lines_outside_fences.append((lineno, raw))
            continue

        start_line, fence_char, fence_len, language = open_fence
        stripped = raw.lstrip()
        indent = len(raw) - len(stripped)
        if indent <= 3 and re.match(rf"^{re.escape(fence_char)}{{{fence_len},}}\s*$", stripped):
            open_fence = None
            continue
        heading = _FENCE_HEADING_RE.match(raw)
        if heading and (len(heading.group(1)) >= 2 or language in _MARKDOWN_FENCE_LANGUAGES):
            # Single-hash comments inside shell/code blocks are not headings;
            # multi-hash lines (and any heading in a Markdown block) are.
            errors.append(
                f"{rel}:{lineno}: Markdown heading nested in fenced code block "
                f"opened at line {start_line}: {raw.strip()}"
            )
            stats["headings_inside_fences"] += 1
    if open_fence is not None:
        start_line, fence_char, fence_len, _language = open_fence
        errors.append(
            f"{rel}: unbalanced code fences: fenced code block opened at line "
            f"{start_line} with {fence_char * fence_len} is never closed"
        )

    headings: list[tuple[int, int, str]] = []
    for index, (_lineno, raw) in enumerate(lines_outside_fences):
        match = _HEADING_RE.match(raw)
        if match:
            headings.append((index, len(match.group(1)), match.group(2).strip()))
    stats["headings_checked"] += len(headings)

    for pos, (index, level, title) in enumerate(headings):
        end_index = len(lines_outside_fences)
        for next_index, next_level, _next_title in headings[pos + 1 :]:
            if next_level <= level:
                end_index = next_index
                break
        has_content = False
        for _lineno, raw in lines_outside_fences[index + 1 : end_index]:
            stripped = raw.strip()
            if not stripped:
                continue
            if re.fullmatch(r"([-*_]\s*){3,}", stripped):
                continue
            # Deeper subheadings are handled by their own entries and count as
            # structural content of the parent section.
            has_content = True
            break
        if not has_content:
            heading_line = lines_outside_fences[index][0]
            errors.append(
                f"{rel}:{heading_line}: empty section '{title}' has no content "
                "before the next heading"
            )
            stats["empty_sections"] += 1


def _strip_inline_code(line: str) -> str:
    return re.sub(r"`[^`\n]*`", "", line)


def _resolve_link(
    source: Path,
    target: str,
    root: Path,
    errors: list[str],
    stats: dict[str, Any],
) -> None:
    raw_target = target.strip()
    if raw_target.startswith("<") and raw_target.endswith(">"):
        raw_target = raw_target[1:-1].strip()
    if not raw_target:
        return
    lowered = raw_target.lower()
    if lowered.startswith(
        ("http://", "https://", "mailto:", "tel:", "data:", "javascript:", "ftp://")
    ):
        return
    if raw_target.startswith("#"):
        path_part, fragment = "", unquote(raw_target[1:])
    else:
        path_part, sep, fragment = raw_target.partition("#")
        path_part = unquote(path_part)
        fragment = unquote(fragment) if sep else ""
    if not path_part:
        resolved = source
    else:
        if path_part.startswith("/"):
            # Absolute repo-relative links are not used in this documentation.
            errors.append(
                f"{source.relative_to(root).as_posix()}: absolute link target "
                f"'{raw_target}' is not a relative link"
            )
            return
        resolved = (source.parent / path_part).resolve()
        try:
            resolved.relative_to(root.resolve())
        except ValueError:
            errors.append(
                f"{source.relative_to(root).as_posix()}: relative link "
                f"'{raw_target}' escapes the repository root"
            )
            return
    stats["links_checked"] += 1
    if not resolved.exists():
        errors.append(
            f"{source.relative_to(root).as_posix()}: broken relative link "
            f"'{raw_target}' (missing {resolved.relative_to(root.resolve()).as_posix() if resolved.is_relative_to(root.resolve()) else resolved})"
        )
        return
    if fragment and resolved.is_file() and resolved.suffix.lower() == ".md":
        stats["anchors_checked"] += 1
        anchors = _extract_anchors(resolved.read_text(encoding="utf-8"))
        if fragment not in anchors:
            errors.append(
                f"{source.relative_to(root).as_posix()}: unresolved anchor "
                f"'#{fragment}' in relative link '{raw_target}'"
            )


def _check_markdown_links(root: Path, errors: list[str], stats: dict[str, Any]) -> list[Path]:
    markdown_files: list[Path] = []
    readme = root / "README.md"
    if readme.is_file():
        markdown_files.append(readme)
    docs_dir = root / "docs"
    if docs_dir.is_dir():
        markdown_files.extend(sorted(docs_dir.rglob("*.md")))
    metadata_readme = root / "examples" / "metadata" / "README.md"
    if metadata_readme.is_file():
        markdown_files.append(metadata_readme)
    # Deduplicate while preserving deterministic order.
    seen: set[Path] = set()
    unique_files: list[Path] = []
    for path in markdown_files:
        resolved = path.resolve()
        if resolved not in seen:
            seen.add(resolved)
            unique_files.append(path)

    for path in unique_files:
        text = path.read_text(encoding="utf-8")
        for _lineno, line in _iter_lines_outside_fences(text):
            cleaned = _strip_inline_code(line)
            for match in _LINK_RE.finditer(cleaned):
                _resolve_link(path, match.group(1), root, errors, stats)
        stats["markdown_files"] += 1
    return unique_files


def _check_example_paths_and_commands(
    root: Path,
    markdown_files: list[Path],
    errors: list[str],
    stats: dict[str, Any],
) -> None:
    rule_names: set[str] = set()
    rule_files = [root / "Snakefile"]
    rules_dir = root / "workflow" / "rules"
    if rules_dir.is_dir():
        rule_files.extend(sorted(rules_dir.glob("*.smk")))
    for rule_file in rule_files:
        if not rule_file.is_file():
            continue
        text = rule_file.read_text(encoding="utf-8")
        for match in re.finditer(r"^\s*rule\s+([A-Za-z0-9_]+):", text, re.MULTILINE):
            rule_names.add(match.group(1))

    for path in markdown_files:
        rel = path.relative_to(root).as_posix()
        text = path.read_text(encoding="utf-8")
        # Inline-code repository paths.
        for _lineno, line in _iter_lines_outside_fences(text):
            for token in _INLINE_CODE_RE.findall(line):
                token = token.strip()
                if not token or any(ch.isspace() for ch in token):
                    continue
                if token in IGNORED_REPO_PATHS:
                    continue
                if any(ch in token for ch in "*?<>{}[]$|,;():"):
                    continue
                if not (
                    token.startswith(REPO_PATH_PREFIXES)
                    or token in {"Snakefile", "pyproject.toml", "README.md"}
                ):
                    continue
                if token.startswith("reports/") and token.lower().endswith(RUNTIME_OUTPUT_SUFFIXES):
                    continue
                if token.startswith("config/") and not token.endswith("/"):
                    suffix = Path(token).suffix.lower()
                    if not suffix:
                        # Prose shorthand such as config/samples, not a path.
                        continue
                candidate = root / token.rstrip("/")
                stats["stale_paths_checked"] += 1
                if not candidate.exists():
                    errors.append(f"{rel}: documented path '{token}' does not exist")

        # Commands in fenced code blocks and inline code (without executing them).
        for lineno, raw in enumerate(_normalize_newlines(text).splitlines(), start=1):
            line = raw.strip()
            if line.startswith("#"):
                continue
            for match in _COMMAND_RE.finditer(raw):
                executable, target = match.group(1), match.group(2)
                target = target.rstrip(".;,)")
                if target.startswith("-") or target.startswith("$") or target.startswith("{"):
                    continue
                if any(ch in target for ch in "<>*?[]{}|"):
                    continue
                if not target.startswith(REPO_PATH_PREFIXES):
                    continue
                stats["commands_checked"] += 1
                if not (root / target).is_file():
                    errors.append(
                        f"{rel}:{lineno}: command references missing script '{target}' "
                        f"({executable})"
                    )
            for match in _SNAKEMAKE_RE.finditer(raw):
                fragment = match.group(1).strip()
                if not fragment:
                    continue
                parts = fragment.split()
                index = 0
                target = None
                while index < len(parts):
                    token = parts[index]
                    token = token.strip("()")
                    if token in _SNAKEMAKE_VALUE_OPTIONS:
                        index += 2
                        continue
                    if token in _SNAKEMAKE_FLAG_OPTIONS or token.startswith("-"):
                        index += 1
                        continue
                    if token in {"&&", "||", ";", "|"} or token.startswith("["):
                        break
                    target = token
                    break
                if target is None:
                    continue
                if target.startswith(("results/", "logs/")):
                    continue
                if not re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*", target):
                    continue
                stats["snakemake_targets_checked"] += 1
                if target not in rule_names:
                    errors.append(
                        f"{rel}:{lineno}: documented Snakemake target '{target}' "
                        "is not a rule in Snakefile/workflow/rules"
                    )


def _load_generator(root: Path):
    generator_path = root / "bin" / "gen_config_reference.py"
    spec = importlib.util.spec_from_file_location("rtrans_gen_config_reference", generator_path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"cannot load {generator_path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _check_config_reference(root: Path, errors: list[str], stats: dict[str, Any]) -> None:
    schema_path = root / "workflow" / "schemas" / "config.schema.yaml"
    out_path = root / "docs" / "configuration_reference.md"
    if not schema_path.is_file():
        errors.append("workflow/schemas/config.schema.yaml is missing")
        return
    if not out_path.is_file():
        errors.append(
            "docs/configuration_reference.md is missing; run: python bin/gen_config_reference.py"
        )
        return
    generator = _load_generator(root)
    try:
        expected = _normalize_newlines(generator.render_reference_text(schema_path))
    except Exception as exc:  # pragma: no cover - defensive diagnostics
        errors.append(f"failed to render configuration reference: {exc}")
        return
    actual = _normalize_newlines(out_path.read_text(encoding="utf-8"))
    stats["config_reference_checked"] = True
    if expected != actual:
        errors.append(
            "docs/configuration_reference.md is stale relative to "
            "workflow/schemas/config.schema.yaml; run: python bin/gen_config_reference.py"
        )
    # Verify every schema property path is present in the generated reference.
    schema = yaml.safe_load(schema_path.read_text(encoding="utf-8"))
    for path_name in _schema_property_paths(schema):
        needle = f"`{path_name}`"
        if needle not in actual:
            errors.append(f"configuration reference does not document schema key {needle}")


def _schema_property_paths(schema: Any, prefix: str = "") -> list[str]:
    paths: list[str] = []
    if not isinstance(schema, dict):
        return paths
    props = schema.get("properties")
    if isinstance(props, dict):
        for name, child in props.items():
            path = f"{prefix}.{name}" if prefix else str(name)
            paths.append(path)
            paths.extend(_schema_property_paths(child, path))
    items = schema.get("items")
    if isinstance(items, dict):
        paths.extend(_schema_property_paths(items, f"{prefix}[]"))
    variants = schema.get("oneOf")
    if isinstance(variants, list):
        for variant in variants:
            paths.extend(_schema_property_paths(variant, prefix))
    return paths


def _check_statuses_and_structure(root: Path, errors: list[str], stats: dict[str, Any]) -> None:
    readme_path = root / "README.md"
    if not readme_path.is_file():
        return
    readme = readme_path.read_text(encoding="utf-8")
    readme_lower = readme.lower()

    for label in STATUS_LABELS:
        if label not in readme_lower:
            errors.append(f"README.md: missing capability status label '{label}'")
    stats["statuses_checked"] = True

    # Feasibility-only issues #25 and #26 must be clearly marked as such.
    for issue, doc_path in (
        ("25", "docs/feasibility/alternative_splicing.md"),
        ("26", "docs/feasibility/multi_omics.md"),
    ):
        lines = [line.lower() for line in readme.splitlines() if f"#{issue}" in line.lower()]
        if not any("feasibility-only" in line for line in lines):
            errors.append(
                f"README.md: issue #{issue} must be marked feasibility-only "
                "(on a line mentioning the issue)"
            )
        if doc_path not in readme:
            errors.append(f"README.md: must link the feasibility note {doc_path}")
        if "not pipeline steps" not in readme_lower:
            errors.append(
                "README.md: must state that feasibility-only modules are not pipeline steps"
            )

    methods_path = root / "docs" / "methods_and_limitations.md"
    if methods_path.is_file():
        methods = methods_path.read_text(encoding="utf-8")
        methods_lower = methods.lower()
        for label in STATUS_LABELS:
            if label not in methods_lower:
                errors.append(f"docs/methods_and_limitations.md: missing status label '{label}'")
        for issue in ("25", "26"):
            lines = [line.lower() for line in methods.splitlines() if f"#{issue}" in line.lower()]
            if not any("feasibility-only" in line for line in lines):
                errors.append(
                    f"docs/methods_and_limitations.md: issue #{issue} must be "
                    "marked feasibility-only"
                )
        if "not pipeline steps" not in methods_lower:
            errors.append(
                "docs/methods_and_limitations.md: must state that feasibility-only "
                "modules are not pipeline steps"
            )

    # README requirement: concise and links to all required docs.
    stats["readme_lines"] = len(readme.splitlines())
    stats["readme_bytes"] = len(readme.encode("utf-8"))
    if stats["readme_lines"] > MAX_README_LINES:
        errors.append(
            f"README.md is not concise: {stats['readme_lines']} lines (limit {MAX_README_LINES})"
        )
    if stats["readme_bytes"] > MAX_README_BYTES:
        errors.append(
            f"README.md is not concise: {stats['readme_bytes']} bytes (limit {MAX_README_BYTES})"
        )
    link_targets: set[str] = set()
    for _lineno, line in _iter_lines_outside_fences(readme):
        cleaned = _strip_inline_code(line)
        for match in _LINK_RE.finditer(cleaned):
            target = match.group(1).strip("<>")
            link_targets.add(target.split("#", 1)[0])
    for required in README_MUST_LINK:
        if required not in link_targets:
            errors.append(f"README.md: missing link to required page '{required}'")


def check_docs(root: Path = ROOT) -> dict[str, Any]:
    root = Path(root).resolve()
    errors: list[str] = []
    stats: dict[str, Any] = {
        "markdown_files": 0,
        "links_checked": 0,
        "anchors_checked": 0,
        "stale_paths_checked": 0,
        "commands_checked": 0,
        "snakemake_targets_checked": 0,
        "code_fences_checked": 0,
        "headings_checked": 0,
        "headings_inside_fences": 0,
        "empty_sections": 0,
        "config_reference_checked": False,
        "statuses_checked": False,
        "readme_lines": 0,
        "readme_bytes": 0,
    }

    for rel in REQUIRED_PAGES:
        if not (root / rel).is_file():
            errors.append(f"required documentation page is missing: {rel}")

    markdown_files = _check_markdown_links(root, errors, stats)
    for path in markdown_files:
        rel = path.relative_to(root).as_posix()
        _check_code_fences_and_sections(
            path.read_text(encoding="utf-8"), rel, errors, stats
        )
    _check_example_paths_and_commands(root, markdown_files, errors, stats)
    _check_config_reference(root, errors, stats)
    _check_statuses_and_structure(root, errors, stats)

    return {
        "ok": not errors,
        "errors": errors,
        **stats,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--json", action="store_true", help="print JSON summary")
    args = parser.parse_args(argv)
    result = check_docs()
    if args.json:
        print(json.dumps(result, ensure_ascii=False, indent=2, sort_keys=True))
    elif result["ok"]:
        print(
            "OK: {files} Markdown files, {links} relative links ({anchors} anchors), "
            "{paths} documented paths, {cmds} commands, {targets} Snakemake targets; "
            "configuration reference in sync; status labels and feasibility-only "
            "#25/#26 present.".format(
                files=result["markdown_files"],
                links=result["links_checked"],
                anchors=result["anchors_checked"],
                paths=result["stale_paths_checked"],
                cmds=result["commands_checked"],
                targets=result["snakemake_targets_checked"],
            )
        )
    else:
        print(
            f"FAILED: documentation checks found {len(result['errors'])} issue(s):",
            file=sys.stderr,
        )
        for error in result["errors"]:
            print(f"  - {error}", file=sys.stderr)
    return 0 if result["ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
