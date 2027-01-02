"""``rtrans init`` project scaffolding command (issue #94).

Creates a minimal, human-readable RTrans project directory and validates the
generated configuration through the shared configuration validator
(``config_validation.validate_workflow_config``) and plan builder
(``analysis_plan.build_analysis_plan``) instead of defining a second schema.

Generated layout (all paths in ``config.yaml`` are absolute so the project
works from the RTrans checkout and from any working directory):

    <project>/
      config.yaml      minimal config: organism, samples, counts, one model,
                       preset: minimal + explicit modern_de-only step flags
      samples.tsv      sample template (unless --samples points at an existing
                       samples TSV)
      counts/          placeholder per-sample counts + README (unless
                       --counts-dir/--counts-table points at existing counts)
      README.md        short quick start with validate/plan/run commands

Existing non-empty files are never overwritten without ``--force`` or an
explicit interactive confirmation.  Interactive prompts are testable without
a TTY via injected ``input_fn``/streams (``_run_init``) or ``--interactive``
with piped stdin.
"""

from __future__ import annotations

import argparse
import copy
import csv
import json
import re
import shlex
import sys
from pathlib import Path
from typing import Any, Callable, TextIO

from .common import (
    EXIT_ERROR,
    EXIT_OK,
    _ArgumentParser,
    _REPO_ROOT,
    _yaml_module,
)

SLUG_RE = re.compile(r"^[a-z0-9_]+$")

DEFAULT_ORGANISM = "human"
DEFAULT_MODEL_NAME = "Condition"
DEFAULT_MODEL_SLUG = "condition"
DEFAULT_FACTOR = "Condition"
DEFAULT_NUMERATOR = "treatment"
DEFAULT_DENOMINATOR = "control"
DEFAULT_TWO_GROUP_FORMULA = "~ Condition"

PLACEHOLDER_GENES = (
    ("PLACEHOLDER_GENE_1", 120),
    ("PLACEHOLDER_GENE_2", 80),
    ("PLACEHOLDER_GENE_3", 240),
    ("PLACEHOLDER_GENE_4", 60),
    ("PLACEHOLDER_GENE_5", 15),
    ("PLACEHOLDER_GENE_6", 300),
)

SAMPLE_TEMPLATES: dict[str, dict[str, Any]] = {
    "two_group": {
        "description": "two independent groups (control vs treatment, 2 replicates each)",
        "header": ["Sample names", "Condition"],
        "rows": [
            ["control_1", "control"],
            ["control_2", "control"],
            ["treatment_1", "treatment"],
            ["treatment_2", "treatment"],
        ],
        "factor": DEFAULT_FACTOR,
        "numerator": DEFAULT_NUMERATOR,
        "denominator": DEFAULT_DENOMINATOR,
        "formula": DEFAULT_TWO_GROUP_FORMULA,
    },
    "paired": {
        "description": "paired design (4 subjects, control vs treatment)",
        "header": ["Sample names", "Subject", "Condition"],
        "rows": [
            ["subject1_control", "subject1", "control"],
            ["subject1_treatment", "subject1", "treatment"],
            ["subject2_control", "subject2", "control"],
            ["subject2_treatment", "subject2", "treatment"],
            ["subject3_control", "subject3", "control"],
            ["subject3_treatment", "subject3", "treatment"],
            ["subject4_control", "subject4", "control"],
            ["subject4_treatment", "subject4", "treatment"],
        ],
        "factor": DEFAULT_FACTOR,
        "numerator": DEFAULT_NUMERATOR,
        "denominator": DEFAULT_DENOMINATOR,
        "formula": "~ Subject + Condition",
        "paired": {
            "subject_column": "Subject",
            "condition_column": "Condition",
            "design": "paired",
            "subject_effect": "fixed",
        },
    },
}

SAMPLE_TEMPLATE_ALIASES = {
    "two-group": "two_group",
    "twogroup": "two_group",
    "two_group": "two_group",
    "paired": "paired",
    "pair": "paired",
}


class InitError(Exception):
    """Actionable ``rtrans init`` error (returns exit code 1)."""


def _abs_path(raw: str | Path) -> Path:
    p = Path(str(raw)).expanduser()
    if not p.is_absolute():
        p = Path.cwd() / p
    return p.resolve()


def _posix_path(path: Path) -> str:
    return Path(path).as_posix()


def _shell_arg(value: str) -> str:
    text = str(value)
    if text and all(ch.isalnum() or ch in "-_./:" for ch in text):
        return text
    return shlex.quote(text)


def _profile_profiles() -> dict:
    from analysis_plan import load_organism_profiles, organism_profiles_path

    path = organism_profiles_path(_REPO_ROOT)
    profiles = load_organism_profiles(_REPO_ROOT)
    if not path.is_file() or not isinstance(profiles, dict):
        raise InitError(f"organism profiles file not found or invalid: {path}")
    return profiles


def _resolve_organism(
    profiles: dict,
    organism_arg: str | None,
    species_arg: str | None,
) -> tuple[str, str]:
    from analysis_plan import find_profile_key

    known = ", ".join(sorted(profiles))
    organism_raw = (organism_arg or "").strip()
    species_raw = (species_arg or "").strip()

    organism_key = None
    if organism_raw:
        organism_key = find_profile_key(profiles, organism_raw)
        if not organism_key:
            raise InitError(
                f"unknown organism profile {organism_raw!r}; known profiles: {known}. "
                "Use --organism with a profile key/alias from workflow/organisms.yaml."
            )

    species_key = None
    if species_raw:
        species_key = find_profile_key(profiles, species_raw)
        if not species_key:
            raise InitError(
                f"unknown species {species_raw!r} (no matching organism profile); "
                f"known profiles: {known}. Pass a valid --species/--organism profile."
            )
        if organism_key and species_key != organism_key:
            raise InitError(
                f"--species {species_raw!r} resolves to profile {species_key!r}, which "
                f"conflicts with --organism {organism_raw!r} ({organism_key!r}); "
                "pass matching values or omit --species."
            )

    if organism_key is None:
        if species_key is not None:
            organism_key = species_key
        elif DEFAULT_ORGANISM in profiles:
            organism_key = DEFAULT_ORGANISM
        elif profiles:
            organism_key = sorted(profiles)[0]
        else:
            raise InitError("no organism profiles found in workflow/organisms.yaml")

    species = species_raw if species_raw else organism_key
    return organism_key, species


def _read_samples_tsv(path: Path) -> dict[str, Any]:
    if not path.exists():
        raise InitError(
            f"samples file not found: {path}. Create it or omit --samples to "
            "generate samples.tsv from a template."
        )
    if path.is_dir():
        raise InitError(
            f"samples path is a directory, expected a TSV file: {path}. "
            "Pass a file path to --samples or omit it to generate a template."
        )
    try:
        with open(path, "r", encoding="utf-8-sig", newline="") as fh:
            rows = list(csv.reader(fh, delimiter="\t"))
    except Exception as exc:
        raise InitError(f"cannot read samples file {path}: {exc}") from exc
    if not rows:
        raise InitError(f"samples file is empty: {path}")
    header = [h.strip() for h in rows[0]]
    if "Sample names" not in header:
        raise InitError(
            f"samples file {path} has no 'Sample names' column (columns: {header}). "
            "Add a header row starting with 'Sample names'."
        )
    si = header.index("Sample names")
    names: list[str] = []
    records: list[dict[str, str]] = []
    for row in rows[1:]:
        if not any(str(cell).strip() for cell in row):
            continue
        padded = list(row) + [""] * (len(header) - len(row))
        rec = {header[i]: str(padded[i]).strip() for i in range(len(header)) if header[i]}
        name = str(padded[si]).strip()
        if not name:
            continue
        names.append(name)
        records.append(rec)
    if not names:
        raise InitError(f"samples file {path} contains no sample rows under 'Sample names'")
    duplicates = sorted({n for n in names if names.count(n) > 1})
    if duplicates:
        raise InitError(f"samples file {path} contains duplicate sample names: {duplicates[:5]}")
    return {"header": header, "names": names, "records": records, "path": path}


def _template_samples(template_name: str) -> dict[str, Any]:
    canonical = SAMPLE_TEMPLATE_ALIASES.get(str(template_name).strip().lower())
    if not canonical:
        known = ", ".join(sorted(k for k in SAMPLE_TEMPLATES))
        raise InitError(f"unknown sample template {template_name!r}; available templates: {known}")
    tpl = SAMPLE_TEMPLATES[canonical]
    header = list(tpl["header"])
    names = [row[0] for row in tpl["rows"]]
    records = [{header[i]: str(row[i]) for i in range(len(header))} for row in tpl["rows"]]
    return {
        "name": canonical,
        "description": tpl["description"],
        "header": header,
        "names": names,
        "records": records,
        "template": tpl,
    }


def _samples_template_text(tpl: dict[str, Any]) -> str:
    lines = ["\t".join(tpl["header"])]
    for row in tpl["records"]:
        lines.append("\t".join(str(row[col]) for col in tpl["header"]))
    return "\n".join(lines) + "\n"


def _slugify(name: str) -> str:
    text = re.sub(r"[^a-z0-9]+", "_", str(name).strip().lower()).strip("_")
    return text or DEFAULT_MODEL_SLUG


def _parse_contrast_spec(raw: str) -> dict[str, str]:
    text = str(raw).strip()
    if ":" in text:
        parts = [p.strip() for p in text.split(":")]
    elif "=" in text and "/" in text:
        # Convenience: factor=numerator/denominator
        factor, rest = text.split("=", 1)
        parts = [factor.strip()] + [p.strip() for p in rest.split("/", 1)]
    else:
        raise InitError(
            f"invalid --contrast {raw!r}; use FACTOR:NUMERATOR:DENOMINATOR "
            "(for example Condition:treatment:control)"
        )
    if len(parts) != 3 or any(not p for p in parts):
        raise InitError(
            f"invalid --contrast {raw!r}; use FACTOR:NUMERATOR:DENOMINATOR "
            "with three non-empty values"
        )
    return {"factor": parts[0], "numerator": parts[1], "denominator": parts[2]}


def _resolve_contrast(args, default: dict[str, str]) -> dict[str, str] | None:
    explicit_triplet = [
        args.contrast_factor,
        args.contrast_numerator,
        args.contrast_denominator,
    ]
    explicit_any = any(v is not None for v in explicit_triplet)
    explicit_all = all(v is not None and str(v).strip() for v in explicit_triplet)
    if args.contrast and explicit_any:
        raise InitError(
            "specify the contrast either with --contrast FACTOR:NUMERATOR:DENOMINATOR "
            "or with --contrast-factor/--contrast-numerator/--contrast-denominator, not both"
        )
    if explicit_any:
        if not explicit_all:
            raise InitError(
                "partial contrast flags: --contrast-factor, --contrast-numerator and "
                "--contrast-denominator must all be provided together"
            )
        return {
            "factor": str(args.contrast_factor).strip(),
            "numerator": str(args.contrast_numerator).strip(),
            "denominator": str(args.contrast_denominator).strip(),
        }
    if args.contrast:
        return _parse_contrast_spec(args.contrast)
    if args.coefficient:
        return None
    return dict(default)


def _validate_model_design(
    *,
    model_name: str,
    model_slug: str,
    formula: str,
    coefficient: str | None,
    contrast: dict[str, str] | None,
    samples: dict[str, Any],
) -> dict[str, Any]:
    name = str(model_name or "").strip()
    if not name:
        raise InitError("model name must be non-empty (--model-name)")
    slug = str(model_slug or "").strip()
    if not slug:
        raise InitError("model slug must be non-empty (--model-slug)")
    if not SLUG_RE.match(slug):
        raise InitError(
            f"invalid model slug {slug!r}; slugs must match ^[a-z0-9_]+$ "
            "(lowercase letters, digits, underscores)"
        )
    form = str(formula or "").strip()
    if not form:
        raise InitError("design formula must be non-empty (--formula)")
    coeff = (coefficient or "").strip() or None
    if coeff and contrast:
        raise InitError(
            "specify either --coefficient or --contrast (or contrast level flags), not both"
        )
    header = list(samples["header"])
    if contrast:
        factor = contrast["factor"]
        numerator = contrast["numerator"]
        denominator = contrast["denominator"]
        if numerator == denominator:
            raise InitError(f"contrast numerator and denominator must differ (both {numerator!r})")
        if factor not in header:
            raise InitError(
                f"contrast factor {factor!r} not found in samples columns {header}. "
                "Pass --contrast FACTOR:NUMERATOR:DENOMINATOR using a real samples column."
            )
        levels = []
        for rec in samples["records"]:
            value = str(rec.get(factor, "")).strip()
            if value and value not in levels:
                levels.append(value)
        missing_levels = [lvl for lvl in (numerator, denominator) if lvl not in levels]
        if missing_levels:
            raise InitError(
                f"contrast level(s) {missing_levels} not found in samples column "
                f"{factor!r} (observed levels: {levels}). Update the contrast or samples."
            )
        model: dict[str, Any] = {
            "name": name,
            "slug": slug,
            "formula": form,
            "contrast": contrast,
            "reference_levels": {factor: denominator},
        }
    elif coeff:
        model = {
            "name": name,
            "slug": slug,
            "formula": form,
            "coefficient": coeff,
        }
    else:
        model = {
            "name": name,
            "slug": slug,
            "formula": form,
        }
    tpl = samples.get("template")
    if isinstance(tpl, dict) and tpl.get("paired"):
        model["paired"] = True
    return model


def _resolve_counts(
    counts_dir: str | None,
    counts_table: str | None,
    counts_suffix: str | None,
    *,
    project_dir: Path,
) -> dict[str, Any]:
    if counts_dir and counts_table:
        raise InitError(
            "specify either --counts-dir (per-sample files) or --counts-table "
            "(single gene_id + sample columns TSV), not both"
        )
    suffix_arg = str(counts_suffix).strip() if counts_suffix else ""
    if counts_dir:
        path = _abs_path(counts_dir)
        if not path.exists():
            raise InitError(
                f"counts directory not found: {path}. Create it, fix --counts-dir, "
                "or omit --counts-dir to generate placeholder counts."
            )
        if not path.is_dir():
            raise InitError(
                f"--counts-dir is not a directory: {path}. Use --counts-table for "
                "a single counts matrix TSV."
            )
        suffix = suffix_arg or ".txt"
        matching = [f for f in sorted(path.iterdir()) if f.is_file() and f.name.endswith(suffix)]
        if not matching:
            observed = sorted(f.suffix or f.name for f in path.iterdir() if f.is_file())
            raise InitError(
                f"no counts files matching suffix {suffix!r} in {path}"
                + (f" (observed suffixes: {observed[:10]})" if observed else "")
                + "; pass --counts-suffix with the correct suffix or fix --counts-dir."
            )
        return {
            "dir": path,
            "suffix": suffix,
            "table": None,
            "placeholder": False,
            "source": "counts-dir",
        }
    if counts_table:
        path = _abs_path(counts_table)
        if not path.exists():
            raise InitError(
                f"counts table not found: {path}. Fix --counts-table or omit it to "
                "generate placeholder counts."
            )
        if path.is_dir():
            raise InitError(
                f"--counts-table is a directory, expected a TSV file: {path}. Use "
                "--counts-dir for per-sample count files."
            )
        suffix = suffix_arg or (path.suffix or ".tsv")
        try:
            with open(path, "r", encoding="utf-8-sig", newline="") as fh:
                header_line = fh.readline().rstrip("\r\n")
        except Exception as exc:
            raise InitError(f"cannot read counts table {path}: {exc}") from exc
        if not header_line.strip():
            raise InitError(f"counts table is empty: {path}")
        return {
            "dir": path.parent,
            "suffix": suffix,
            "table": path,
            "placeholder": False,
            "source": "counts-table",
            "table_header": [h.strip() for h in header_line.split("\t")],
        }
    suffix = suffix_arg or ".txt"
    if not suffix:
        suffix = ".txt"
    return {
        "dir": project_dir / "counts",
        "suffix": suffix,
        "table": None,
        "placeholder": True,
        "source": "placeholder",
    }


def _verify_counts_against_samples(counts: dict[str, Any], samples: dict[str, Any]) -> None:
    if counts.get("placeholder"):
        return
    names = list(samples["names"])
    table = counts.get("table")
    if table is not None:
        header = list(counts.get("table_header") or [])
        missing = [n for n in names if n not in header]
        if missing:
            shown = missing[:10]
            raise InitError(
                f"counts table {table} is missing sample column(s): {shown}; "
                f"table columns: {header[1:] if len(header) > 1 else header}. Make the "
                "samples table and counts columns match."
            )
        return
    counts_dir = counts["dir"]
    suffix = counts["suffix"]
    missing_files = []
    for name in names:
        direct = counts_dir / f"{name}{suffix}"
        if direct.exists():
            continue
        parts = [p.strip() for p in str(name).split(",")] if "," in str(name) else []
        if (
            len(parts) > 1
            and all(parts)
            and all((counts_dir / f"{part}{suffix}").exists() for part in parts)
        ):
            continue
        missing_files.append(f"{name}{suffix}")
    if missing_files:
        shown = missing_files[:10]
        raise InitError(
            f"counts directory {counts_dir} is missing per-sample file(s) for "
            f"samples.tsv entries: {shown}"
            + (" ..." if len(missing_files) > 10 else "")
            + f". Expected <sample>{suffix} files (or merged parts); align --samples "
            "with the counts files or omit --samples to generate a matching template."
        )


def _safe_sample_names_for_placeholder(names: list[str]) -> None:
    invalid = []
    for name in names:
        if (
            not name
            or name in (".", "..")
            or "/" in name
            or "\\" in name
            or Path(name).name != name
        ):
            invalid.append(name)
    if invalid:
        raise InitError(
            f"sample name(s) cannot be used as placeholder count filenames: {invalid[:5]}. "
            "Provide counts with --counts-dir/--counts-table or fix sample names."
        )


def _placeholder_counts_text(sample_index: int) -> str:
    lines = []
    for gene, base in PLACEHOLDER_GENES:
        value = base + sample_index * 7
        lines.append(f"{gene}\t{value}")
    return "\n".join(lines) + "\n"


def _placeholder_counts_readme() -> str:
    return (
        "# Placeholder counts\n\n"
        "These per-sample files were generated by `rtrans init` as synthetic\n"
        "placeholders (not biological data). Each file is a headerless\n"
        "two-column TSV (`gene_id<TAB>count`) matching `samples.tsv`.\n\n"
        "Replace them with real validated raw counts before a production run,\n"
        "or point `counts.dir`/`counts.suffix` (or `counts.table`) in\n"
        "`config.yaml` at your own data, then re-run `rtrans validate`.\n"
    )


def _config_text(config: dict[str, Any]) -> str:
    yaml = _yaml_module()
    header = (
        "# RTrans project configuration (generated by `rtrans init`).\n"
        "# Paths are absolute so the project works with the RTrans checkout and\n"
        "# from any working directory. Replace placeholder samples/counts before\n"
        "# a real run; see README.md.\n"
        "# `preset: minimal` plus explicit steps.* flags below keep only modern_de\n"
        "# enabled (the explicit flags also prevent repo base step flags leaking\n"
        "# in when this file is passed to `rtrans run --configfile`).\n"
    )
    return header + yaml.safe_dump(config, sort_keys=False, allow_unicode=True)


def _next_commands(config_path: Path) -> list[str]:
    cfg = _shell_arg(_posix_path(config_path))
    return [
        f"rtrans validate {cfg}",
        f"rtrans plan --config {cfg}",
        f"rtrans run --dry-run --cores 1 --configfile {cfg}",
        f"rtrans run --cores 4 --configfile {cfg}",
    ]


def _readme_text(
    *,
    project_dir: Path,
    config_path: Path,
    samples: dict[str, Any],
    samples_path: Path,
    counts: dict[str, Any],
    models: list[dict[str, Any]],
    organism: str,
    next_commands: list[str],
    source_excel: Path | None = None,
) -> str:
    samples_line = (
        f"- `samples.tsv` - generated sample template ({samples['description']})."
        if samples.get("template")
        else (
            "- `samples.tsv` - imported samples table generated from the workbook."
            if samples.get("source") == "excel"
            else f"- samples table: `{_posix_path(samples_path)}` (referenced, not copied)."
        )
    )
    if counts.get("placeholder"):
        counts_line = (
            "- `counts/` - placeholder per-sample counts (`<sample>.txt`, headerless\n"
            "  `gene_id<TAB>count`) plus a short note. They are synthetic examples,\n"
            "  not biological data; replace them before a real run."
        )
    elif counts.get("table") is not None:
        counts_line = f"- counts table: `{_posix_path(counts['table'])}` (referenced, not copied)."
    else:
        counts_line = (
            f"- counts directory: `{_posix_path(counts['dir'])}` "
            f"(suffix `{counts['suffix']}`, referenced, not copied)."
        )
    model_lines: list[str] = []
    for model in models:
        if model.get("contrast"):
            c = model["contrast"]
            model_lines.append(
                f"Model effect: `{model['name']}` tests `{c['numerator']}` vs "
                f"`{c['denominator']}` for factor `{c['factor']}` "
                f"(`formula: {model.get('formula', '')}`)."
            )
        elif model.get("coefficient"):
            model_lines.append(
                f"Model effect: `{model['name']}` tests coefficient "
                f"`{model['coefficient']}` (`formula: {model.get('formula', '')}`)."
            )
        else:
            model_lines.append(
                f"Model effect: `{model['name']}` (`formula: {model.get('formula', '')}`)."
            )
    contrast_line = "\n" + "\n".join(model_lines) + "\n" if model_lines else ""
    model_names = ", ".join(f"`{m['name']}` (`{m['slug']}`)" for m in models)
    source_note = ""
    if source_excel is not None:
        source_note = (
            "\n## Source workbook\n\n"
            f"This project was imported from the optional Excel workbook\n"
            f"`{_posix_path(Path(source_excel))}`. Excel is an optional front-end;\n"
            "the canonical files `config.yaml` and `samples.tsv` are the source of\n"
            "truth for runs and CI. After later edits to the workbook, re-import it\n"
            "with `rtrans init <project-dir> --from-excel <workbook.xlsx> --force`.\n"
        )
    commands_block = "\n".join(next_commands)
    return (
        f"# RTrans project: {project_dir.name}\n\n"
        "This minimal project was created by `rtrans init` for organism profile "
        f"`{organism}` and model(s) {model_names}.\n"
        f"{contrast_line}\n"
        "## Files\n\n"
        f"- `config.yaml` - minimal configuration with `preset: minimal` and explicit\n"
        f"  `steps` flags enabling only `modern_de` (all optional/legacy steps are off).\n"
        f"{samples_line}\n"
        f"{counts_line}\n"
        "- `README.md` - this file.\n"
        f"{source_note}\n"
        "Placeholder counts are synthetic placeholders, not biological data. Replace\n"
        "them (or update `counts:`/`samples:` in `config.yaml`) before a real run.\n\n"
        "## Next commands\n\n"
        "Run these from the RTrans checkout root (where `Snakefile` and `bin/rtrans`\n"
        "live). If `rtrans` is not on `PATH`, replace `rtrans` with `python bin/rtrans.py`.\n\n"
        "```bash\n"
        f"{commands_block}\n"
        "```\n\n"
        "`rtrans validate` uses the shared configuration validator, `rtrans plan`\n"
        "builds `analysis_plan.json`, `rtrans run --dry-run` previews the DAG and\n"
        "`rtrans run` executes the workflow.\n\n"
        "## Advanced/custom use\n\n"
        "Everyday use goes through the `rtrans` commands above. Snakemake\n"
        "(`snakemake ...`) is only needed for advanced/custom target selection,\n"
        "profiles or direct overrides; see the RTrans README and user guide.\n"
    )


class _Prompter:
    def __init__(self, input_fn: Callable[[str], str] | None, out: TextIO):
        self._input = input_fn or input
        self._out = out

    def ask(self, label: str, default: str | None = None) -> str:
        suffix = f" [{default}]" if default not in (None, "") else ""
        try:
            self._out.write(f"{label}{suffix}: ")
            self._out.flush()
        except Exception:
            pass
        try:
            raw = self._input("")
        except EOFError:
            raw = ""
        text = str(raw).strip()
        if text:
            return text
        return "" if default is None else str(default)


def _can_prompt(args, stdin: TextIO | None) -> bool:
    if args.interactive:
        return True
    if args.non_interactive or args.yes:
        return False
    stream = stdin if stdin is not None else sys.stdin
    isatty = getattr(stream, "isatty", None)
    try:
        return bool(isatty and isatty())
    except Exception:
        return False


def _flag_conflicts(args, ignored: tuple[str, ...] = ()) -> list[str]:
    candidates = (
        "organism",
        "species",
        "counts_dir",
        "counts_table",
        "counts_suffix",
        "samples",
        "sample_template",
        "model_name",
        "model_slug",
        "formula",
        "coefficient",
        "contrast",
        "contrast_factor",
        "contrast_numerator",
        "contrast_denominator",
    )
    conflicts = []
    for name in candidates:
        if name in ignored:
            continue
        value = getattr(args, name, None)
        if value is not None and value != "" and value is not False:
            conflicts.append("--" + name.replace("_", "-"))
    return conflicts


def _validate_args(args) -> None:
    if (args.non_interactive or args.yes) and args.interactive:
        raise InitError("--interactive cannot be combined with --non-interactive/--yes")
    if args.excel_template and args.from_excel:
        raise InitError("--excel-template and --from-excel cannot be combined")
    if args.excel_template:
        if args.project_dir:
            raise InitError(
                "--excel-template writes a template workbook and does not create a project; "
                "omit PROJECT_DIR (use `rtrans init <project-dir> --from-excel <file>` to import)"
            )
        if args.interactive:
            raise InitError("--interactive cannot be combined with --excel-template")
        conflicts = _flag_conflicts(args)
        if conflicts:
            raise InitError(
                "--excel-template cannot be combined with project options: " + ", ".join(conflicts)
            )
        return
    if not args.project_dir:
        raise InitError(
            "missing PROJECT_DIR (required for project creation; use `rtrans init "
            "--excel-template <path>` to only write a template workbook)"
        )
    if args.from_excel:
        if args.interactive:
            raise InitError(
                "--interactive cannot be combined with --from-excel; the workbook is the "
                "authoritative input, rerun with --force to overwrite existing project files"
            )
        conflicts = _flag_conflicts(args)
        if conflicts:
            raise InitError(
                "--from-excel imports the workbook as the source of truth; do not combine "
                "with project flags: " + ", ".join(conflicts) + ". Edit the workbook instead."
            )
        return
    if args.samples and args.sample_template:
        raise InitError(
            "specify either --samples (existing TSV) or --sample-template (generate "
            "from template), not both"
        )
    explicit_contrast = bool(
        args.contrast
        or args.contrast_factor is not None
        or args.contrast_numerator is not None
        or args.contrast_denominator is not None
    )
    if args.coefficient and explicit_contrast:
        raise InitError(
            "specify either --coefficient or --contrast (or contrast level flags), not both"
        )


def _gather_prompted(args, prompter: _Prompter) -> dict[str, Any]:
    from analysis_plan import find_profile_key

    profiles = _profile_profiles()
    known_default = DEFAULT_ORGANISM if DEFAULT_ORGANISM in profiles else sorted(profiles)[0]
    organism_answer = prompter.ask(
        "Organism profile",
        default=args.organism or args.species or known_default,
    )
    organism_key = find_profile_key(profiles, organism_answer)
    if not organism_key:
        known = ", ".join(sorted(profiles))
        raise InitError(f"unknown organism profile {organism_answer!r}; known profiles: {known}")
    species_answer = prompter.ask("Species (defaults to profile key)", default=organism_key)

    counts_mode_default = "table" if args.counts_table else "dir"
    counts_mode = prompter.ask(
        "Counts input format (dir or table; blank path creates placeholder counts)",
        default=counts_mode_default,
    ).lower()
    counts_dir = None
    counts_table = None
    counts_suffix = args.counts_suffix
    if counts_mode in ("table", "tsv", "single"):
        counts_table = prompter.ask(
            "Counts table TSV (leave blank for placeholder counts)",
            default=args.counts_table or "",
        )
        counts_suffix = args.counts_suffix
    elif counts_mode in ("dir", "directory", "per-sample", "per_sample"):
        counts_dir = prompter.ask(
            "Counts directory (leave blank for placeholder counts)",
            default=args.counts_dir or "",
        )
        counts_suffix = prompter.ask(
            "Counts file suffix",
            default=args.counts_suffix or ".txt",
        )
    else:
        raise InitError(f"unknown counts input format {counts_mode!r}; use 'dir' or 'table'")

    samples_default = args.samples or "template"
    samples_answer = prompter.ask(
        "Samples source (TSV path or 'template')",
        default=samples_default,
    )
    samples_path_arg = None
    sample_template = None
    if samples_answer.strip().lower() in ("template", "t", "default"):
        sample_template = prompter.ask(
            "Sample template (two_group, paired)",
            default=args.sample_template or "two_group",
        )
    else:
        samples_path_arg = samples_answer

    model_name = prompter.ask(
        "Model name",
        default=args.model_name or DEFAULT_MODEL_NAME,
    )
    model_slug = prompter.ask(
        "Model slug",
        default=args.model_slug or _slugify(model_name),
    )
    template_default = SAMPLE_TEMPLATES["two_group"]
    if sample_template:
        canonical = SAMPLE_TEMPLATE_ALIASES.get(str(sample_template).strip().lower())
        if canonical:
            template_default = SAMPLE_TEMPLATES[canonical]
    formula = prompter.ask(
        "Design formula",
        default=args.formula or template_default["formula"],
    )
    coefficient = prompter.ask(
        "Coefficient (leave blank to use a contrast)",
        default=args.coefficient or "",
    )
    contrast_values: dict[str, str] | None = None
    if not str(coefficient).strip():
        base = _resolve_contrast(
            args,
            {
                "factor": template_default["factor"],
                "numerator": template_default["numerator"],
                "denominator": template_default["denominator"],
            },
        ) or {
            "factor": template_default["factor"],
            "numerator": template_default["numerator"],
            "denominator": template_default["denominator"],
        }
        factor = prompter.ask("Contrast factor column", default=base["factor"])
        numerator = prompter.ask("Contrast numerator level", default=base["numerator"])
        denominator = prompter.ask("Contrast denominator level", default=base["denominator"])
        contrast_values = {
            "factor": factor.strip(),
            "numerator": numerator.strip(),
            "denominator": denominator.strip(),
        }

    return {
        "organism": organism_key,
        "species": species_answer or organism_key,
        "counts_dir": counts_dir or None,
        "counts_table": counts_table or None,
        "counts_suffix": counts_suffix,
        "samples": samples_path_arg,
        "sample_template": sample_template,
        "model_name": model_name,
        "model_slug": model_slug,
        "formula": formula,
        "coefficient": str(coefficient).strip() or None,
        "contrast": contrast_values,
    }


def _gather_noninteractive(args) -> dict[str, Any]:
    profiles = _profile_profiles()
    organism_key, species = _resolve_organism(profiles, args.organism, args.species)
    return {
        "organism": organism_key,
        "species": species,
        "counts_dir": args.counts_dir,
        "counts_table": args.counts_table,
        "counts_suffix": args.counts_suffix,
        "samples": args.samples,
        "sample_template": args.sample_template or (None if args.samples else "two_group"),
        "model_name": args.model_name or DEFAULT_MODEL_NAME,
        "model_slug": args.model_slug,
        "formula": args.formula,
        "coefficient": args.coefficient,
        "contrast": None
        if args.coefficient
        else _resolve_contrast(
            args,
            {
                "factor": DEFAULT_FACTOR,
                "numerator": DEFAULT_NUMERATOR,
                "denominator": DEFAULT_DENOMINATOR,
            },
        ),
    }


def _build_project(args, gathered: dict[str, Any], project_dir: Path) -> dict[str, Any]:
    profiles = _profile_profiles()
    organism_key, species = _resolve_organism(
        profiles,
        gathered["organism"],
        gathered["species"],
    )

    sample_template = gathered.get("sample_template")
    if gathered.get("samples"):
        sample_path = _abs_path(gathered["samples"])
        samples = _read_samples_tsv(sample_path)
        samples["template"] = None
        samples["source"] = "existing"
    else:
        samples = _template_samples(sample_template or "two_group")
        sample_path = project_dir / "samples.tsv"
        samples["path"] = sample_path
        samples["source"] = "template"

    model_name = str(gathered.get("model_name") or DEFAULT_MODEL_NAME).strip()
    model_slug = str(gathered.get("model_slug") or "").strip() or _slugify(model_name)
    tpl = samples.get("template")
    if gathered.get("formula"):
        formula = str(gathered["formula"])
    elif isinstance(tpl, dict):
        formula = str(tpl.get("formula") or DEFAULT_TWO_GROUP_FORMULA)
    else:
        formula = DEFAULT_TWO_GROUP_FORMULA
    coefficient = gathered.get("coefficient")
    contrast = gathered.get("contrast")
    if contrast is None and not coefficient:
        if isinstance(tpl, dict):
            contrast = {
                "factor": tpl["factor"],
                "numerator": tpl["numerator"],
                "denominator": tpl["denominator"],
            }
        else:
            contrast = {
                "factor": DEFAULT_FACTOR,
                "numerator": DEFAULT_NUMERATOR,
                "denominator": DEFAULT_DENOMINATOR,
            }
    model = _validate_model_design(
        model_name=model_name,
        model_slug=model_slug,
        formula=formula,
        coefficient=str(coefficient).strip() if coefficient else None,
        contrast=contrast if not coefficient else None,
        samples=samples,
    )

    counts = _resolve_counts(
        gathered.get("counts_dir"),
        gathered.get("counts_table"),
        gathered.get("counts_suffix"),
        project_dir=project_dir,
    )
    _verify_counts_against_samples(counts, samples)
    if counts.get("placeholder"):
        _safe_sample_names_for_placeholder(samples["names"])

    config: dict[str, Any] = {
        "species": species,
        "organism": organism_key,
        "results_dir": _posix_path(project_dir / "results"),
        "samples": _posix_path(sample_path),
        "counts": {
            "dir": _posix_path(counts["dir"]),
            "suffix": counts["suffix"],
            "table": _posix_path(counts["table"]) if counts.get("table") is not None else None,
            "fractional_policy": "reject",
            "cache": "auto",
        },
        "models": [model],
    }
    if "paired" in model:
        config["paired"] = copy.deepcopy(SAMPLE_TEMPLATES["paired"]["paired"])
    from step_registry import TOP_LEVEL_FLAG_SPECS

    config["preset"] = "minimal"
    # Explicitly disable every top-level step flag except modern_de.  Besides
    # making the minimal intent explicit this neutralizes base step flags when
    # this config is used as a --configfile override over the repository
    # config/config.yaml (e.g. `rtrans run --dry-run --configfile ...`).
    config["steps"] = {spec.flag: bool(spec.id == "modern_de") for spec in TOP_LEVEL_FLAG_SPECS}
    config["modern_de"] = {
        "features": ["deseq2", "limma_voom"],
        "gene_sets": [],
    }

    planned: list[tuple[Path, str]] = []
    config_path = project_dir / "config.yaml"
    planned.append((config_path, _config_text(config)))

    if samples["source"] == "template":
        planned.append((sample_path, _samples_template_text(samples)))

    if counts.get("placeholder"):
        counts_dir = counts["dir"]
        for idx, name in enumerate(samples["names"]):
            planned.append(
                (counts_dir / f"{name}{counts['suffix']}", _placeholder_counts_text(idx))
            )
        planned.append((counts_dir / "README.md", _placeholder_counts_readme()))

    next_commands = _next_commands(config_path)
    readme = _readme_text(
        project_dir=project_dir,
        config_path=config_path,
        samples=samples,
        samples_path=sample_path,
        counts=counts,
        models=[model],
        organism=organism_key,
        next_commands=next_commands,
    )
    planned.append((project_dir / "README.md", readme))

    return {
        "config": config,
        "config_path": config_path,
        "samples": samples,
        "samples_path": sample_path,
        "counts": counts,
        "model": model,
        "models": [model],
        "organism": organism_key,
        "species": species,
        "planned": planned,
        "next_commands": next_commands,
        "placeholder": bool(counts.get("placeholder")),
    }


def _preflight_targets(project_dir: Path, planned: list[tuple[Path, str]]) -> list[Path]:
    if project_dir.exists() and not project_dir.is_dir():
        raise InitError(
            f"project path exists and is not a directory: {project_dir}. "
            "Pass a directory path for the new project."
        )
    conflicts: list[Path] = []
    seen: set[str] = set()
    for target, _content in planned:
        key = str(target)
        if key in seen:
            continue
        seen.add(key)
        parent = target.parent
        while True:
            if parent.exists() and not parent.is_dir():
                raise InitError(
                    f"cannot create file {target}: parent path is not a directory: {parent}"
                )
            if parent == project_dir or parent.parent == parent:
                break
            parent = parent.parent
        if target.exists():
            if target.is_dir():
                raise InitError(f"cannot write file {target}: path exists and is a directory")
            if target.stat().st_size > 0:
                conflicts.append(target)
    return conflicts


def _confirm_overwrite(
    conflicts: list[Path],
    *,
    force: bool,
    can_prompt: bool,
    prompter: _Prompter | None,
) -> None:
    if not conflicts or force:
        return
    listed = ", ".join(_posix_path(p) for p in conflicts)
    if can_prompt and prompter is not None:
        answer = prompter.ask(
            f"Overwrite {len(conflicts)} existing non-empty file(s)? [y/N] ({listed})",
            default="n",
        )
        if answer.strip().lower() not in ("y", "yes"):
            raise InitError(
                f"aborted: existing non-empty file(s) were not overwritten ({listed}); "
                "rerun with --force to overwrite."
            )
        return
    raise InitError(
        f"refusing to overwrite existing non-empty file(s): {listed}. "
        "Rerun with --force to overwrite them or choose another project directory."
    )


def _restore_backups(backups: dict[Path, bytes | None]) -> None:
    for path, content in backups.items():
        try:
            if content is None:
                if path.exists() and path.is_file():
                    path.unlink()
            else:
                path.write_bytes(content)
        except OSError:
            pass


def _write_planned(
    planned: list[tuple[Path, str]],
) -> tuple[list[Path], list[Path], dict[Path, bytes | None]]:
    created: list[Path] = []
    overwritten: list[Path] = []
    backups: dict[Path, bytes | None] = {}
    for target, content in planned:
        parent = target.parent
        try:
            parent.mkdir(parents=True, exist_ok=True)
        except OSError as exc:
            _restore_backups(backups)
            raise InitError(f"cannot create directory {parent}: {exc}") from exc
        if target.exists():
            backups[target] = target.read_bytes()
            overwritten.append(target)
        else:
            backups[target] = None
            created.append(target)
        try:
            with open(target, "w", encoding="utf-8", newline="\n") as fh:
                fh.write(content)
        except OSError as exc:
            _restore_backups(backups)
            raise InitError(f"cannot write file {target}: {exc}") from exc
    return created, overwritten, backups


def _validate_generated(config: dict[str, Any]) -> None:
    from analysis_plan import build_analysis_plan
    from config_validation import validate_workflow_config

    try:
        validate_workflow_config(copy.deepcopy(config), _REPO_ROOT)
        build_analysis_plan(copy.deepcopy(config), _REPO_ROOT)
    except InitError:
        raise
    except Exception as exc:
        raise InitError(f"generated project failed shared validation: {exc}") from exc


def _emit_error(
    message: str,
    *,
    as_json: bool,
    stdout: TextIO | None = None,
    stderr: TextIO | None = None,
    diagnostics: list[dict[str, Any]] | None = None,
) -> int:
    out = stdout if stdout is not None else sys.stdout
    err = stderr if stderr is not None else sys.stderr
    if as_json:
        payload: dict[str, Any] = {"ok": False, "command": "init", "error": str(message)}
        if diagnostics is not None:
            payload["diagnostics"] = diagnostics
        print(json.dumps(payload, ensure_ascii=False, indent=2, default=str), file=out)
    else:
        if diagnostics:
            for diag in diagnostics:
                if diag.get("severity") == "warning":
                    err.write(f"rtrans init: warning: {diag.get('message')}\n")
            errors = [d for d in diagnostics if d.get("severity") == "error"]
            if errors:
                for diag in errors:
                    err.write(f"rtrans init: error: {diag.get('message')}\n")
            else:
                err.write(f"rtrans init: error: {message}\n")
        else:
            err.write(f"rtrans init: error: {message}\n")
    return EXIT_ERROR


def _build_parser() -> _ArgumentParser:
    ap = _ArgumentParser(
        prog="rtrans init",
        description=(
            "Create a minimal RTrans project (config.yaml, samples.tsv, counts/,\n"
            "README.md) and validate it through the shared configuration validator.\n"
            "Interactive mode prompts for organism, counts path/format, samples\n"
            "source/template and comparison/contrast when stdin is a TTY (or with\n"
            "--interactive); --non-interactive/--yes use flags and deterministic\n"
            "defaults for scripts and tests. Optional Excel front-end (issue #95):\n"
            "`--excel-template <path>` writes a clean modern template workbook and\n"
            "`--from-excel <workbook.xlsx>` imports it into canonical config.yaml/\n"
            "samples.tsv with cell-level diagnostics (requires optional openpyxl;\n"
            "Excel is never required for validate/plan/run or non-Excel init)."
        ),
        epilog=(
            "Examples:\n"
            "  rtrans init my_study                         # interactive on a TTY\n"
            "  rtrans init my_study --non-interactive       # defaults, no prompts\n"
            "  rtrans init my_study --non-interactive --organism arabidopsis \\\n"
            "      --counts-dir data/counts --samples data/samples.tsv \\\n"
            "      --model-name Genotype --model-slug genotype \\\n"
            '      --formula "~ Genotype" --contrast Genotype:mutant:wild_type\n'
            "  rtrans init my_study --non-interactive --sample-template paired\n"
            "  rtrans init my_study --force                  # overwrite existing files\n"
            "  rtrans init --excel-template template.xlsx    # write optional Excel template\n"
            "  rtrans init my_study --from-excel template.xlsx --json\n"
            "  printf 'mouse\\n\\n\\n\\n\\n\\n\\n\\n\\n\\n\\n\\n' | \\\n"
            "      python bin/rtrans.py init my_study --interactive\n\n"
            "Excel is an optional front-end only: generated config.yaml/samples.tsv are\n"
            "the canonical reproducible source of truth, and later workbook edits\n"
            "require re-import with --from-excel (use --force to overwrite). Blocking\n"
            "workbook errors are reported at cell/row/column granularity (for example\n"
            "Samples!C14: missing sample name) with exit code 1 and --json structured\n"
            "diagnostics. Merged cells, duplicate/missing sheets or headers, formula\n"
            "cells without cached values, macros and invalid values are rejected or\n"
            "warned explicitly; no macros/external links/network access are used.\n"
            "Existing non-empty files are never overwritten without --force or an\n"
            "interactive confirmation. Generated paths in config.yaml are absolute\n"
            "so validate/plan/run work from the RTrans checkout and any directory.\n"
            "Run the printed next commands from the RTrans checkout root; Snakemake\n"
            "is only needed for advanced/custom targets."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    ap.add_argument(
        "project_dir",
        metavar="PROJECT_DIR",
        nargs="?",
        default=None,
        help=(
            "Directory to create/populate with the minimal RTrans project "
            "(omit only with --excel-template)"
        ),
    )
    ap.add_argument(
        "--organism",
        default=None,
        metavar="PROFILE",
        help="Organism profile key/alias from workflow/organisms.yaml (default: human)",
    )
    ap.add_argument(
        "--species",
        default=None,
        metavar="SPECIES",
        help="Species recorded in config (default: resolved organism profile key)",
    )
    ap.add_argument(
        "--counts-dir",
        default=None,
        metavar="DIR",
        help="Existing directory of per-sample counts files (default: placeholder counts/)",
    )
    ap.add_argument(
        "--counts-table",
        default=None,
        metavar="FILE",
        help="Existing single counts matrix TSV (gene_id + sample columns)",
    )
    ap.add_argument(
        "--counts-suffix",
        default=None,
        metavar="SUFFIX",
        help="Per-sample counts file suffix (default: .txt; table default: its suffix)",
    )
    ap.add_argument(
        "--samples",
        default=None,
        metavar="FILE",
        help="Existing samples TSV (requires 'Sample names' column); default creates samples.tsv",
    )
    ap.add_argument(
        "--sample-template",
        "--template",
        dest="sample_template",
        default=None,
        metavar="NAME",
        help="Sample template for generated samples.tsv: two_group (default), paired",
    )
    ap.add_argument(
        "--model-name",
        default=None,
        metavar="NAME",
        help=f"Model display name (default: {DEFAULT_MODEL_NAME})",
    )
    ap.add_argument(
        "--model-slug",
        default=None,
        metavar="SLUG",
        help="Model slug matching ^[a-z0-9_]+$ (default: derived from --model-name)",
    )
    ap.add_argument(
        "--formula",
        default=None,
        metavar="FORMULA",
        help="R design formula (default: '~ Condition'; paired template: '~ Subject + Condition')",
    )
    ap.add_argument(
        "--coefficient",
        default=None,
        metavar="COEF",
        help="Explicit design-matrix coefficient to test (alternative to --contrast)",
    )
    ap.add_argument(
        "--contrast",
        default=None,
        metavar="FACTOR:NUMERATOR:DENOMINATOR",
        help="Explicit contrast (for example Condition:treatment:control)",
    )
    ap.add_argument(
        "--contrast-factor",
        default=None,
        metavar="COLUMN",
        help="Contrast factor column (use together with numerator/denominator flags)",
    )
    ap.add_argument(
        "--contrast-numerator",
        default=None,
        metavar="LEVEL",
        help="Contrast numerator level",
    )
    ap.add_argument(
        "--contrast-denominator",
        default=None,
        metavar="LEVEL",
        help="Contrast denominator level",
    )
    ap.add_argument(
        "--excel-template",
        default=None,
        metavar="XLSX",
        help=(
            "Write the optional clean modern Excel project template workbook to XLSX "
            "and exit (omit PROJECT_DIR; requires optional openpyxl; use --force to overwrite)"
        ),
    )
    ap.add_argument(
        "--from-excel",
        default=None,
        metavar="XLSX",
        help=(
            "Import an Excel project workbook (sheets Experiment/Samples/Models and "
            "optional Options) into canonical config.yaml/samples.tsv; requires optional "
            "openpyxl; cell-level errors use --json diagnostics"
        ),
    )
    ap.add_argument(
        "--force",
        action="store_true",
        help="Overwrite existing non-empty project files without asking",
    )
    ap.add_argument(
        "--non-interactive",
        action="store_true",
        help="Never prompt; use flags and deterministic defaults (automatic when stdin is not a TTY)",
    )
    ap.add_argument(
        "--yes",
        "-y",
        action="store_true",
        help="Alias for --non-interactive (accept defaults without prompting)",
    )
    ap.add_argument(
        "--interactive",
        action="store_true",
        help="Force interactive prompts even when stdin is not a TTY (works with piped input)",
    )
    ap.add_argument(
        "--json",
        action="store_true",
        help="Print one JSON summary document on stdout instead of human text",
    )
    return ap


def _json_payload(
    result: dict[str, Any],
    created: list[Path],
    overwritten: list[Path],
    *,
    interactive: bool = False,
    mode: str | None = None,
) -> dict[str, Any]:
    counts = result["counts"]
    models = result.get("models") or [result["model"]]
    payload: dict[str, Any] = {
        "ok": True,
        "command": "init",
        "mode": mode or ("interactive" if interactive else "non-interactive"),
        "interactive": bool(interactive),
        "source": result.get("source", "flags"),
        "project_dir": _posix_path(result["project_dir"]),
        "config": _posix_path(result["config_path"]),
        "samples": _posix_path(result["samples_path"]),
        "counts": {
            "dir": _posix_path(counts["dir"]),
            "suffix": counts["suffix"],
            "table": _posix_path(counts["table"]) if counts.get("table") is not None else None,
            "placeholder": bool(counts.get("placeholder")),
            "source": counts.get("source"),
        },
        "organism": result["organism"],
        "species": result["species"],
        "model": copy.deepcopy(result["model"]),
        "models": copy.deepcopy(models),
        "files_created": [_posix_path(p) for p in created],
        "files_overwritten": [_posix_path(p) for p in overwritten],
        "warnings": result.get("warnings", []),
        "diagnostics": copy.deepcopy(result.get("diagnostics", [])),
        "next_commands": list(result["next_commands"]),
    }
    if result.get("excel_path") is not None:
        payload["excel"] = _posix_path(result["excel_path"])
    return payload


def _print_human(
    result: dict[str, Any],
    created: list[Path],
    overwritten: list[Path],
    *,
    stdout: TextIO,
    interactive: bool,
) -> None:
    project_dir = result["project_dir"]
    stdout.write(f"Created RTrans project at {_posix_path(project_dir)}:\n")
    if created:
        stdout.write("  created files:\n")
        for path in created:
            stdout.write(f"    - {_posix_path(path)}\n")
    if overwritten:
        stdout.write("  overwritten files:\n")
        for path in overwritten:
            stdout.write(f"    - {_posix_path(path)}\n")
    if not created and not overwritten:
        stdout.write("  no files written\n")
    models = result.get("models") or [result["model"]]
    if len(models) == 1:
        stdout.write(
            f"  organism: {result['organism']} (species={result['species']}); "
            f"model: {models[0]['name']} [{models[0]['slug']}]\n"
        )
    else:
        listed = ", ".join(f"{m['name']} [{m['slug']}]" for m in models)
        stdout.write(
            f"  organism: {result['organism']} (species={result['species']}); "
            f"models ({len(models)}): {listed}\n"
        )
    if result.get("source") == "excel":
        stdout.write(f"  mode: from-excel ({_posix_path(result['excel_path'])})\n")
    elif interactive:
        stdout.write("  mode: interactive\n")
    else:
        stdout.write("  mode: non-interactive\n")
    if result.get("placeholder"):
        stdout.write(
            "  note: counts/ contains synthetic placeholder files; replace them before a real run\n"
        )
    if result.get("source") == "excel":
        stdout.write(
            "  note: Excel is an optional front-end; config.yaml/samples.tsv are canonical and "
            "workbook edits require re-import\n"
        )
    stdout.write(
        "Next commands (run from the RTrans checkout root; use `python bin/rtrans.py` "
        "if `rtrans` is not on PATH):\n"
    )
    for command in result["next_commands"]:
        stdout.write(f"  {command}\n")
    stdout.write(
        "Snakemake is only needed for advanced/custom target selection; everyday use "
        "is through `rtrans`.\n"
    )


def _run_excel_template_mode(
    args,
    *,
    out: TextIO,
    err: TextIO,
    as_json: bool,
) -> int:
    from . import excel_project

    out_path = _abs_path(args.excel_template)
    if out_path.exists() and out_path.is_dir():
        raise InitError(f"template path is a directory: {out_path}")
    existed = out_path.exists()
    if existed and out_path.stat().st_size > 0 and not args.force:
        raise InitError(
            f"refusing to overwrite existing non-empty template {out_path}; "
            "rerun with --force to overwrite it"
        )
    try:
        info = excel_project.write_project_template(out_path, force=bool(args.force))
    except excel_project.ExcelDependencyError as exc:
        raise InitError(str(exc)) from exc
    created = [] if existed else [out_path]
    overwritten = [out_path] if existed else []
    next_commands = [f"rtrans init <project-dir> --from-excel {_shell_arg(_posix_path(out_path))}"]
    if as_json:
        payload = {
            "ok": True,
            "command": "init",
            "mode": "excel-template",
            "excel_template": _posix_path(out_path),
            "sheets": list(info.get("sheets", [])),
            "data_validations": list(info.get("data_validations", [])),
            "files_created": [_posix_path(p) for p in created],
            "files_overwritten": [_posix_path(p) for p in overwritten],
            "warnings": [],
            "diagnostics": [],
            "next_commands": next_commands,
        }
        print(json.dumps(payload, ensure_ascii=False, indent=2, default=str), file=out)
    else:
        out.write(f"Wrote Excel project template to {_posix_path(out_path)}\n")
        out.write(f"  sheets: {', '.join(info.get('sheets', []))}\n")
        out.write("  optional dependency: openpyxl (used only for template/import commands)\n")
        out.write("Next command:\n")
        for command in next_commands:
            out.write(f"  {command}\n")
    return EXIT_OK


def _run_from_excel_mode(
    args,
    project_dir: Path,
    *,
    out: TextIO,
    err: TextIO,
    as_json: bool,
) -> int:
    from . import excel_project

    workbook_path = _abs_path(args.from_excel)
    result = excel_project.build_excel_project(workbook_path, project_dir, _REPO_ROOT)
    diagnostics = list(result.get("diagnostics", []))
    errors = [diag for diag in diagnostics if diag.get("severity") == "error"]
    if not result.get("ok") or errors:
        message = errors[0]["message"] if errors else "Excel import failed"
        return _emit_error(
            message,
            as_json=as_json,
            stdout=out,
            stderr=err,
            diagnostics=diagnostics,
        )
    result["project_dir"] = project_dir
    planned = result["planned"]
    conflicts = _preflight_targets(project_dir, planned)
    _confirm_overwrite(
        conflicts,
        force=bool(args.force),
        can_prompt=False,
        prompter=None,
    )
    created, overwritten, backups = _write_planned(planned)
    try:
        _validate_generated(result["config"])
    except InitError:
        _restore_backups(backups)
        raise
    backups.clear()
    warnings = result.get("warnings", [])
    if as_json:
        print(
            json.dumps(
                _json_payload(result, created, overwritten, interactive=False, mode="from-excel"),
                ensure_ascii=False,
                indent=2,
                default=str,
            ),
            file=out,
        )
    else:
        for message in warnings:
            err.write(f"rtrans init: warning: {message}\n")
        _print_human(result, created, overwritten, stdout=out, interactive=False)
    return EXIT_OK


def _run_init(
    argv,
    *,
    input_fn: Callable[[str], str] | None = None,
    stdin: TextIO | None = None,
    stdout: TextIO | None = None,
    stderr: TextIO | None = None,
) -> int:
    ap = _build_parser()
    args = ap.parse_args(list(argv))
    out = stdout if stdout is not None else sys.stdout
    err = stderr if stderr is not None else sys.stderr
    as_json = bool(args.json)
    try:
        _validate_args(args)
        if args.excel_template:
            return _run_excel_template_mode(args, out=out, err=err, as_json=as_json)
        project_dir = _abs_path(args.project_dir)
        if args.from_excel:
            return _run_from_excel_mode(args, project_dir, out=out, err=err, as_json=as_json)
        interactive = _can_prompt(args, stdin)
        prompt_stream = err if as_json else out
        prompter = _Prompter(input_fn, prompt_stream) if interactive else None
        if interactive:
            assert prompter is not None
            gathered = _gather_prompted(args, prompter)
        else:
            gathered = _gather_noninteractive(args)

        result = _build_project(args, gathered, project_dir)
        result["project_dir"] = project_dir
        planned = result["planned"]
        conflicts = _preflight_targets(project_dir, planned)
        _confirm_overwrite(
            conflicts,
            force=bool(args.force),
            can_prompt=bool(interactive),
            prompter=prompter,
        )

        created, overwritten, backups = _write_planned(planned)
        try:
            _validate_generated(result["config"])
        except InitError:
            _restore_backups(backups)
            raise

        # Drop backups for successfully validated files.
        backups.clear()
        if as_json:
            print(
                json.dumps(
                    _json_payload(result, created, overwritten, interactive=interactive),
                    ensure_ascii=False,
                    indent=2,
                    default=str,
                ),
                file=out,
            )
        else:
            _print_human(
                result,
                created,
                overwritten,
                stdout=out,
                interactive=interactive,
            )
        return EXIT_OK
    except InitError as exc:
        return _emit_error(str(exc), as_json=as_json, stdout=out, stderr=err)
    except Exception as exc:  # pragma: no cover - defensive CLI boundary
        return _emit_error(str(exc), as_json=as_json, stdout=out, stderr=err)


def cmd_init(argv) -> int:
    return _run_init(argv)
