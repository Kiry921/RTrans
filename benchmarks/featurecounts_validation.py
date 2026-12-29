#!/usr/bin/env python3
"""Reproducible featureCounts adapter validation on realistic fixtures (issue #58).

Runs ``workflow/scripts/counts_import.py`` against the checked-in realistic
featureCounts fixtures (versioned synthetic Ensembl-style IDs, multi-sample
matrix and per-sample tables, annotation-only genes, extra metadata columns and
explicit version/fraction edge cases) and writes validation artifacts under
``docs/validation/``:

* ``counts_import_validation.json`` - machine-readable case summary;
* ``counts_import_validation.tsv`` - one row per validation case;
* ``counts_import_validation_report.md`` - readable report.

Outputs are deterministic apart from the report timestamp and the fixed import
manifest timestamps used internally.  Temporary import outputs live outside the
repository and are removed on exit.

Usage::

    python benchmarks/featurecounts_validation.py \
        --root . --out-dir docs/validation
"""

from __future__ import annotations

import argparse
import json
import platform
import shutil
import sys
import tempfile
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

import counts_import as ci  # noqa: E402
from rtrans_core.time import utc_now_iso  # noqa: E402

FIXED_NOW = datetime(2026, 12, 30, 12, 0, 0, tzinfo=timezone.utc)
FIXTURES = ROOT / "tests" / "fixtures" / "validation" / "featurecounts"


def _case_row(
    case_id: str,
    scenario: str,
    expected: str,
    observed: str,
    passed: bool,
    details: dict[str, Any] | None = None,
) -> dict[str, Any]:
    return {
        "case_id": case_id,
        "scenario": scenario,
        "expected": expected,
        "observed": observed,
        "passed": passed,
        "details": details or {},
    }


def _matrix_case(tmp: Path) -> dict[str, Any]:
    out = tmp / "matrix_out"
    options = ci.ImportOptions(
        source_format="featurecounts-matrix",
        counts_path=FIXTURES / "featurecounts_matrix.txt",
        samples_path=FIXTURES / "samples_mapping.tsv",
        annotation_path=FIXTURES / "annotation.tsv",
        out_dir=out,
    )
    manifest = ci.import_counts(options, now=FIXED_NOW)
    fc = manifest["source"]["featurecounts"]
    samples = manifest["samples"]
    observed = (
        f"{manifest['counts']['n_genes']} genes x {manifest['counts']['n_samples']} samples; "
        f"version={fc['tool_version']}; annotation-only={manifest['annotation']['n_annotation_genes_without_counts']}; "
        f"warnings={len(manifest['validation']['warnings'])}"
    )
    passed = (
        manifest["counts"]["n_genes"] == 10
        and manifest["counts"]["n_samples"] == 6
        and fc["tool_version"] == "2.0.6"
        and manifest["annotation"]["n_annotation_genes_without_counts"] == 2
        and (out / "unmapped_annotation_genes.tsv").is_file()
        and (out / "samples.tsv")
        .read_text(encoding="utf-8")
        .startswith("Sample names\tCondition\tBatch\tSubject\tTissue\n")
    )
    return _case_row(
        "realistic_matrix",
        "combined featureCounts v2.0.6 matrix with comments, versioned IDs and extra metadata",
        "imports 10 genes x 6 samples, records 2 annotation-only genes explicitly, preserves metadata columns",
        observed,
        passed,
        {
            "featurecounts": fc,
            "annotation": manifest["annotation"],
            "warnings": [w["code"] for w in manifest["validation"]["warnings"]],
            "library_sizes": {s["sample"]: s["library_size"] for s in samples},
            "genes_sha256": manifest["counts"]["genes_sha256"],
            "samples_sha256": manifest["outputs"]["samples_tsv"]["sha256"],
        },
    )


def _tables_case(tmp: Path) -> dict[str, Any]:
    out = tmp / "tables_out"
    options = ci.ImportOptions(
        source_format="featurecounts-tables",
        counts_path=FIXTURES / "per_sample",
        samples_path=FIXTURES / "samples_mapping_tables.tsv",
        annotation_path=FIXTURES / "annotation.tsv",
        out_dir=out,
    )
    manifest = ci.import_counts(options, now=FIXED_NOW)
    fc = manifest["source"]["featurecounts"]
    matrix_total = _matrix_total_counts()
    observed = (
        f"{len(manifest['samples'])} per-sample tables, {manifest['counts']['n_genes']} genes each; "
        f"version={fc['tool_version']}; total_counts={manifest['counts']['total_counts']}"
    )
    same_total = manifest["counts"]["total_counts"] == matrix_total
    passed = (
        manifest["counts"]["n_samples"] == 6
        and manifest["counts"]["n_genes"] == 10
        and fc["tool_version"] == "2.0.6"
        and same_total
    )
    return _case_row(
        "realistic_tables",
        "6 per-sample featureCounts tables with matching genes and counts",
        "imports identically to combined matrix (same total counts) and gene consistency check passes",
        observed,
        passed,
        {
            "featurecounts": fc,
            "counts": {
                "n_genes": manifest["counts"]["n_genes"],
                "n_samples": manifest["counts"]["n_samples"],
                "total_counts": manifest["counts"]["total_counts"],
                "genes_sha256": manifest["counts"]["genes_sha256"],
            },
            "checks": [c["name"] for c in manifest["validation"]["checks"]],
            "warnings": [w["code"] for w in manifest["validation"]["warnings"]],
        },
    )


def _matrix_total_counts() -> int:
    out = Path(tempfile.mkdtemp(prefix="rtrans_fc_matrix_ref_"))
    try:
        options = ci.ImportOptions(
            source_format="featurecounts-matrix",
            counts_path=FIXTURES / "featurecounts_matrix.txt",
            samples_path=FIXTURES / "samples_mapping.tsv",
            annotation_path=FIXTURES / "annotation.tsv",
            out_dir=out,
        )
        manifest = ci.import_counts(options, now=FIXED_NOW)
        return int(manifest["counts"]["total_counts"])
    finally:
        shutil.rmtree(out, ignore_errors=True)


def _version_mismatch_case(tmp: Path) -> dict[str, Any]:
    out = tmp / "version_mismatch_out"
    options = ci.ImportOptions(
        source_format="featurecounts-matrix",
        counts_path=FIXTURES / "featurecounts_matrix.txt",
        samples_path=FIXTURES / "samples_mapping.tsv",
        annotation_path=FIXTURES / "annotation_unversioned.tsv",
        out_dir=out,
    )
    try:
        ci.import_counts(options, now=FIXED_NOW)
        observed = "import unexpectedly succeeded"
        passed = False
        message = ""
    except ci.CountsImportError as exc:
        message = str(exc)
        passed = (
            "annotation compatibility failed" in message
            and "Version-suffix diagnostic" in message
            and "no automatic version stripping" in message
            and not out.exists()
        )
        observed = "explicit error with version-suffix diagnostic; no output written"
    return _case_row(
        "annotation_version_mismatch",
        "versioned counts IDs vs unversioned annotation IDs",
        "fatal error, no silent version stripping, diagnostic names affected pairs, no output created",
        observed,
        passed,
        {"error_message": message},
    )


def _fractional_cases(tmp: Path) -> list[dict[str, Any]]:
    cases: list[dict[str, Any]] = []
    reject_out = tmp / "fractional_reject_out"
    reject_options = ci.ImportOptions(
        source_format="featurecounts-matrix",
        counts_path=FIXTURES / "featurecounts_matrix_fractional.txt",
        samples_path=FIXTURES / "samples_mapping.tsv",
        annotation_path=FIXTURES / "annotation.tsv",
        out_dir=reject_out,
    )
    try:
        ci.import_counts(reject_options, now=FIXED_NOW)
        reject_observed = "import unexpectedly succeeded"
        reject_message = ""
        reject_passed = False
    except ci.CountsImportError as exc:
        reject_message = str(exc)
        reject_passed = (
            "Non-integer (fractional) count values: 2 of" in reject_message
            and "policy='reject'" in reject_message
            and not reject_out.exists()
        )
        reject_observed = "explicit fractional rejection (2 values); no output written"
    cases.append(
        _case_row(
            "fractional_reject_default",
            "featureCounts --fraction style fractional values (default policy)",
            "rejects fractional values explicitly with affected values listed, no output",
            reject_observed,
            reject_passed,
            {"error_message": reject_message},
        )
    )

    round_out = tmp / "fractional_round_out"
    round_options = ci.ImportOptions(
        source_format="featurecounts-matrix",
        counts_path=FIXTURES / "featurecounts_matrix_fractional.txt",
        samples_path=FIXTURES / "samples_mapping.tsv",
        annotation_path=FIXTURES / "annotation.tsv",
        out_dir=round_out,
        fractional_policy="round",
    )
    manifest = ci.import_counts(round_options, now=FIXED_NOW)
    frac = manifest["validation"]["fractional_counts"]
    warning_codes = [w["code"] for w in manifest["validation"]["warnings"]]
    round_passed = (
        frac["action"] == "rounded"
        and frac["n_affected"] == 2
        and "fractional_counts_rounded" in warning_codes
        and (round_out / "counts" / "CTRL_1.txt").is_file()
    )
    cases.append(
        _case_row(
            "fractional_round_explicit",
            "same fractional matrix with --fractional-policy round",
            "rounds explicitly (419.5->420, 82.25->82), records action/examples and warning",
            f"action={frac['action']}; n_affected={frac['n_affected']}; warning present",
            round_passed,
            {
                "fractional_counts": frac,
                "warnings": warning_codes,
                "total_counts": manifest["counts"]["total_counts"],
            },
        )
    )
    return cases


def _mixed_version_case(tmp: Path) -> dict[str, Any]:
    tables = tmp / "mixed_versions_tables"
    shutil.copytree(FIXTURES / "per_sample", tables)
    target = tables / "per_sample_3.txt"
    text = target.read_text(encoding="utf-8")
    if "v2.0.6" not in text:
        raise RuntimeError("expected v2.0.6 comment in fixture per-sample table")
    target.write_text(text.replace("v2.0.6", "v2.0.8", 1), encoding="utf-8", newline="\n")
    out = tmp / "mixed_versions_out"
    options = ci.ImportOptions(
        source_format="featurecounts-tables",
        counts_path=tables,
        samples_path=FIXTURES / "samples_mapping_tables.tsv",
        annotation_path=FIXTURES / "annotation.tsv",
        out_dir=out,
    )
    manifest = ci.import_counts(options, now=FIXED_NOW)
    fc = manifest["source"]["featurecounts"]
    passed = (
        fc["tool_version"] is None
        and sorted(fc["versions_observed"]) == ["2.0.6", "2.0.8"]
        and fc["detected_in_files"] == 6
    )
    return _case_row(
        "mixed_comment_versions",
        "per-sample tables reporting mixed featureCounts v2.0.6 and v2.0.8 comments",
        "records versions_observed=[2.0.6, 2.0.8], leaves single tool_version null, imports successfully",
        f"versions_observed={fc['versions_observed']}; tool_version={fc['tool_version']}",
        passed,
        {"featurecounts": fc},
    )


def _ambiguous_annotation_case(tmp: Path) -> dict[str, Any]:
    annotation = tmp / "annotation_duplicate.tsv"
    lines = (FIXTURES / "annotation.tsv").read_text(encoding="utf-8").splitlines()
    lines.append(lines[1])
    annotation.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
    out = tmp / "ambiguous_out"
    options = ci.ImportOptions(
        source_format="featurecounts-matrix",
        counts_path=FIXTURES / "featurecounts_matrix.txt",
        samples_path=FIXTURES / "samples_mapping.tsv",
        annotation_path=annotation,
        out_dir=out,
    )
    try:
        ci.import_counts(options, now=FIXED_NOW)
        observed = "import unexpectedly succeeded"
        message = ""
        passed = False
    except ci.CountsImportError as exc:
        message = str(exc)
        passed = "duplicate gene ID" in message and not out.exists()
        observed = "explicit duplicate annotation gene ID error; no output written"
    return _case_row(
        "ambiguous_annotation_duplicate",
        "annotation table with duplicate gene_id rows",
        "explicit fatal duplicate ID error, no output",
        observed,
        passed,
        {"error_message": message},
    )


def _extra_file_case(tmp: Path) -> dict[str, Any]:
    tables = tmp / "extra_tables"
    shutil.copytree(FIXTURES / "per_sample", tables)
    (tables / "unreferenced.txt").write_text(
        "# unused\nGeneid\tChr\tcount\nG\tchr1\t0\n", encoding="utf-8"
    )
    out = tmp / "extra_out"
    options = ci.ImportOptions(
        source_format="featurecounts-tables",
        counts_path=tables,
        samples_path=FIXTURES / "samples_mapping_tables.tsv",
        annotation_path=FIXTURES / "annotation.tsv",
        out_dir=out,
        allow_extra_count_files=True,
    )
    manifest = ci.import_counts(options, now=FIXED_NOW)
    ignored = manifest["validation"]["ignored_count_files"]
    warnings = [w["code"] for w in manifest["validation"]["warnings"]]
    passed = (
        ignored == ["unreferenced.txt"]
        and "extra_count_files_ignored" in warnings
        and manifest["counts"]["n_genes"] == 10
    )
    return _case_row(
        "extra_count_files_explicit",
        "counts directory with an unreferenced extra file and --allow-extra-count-files",
        "ignores extra file only with explicit flag, records path and warning",
        f"ignored={ignored}; warning present={('extra_count_files_ignored' in warnings)}",
        passed,
        {"ignored_count_files": ignored, "warnings": warnings},
    )


def build_cases() -> list[dict[str, Any]]:
    tmp = Path(tempfile.mkdtemp(prefix="rtrans_fc_validation_"))
    try:
        cases = [
            _matrix_case(tmp),
            _tables_case(tmp),
            _version_mismatch_case(tmp),
            *_fractional_cases(tmp),
            _mixed_version_case(tmp),
            _ambiguous_annotation_case(tmp),
            _extra_file_case(tmp),
        ]
        return cases
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


COLUMNS = ("case_id", "scenario", "expected", "observed", "passed")


def write_outputs(cases: list[dict[str, Any]], out_dir: Path) -> dict[str, Any]:
    n_passed = sum(1 for case in cases if case["passed"])
    payload: dict[str, Any] = {
        "schema_version": 1,
        "kind": "rtrans_counts_import_validation",
        "status": "experimental_validation",
        "generated_at": utc_now_iso(),
        "software": {
            "python": platform.python_version(),
            "platform": platform.platform(),
            "adapter": ci.IMPORT_TOOL_NAME,
            "adapter_version": ci.IMPORT_TOOL_VERSION,
        },
        "fixture_dir": "tests/fixtures/validation/featurecounts",
        "summary": {
            "n_cases": len(cases),
            "n_passed": n_passed,
            "n_failed": len(cases) - n_passed,
            "all_passed": n_passed == len(cases),
        },
        "cases": cases,
    }
    out_dir.mkdir(parents=True, exist_ok=True)
    tsv_lines = ["\t".join(COLUMNS)]
    for case in cases:
        tsv_lines.append(
            "\t".join(
                "true" if case[col] is True else "false" if case[col] is False else str(case[col])
                for col in COLUMNS
            )
        )
    (out_dir / "counts_import_validation.tsv").write_text(
        "\n".join(tsv_lines) + "\n", encoding="utf-8", newline="\n"
    )
    (out_dir / "counts_import_validation.json").write_text(
        json.dumps(payload, indent=2, sort_keys=True, ensure_ascii=False) + "\n",
        encoding="utf-8",
        newline="\n",
    )
    lines = [
        "# featureCounts adapter realistic validation (issue #58)",
        "",
        "- Status: **experimental validation** (issue #58); the counts import adapter",
        "  remains an optional standalone pre-processing CLI (opt-in, not wired into",
        "  the Snakemake DAG), pending review.",
        f"- Generated (UTC): {payload['generated_at']}",
        (
            "- Software: Python {}; adapter {} v{}.".format(
                payload["software"]["python"],
                payload["software"]["adapter"],
                payload["software"]["adapter_version"],
            )
        ),
        "- Fixture: `tests/fixtures/validation/featurecounts` (synthetic versioned",
        "  Ensembl-style IDs, multi-sample matrix + per-sample tables, annotation",
        "  with extra columns, annotation-only genes, comment variants, fractional",
        "  and version-mismatch edge cases; not biological data).",
        "",
        "## Cases",
        "",
        "| case | scenario | expected | observed | passed |",
        "|---|---|---|---|---|",
    ]
    for case in cases:
        lines.append(
            "| {} | {} | {} | {} | {} |".format(
                case["case_id"],
                case["scenario"],
                case["expected"],
                case["observed"],
                "true" if case["passed"] else "false",
            )
        )
    lines.extend(
        [
            "",
            "## Summary",
            "",
            f"- Cases: {len(cases)}; passed: {n_passed}; failed: {len(cases) - n_passed}.",
            "",
            "## Limits",
            "",
            "- featureCounts outputs are synthetic fixtures; real BAM/GTF runs and",
            "  upstream alignment/quantification are external and not validated here.",
            "- Exact identifier matching is intentional: version suffixes are never",
            "  stripped/remapped automatically (mismatch errors include a diagnostic",
            "  naming candidate version-suffix pairs only).",
            "- Only gene-level featureCounts outputs are supported; transcript-level",
            "  tximport/Salmon/kallisto routes and trust in featureCounts accounting",
            "  settings (strandness, multimapping/fraction) remain external.",
            "",
        ]
    )
    (out_dir / "counts_import_validation_report.md").write_text(
        "\n".join(lines), encoding="utf-8", newline="\n"
    )
    return payload


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out-dir", type=Path, default=ROOT / "docs" / "validation")
    args = parser.parse_args(argv)
    out_dir = args.out_dir if args.out_dir.is_absolute() else Path.cwd() / args.out_dir
    payload = write_outputs(build_cases(), out_dir.resolve())
    print(json.dumps(payload["summary"], indent=2, sort_keys=True))
    return 0 if payload["summary"]["all_passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
