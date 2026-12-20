#!/usr/bin/env python3
"""Import external featureCounts outputs into the RTrans validated counts contract (issue #47).

This is an optional, standalone adapter: RTrans itself does not process raw
reads (FASTQ/BAM).  Run alignment and featureCounts externally, then use this
CLI to validate and convert featureCounts gene-level results into the
per-sample counts layout consumed by ``workflow/scripts/count_io.R``.

Supported input routes (``--format``):
  featurecounts-matrix   one combined featureCounts output file with multiple
                         sample/BAM count columns (default)
  featurecounts-tables   directory with one featureCounts output table per
                         sample

Outputs under ``--out-dir``:
  counts/<sample>.txt    per-sample 2-column TSV (gene_id, integer count; no header)
  samples.tsv            normalized RTrans sample table (Sample names + metadata)
  import_manifest.json   provenance, input/output SHA-256, parameters, warnings
  unmapped_annotation_genes.tsv  only when annotation genes have no counts
  optional HTML report   via ``--report`` (relative paths are inside --out-dir)

The adapter uses only the Python standard library and existing pure-Python
repository helpers; it is not wired into the Snakefile / ``snakemake all`` and
adds no workflow dependencies.  Validation failures exit with code 1 and never
write or overwrite output files.

Usage:
  python bin/rtrans-import-counts.py \\
      --format featurecounts-matrix \\
      --counts featurecounts.txt \\
      --samples samples_mapping.tsv \\
      --annotation annotation.tsv \\
      --out-dir imported_counts

  python bin/rtrans-import-counts.py --format featurecounts-tables \\
      --counts featurecounts_tables/ \\
      --samples samples_mapping_tables.tsv \\
      --annotation annotation.tsv \\
      --out-dir imported_counts
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
_SCRIPTS_DIR = ROOT / "workflow" / "scripts"
if str(_SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPTS_DIR))

from counts_import import (  # noqa: E402
    DEFAULT_COUNTS_SUFFIX,
    FRACTIONAL_POLICIES,
    IMPORT_MANIFEST_FILENAME,
    IMPORT_SUPPORTED_FORMATS,
    CountsImportError,
    ImportOptions,
    import_counts,
)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "--format",
        dest="source_format",
        choices=IMPORT_SUPPORTED_FORMATS,
        default="featurecounts-matrix",
        help=(
            "featureCounts input route: combined matrix file or directory of "
            "per-sample tables (default: featurecounts-matrix)"
        ),
    )
    parser.add_argument(
        "--counts",
        required=True,
        type=Path,
        help=(
            "featureCounts matrix file (featurecounts-matrix) or directory of "
            "per-sample featureCounts tables (featurecounts-tables)"
        ),
    )
    parser.add_argument(
        "--samples",
        required=True,
        type=Path,
        help=(
            "samples mapping TSV: 'Sample names' + source column "
            "(count_column for matrix, File names for tables) + metadata columns"
        ),
    )
    parser.add_argument(
        "--annotation",
        required=True,
        type=Path,
        help=(
            "gene annotation/identifier TSV with a gene_id column matching the "
            "annotation used for featureCounts (NOT RTrans config/annotations.tsv)"
        ),
    )
    parser.add_argument(
        "--out-dir",
        required=True,
        type=Path,
        help="output directory (must not exist or be empty; never overwritten)",
    )
    parser.add_argument(
        "--sample-column",
        default="Sample names",
        help="samples mapping column with RTrans sample names (default: Sample names)",
    )
    parser.add_argument(
        "--source-column",
        default=None,
        help=(
            "samples mapping column with the count source "
            "(default: count_column for featurecounts-matrix, File names for "
            "featurecounts-tables)"
        ),
    )
    parser.add_argument(
        "--annotation-gene-column",
        default="gene_id",
        help="annotation table column with gene IDs (default: gene_id)",
    )
    parser.add_argument(
        "--fractional-policy",
        choices=FRACTIONAL_POLICIES,
        default="reject",
        help=(
            "handling of fractional counts: reject (default) or round explicitly "
            "(recorded in the manifest)"
        ),
    )
    parser.add_argument(
        "--suffix",
        default=DEFAULT_COUNTS_SUFFIX,
        help="suffix for output per-sample count files (default: .txt)",
    )
    parser.add_argument(
        "--require-all-annotation-genes",
        action="store_true",
        help=(
            "fail if any annotation gene_id has no counts (default: list them in "
            "unmapped_annotation_genes.tsv and record a warning)"
        ),
    )
    parser.add_argument(
        "--allow-extra-count-files",
        action="store_true",
        help=(
            "featurecounts-tables only: ignore files in --counts not referenced by "
            "the samples mapping (recorded in the manifest warning)"
        ),
    )
    parser.add_argument(
        "--report",
        type=Path,
        default=None,
        help=("optional HTML report path; relative paths are written inside --out-dir"),
    )
    parser.add_argument(
        "--json",
        action="store_true",
        help="print the full import manifest JSON to stdout",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    options = ImportOptions(
        source_format=args.source_format,
        counts_path=args.counts,
        samples_path=args.samples,
        annotation_path=args.annotation,
        out_dir=args.out_dir,
        sample_column=args.sample_column,
        source_column=args.source_column,
        annotation_gene_column=args.annotation_gene_column,
        fractional_policy=args.fractional_policy,
        suffix=args.suffix,
        require_all_annotation_genes=args.require_all_annotation_genes,
        allow_extra_count_files=args.allow_extra_count_files,
        report_path=args.report,
    )
    try:
        manifest = import_counts(options)
    except CountsImportError as exc:
        if args.json:
            print(
                json.dumps(
                    {"status": "error", "error": str(exc)},
                    ensure_ascii=False,
                    indent=2,
                    sort_keys=True,
                )
            )
        print(f"error: {exc}", file=sys.stderr)
        return 1
    except Exception as exc:  # unexpected error: report explicitly, no traceback
        message = f"unexpected error: {exc}"
        if args.json:
            print(
                json.dumps(
                    {"status": "error", "error": message},
                    ensure_ascii=False,
                    indent=2,
                    sort_keys=True,
                )
            )
        print(f"error: {message}", file=sys.stderr)
        return 1

    warnings = manifest["validation"].get("warnings") or []
    for warning in warnings:
        print(
            f"warning: {warning.get('code', 'warning')}: {warning.get('message', '')}",
            file=sys.stderr,
        )
    if args.json:
        print(
            json.dumps(
                manifest,
                ensure_ascii=False,
                indent=2,
                sort_keys=True,
            )
        )
    else:
        counts = manifest["counts"]
        out_dir = args.out_dir
        print(
            f"OK: imported {counts['n_genes']} genes x {counts['n_samples']} samples "
            f"into {out_dir.as_posix()}"
        )
        print(f"  samples: {out_dir.as_posix()}/samples.tsv")
        print(
            f"  counts:  {out_dir.as_posix()}/counts/ (suffix {manifest['parameters']['suffix']})"
        )
        print(f"  manifest: {out_dir.as_posix()}/{IMPORT_MANIFEST_FILENAME}")
        if manifest["outputs"].get("report"):
            report_info = manifest["outputs"]["report"]
            report_shown = Path(report_info["path"])
            if not report_shown.is_absolute():
                report_shown = out_dir / report_shown
            print(f"  report:  {report_shown.as_posix()}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
