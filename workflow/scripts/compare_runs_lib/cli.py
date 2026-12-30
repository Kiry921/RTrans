"""CLI parser and entry point for ``rtrans compare`` / ``compare_runs.py``."""

from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

from .constants import DEFAULT_HTML_MAX_ROWS
from .errors import CompareError
from .exports import write_comparison_outputs


class _ArgumentParser(argparse.ArgumentParser):
    def error(self, message):
        self.print_usage(sys.stderr)
        self.exit(1, f"{self.prog}: error: {message}\n")


def _safe_name(text: str) -> str:
    cleaned = re.sub(r"[^A-Za-z0-9._-]+", "_", str(text)).strip("._-")
    return cleaned or "run"


def add_compare_arguments(ap: argparse.ArgumentParser) -> argparse.ArgumentParser:
    ap.add_argument(
        "run_a",
        metavar="RUN_A",
        help="Run A: archived run directory (results/runs/<id>), results directory with "
        "run_manifest.json, run_manifest.json path, or run_id under --results-a/--results",
    )
    ap.add_argument("run_b", metavar="RUN_B", help="Run B (same forms as RUN_A)")
    ap.add_argument(
        "--results",
        default=None,
        help="Shared results root for resolving run_id arguments and reading artifacts",
    )
    ap.add_argument(
        "--results-a",
        default=None,
        help="Results root (artifact snapshot) for run A; overrides inference/--results",
    )
    ap.add_argument(
        "--results-b",
        default=None,
        help="Results root (artifact snapshot) for run B; overrides inference/--results",
    )
    ap.add_argument(
        "--project-root",
        default=None,
        help="Shared project root for reading relative sample tables from archived runs",
    )
    ap.add_argument("--project-root-a", default=None, help="Project root for run A")
    ap.add_argument("--project-root-b", default=None, help="Project root for run B")
    ap.add_argument(
        "--out-dir",
        default=None,
        help="Output directory for compare_report.{json,html}, TSV tables and compare_manifest.json",
    )
    ap.add_argument(
        "--overwrite", action="store_true", help="Allow writing into a non-empty --out-dir"
    )
    ap.add_argument(
        "--padj-cutoff",
        type=float,
        default=None,
        help="Explicit padj cutoff (<) for significance; default 0.05 or shared config de_comparison value",
    )
    ap.add_argument(
        "--lfc-cutoff",
        type=float,
        default=None,
        help="Explicit |log2FC| cutoff (>=) for significance; default 1.0 or shared config value",
    )
    ap.add_argument(
        "--allow-incompatible",
        action="store_true",
        help="Return exit code 0 even when status is incompatible (report is still marked incompatible)",
    )
    ap.add_argument(
        "--json", action="store_true", help="Print machine-readable summary JSON to stdout"
    )
    ap.add_argument(
        "--max-gene-rows",
        type=int,
        default=None,
        help="Optional cap on rows written to effect_gene_changes.tsv "
        "(default: unlimited; cap is recorded in compare_manifest.json)",
    )
    ap.add_argument(
        "--html-max-rows",
        type=int,
        default=DEFAULT_HTML_MAX_ROWS,
        help=f"Maximum rows per table in compare_report.html (default: {DEFAULT_HTML_MAX_ROWS})",
    )
    ap.add_argument(
        "--redact",
        action="store_true",
        help="Redact sensitive sample/clinical metadata from comparison report exports",
    )
    ap.add_argument(
        "--share",
        action="store_true",
        help="Alias for --redact (shareable comparison report mode)",
    )
    ap.add_argument(
        "--sensitive-column",
        action="append",
        default=[],
        help="Additional sensitive column name to mask (repeatable)",
    )
    ap.add_argument(
        "--identifier-column",
        action="append",
        default=[],
        help="Additional identifier column name to pseudonymize (repeatable)",
    )
    return ap


def build_compare_parser(prog: str = "rtrans compare") -> argparse.ArgumentParser:
    ap = _ArgumentParser(
        prog=prog,
        description=(
            "Compare two RTrans runs: metadata/config/samples/design/software/resources/timing "
            "differences, matched-effect correlations, gained/lost results, incompatibilities, "
            "machine-readable JSON/TSV and standalone offline HTML."
        ),
    )
    return add_compare_arguments(ap)


def compare_command_main(argv=None, *, prog: str = "rtrans compare") -> int:
    from compare_runs import run_comparison

    ap = build_compare_parser(prog)
    args = ap.parse_args(argv)
    try:
        result = run_comparison(
            args.run_a,
            args.run_b,
            results=args.results,
            results_a=args.results_a,
            results_b=args.results_b,
            project_root=args.project_root,
            project_root_a=args.project_root_a,
            project_root_b=args.project_root_b,
            padj_cutoff=args.padj_cutoff,
            lfc_cutoff=args.lfc_cutoff,
        )
        report = result["report"]
        if args.out_dir is not None:
            out_dir = Path(args.out_dir)
        else:
            out_dir = Path.cwd() / (
                f"compare_{_safe_name(report['runs']['a']['run_id'])}"
                f"_vs_{_safe_name(report['runs']['b']['run_id'])}"
            )
        redaction_policy = {
            "sensitive_columns": list(args.sensitive_column or []),
            "identifier_columns": list(args.identifier_column or []),
        }
        exported = write_comparison_outputs(
            result,
            out_dir,
            overwrite=args.overwrite,
            html_max_rows=args.html_max_rows,
            max_gene_rows=args.max_gene_rows,
            redaction=redaction_policy,
            redact=args.redact,
            share=args.share,
        )
        status = report["status"]
        exit_code = 2 if status == "incompatible" and not args.allow_incompatible else 0
    except CompareError as exc:
        if getattr(args, "json", False):
            print(json.dumps({"ok": False, "error": str(exc)}, ensure_ascii=False, indent=2))
        else:
            print(f"error: {exc}", file=sys.stderr)
        return 1
    except Exception as exc:  # pragma: no cover - defensive
        if getattr(args, "json", False):
            print(
                json.dumps(
                    {"ok": False, "error": f"unexpected error: {exc}"}, ensure_ascii=False, indent=2
                )
            )
        else:
            print(f"error: unexpected failure: {exc}", file=sys.stderr)
        return 1

    if args.json:
        print(
            json.dumps(
                {
                    "ok": exit_code == 0,
                    "status": status,
                    "run_a": report["runs"]["a"]["run_id"],
                    "run_b": report["runs"]["b"]["run_id"],
                    "out_dir": exported["out_dir"],
                    "files": exported["files"],
                    "summary": report["summary"],
                    "incompatibilities": report["incompatibilities"],
                    "unavailable_comparisons": report["unavailable_comparisons"],
                    "manifest_consistency_issues": report["manifest_consistency_issues"],
                },
                ensure_ascii=False,
                indent=2,
                default=str,
            )
        )
    else:
        print(f"Run A: {report['runs']['a']['run_id']} ({report['runs']['a']['manifest_path']})")
        print(f"Run B: {report['runs']['b']['run_id']} ({report['runs']['b']['manifest_path']})")
        print(f"Status: {status}")
        counts = report["effects"]["counts"]
        print(
            f"Effect comparisons: {counts['compared']} compared, {counts['incompatible']} incompatible, "
            f"{counts['unavailable_or_error']} unavailable/error, {counts['only_in_one_side']} only-in-one-side"
        )
        changed_sections = [
            k for k, v in report["summary"]["semantic_sections_changed"].items() if v
        ]
        print(
            "Changed metadata/result sections: "
            + (", ".join(changed_sections) if changed_sections else "none")
        )
        print(f"Timing changed: {'yes' if report['summary']['timing_changed'] else 'no'}")
        if report["incompatibilities"]:
            print(f"Incompatible comparisons: {len(report['incompatibilities'])}")
            for item in report["incompatibilities"][:10]:
                print(f"  - {item['comparison_id']}: {', '.join(item['reasons'])}")
        if report["unavailable_comparisons"]:
            print(f"Unavailable/error comparisons: {len(report['unavailable_comparisons'])}")
        if report["manifest_consistency_issues"]:
            print(
                "Manifest consistency issues: " + "; ".join(report["manifest_consistency_issues"])
            )
        print(f"Output: {exported['out_dir']}")
        print("  - compare_report.json / compare_report.html / compare_manifest.json")
        print("  - metadata_diff.tsv / effect_comparisons.tsv / effect_gene_changes.tsv")
    return exit_code


def main(argv=None) -> int:
    raw = list(sys.argv[1:] if argv is None else argv)
    if raw and raw[0] == "compare":
        raw = raw[1:]
    return compare_command_main(raw, prog="compare_runs.py compare")
