#!/usr/bin/env python3
"""Write validated Quarto report parameter files for the Bioconductor fixture.

Uses the same workflow/scripts/report_params.py contract as the Snakemake
report rules, so the integration test checks the real parameter schema
(including the optional compact analysis_plan with skipped steps).
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

from report_params import (  # noqa: E402
    write_model_report_params,
    write_summary_report_params,
)


def fixture_analysis_plan() -> dict:
    return {
        "schema_version": 1,
        "enabled_steps": ["modern_de", "wgcna", "reports"],
        "skipped_steps": [
            {
                "step": "enrichplot_viz",
                "code": "disabled_by_config",
                "detail": "not part of the small Bioconductor fixture",
            },
            {
                "step": "legacy_de",
                "code": "not_applicable_for_organism",
                "detail": "Arabidopsis profile has legacy=false",
            },
        ],
        "organism": {
            "profile_key": "arabidopsis",
            "code": "ath",
            "name": "Arabidopsis thaliana",
        },
    }


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", default=str(ROOT))
    parser.add_argument("--results-dir", required=True)
    parser.add_argument("--slug", default="bioc_model")
    parser.add_argument("--model", default="Condition")
    parser.add_argument("--organism", default="Arabidopsis thaliana (ath)")
    parser.add_argument("--model-out")
    parser.add_argument("--summary-out")
    args = parser.parse_args(argv)

    root = str(Path(args.root).resolve())
    results_dir = str(Path(args.results_dir).resolve())
    modern_rel = Path("models") / args.slug / "modern" / "modern_de.manifest.json"
    modern_manifest = str((Path(results_dir) / modern_rel).resolve())
    analysis_plan = fixture_analysis_plan()

    if args.model_out:
        write_model_report_params(
            args.model_out,
            root=root,
            results_dir=results_dir,
            slug=args.slug,
            model=args.model,
            organism=args.organism,
            manifests={"modern": modern_manifest},
            analysis_plan=analysis_plan,
        )
    if args.summary_out:
        write_summary_report_params(
            args.summary_out,
            root=root,
            results_dir=results_dir,
            models=[{"name": args.model, "slug": args.slug}],
            manifests={args.slug: {"modern": modern_manifest}},
            analysis_plan=analysis_plan,
        )
    if not args.model_out and not args.summary_out:
        parser.error("at least one of --model-out/--summary-out is required")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
