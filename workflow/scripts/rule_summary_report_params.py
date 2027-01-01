#!/usr/bin/env python3
"""External Snakemake script entry point for rule ``summary_report_params``.

Executed through Snakemake's ``script:`` directive in a dedicated subprocess so
``benchmark:`` CPU/memory measurements belong to this job rather than to the
long-lived Snakemake controller process (issue #33).
"""

from report_params import write_summary_report_params

write_summary_report_params(
    snakemake.output.params_file,
    root=snakemake.params.root,
    results_dir=snakemake.params.results_dir,
    models=snakemake.params.models,
    manifests=snakemake.params.manifests,
    analysis_plan=snakemake.params.analysis_plan,
    input_mode=getattr(snakemake.params, "input_mode", None),
    locale=snakemake.params.locale,
    redaction=getattr(snakemake.params, "redaction", None),
    model_overrides=getattr(snakemake.params, "model_overrides", None),
)
