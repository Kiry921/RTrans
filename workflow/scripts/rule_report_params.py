#!/usr/bin/env python3
"""External Snakemake script entry point for rule ``report_params`` (issue #33).

Executed through Snakemake's ``script:`` directive in a dedicated subprocess so
``benchmark:`` CPU/memory measurements belong to this job rather than to the
long-lived Snakemake controller process.  Complex manifest maps and the
analysis-plan summary are passed through Snakemake's pickled script context
(not the OS command line), so large studies remain supported.
"""

from report_params import write_model_report_params

write_model_report_params(
    snakemake.output.params_file,
    root=snakemake.params.root,
    results_dir=snakemake.params.results_dir,
    slug=snakemake.wildcards.model,
    model=snakemake.params.model_name,
    organism=snakemake.params.organism_label,
    manifests=snakemake.params.manifests,
    analysis_plan=snakemake.params.analysis_plan,
    input_mode=getattr(snakemake.params, "input_mode", None),
    locale=snakemake.params.locale,
    redaction=getattr(snakemake.params, "redaction", None),
    model_overrides=getattr(snakemake.params, "model_overrides", None),
)
