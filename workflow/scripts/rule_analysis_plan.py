#!/usr/bin/env python3
"""External Snakemake script entry point for rule ``analysis_plan`` (issue #33).

Executed through Snakemake's ``script:`` directive in a dedicated subprocess so
``benchmark:`` CPU/memory measurements belong to this job rather than to the
long-lived Snakemake controller process.
"""

from analysis_plan import write_analysis_plan

write_analysis_plan(snakemake.output.plan, snakemake.params.plan)
