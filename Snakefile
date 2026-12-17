# RTrans Snakemake workflow
#
# Run from the project root:
#   snakemake -n                 # dry-run of the default target
#   snakemake prepare --cores 1  # only the prepare step
#
# All configuration lives in config/config.yaml (see config/config.yaml and
# workflow/schemas/config.schema.yaml).

import os

ROOT = os.path.dirname(os.path.abspath(workflow.snakefile))
configfile: os.path.join(ROOT, "config", "config.yaml")

include: os.path.join(ROOT, "workflow", "rules", "common.smk")
include: os.path.join(ROOT, "workflow", "rules", "prepare.smk")
