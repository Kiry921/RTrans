# Metadata templates for opt-in designs (issue #43)

Self-contained, synthetic onboarding examples for the paired, irregular
time-course and right-censored survival modules. All sample IDs, subject IDs,
groups, ages and counts are **synthetic placeholders** ("SYN-...") and must be
replaced with real metadata; nothing here should be read as clinical advice.

| Template | Design | Key sample columns | Config block |
| --- | --- | --- | --- |
| [`paired/`](paired/) | paired / repeated measures | `Sample names`, `Subject`, `Condition` | `paired:` + model `formula: "~ Subject + Condition"` |
| [`time_course_irregular/`](time_course_irregular/) | irregular time-course (0, 2, 11 days) | `Sample names`, `time_days`, `Subject`, `Group`, `Age`, `Batch` | `time_course:` with explicit `time_unit` and `timepoint_order` |
| [`survival_right_censored/`](survival_right_censored/) | right-censored survival | `Sample names`, `time_days`, `event_status`, `Subject`, `Group`, `Age` | `survival:` with explicit `event_codes` / `censor_codes` |

Each directory contains `samples.tsv`, a matching synthetic `counts.tsv`
(columns are the sample names) and a runnable `config.yaml` using relative
paths from the repository root.

## Validate before computing

```bash
# Standalone template (prints the metadata checks and resolved columns/codes)
python bin/check_config.py examples/metadata/paired/config.yaml
python bin/check_config.py examples/metadata/time_course_irregular/config.yaml
python bin/check_config.py examples/metadata/survival_right_censored/config.yaml

# Use a template as an override for a dry-run DAG check on the repository config
python -m snakemake -n --configfile examples/metadata/paired/config.yaml --cores 1
```

To build your own study metadata, copy a template directory, replace
`samples.tsv`, `counts.tsv` and the paths/models in `config.yaml`, then run
`python bin/check_config.py <your-config.yaml>` (and `snakemake -n`) before any
computation. `check_config.py` exits non-zero and lists the exact missing or
conflicting items; record-level issues are printed as explicit warnings and
those records are excluded, never silently imputed or inferred.

See [docs/user_guide.md](../../docs/user_guide.md) for the English metadata
contracts, [docs/methods_and_limitations.md](../../docs/methods_and_limitations.md)
for scientific assumptions, and [docs/ru/user_guide.md](../../docs/ru/user_guide.md)
(«Шаблоны метаданных и onboarding-проверка (issue #43)») for column contracts,
event/censoring coding and common pitfalls. Capability statuses and the
feasibility-only notes (#25/#26, not pipeline steps) are listed in the main
[README.md](../../README.md).
