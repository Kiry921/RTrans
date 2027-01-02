# Real-data reference run: Linum usitatissimum cv. Atlant (issue #42)

This directory stores the curated recipe, configuration snapshot and compact
baseline of a full real-dataset run of the expanded RTrans Snakemake workflow
through `snakemake all`, `check_results` and `check_run`. Raw counts, GTF and
annotation tables are **not** committed here (see `baseline.json` →
`dataset.raw_data_committed = false`).

## Dataset and design

- 184 RNA-Seq libraries of *Linum usitatissimum* cv. Atlant and related
  genotypes (4 genotypes × 2 conditions drought/control × 4 stages × 7 organs;
  92 complete `PairBlock` matched pairs).
- 13 models, including a 184-sample adjusted drought model, 4 per-genotype
  paired models (`~ PairBlock + Condition_*`, fixed subject effects) and
  genotype/tolerance contrasts; all model formulas/contrasts are recorded in
  `config.yaml`.
- Server inputs used by the reference run (public/shared project storage, not
  part of the repository): counts directory, custom Atlant GTF/annotation TSV,
  Linum YY5 GO/KO raw tables and the DIAMOND `lus_to_atlant` mapping declared
  in `config.yaml`; annotation cache was reused from the server
  `resources/annotation_cache/atlant`.

## Environment and commands

The run used the committed explicit production lockfile
(`workflow/envs/rtrans.lock.linux-64.txt`, SHA-256 is recorded in
`baseline.json`) in a clean environment:

```bash
BIOCONDUCTOR_MIRROR=https://bioconductor.posit.co \
  micromamba create -y -p /tmp/rtrans_ref -f workflow/envs/rtrans.lock.linux-64.txt
export PATH=/tmp/rtrans_ref/bin:$PATH
bash bin/postinstall-quarto-fix.sh /tmp/rtrans_ref
python bin/check_env_lock.py

# project config references server-local absolute paths; see config.yaml
python bin/check_config.py <project_dir>/config.yaml
snakemake --configfile <project_dir>/config.yaml --cores 16 --rerun-incomplete

python bin/check_results.py --results <project_dir>/results \
  --config <project_dir>/config.yaml
python bin/check_run.py --results <project_dir>/results
```

Server reference artifacts (not in git):
`/local/klimovKA/rtrans_trials/atlant_clean_2026_ref_issue42/` (logs, full
results, `check_results_ref42.log`, `check_run_ref42.log`, `run_ref42.log`).
The run is also reproducible from `/tmp` copies of the repository commit
recorded in `baseline.json` with `/tmp/rtrans_issue36_env`/lock environment.

## Baseline contents

`baseline.json` records:

- dataset/design summary and provenance (code commit, config SHA-256,
  lockfile path/SHA-256/packages, Python/R versions);
- `check_config`, `check_results`, `check_run` exit codes and run-manifest
  status/fingerprint/artifact counts;
- per-step summaries (`qc`, `annotation_coverage`, `cross_model` including the
  comparability-fingerprint policy, `de_excel`, `dashboard`, `gene_lookup`,
  `publication`, `summary_report`);
- per-model design, sample/gene counts, declared DE-file counts and tested/
  significant counts for each inferential DE table (`padj < 0.05` and
  `|log2FC| >= 1`);
- SHA-256/size for every active `*.manifest.json`, `analysis_plan.json`,
  `run_manifest.json`, `summary_report_params.json` and `runs/index.json`;
- `baseline_policy` (refresh policy) and, when present, summaries of newly
  enabled steps (for example `gene_families`/`overview`).

Regenerate after a deliberate workflow/config change only, review the diff and
keep the raw-data note. Structural checks live in
`tests/test_real_reference_run.py`.

The current baseline was refreshed on the integrated workflow code
(`8e26000`, 2027-01-02; analytical run started at `f5f4d84`, resumed after a
`run_manifest` warning-detail fix, a formatting-only `overview.py` follow-up
(50s), the report-theme commit `e165a78` (17 reporting/publication steps in
37s) and the report-theme localization/CI fix `8e26000` (locale catalogs are
runtime report inputs, so the 17 reporting/publication steps were explicitly
forced in 40s; no analytical changes); 145/145 steps total, initial clean run
14m15s plus 34/34 remaining steps in 2m32s on `eimb2-internal`; R 4.5.3,
Python 3.12.16, 588 lockfile packages / edgeR 4.10.7 / limma 3.68.5, lockfile
SHA-256 `2bf147ac...`). Previous server outputs were archived as
`results_issue81_archive/` and `logs_issue81_archive/` (earlier archives
remain as `results_issue79_archive/`, `logs_issue79_archive/`,
`results_issue42_archive/` and `logs_issue42_archive/`). The detailed
comparison with the previous baseline (dataset/design/DE counts unchanged;
new opt-in steps reported `not_configured`; run-manifest warnings 535 vs
527; overview findings 2874 vs 2868; same 117 manifest paths and 1,375
artifacts) is in
[`docs/validation/real_atlant_baseline_refresh.md`](../../../docs/validation/real_atlant_baseline_refresh.md).

## Refresh policy and pre-release check

`baseline.json` records `baseline_policy` (see `provenance` too): refresh on
every release tag, before a release candidate whenever workflow/reporting/
annotation-pipeline files changed since the baseline commit, at least every
180 days, and after any deliberate change to `config.yaml` or the DE/report
outputs. The baseline is tied to the code commit recorded in
`provenance.code_commit` (which may precede the docs/baseline commit by one
non-workflow commit).

Refresh from a completed reference run on the server with the pinned
environment (defaults keep raw data outside git):

```bash
python tests/reference/refresh_real_atlant_baseline.py \
  --repo <checkout> \
  --results <project_dir>/results \
  --config <project_dir>/config.yaml \
  --project-dir <project_dir> \
  --code-commit "$(git -C <checkout> rev-parse HEAD)" \
  --output tests/reference/real_atlant_2026/baseline.json \
  --previous-baseline <old_baseline.json> \
  --comparison-json /tmp/atlant_baseline_comparison.json
```

The script re-runs `check_config.py`, `check_results.py` and `check_run.py`,
recomputes model/DE summaries and manifest checksums, and writes a comparison
against the previous baseline. Review `docs/validation/real_atlant_baseline_refresh.md`
(policy, expected changes and remaining limits) before committing the
baseline diff.

Pre-release readiness check (fails when the baseline is stale relative to
HEAD under the recorded policy):

```bash
python bin/check_release_readiness.py --json --require-fresh
```

`tests/test_real_reference_run.py` verifies the policy, stale-detection
behavior, refresh/comparison helpers and structural checks.

## Known limitations of this reference run

- `survival` and `time_course` are opt-in and were **not** run: the reference
  sample sheet has no explicit event/censoring codes or numeric time column;
  their metadata contracts are covered by `examples/metadata/` templates and
  synthetic tests. No events are inferred.
- Paired models use fixed subject effects (one dummy per `PairBlock`); no
  random-effects or `limma::duplicateCorrelation` alternative is fitted
  (tracked by issue #41).
- The reference run reused the server annotation cache rather than
  reconstructing it from a pinned offline bundle; per-collection
  provenance/checksums are recorded in `annotation.manifest.json`, and issue
  #37 provides `bin/rtrans-annotation-bundle.py` to export/import a checksummed
  offline bundle from that cache.
