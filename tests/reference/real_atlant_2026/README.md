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
  `run_manifest.json`, `summary_report_params.json` and `runs/index.json`.

Regenerate after a deliberate workflow/config change only, review the diff and
keep the raw-data note. Structural checks live in
`tests/test_real_reference_run.py`.

## Known limitations of this reference run

- `survival` and `time_course` are opt-in and were **not** run: the reference
  sample sheet has no explicit event/censoring codes or numeric time column;
  their metadata contracts are covered by `examples/metadata/` templates and
  synthetic tests. No events are inferred.
- Paired models use fixed subject effects (one dummy per `PairBlock`); no
  random-effects or `limma::duplicateCorrelation` alternative is fitted
  (tracked by issue #41).
- The annotation cache was reused instead of reconstructed from a pinned
  offline bundle (tracked by issue #37); per-collection versions/hashes are
  still recorded in the annotation manifest and run manifest.
