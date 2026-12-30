# Inferential Snakemake end-to-end CI fixture (issue #55)

This document describes the small, deterministic, offline inferential fixture
used to exercise the real RTrans Snakemake DAG through the inferential
`modern_de` path (DESeq2 + apeglm, limma-voom, limma-trend, edgeR QL F-test,
fgsea, GSVA and plots), and how to reproduce and verify it locally or on
`eimb2-internal`.

## Fixture contract

Profile: `benchmarks/profiles/ci_inferential.yaml`

- 8 samples: 4 `Condition: control` / 4 `Condition: treatment`, balanced
  4 `Batch: A` / 4 `Batch: B` (`ci_ctrl_1..4`, `ci_treat_1..4`).
- 2 contrasts/models: `Condition` (slug `condition`; R design/limma
  coefficient `Conditiontreatment`, DESeq2 `resultsNames` coefficient
  `Condition_treatment_vs_control`) and `Batch` (slug `batch`; R design/limma
  coefficient `BatchB`, DESeq2 coefficient `Batch_B_vs_A`).
- 100 deterministic synthetic genes (`BENCH0001..BENCH0100`), seed `20261230`:
  `BENCH0001..0010` up 4x under treatment (indices 0-9),
  `BENCH0011..0020` down 0.25x under treatment (indices 10-19),
  `BENCH0031..0040` up 1.6x for `Batch: B` (indices 30-39).
- 3 explicit synthetic gene sets aligned to those signal blocks:
  `BENCH_SET_COND_UP` (genes 1-10), `BENCH_SET_COND_DOWN` (genes 11-20),
  `BENCH_SET_BATCH_UP` (genes 31-40).
- Features: `[deseq2, limma_voom, limma_trend, edger_ql, fgsea, gsva, plots]`.
- Organism: custom non-legacy (`organism.code: bench`, `legacy: false`) with
  a synthetic cached annotation and cached `bench_sets` collection under
  `resources/annotation_cache/bench/`; no network access is needed.
- 100 genes is deliberate: the fgsea stage requires >= 100 ranked statistics
  (it runs), while enrichplot's running-ES GSEA panels require > 100 finite
  statistics and are therefore recorded as the explicit label
  `skipped (fewer than 100 finite ranked statistics)`.

The generator writes byte-identical projects for the same profile (counts,
samples, config, annotation, gene-set gzip archive with `mtime=0`).

## Local reproduction (pinned environment)

Run from a checkout of this repository. The offline fixture uses the pinned
production lockfile environment (`workflow/envs/rtrans.lock.linux-64.txt`,
the same environment as CI job `lockfile-e2e`). Make sure Quarto helper links
are fixed once per environment:

```bash
micromamba create -y -n rtrans-lock \
  --file workflow/envs/rtrans.lock.linux-64.txt
micromamba run -n rtrans-lock bash bin/postinstall-quarto-fix.sh "$(micromamba run -n rtrans-lock python -c 'import sys; print(sys.prefix)')"

export PATH="$HOME/micromamba/envs/rtrans-lock/bin:$PATH"
```

Generate and run the fixture (bounded: the CI step has `timeout-minutes: 25`
and the job `timeout-minutes: 90`):

```bash
rm -rf /tmp/rtrans_inferential_e2e && mkdir -p /tmp/rtrans_inferential_e2e
python benchmarks/run_fixture.py generate \
  --profile ci_inferential \
  --out-dir /tmp/rtrans_inferential_e2e \
  --link-mode copy
(cd /tmp/rtrans_inferential_e2e && time snakemake all --cores 2 2>&1 | tee snakemake.log)
```

Verify canonical results, run manifest integrity and inferential semantics:

```bash
python bin/check_results.py \
  --results /tmp/rtrans_inferential_e2e/results \
  --config /tmp/rtrans_inferential_e2e/config/config.yaml
python bin/check_run.py --results /tmp/rtrans_inferential_e2e/results
python bin/check_e2e_fixture.py \
  --project /tmp/rtrans_inferential_e2e --profile ci_inferential
```

`bin/check_e2e_fixture.py --profile ci_inferential` verifies:

- non-legacy organism path, explicit legacy skip labels
  (`not_applicable_for_organism`) and absence of legacy result artifacts;
- per-model `modern_de.manifest.json` with `method: deseq2/limma`, the
  configured features, and all four stage manifests (`design`, `de`,
  `genesets`, `plots`) with `status: ok`;
- DESeq2 + apeglm shrinkage metadata (`applied: true`, `actual: apeglm`,
  `fallback: false`, `de_deseq2_apeglm.tsv`, no `de_deseq2_mle.tsv` or
  descriptive `de_log2fc_only.tsv` fallback);
- edgeR QL (`de_edger_ql.tsv`) manifest metadata/settings (edgeR version and
  provenance, TMM/`normLibSizes`, robust dispersion/QL fit, `glmQLFTest`,
  BH/unsorted `topTags`, resolved effect/coefficient/contrast, `fallback:
  false`, contract columns `gene_id, logFC, logCPM, F, pvalue, padj, symbol,
  biotype`) and volcano/MA plots;
- effect direction in `de_deseq2_apeglm.tsv` (both apeglm shrunken and MLE
  log2FC), `de_limma_voom.tsv`, `de_limma_trend.tsv` and `de_edger_ql.tsv` for
  the expected up/down signal blocks, with >=5 significant genes (`padj <
  0.05`) per method, >=100 shared genes and >=80% sign agreement across
  DESeq2/limma-voom/limma-trend/edgeR QL pairs;
- fgsea pathway NES signs and GSVA per-sample score direction (high vs low
  group means) for the aligned gene sets;
- `de_comparison` ran with `status_code: ok`, direction check `ok`, all three
  baseline methods usable (edgeR QL additionally checked when the consumer
  registry exposes it), no threshold-LFC fallback and no missing methods;
- `enrichplot` used the `deseq2_apeglm` source and declared
  `fgsea_bench_sets.tsv`, with explicit status labels (ORA `bench_sets` ok,
  non-applicable databases `skipped (not applicable for organism)`, and the
  explicit fgsea/enrichplot GSEA skip/ok label);
- rendered `model_report.html` (and summary/dashboard/overview reports) with
  method labels `DESeq2 + apeglm`, `limma-voom`, `limma-trend` and no
  unexpected DESeq2 fallback note; external Python rule outputs
  (`analysis_plan`, `report_params`, `summary_report_params`, `dashboard`,
  `overview`, `run_manifest`) are present.

## CI wiring and failure artifacts

The inferential fixture is appended to the `lockfile-e2e` job in
`.github/workflows/ci.yml` (same pinned explicit-lock environment as the
`ci_smoke` smoke fixture). The run step has `timeout-minutes: 25`, and the
`actions/upload-artifact@v4` step has `if: always()`. On failure (or success)
CI archives `snakemake.log`, `benchmark_fixture.json`, `config/`, `logs/`,
`results/` and `.snakemake/log/` for both `lock-e2e-work` and
`lock-e2e-inferential` under deliverable
`lockfile-e2e-artifacts-<run_attempt>` (retention 14 days).

Python regression tests live in `tests/test_inferential_e2e.py` (profile
generator/determinism/contracts, CI wiring, verifier helpers) and
`tests/test_e2e_ci.py`/`tests/test_env_lock.py` remain the smoke-fixture /
lockfile checks.

## Recorded server verification (eimb2-internal)

Observed on `eimb2-internal` on 2026-12-30 with the production environment
`/local/klimovKA/envs/rtrans` (`python 3.12.16`, `snakemake 9.27.2`,
`R 4.5.3`, `DESeq2 1.50.2`, `apeglm 1.32.0`, `limma 3.68.5`, `edgeR 4.10.7`,
`fgsea 1.36.2`, `GSVA 2.4.9`, `clusterProfiler 4.18.4`, `enrichplot 1.30.5`),
running from an isolated `/tmp` copy (repository `/local/klimovKA/RTrans` was
not touched):

```bash
python benchmarks/run_fixture.py generate \
  --profile ci_inferential --out-dir /tmp/rtrans_issue55_proj --link-mode copy
(cd /tmp/rtrans_issue55_proj && snakemake all --cores 2)
python bin/check_results.py --results /tmp/rtrans_issue55_proj/results \
  --config /tmp/rtrans_issue55_proj/config/config.yaml
python bin/check_run.py --results /tmp/rtrans_issue55_proj/results
python bin/check_e2e_fixture.py --project /tmp/rtrans_issue55_proj \
  --profile ci_inferential
```

Observed results: `snakemake all --cores 2` finished all jobs with exit code
0 in **115 seconds** (~2 minutes, well inside the 25-minute step timeout);
2 models each produced 18 modern files + 8 files for `condition`/`de_comparison`
and 6 for `batch`/`de_comparison`; `check_results.py` OK for all models/steps;
`check_run.py` OK (run manifest artifacts intact); `check_e2e_fixture.py
--profile ci_inferential` OK.  Observed contract values: 100/100 genes tested
per model, 20 significant genes (`padj < 0.05`, |log2FC| >= 1) for `Condition`
in each of DESeq2+apeglm / limma-voom / limma-trend, all three methods usable
in `de_comparison` (`status_code: ok`, direction check `ok`, 0 threshold-LFC
fallbacks), DESeq2 apeglm `applied: true`, `fallback: false` and
`fallback_count: 0` in `run_manifest.json`; fgsea NES `+1.66` for
`BENCH_SET_COND_UP` and `-1.68` for `BENCH_SET_COND_DOWN` (condition) and
`+1.84` for `BENCH_SET_BATCH_UP` (batch); GSVA mean score directions match the
simulated blocks; `enrichplot` `gsea_status` is the explicit label
`skipped (fewer than 100 finite ranked statistics)` with ORA `bench_sets`
`ok (0 terms)` and non-applicable databases
`skipped (not applicable for organism)`; model and summary HTML reports
contain `DESeq2 + apeglm`, `limma-voom` and `limma-trend` and no fallback note.

The production spec/lockfile and `rtrans-bioc-ci.yaml` now pin the same
edgeR 4.10.7 / limma 3.68.5 pair (issue #74; see
`docs/environment_upgrade.md`), so the pinned CI job tests the same estimator
stack; timing numbers are not fabricated here.  These synthetic fixture timings
do not change scheduling resource defaults.  EdgeR QL agreement with
DESeq2/limma on this fixture is estimator sensitivity, not independent
validation.
