# RTrans benchmarks (issue #11)

This directory contains the reproducible benchmarking tooling for RTrans
Snakemake stages: fixture profiles, a fixture generator/runner, a comparison
helper, a machine-readable snapshot of **currently requested** scheduling
defaults, and a template for recording server measurements.

Nothing in this directory changes scheduling defaults without measurements.
The current rule fallbacks were implemented before issue #11 and are recorded as
`measured_conservative` in `resource_defaults.yaml` after the issue #34
representative-workload calibration (24 samples, 3 models, 2000 genes:
measured peak RSS <= 908 MB, >= 15x below configured requests; defaults were
retained as conservative scheduling requests). Any change still requires fresh
server measurements (`eimb2-internal`, environment
`/local/klimovKA/envs/rtrans`) and updated calibration evidence.

## What is measured

Every expensive rule declares a Snakemake `benchmark:` file under
`logs/benchmarks/`:

| Stage / rule | Benchmark path |
|---|---|
| `analysis_plan` | `logs/benchmarks/analysis_plan.tsv` |
| `prepare` | `logs/benchmarks/prepare.tsv` |
| `de` (legacy) | `logs/benchmarks/models/<slug>/de.tsv` |
| `heatmaps`, `indetails`, `kegg_viz`, `enrichment_{db}_{kind}`, `enrichment_topgo`, `profile_{db}`, `summaries` | `logs/benchmarks/models/<slug>/<rule>.tsv` (summaries: `logs/benchmarks/summaries.tsv`) |
| `annotation_resources` | `logs/benchmarks/annotation_resources.tsv` |
| `wikipathways_gmt` | `logs/benchmarks/wikipathways_gmt.tsv` |
| `annotation_coverage` | `logs/benchmarks/annotation_coverage.tsv` |
| `qc` | `logs/benchmarks/qc.tsv` |
| `modern_de` | `logs/benchmarks/models/<slug>/modern_de.tsv` |
| `de_comparison` | `logs/benchmarks/models/<slug>/de_comparison.tsv` |
| `enrichplot_viz` | `logs/benchmarks/models/<slug>/enrichplot_viz.tsv` |
| `cross_model` | `logs/benchmarks/cross_model.tsv` |
| `gene_lookup` | `logs/benchmarks/gene_lookup.tsv` |
| `gene_panels` | `logs/benchmarks/gene_panels.tsv` |
| `wgcna` | `logs/benchmarks/wgcna.tsv` |
| `report_params` / `report` (Quarto) | `logs/benchmarks/models/<slug>/report_params.tsv`, `logs/benchmarks/models/<slug>/report.tsv` |
| `summary_report_params` / `summary_report` (Quarto) | `logs/benchmarks/summary_report_params.tsv`, `logs/benchmarks/summary_report.tsv` |
| `dashboard` | `logs/benchmarks/dashboard.tsv` |
| `run_manifest` | `logs/benchmarks/run_manifest.tsv` |

Raw benchmark files live under `logs/` (ignored by git), **not** under
`results/`; they therefore do not change canonical result manifests,
`bin/check_results.py` expectations or `results/run_manifest.json` artifact
lists.  Snakemake rewrites a benchmark file whenever the rule executes.

**External-process attribution (issue #33).**  Snakemake benchmarks a `run:`
block against the long-lived controller process, so CPU/memory of those rows
is not attributable to the job (previously `run_manifest` showed 15.05 s CPU
for 0.31 s wall at `threads: 1`).  Every benchmarked rule therefore executes
in a dedicated external process: `shell:` CLI scripts or `script:` wrappers
(`workflow/scripts/rule_analysis_plan.py`, `rule_report_params.py`,
`rule_summary_report_params.py`, `rule_run_manifest.py`, `rule_dashboard.py`,
`rule_de_excel.py`).  `tests/test_benchmarks_wiring.py` rejects any rule that
has both `benchmark:` and an in-process `run:` block.

`--benchmark-extended` adds extra columns (for example `job`, `rule`,
`wildcards`, `params`, `log`, `threads`); the summarizer accepts both the
standard and extended formats and never treats missing columns as zero.

## Summarizing

```bash
# after running any workflow stages:
snakemake benchmark_summary --cores 1
# or the alias:
snakemake benchmarks_all --cores 1
# standalone Python CLI:
python workflow/scripts/summarize_benchmarks.py \
  --benchmarks-dir logs/benchmarks \
  --out-dir logs/benchmarks/summary \
  --config config/config.yaml
```

Outputs (all in `logs/benchmarks/summary/`):

- `benchmark_jobs.tsv` — one normalized row per benchmark job (including
  `status` = `ok` / `error` / `unattributable`, `cpu_wall_ratio` and `error`);
- `benchmark_summary.tsv` — aggregation by rule + model (elapsed wall time,
  CPU time, peak RSS/VMS/USS/PSS, I/O, mean load, threads, job counts,
  share of total elapsed, explicit `n_missing_*` counters);
- `benchmark_by_rule.tsv` — aggregation per rule across models;
- `benchmark_summary.html` — self-contained readable report with top stages
  by elapsed share, per-rule/model table, issues and configured resources;
- `benchmark_summary.manifest.json` — `files`, `file_sizes`, `status`
  (`ok` / `partial` / `failed` / `empty`), parsed file details, explicit
  issues (missing/empty/broken files or columns), attribution policy,
  `unattributable_job_count`, `excluded_job_count`, `unattributable_jobs`
  details and the effective `resources:` block from config.

Missing values are written as `NA` and counted; a broken/empty benchmark file
is recorded as an error.  `--strict` makes the CLI exit non-zero when status
is not `ok` (the Snakemake rule intentionally still writes the report and
records the status).

**Impossible/unattributable rows are rejected, never summed.**  When a row
reports `threads` (Snakemake `--benchmark-extended`), its `cpu_time` must be
plausible for that thread count and wall time (`cpu_time <= elapsed *
max(1, threads) * 1.25 + 0.05 s`) and `mean_load <= threads * 100% * 1.25`.
Rows exceeding these limits (for example a 15 s controller CPU on a 0.3 s
single-threaded job) are marked `status=unattributable` with an error issue,
excluded from `benchmark_summary.tsv`/`benchmark_by_rule.tsv`/HTML totals,
and make the summary `partial` (or `failed` if no valid rows remain).
Rows without a `threads` column are not judged by the tight per-thread limit
because multi-core CPU > wall is legitimate there; only extreme ratios
(`cpu/wall > 32x` or `mean_load > 3200%`) are rejected as unattributable.
Short jobs that finish before Snakemake can sample CPU/memory remain explicit
`NA` (never zero and never replaced by controller values).

The `benchmark_summary`/`benchmarks_all` target is **not** part of `all`:
benchmarking is optional telemetry and does not alter existing default
workflow targets, `analysis_plan.json` or `check_results.py` contracts.

## Fixture profiles

`benchmarks/profiles/*.yaml` define four deterministic, offline benchmark
workloads plus the tiny end-to-end CI smoke fixture:

| Profile | Samples | Models | Workload |
|---|---|---|---|
| `descriptive` | 2 (1 vs 1) | 2 (`Condition`, `Contrast2`) | two-sample log2FC-only, 120 synthetic genes |
| `replicated` | 8 (4 vs 4) | 2 (`Condition`, balanced `Batch`) | inferential DESeq2/limma-voom/limma-trend, fgsea/GSVA/ssGSEA, gene sets |
| `many_model` | 8 (4 vs 4) | 9 balanced predictors | same inferential stack per model, scaling with model count |
| `representative` | 24 (12 vs 12) | 3 (`Condition`, `Batch`, `Group`) | representative scale (issue #34): 2000 synthetic genes, DESeq2 + limma-voom/limma-trend + plots |
| `ci_smoke` | 2 (1 vs 1) | 2 (`Condition`, `Batch`) | offline CI smoke fixture: 80 genes, features `[plots]`, legacy-disabled custom organism |
| `ci_inferential` | 8 (4 vs 4, balanced Batch) | 2 (`Condition`, `Batch`) | offline CI inferential fixture (issue #55): 100 genes, 3 aligned gene sets, DESeq2/apeglm + limma-voom/trend + edgeR QL + fgsea/GSVA + plots |

`run_fixture.py` generates a temporary project directory by linking (or
copying) the real `Snakefile`, `workflow/` and `reports/`, writing synthetic
samples, headerless two-column count files per sample, a synthetic cached
annotation/gene-set collection under `resources/annotation_cache/bench/`
(no network), and `config/config.yaml` with legacy steps disabled and the
requested `resources:` defaults copied from `resource_defaults.yaml`.

### Server run (Linux, `eimb2-internal`)

```bash
export PATH=/local/klimovKA/envs/rtrans/bin:$PATH
cd /path/to/RTrans-worktree

# 1) Generate and run each profile independently in /tmp (or another scratch dir).
for p in descriptive replicated many_model representative; do
  python benchmarks/run_fixture.py generate \
    --profile "$p" --out-dir "/tmp/rtrans_bench/$p" --force
  python benchmarks/run_fixture.py run \
    --profile "$p" --out-dir "/tmp/rtrans_bench/$p" \
    --cores 4 --target all
  # run_fixture.py runs summarize_benchmarks.py automatically after success;
  # to summarize again manually:
  python workflow/scripts/summarize_benchmarks.py \
    --benchmarks-dir "/tmp/rtrans_bench/$p/logs/benchmarks" \
    --out-dir "/tmp/rtrans_bench/$p/logs/benchmarks/summary" \
    --config "/tmp/rtrans_bench/$p/config/config.yaml"
done

# 2) Compare the three summaries.
python benchmarks/compare_fixtures.py \
  --project descriptive=/tmp/rtrans_bench/descriptive \
  --project replicated=/tmp/rtrans_bench/replicated \
  --project many_model=/tmp/rtrans_bench/many_model \
  --project representative=/tmp/rtrans_bench/representative \
  --out-dir /tmp/rtrans_bench/comparison
```

Notes for server runs:

- `run_fixture.py run` passes `--benchmark-extended` by default.  Use
  `--no-benchmark-extended` to compare standard format.  Run Snakemake from
  the fixture project directory (the runner does this; ROOT becomes the
  fixture project).
- The synthetic `annotation_resources` manifest is written last so Snakemake
  considers the cache current and does not download resources.  Do not use
  `--forceall`; use `--forcerun modern_de ...` if a stage must be re-measured.
- Quarto rendering is enabled for the fixture reports; make sure the pinned
  environment (`workflow/envs/rtrans.yaml`, with the Quarto fix via
  `bin/postinstall-quarto-fix.sh`) is active.
- The fixture profiles measure relative scaling, not real-study absolute
  resource usage.  For real-project measurements run the normal workflow with
  `--benchmark-extended`, then `snakemake benchmarks_all --cores 1` and
  `python workflow/scripts/summarize_benchmarks.py ...`.
- See also `docs/architecture.md` section 18 and `benchmarks/README.md`.

### Offline end-to-end CI smoke fixture (issue #32)

The `ci_smoke` profile is a minimal, network-free fixture for the CI job
`e2e-fixture` and for local verification (`workflow/envs/rtrans-e2e-ci.yaml`).
It keeps `modern_de` in the explicit two-sample log2FC-only mode, uses only
cached synthetic annotation/gene sets and features `[plots]`, while still
running the real Snakemake DAG (`annotation cache -> modern_de stages -> QC ->
de_comparison/enrichplot skips -> de_excel -> cross_model -> gene_lookup ->
reports -> dashboard -> run_manifest -> publication`) with a legacy-disabled
custom organism (`legacy: false`).

```bash
# In workflow/envs/rtrans-e2e-ci.yaml (after bin/postinstall-quarto-fix.sh):
rm -rf /tmp/rtrans_e2e_ci && mkdir -p /tmp/rtrans_e2e_ci
python benchmarks/run_fixture.py generate --profile ci_smoke \
  --out-dir /tmp/rtrans_e2e_ci --link-mode copy
(cd /tmp/rtrans_e2e_ci && snakemake all --cores 2)
python bin/check_results.py --results /tmp/rtrans_e2e_ci/results \
  --config /tmp/rtrans_e2e_ci/config/config.yaml
python bin/check_run.py --results /tmp/rtrans_e2e_ci/results
python bin/check_e2e_fixture.py --project /tmp/rtrans_e2e_ci --profile ci_smoke
```

`bin/check_e2e_fixture.py` verifies the key manifests/reports, explicit
`skipped` statuses for descriptive-only steps, the legacy-disabled skip reasons
(`not_applicable_for_organism`) and outputs of the Python rules executed as
external `script:` wrappers (`analysis_plan`, `report_params`,
`summary_report_params`, `dashboard`, `run_manifest`; formerly in-process
`run:` rules, moved in issue #33 for valid benchmark attribution). CI archives
`snakemake.log`, `config/`, `logs/` and `results/` with `if: always()`.

### Offline inferential end-to-end CI fixture (issue #55)

The `ci_inferential` profile is a small deterministic offline fixture that
runs the real inferential `modern_de` path through Snakemake: 8 samples
(4v4 plus balanced `Batch`), 100 synthetic genes, 2 contrasts and 3 gene sets
aligned to the simulated signal blocks, features
`[deseq2, limma_voom, limma_trend, edger_ql, fgsea, gsva, plots]`, cached synthetic
annotation/gene sets and a legacy-disabled custom organism.  It runs in the
pinned `workflow/envs/rtrans.lock.linux-64.txt` environment as an extra step
of the `lockfile-e2e` CI job (`timeout-minutes: 25` for the run; artifacts
archived with `if: always()`).

```bash
# In the pinned lockfile environment (after bin/postinstall-quarto-fix.sh):
rm -rf /tmp/rtrans_inferential_e2e && mkdir -p /tmp/rtrans_inferential_e2e
python benchmarks/run_fixture.py generate --profile ci_inferential \
  --out-dir /tmp/rtrans_inferential_e2e --link-mode copy
(cd /tmp/rtrans_inferential_e2e && snakemake all --cores 2)
python bin/check_results.py --results /tmp/rtrans_inferential_e2e/results \
  --config /tmp/rtrans_inferential_e2e/config/config.yaml
python bin/check_run.py --results /tmp/rtrans_inferential_e2e/results
python bin/check_e2e_fixture.py --project /tmp/rtrans_inferential_e2e \
  --profile ci_inferential
```

`bin/check_e2e_fixture.py --profile ci_inferential` verifies DESeq2/apeglm,
limma-voom, limma-trend and edgeR QL outputs and effect directions, fgsea/GSVA
directions, per-stage manifests, `de_comparison`, report rendering and
explicit skipped/fallback labels (e.g. `de_deseq2_apeglm.tsv` with
`fallback: false`, no descriptive `de_log2fc_only.tsv`, legacy
`not_applicable_for_organism` skips and enrichplot explicit skip labels).
Full details and local reproduction are in
`docs/validation/inferential_e2e_fixture.md`; regression tests are in
`tests/test_inferential_e2e.py`.

### Recorded server measurement (2026-12-20, issue #33 attribution fix)

Server run on `eimb2-internal` (`--cores 4`, Snakemake 9.27.2, R 4.5.3,
Python 3.12.16, Quarto 1.11.9, environment `workflow/envs/rtrans.yaml` +
`bin/postinstall-quarto-fix.sh`) with the issue #33 fix (code copied to
`/tmp/rtrans_issue33_code`) completed all three profiles with summary status
`ok` (0 issues, `unattributable_job_count=0`).  Raw artifacts and regenerated
summaries/comparison are under
`/local/klimovKA/rtrans_trials/benchmark_issue33/`; the reviewed per-rule
snapshot is committed as `benchmarks/baselines/measured_baseline.yaml`
(`status: measured`):

| Profile | Rules / jobs | Elapsed (s) | CPU (s) | Peak RSS (MB) | Top rule |
|---|---|---|---|---|---|
| `descriptive` | 20 / 30 | 45.35 | 32.30 | 718.40 | `modern_de_genesets` (16.43 s) |
| `replicated` | 20 / 30 | 82.99 | 69.62 | 866.76 | `modern_de_genesets` (22.39 s) |
| `many_model` | 20 / 100 | 338.93 | 293.65 | 866.70 | `modern_de_genesets` (100.64 s for 9 models) |

The previous 2026-12-18 run (`/local/klimovKA/rtrans_trials/benchmark_issue11/`)
included ~74.8 s of Snakemake-controller CPU in `descriptive` because four
rules ran in-process via `run:` (e.g. `run_manifest` 15.05 s CPU for 0.31 s
wall); those numbers are superseded and must not be used to tune defaults.
Short jobs that finished before Snakemake could sample CPU/memory are explicit
`null`/`NA` in the baseline (never zero-imputed).  These are synthetic-fixture
observations for relative scaling, not real-study resource requirements;
requested `resources:` defaults were kept unchanged.  The empty template
`measured_baseline.template.yaml` remains for future runs.

### Representative workload calibration (2026-12-20, issue #34)

The larger `representative` profile (24 samples = 12v12, 3 balanced models,
2000 genes, DESeq2 + limma-voom/limma-trend + plots) was run on
`eimb2-internal` with `--cores 4`: 41/41 steps, 40 benchmark jobs, summary
status `ok` (0 issues, 0 unattributable), wall elapsed 30.6 s, maximum per-rule
peak RSS 908.04 MB (`modern_de_de`).  Existing scheduling defaults are at least
15x above the observed representative peak RSS and were retained as
conservative requests (real studies may be larger); the machine snapshot is
`benchmarks/baselines/representative_measured_2026-12-20.yaml`, raw summaries
are under `docs/validation/representative_workload/`, and the full calibration
table/rationale is in `docs/validation/representative_workload_summary.md`.
`resource_defaults.yaml` status is `measured_conservative` with a `calibration`
block.

The legacy global `resources.mem_mb` key is deprecated and unused (issue #34):
it was removed from generated configs (`bin/rtrans-params-to-yaml.py`,
`config/config.yaml`), remains accepted by the JSON schema with
`deprecated: true` for old configs, and validation emits an explicit
`resources_mem_mb_deprecated` warning.  Use per-rule
`resources.<step>_mem_mb` keys instead.

## Counts cache benchmark: overlapping vs disjoint models (issue #10)

`counts_cache_benchmark.py` + `counts_cache_benchmark.R` measure the shared
validated raw-counts cache (`workflow/scripts/count_cache.R`) independently of
the full pipeline stages:

- **overlapping** scenario: all consumers (models/QC/WGCNA-like readers) share
  the same sample mapping and count files → first consumer misses and
  publishes the cache entry, subsequent consumers hit it;
- **disjoint** scenario: every consumer has its own samples and count files →
  every consumer misses and pays fingerprint/write overhead, so the direct
  read path (`counts.cache: "off"` / `--counts-cache off`) can be preferable;
- `counts.cache=auto` is adaptive since issue #59: inputs below
  `counts.cache_auto_max_bytes` (default 1 MiB) record `status=bypassed` and
  use the direct validated read without fingerprint/publication; inputs
  at/above it use the normal cache path;
- modes compared: `cache` (`counts.cache=auto`, adaptive), `direct`
  (`counts.cache=off`) and `forced` (`counts.cache=on`, explicit cache use
  regardless of size), each consumer in a fresh `Rscript` process; modes are
  interleaved per consumer to reduce shared-host load drift;
- metrics: wall/CPU time (`proc.time`), I/O byte counters
  (`/proc/self/io` on Linux: `rchar`/`wchar`/`read_bytes`/`write_bytes`;
  `NA` where unavailable), peak RSS (`VmHWM` on Linux; `NA` elsewhere), and a
  deterministic signature of matrix values/order to verify that cache and
  direct modes return identical results.

Server / CI command (requires R and the workflow R packages):

```bash
export PATH=/local/klimovKA/envs/rtrans/bin:$PATH
python benchmarks/counts_cache_benchmark.py run \
  --out-dir /tmp/rtrans_counts_bench_small \
  --consumers 9 --samples 8 --genes 300 --disjoint-samples 2 \
  --modes cache,direct,forced
python benchmarks/counts_cache_benchmark.py run \
  --out-dir /tmp/rtrans_counts_bench_medium \
  --consumers 9 --samples 8 --genes 3000 --disjoint-samples 2 \
  --modes cache,direct,forced
python benchmarks/counts_cache_benchmark.py run \
  --out-dir /tmp/rtrans_counts_bench_large \
  --consumers 9 --samples 8 --genes 20000 --disjoint-samples 8 \
  --modes cache,direct,forced
```

Run each size 3 times and take medians; the shared server load varies enough
that single-run elapsed differences below ~10% are not meaningful. Outputs
include `status=bypassed` and `cache_auto_policy_decision` /
`cache_auto_policy_threshold_bytes` columns so policy decisions can be audited
without rerunning R.

Outputs under `--out-dir`:

- `counts_cache_benchmark.tsv` — one row per scenario/mode/consumer;
- `counts_cache_summary.tsv` — per scenario/mode totals, cache hit/miss/
  fallback counts, `n_missing_*` counters and `all_matrices_equal`;
- `counts_cache_comparison.tsv` — cache vs direct elapsed/I/O ratios and
  `preferred_by_elapsed` / `preferred_by_io` derived only from observed values;
- `counts_cache_summary.md` — readable tables with explicit `NA`;
- `counts_cache_benchmark.manifest.json` — status (`ok`/`partial`/`failed`/
  `empty`), issues, files/sizes, host/platform/R version/parameters/commands.

Historical issue #10 measurement (2026-12-18, `eimb2-internal`, R 4.5.3, 9
consumers, 8 samples, 300 genes, 2 disjoint samples; snapshot
`benchmarks/baselines/counts_cache_measured.yaml`):

| Scenario | Hits/misses | Cache elapsed (s) | Direct elapsed (s) | Cache rchar (bytes) | Direct rchar (bytes) | Peak RSS cache/direct (MB) | Preferred |
|---|---|---|---|---|---|---|---|
| overlapping | 8/1 | 1.408 | 1.188 | 4,921,141 | 6,902,001 | 93.51 / 93.25 | I/O: cache; elapsed: direct (small files) |
| disjoint | 0/9 | 2.344 | 1.163 | 9,450,989 | 6,680,817 | 93.52 / 93.27 | direct |

Adaptive policy measurement (issue #59; 2026-12-30, `eimb2-internal`, R 4.5.3,
9 consumers, 3 repeated interleaved runs per size, medians; snapshot
`benchmarks/baselines/counts_cache_auto_policy.yaml`, raw outputs under
`/tmp/rtrans_issue59/` on the server):

| Scenario (genes × samples) | Input bytes/consumer | Auto decision | Auto/direct elapsed ratio | Forced `on`/direct | Published |
|---|---|---|---|---|---|
| small overlapping (300 × 8) | 37,870 | bypassed ×9 | 0.998 | 1.21 | 0 |
| small disjoint (300 × 2) | 9,473 | bypassed ×9 | 1.016 | 1.88 | 0 |
| medium overlapping (3000 × 8) | 378,686 | bypassed ×9 | 0.985 | 1.18 | 0 |
| medium disjoint (3000 × 2) | 94,656 | bypassed ×9 | 1.002 | 1.70 | 0 |
| large overlapping (20000 × 8) | 2,525,108 | 1 miss + 8 hits | 0.996 (pooled 6 runs 0.965) | 0.97 | 1 |
| large disjoint < threshold (20000 × 2) | 631,206 | bypassed ×9 | 1.033 | 1.85 | 0 |
| large disjoint > threshold (20000 × 8) | 2,525,108 | 9 misses | 1.702 | 1.67 | 9 |

`all_matrices_equal=true` in every scenario. Adaptive auto bypasses
below-threshold inputs without fingerprint/publication, keeps cache overhead
away from small/disjoint workloads, and preserves the normal cache path for
larger overlapping consumers. Above-threshold disjoint consumers still pay
fingerprint/publication overhead with no hits, so `counts.cache: "off"` remains
the documented choice for known one-off/disjoint large workloads. For large
overlapping inputs `rchar` is higher with cache hits because fingerprinting
hashes all input files and reads `matrix.rds` (direct `fread` uses mmap);
elapsed time is neutral-to-better. No numbers are prefilled in code or
defaults; regenerate with the commands above after fixture/reader changes,
run 3 repeats and review before recording. On Windows/without R only `generate`
and the Python unit tests (`tests/test_counts_cache_benchmark.py`, fixture
generation, summarisation, `NA` handling, manifest status) run; they do not
claim R measurements. The cache is stored in an isolated `--out-dir/cache`
directory during the benchmark (not in repository `resources/`). `runtime`
does not change `resources:` defaults (issue #11 policy).

## Updating measured baselines and documentation

1. Run the three profiles on the server with a fixed `--cores` value (start
   with `--cores 4`; also run `--cores 1` if thread scaling is being studied).
2. Inspect `<project>/logs/benchmarks/summary/benchmark_summary.manifest.json`
   for status (`ok` expected; investigate any `partial`/`failed` issues),
   `unattributable_job_count` (`0` expected; non-zero means a row had
   impossible CPU/wall attribution and was excluded from totals) and
   `<project>/logs/benchmarks/summary/benchmark_summary.html` /
   `benchmark_by_rule.tsv` for per-rule timings, CPU, peak RSS/USS/PSS and I/O.
   Explicit `NA` CPU/memory for short jobs is expected and must stay `null` in
   the baseline, never zero-filled.
3. Copy `benchmarks/baselines/measured_baseline.template.yaml` to
   `benchmarks/baselines/measured_baseline.yaml`, fill host/versions/cores/
   command and the observed per-profile metrics (keep `unattributable_job_count`
   and `excluded_job_count` from each profile manifest), and commit it with the
   reviewable measurement artifacts (or attach artifacts to the PR).
4. Only after reviewing those measurements, update:
   - the measured-resources table in `docs/architecture.md` section 18 and
     `benchmarks/README.md` (explicitly mark values as measured on the server,
     including date/cores/versions);
   - `resources:` defaults in `workflow/rules/*.smk` / `config/config.yaml`
     if the evidence supports changing them (keep old defaults and explain the
     change in the commit/PR).  Never edit defaults without measurements.

## Resource defaults and overrides (documented, not yet measured)

Current fallback values (requested scheduling values, not measurements) live
in `benchmarks/resource_defaults.yaml`.  Summary of rule defaults:

| Rule(s) | Threads (config key) | `mem_mb` (config key) |
|---|---|---|
| `de` (legacy, per model) | `resources.de_threads` = 1 | `resources.de_mem_mb` = 12000 |
| `modern_de` (per model) | `resources.modern_de_threads` = 1 | `resources.modern_de_mem_mb` = 16000 |
| `enrichplot_viz` | 1 | `resources.enrichplot_mem_mb` = 12000 |
| `de_comparison` | 1 | `resources.de_comparison_mem_mb` = 4000 |
| `annotation_resources` | 1 | `resources.annotation_mem_mb` = 16000 |
| `annotation_coverage` | 1 | `resources.annotation_coverage_mem_mb` = 4000 |
| `qc` | 1 | `resources.qc_mem_mb` = 4000 |
| `time_course` (opt-in trajectories) | 1 | `resources.time_course_mem_mb` = 8000 |
| `cross_model` | 1 | `resources.cross_model_mem_mb` = 8000 |
| `wgcna` | `resources.wgcna_threads` = 4 | `resources.wgcna_mem_mb` = 32000 |
| `report`, `summary_report` (Quarto) | 1 | `resources.report_mem_mb` = 8000 |
| `dashboard` (offline HTML) | 1 | `resources.dashboard_mem_mb` = 2000 |
| legacy model steps (`heatmaps`, `indetails`, `enrichment`, `topgo_enrichment`, `kegg_viz`, `profile`, `summaries`) | 1 | `resources.step_mem_mb` = 12000 |
| `prepare` | 1 | `resources.prepare_mem_mb` = 16000 |
| `run_manifest` | 1 | `resources.run_manifest_mem_mb` = 500 |
| `report_params`, `summary_report_params`, `analysis_plan` | 1 | 200 |
| `wikipathways_gmt` | 1 | 2000 |
| `benchmark_summary` | 1 | 500 |

`resources.mem_mb` is deprecated and unused (issue #34): new
`config/config.yaml` / converter output omit it; old configs that still set it
remain schema-valid with `deprecated: true` and emit the
`resources_mem_mb_deprecated` validation warning. No current rule consumes that
key (rules read the specific keys above), so it does not constrain scheduling.
Use the specific keys instead of `mem_mb`; calibration evidence for retaining
these conservative defaults is in
`docs/validation/representative_workload_summary.md` and
`benchmarks/resource_defaults.yaml` (`calibration` block).

### Thread limits and user overrides

- Rule `threads:` values are **upper limits per job** as declared in rules
  (`de_threads`, `modern_de_threads`, `wgcna_threads`; all other rules use 1).
  The actual parallelism is controlled by Snakemake `--cores N` and, if used,
  `--jobs`/cluster scheduler limits.  `wgcna_threads: 4` only has an effect
  when `--cores >= 4` (and `step_wgcna.R` receives `--threads`).
- Override resources without editing tracked config via a YAML override file
  merged by `--configfile` / `--configfiles` (Snakemake merges over base
  `config/config.yaml`; resource-only overrides keep consistency checks):

```yaml
# config/local/resources-replicated.yaml (example, not committed)
resources:
  modern_de_threads: 2
  modern_de_mem_mb: 24000
  enrichplot_mem_mb: 12000
```

```bash
snakemake all --cores 4 --configfile config/local/resources-replicated.yaml
```

`--config key=value` подходит для скалярных ключей верхнего уровня; для
вложенного `resources:` используйте YAML-файл через `--configfile`
(несколько файлов можно передать повторно; они сливаются поверх базового
`config/config.yaml`).

- Validate overrides before a long run:

```bash
python bin/check_config.py config/config.yaml \
  --configfile config/local/resources-replicated.yaml
```

- Presets are intentionally **not** baked into the repository until measured
  profiles exist.  After measurements, record recommended per-workload
  override files under `config/presets/` (or exercise them from
  `benchmarks/baselines/measured_baseline.yaml`) and document them in
  `docs/architecture.md`.

## Offline report scaling benchmark (issue #53)

`benchmarks/offline_reports_benchmark.py` generates a deterministic synthetic
multi-model study and benchmarks offline report generation (dashboard inline
and split-file, gene lookup inline and split-file, compare export, per-model
de_excel) plus browser-equivalent payload decode/parse (Python gzip+JSON and
Node/V8/zlib when `node` is on PATH).  Measurements include elapsed time,
peak traced memory, peak RSS (when available), output file sizes, explicit
caps/truncation and any missing-tool statuses (`unavailable`/`None` are never
replaced with fabricated numbers).

```bash
python benchmarks/offline_reports_benchmark.py run \
  --profile smoke --split-files --out-dir /tmp/rtrans_offline_bench
python benchmarks/offline_reports_benchmark.py run \
  --profile scaled --models 24 --genes 500 --samples 6 --split-files \
  --out-dir /tmp/rtrans_offline_bench_scaled
```

Outputs in `--out-dir`: `offline_reports_benchmark.tsv`,
`offline_reports_benchmark.json` and
`offline_reports_benchmark.manifest.json` (`files`/`file_sizes`/`status`/
`settings`/`issues`).  Recommended caps and the optional split-file/export mode
are documented in README (section «Масштабирование офлайн-отчётов») and
`docs/architecture.md` section 44.  Regression: `tests/test_offline_reports_benchmark.py`.
