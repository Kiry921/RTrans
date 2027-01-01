# Advanced sample clustering (`advanced_clustering`)

Status: **opt-in** implemented workflow (issue #84). The step is controlled by
`steps.advanced_clustering` (default `false`) and requires an explicit
`advanced_clustering:` configuration block. Without that block the plan
reports skip reason `not_configured`; `steps.advanced_clustering: false`
reports `disabled_by_config`. Default `qc` and all DE inference steps are
unchanged and never run advanced clustering implicitly.

## When to use it

- Exploratory sample-level clustering with an explicit distance metric,
  software-chosen or manual top-variable gene count, clustering method and
  cluster count.
- You want **bootstrap branch support** (ordinary bootstrap probability, BP)
  as a measure of cluster stability under gene resampling.
- You want deterministic automatic parameter selection (gene count × method ×
  k grid scored by mean silhouette width) or an explicitly recorded manual
  override of `k` and/or `gene_count`.
- You want per-model / per-group MDS views and cluster assignments under
  `results/advanced_clustering/`.

Do **not** use this step as:

- a substitute for QC sample-level diagnostics (`qc` remains the canonical
  source for PCA/MDS/correlations/outlier flags);
- a statistical significance test: bootstrap branch support measures cluster
  stability, **not a p-value** (no p-values, no AU/multiscale p-values, no
  hypothesis testing);
- a clustering-based DE method: DE inference (`modern_de`) is not affected by
  this step and counts/expression/sample tables are never modified.

## Configuration

```yaml
steps:
  advanced_clustering: true
advanced_clustering:
  distance_metric: pearson          # pearson | spearman | euclidean | manhattan | canberra | maximum
  gene_counts: [500, 1000, 2000]    # top-variable genes grid (zero-variance genes excluded)
  methods: [ward.D2, average, complete]
  bootstrap_replicates: 100
  seed: 1
  threads: 1
  min_cluster_size: 2
  k_range: [2, 6]
  k: null                           # manual k override (integer >= 2) or null
  gene_count: null                  # manual top-variable gene-count override or null
  override_reason: null             # rationale recorded with manual overrides
  min_samples: 4
  subsets:                          # optional per-model sample subsets
    - name: m1_control               # safe scope name (not 'global')
      model: m1                      # optional configured model slug
      column: Condition              # samples-table column filter
      values: [control]
    - name: m1_samples
      model: m1
      samples: [S01, S02, S03]      # or explicit sample IDs
```

`advanced_clustering:` with no keys (`{}`) is a valid block using all
defaults. `steps.advanced_clustering: true` without the block is a validation
error. Unknown keys, invalid metric/method names, invalid `gene_counts`,
`k_range`, `k`, `gene_count`, malformed subsets, duplicate subset names,
unknown model slugs, unknown explicit sample IDs and unknown subset columns
are rejected by `bin/check_config.py` and at Snakemake parse time.

### Supported metrics and methods

- `distance_metric`: `pearson` (default, `1 - Pearson correlation`),
  `spearman` (`1 - Spearman correlation`), `euclidean`, `manhattan`,
  `canberra`, `maximum`. Correlation distances are computed across the
  selected top-variable genes; a zero-variance sample profile makes
  correlation distance undefined and is reported explicitly.
- `methods`: any `stats::hclust` agglomeration method (`ward.D2`, `ward.D`,
  `single`, `complete`, `average`, `mcquitty`, `median`, `centroid`).
  Config order is preserved as the final tie-break.

### Top-variable genes and subsets

Expression is `log2(CPM + 1)` computed from validated raw counts with the same
`count_io.R` rules as `modern_de`/`qc` (fractional counts policy, merged sample
separator, direct-file precedence, strict gene-set checks). Counts and the
sample table are read-only.

For each scope (global all-samples scope and each configured subset), genes
are ranked by sample variance (descending) with `gene_id` as deterministic
tie-break. Zero-variance and non-finite-variance genes are excluded explicitly
(info diagnostics). A requested gene count above the number of variable genes
is capped explicitly and recorded (`gene_count_capped`).

Subsets are analyzed in configured order, in addition to `global`. A subset
uses either explicit `samples` (sample-table IDs) or a samples-table
`column` + `values` filter; an optional `model` slug associates the subset
with a configured model. Unknown explicit sample IDs / missing columns are
reported; subsets resolving to zero samples are recorded as skipped
(`empty_subset`).

## Automatic selection criterion

Candidates are evaluated over the grid `gene_counts` (or manual
`gene_count`) × `methods` × candidate `k` values from `k_range` (or manual
`k`). For every candidate the selected-metric distance matrix is computed and
hierarchical clustering is cut at `k`; candidates are scored by **mean
silhouette width** on the same distance matrix (silhouette is defined for any
distance matrix; singleton clusters get silhouette 0).

Deterministic selection and tie-breaks (documented in the manifest and
`advanced_clustering_methods.tsv`):

1. higher mean silhouette width (rounded to 12 decimals);
2. smaller `k`;
3. smaller effective (used) gene count;
4. smaller requested gene count;
5. earlier method in the configured `methods` order.

`min_cluster_size` invalidates automatic candidates with a smaller cluster.
If no automatic candidate satisfies `min_cluster_size`, the step falls back
explicitly to the best silhouette candidate ignoring the constraint and
records `selection_fallback: no_candidate_meets_min_cluster_size` as a
warning. Manual overrides (`k`, `gene_count`) restrict the grid to the
requested value(s), are recorded in the manifest (`selection_mode`,
`manual_k`, `manual_gene_count`, `override_reason`) and kept even when
`min_cluster_size` is violated (explicit warning). A validation warning is
emitted when a manual override has no `override_reason`.

`k` candidates are clamped explicitly to `k <= n_samples - 1`; a manual `k`
above that limit skips the scope with `invalid_k`.

## Bootstrap branch support (BP) — stability, not a p-value

For the selected gene count/metric/method, `bootstrap_replicates` bootstrap
samples of the selected genes are drawn with replacement (nonparametric
bootstrap over features, pvclust-style). Each replicate recomputes the same
distance matrix and clustering, and for every original internal branch/clade
we record the fraction of **valid** bootstrap dendrograms containing the exact
same clade:

- `support_bp = support_count / support_valid_total` (0..1; Newick internal
  labels are rounded percentages).
- `bootstrap_replicates`: total requested; `bootstrap_replicates_valid` and
  `bootstrap_replicates_invalid` are recorded explicitly. Invalid replicates
  (non-finite/constant bootstrap distances, clustering errors) are excluded
  from the support denominator and counted in diagnostics; if zero replicates
  are valid, support is `NA` with an explicit warning (never fabricated).
- **Support measures cluster/branch stability under gene resampling. It is
  not a p-value, does not test a null hypothesis and must not be reported as
  statistical significance.** No AU/multiscale p-values are computed.

Determinism and threads: the manifest records `seed` and the exact per-
replicate seed schedule `set.seed(seed + (b - 1))` for replicate `b` in
`1..B`; results are aggregated in replicate index order. With `threads > 1`,
`parallel::mclapply` is used on Unix (each replicate still sets its own
fixed seed); on Windows/unsupported platforms execution falls back explicitly
to serial and records `parallel_backend` / `threads_used`. Replicate results
are identical across fixed-seed reruns and across `threads` values.

Dependencies: the implementation uses base R (`stats`, `grDevices`,
`parallel`) plus existing step IO packages (`jsonlite`, `data.table`,
`base64enc`, `yaml`); **no new R packages are required**. Optional packages
`pvclust`, `dendextend` and `ggplot2` are not used and not required; their
availability/version is recorded in the manifest (no silent fallback).

## Outputs (`results/advanced_clustering/`)

Top-level files (always written, including skipped scopes):

- `advanced_clustering.manifest.json` — status, resolved parameters, seed,
  per-replicate seed schedule, R/package versions, optional package
  availability, input provenance/counts validation, per-scope selected
  parameters/criterion/fallback/files/warnings, diagnostics.
- `advanced_clustering.html` — standalone offline report (no scripts/external
  assets) with summary, branch support, assignments, MDS coordinates,
  methods, diagnostics.
- `advanced_clustering_summary.tsv` — one row per scope (`global` + subsets)
  with status/skip reason, sample/gene counts, selected gene count/method/k,
  mean silhouette, bootstrap valid/invalid counts and branch support summary.
- `advanced_clustering_methods.tsv` — method notes: selection criterion,
  tie-breaks, support definition/stability note, dependency policy, cost,
  limitations.
- `advanced_clustering_diagnostics.tsv` — explicit codes/severity/details
  (skipped scopes, zero-variance genes excluded, gene-count caps, fallbacks,
  invalid replicates, MDS notes).

Per successfully analyzed scope (`global/` and `subsets/<name>/`):

- `candidates.tsv` — full candidate grid with `mean_silhouette`,
  `min_cluster_size_observed`, `n_clusters_observed`, `valid`,
  `invalid_reason`, `selected` and deterministic tie-break fields.
- `distance_matrix.tsv` — sample × sample distance matrix (selected gene
  count/metric).
- `dendrogram.rds` — R `dendrogram` object (bootstrap support attached to node
  attributes), `dendrogram.nwk` — Newick with rounded integer BP branch
  labels, `branches.tsv` — branch table (`node_id`, children, height, clade
  samples, `support_bp`, `support_count`, totals, root flag, `cluster_id_at_k`).
- `cluster_assignments.tsv` — sample, cluster, per-sample silhouette, cluster
  size, cluster clade support.
- `cluster_summary.tsv` — per-cluster size, support BP/count/total, member
  samples.
- `mds_coordinates.tsv` and `mds_plot.png` — classical MDS (2D
  `stats::cmdscale` on the selected distance matrix) with cluster labels; MDS
  failures/degenerate coordinates/plot-device failures are explicit warnings
  and do not fabricate coordinates/images.

## Edge cases and explicit states

Skipped scopes have no scope directory/artifacts; they appear as `skipped`
rows in the summary, diagnostics and manifest:

| Edge case | State |
| --- | --- |
| empty subset / no matching samples | skipped `empty_subset` |
| too few samples (`< min_samples` or `< 3`) | skipped `too_few_samples` |
| all genes zero-variance | skipped `no_variable_genes` |
| fewer than 2 variable genes | skipped `too_few_variable_genes` |
| zero-variance sample profile (correlation undefined) | skipped/candidate invalid `constant_sample_profile` |
| all sample profiles identical | skipped `no_variable_genes` with explicit `all_identical_samples` warning/detail (same input state: identical sample columns imply zero-variance genes) |
| constant distance matrix (all pairwise distances 0) | skipped `constant_distances` |
| non-finite/singular distance matrix | skipped `singular_distance_matrix` |
| manual `k > n_samples - 1` | skipped `invalid_k` |
| no valid automatic `k` for sample count | skipped `no_candidate_k` |
| `min_cluster_size` unsatisfiable automatically | explicit fallback + warning |
| bootstrap replicates all invalid | support `NA` + `bootstrap_no_valid_replicates` warning |
| degenerate MDS coordinates/failure | warning, no fabricated MDS files |
| zero-library sample | excluded explicitly with warning `zero_library_size_excluded` |

## Computational cost

Candidate selection costs
`O(Σ gene_counts × n_methods × n_k × n_samples²)` per scope; bootstrap support
costs `O(bootstrap_replicates × gene_count × n_samples²)` per analyzed scope
(global plus each configured subset). Cost grows with the number of scopes,
bootstrap replicates and selected gene count; reduce `bootstrap_replicates`,
`gene_counts` or subsets for large studies. `threads` parallelizes bootstrap
replicates on Unix without changing results.

## Commands

```bash
python bin/check_config.py config/config.yaml
snakemake -n --cores 1
snakemake advanced_clustering_all --cores 4
python bin/check_results.py --results results --config config/config.yaml
```

Full schema keys are documented in
[configuration_reference.md](configuration_reference.md); scientific status
and limitations are summarized in
[methods_and_limitations.md](methods_and_limitations.md#advanced-sample-clustering-advanced_clustering).
