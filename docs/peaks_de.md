# Peak-level differential expression and peak-to-gene aggregation (`peaks_de`, issue #89)

Status: **opt-in** (priority P3). `steps.peaks_de` defaults to `false` and an
absent `peaks_de:` block leaves the default RNA-seq workflow, manifests and
outputs unchanged. When enabled, all outputs are isolated under
`results/peaks_de/`; no default counts, models or modern_de outputs are
modified.

`peaks_de` is a standalone extension for ATAC/ChIP-like peak abundance tables:
it validates a peak abundance table and genome GTF, maps peaks to genes with
explicit promoter/gene-body/strand overlap rules, runs peak-level differential
expression with configured samples/design/contrast, aggregates multiple peaks
per gene deterministically, and writes enrichment input tables for `by_peaks`
and `by_genes` cuts with mapping/direction consistency recorded in manifests.

## Configuration

Minimal example (`config/config.yaml`):

```yaml
steps:
  peaks_de: true
peaks_de:
  peak_table: examples/peaks/peaks.tsv
  gtf: resources/annotation_cache/hsa/genome.gtf
  peak_format: auto
  coordinate_system: one_based
  overlap_mode: promoter_or_gene_body
  promoter_upstream: 2000
  promoter_downstream: 500
  strand_rule: ignore
  multi_gene_peak: assign_all
  chromosome_mode: normalize
  aggregation: most_significant
  enrichment_cut: by_genes
  enrichment_padj_threshold: 0.05
  enrichment_lfc_threshold: 1.0
  de_engine: r_bioc
  de_methods: [limma_voom, edger_ql]
  # models: [m1c_vs_m1b]        # optional references or explicit model objects
  # sample_columns: [s1, s2, s3] # optional explicit sample columns
```

`peaks_de.enabled` is accepted as a convenience switch; explicit
`steps.peaks_de` is authoritative. Enabling the step requires an explicit
`peaks_de:` block with `peak_table` and `gtf`; the plan marks the step
`not_configured` otherwise. Invalid option values, unknown keys, unknown model
references and missing tables are rejected by config validation with
actionable errors.

Models: by default `peaks_de` reuses the configured top-level `models:` and the
configured sample sheet (`samples:`). `peaks_de.models` may instead list
references to configured model slugs/names and/or explicit model objects with
the same fields as top-level models (`name`, `slug`, `formula`, `coefficient`,
`contrast`, `reference_levels`, `paired`).

## Peak abundance table formats

Accepted formats: TSV (default for `.tsv`/`.tab`/`.txt`) or CSV (`.csv`);
delimiters are tab/comma with a header row. Sample values must be finite,
non-negative numbers; missing/NA/NaN/negative/non-numeric values are errors
listing row, peak ID and sample column (no silent zero-fill or NA handling).
Non-integer abundance values are accepted as abundance and counted in the
manifest/warning (`peaks_non_integer_values`), but `deseq2` peak DE explicitly
requires integer counts.

Coordinate input modes (`peak_format: auto` detects explicit coordinate
columns first):

1. **Coordinate columns**: chromosome/start/end columns with optional peak ID
   and strand columns. Recognized case-insensitive aliases:
   - peak ID: `peak_id`, `peak`, `id`, `name`, `region`, `peakid`
   - chromosome: `chr`, `chrom`, `chromosome`, `seqname`, `contig`, `seqid`
   - start: `start`, `peak_start`, `chromstart`, `chrom_start`
   - end: `end`, `peak_end`, `chromend`, `chrom_end`
   - strand: `strand`, `peak_strand` (`+`, `-`, `.`; missing/NA means `.`)
   When no peak ID column is present, the canonical ID
   `chrom:start-end[:strand]` is generated.
2. **Peak IDs carrying coordinates** (`peak_format: id_coordinates` or auto
   when no coordinate columns exist). Supported ID forms:
   - `chrom:start-end` with optional trailing `:strand`, `(+/-)` or `+/-`
   - `chrom_start_end` with optional trailing `_strand` (contigs may contain
     underscores; the final numeric/strand tokens are parsed as coordinates)

Every peak ID must be unique and parseable; duplicate/invalid IDs and invalid
coordinates are errors with row and offending ID.

`coordinate_system` documents the input convention:
- `one_based` (default): 1-based closed intervals (`start >= 1`, `end >= start`)
- `bed`: 0-based half-open intervals (`start >= 0`, `end > start`) converted to
  internal 1-based closed coordinates (`start_1 = start + 1`, `end_1 = end`)

Sample columns: by default all columns that are not recognized peak metadata
columns are sample columns; `sample_columns` may explicitly select and order
them. Columns not present in the configured sample sheet produce an explicit
warning (`sample_columns_not_in_sample_sheet`); per-model sample selection uses
the configured sample sheet and missing sample columns fail that model with an
explicit reason.

## GTF annotation assumptions

The GTF is parsed as tab-separated 9-column records (comments/blank lines
skipped). Only rows whose feature type equals `gtf_feature` (default `gene`)
are used; `gene_id` (required) and `gene_name` (defaults to `gene_id`) are
read from `key "value"` attributes. Rows lacking `gene_id` or with malformed
coordinates are counted and warned about; if no usable feature remains the
step fails with an actionable error naming the observed feature types. When a
non-`gene` feature such as `transcript`/`exon` is selected, intervals are
merged per `(gene_id, contig, strand)` (min start, max end) and the merged
feature count is recorded. The GTF SHA-256, gene/interval counts and invalid
row counts are recorded in the manifest.

## Chromosome naming normalization and mismatches

`chromosome_mode: normalize` (default) prefers exact GTF contig names first,
then falls back to a documented normalization only when it resolves to a
single GTF contig:

- strip a leading `chr` (case-insensitive), uppercase;
- unify `M` and `MT` as `MT`;
- strip leading zeros from purely numeric contigs (`chr01` -> `1`).

Normalized matches are counted and the raw -> GTF mapping is recorded in the
manifest/warning (`chromosome_normalized`). If multiple GTF contigs normalize
to the same name, normalized matching is refused for that chromosome
(`gtf_ambiguous_normalized_chromosomes`) and only exact matches are used.
Peaks on chromosomes absent from the GTF are reported as unmapped with reason
`chromosome_not_in_gtf`; with `chromosome_mode: strict` only exact matches are
allowed and near-mismatches are reported as `chromosome_mismatch` (never
silently renamed).

## Peak-to-gene overlap rules

All internal coordinates are 1-based closed. Gene body overlap requires
`peak_start <= gene_end and peak_end >= gene_start`. Promoter windows use the
strand-aware TSS:

- gene `+`: TSS = `gene_start`; promoter = `[TSS - promoter_upstream, TSS + promoter_downstream]`
- gene `-`: TSS = `gene_end`; promoter = `[TSS - promoter_downstream, TSS + promoter_upstream]`
- gene `.` (unstranded GTF): TSS = `gene_start` with the `+` convention
  (recorded warning `gtf_unstranded_genes`); window start is clamped to 1.

`overlap_mode` selects the mapping rule: `promoter`, `gene_body` or
`promoter_or_gene_body` (default). For each mapped peak-gene pair the mapping
table records `overlap_type` (`promoter`, `gene_body`,
`promoter_and_gene_body`), promoter window coordinates, `overlap_bp`,
`overlap_fraction_peak`, containment flags (`nested_peak_in_gene`,
`nested_gene_in_peak`, `partial_overlap`), and `antisense` (peak and gene have
known opposite strands). Nested/partial overlaps are reported, not collapsed.

`strand_rule`:
- `ignore` (default): map regardless of strand; antisense pairs are flagged and
  counted (`peaks_antisense`);
- `match`: require known equal peak/gene strands; unstranded peaks/genes and
  antisense overlaps are excluded and reported as unmapped;
- `opposite`: require known opposite strands; same-strand matches are excluded.

Multiple candidate genes per peak (`multi_gene_peak`):
- `assign_all` (default): the peak is assigned to every overlapping candidate
  gene; every pair is listed in `results/peaks_de/multi_mapping_peaks.tsv`,
  `multi_gene_peak=1` is flagged in the mapping table, and shared peaks are
  counted/warned (`peaks_multi_gene`);
- `exclude`: the peak is reported as unmapped with reason
  `multi_gene_excluded` and all candidate pairs remain listed in
  `multi_mapping_peaks.tsv` with `assigned=0`.

Peak-peak overlaps (overlapping, nested or identical intervals on the same
contig) are detected deterministically and reported in
`results/peaks_de/overlapping_peaks.tsv` with `relation`
(`identical`/`nested`/`partial`), `overlap_bp`, and per-peak
`overlaps_other_peaks` counts. Unmapped peaks are never dropped silently: they
are listed in `results/peaks_de/unmapped_peaks.tsv` with a mapping reason and
counted in the manifest.

## Peak-level differential expression

Samples and design reuse the configured sample sheet and model specification
(`formula`, `coefficient`, `contrast`, `reference_levels`, `paired`), following
the same design rules as `modern_de`: complete predictor rows, factor/numeric
predictor typing, reference levels, rank/estimability checks and paired
subject fixed effects. Model-level failures (missing samples, rank-deficient
design, ambiguous effect) are recorded as explicit model statuses, never
silently replaced.

### `de_engine: r_bioc` (default)

Calls `workflow/scripts/step_peaks_de_de.R` through `Rscript` (resolved from
`peaks_de.rscript`, `$RSCRIPT` or `PATH`). Supported methods:

- `limma_voom`: TMM normalization (`edgeR::normLibSizes`, guarded explicit
  record when the older `calcNormFactors` compatibility path is used), voom,
  `lmFit`, contrast/coefficient fit, `eBayes(robust=TRUE)`;
- `edger_ql`: TMM normalization, `estimateDisp(robust=TRUE)`,
  `glmQLFit(robust=TRUE, legacy=FALSE)`, `glmQLFTest`, BH `topTags`;
- `deseq2` (optional, integer counts only): `DESeqDataSetFromMatrix`,
  `DESeq`, `results` with explicit contrast/coefficient; DESeq2 MLE
  (unshrunken) log2FC is recorded explicitly (`shrinkage: none (MLE)`).

Package versions, per-method statuses and design metadata are written to
`results/peaks_de/models/<slug>/peak_de_run_info.json`-equivalent model
manifest fields. If `Rscript` or a required package is unavailable, or a
method fails, the failure is recorded explicitly in the manifest/status with no
silent fallback to another method or engine. Peak DE tables contain `peak_id`,
coordinates, `baseMean`, `log2FoldChange`, `lfcSE`, `stat`, `pvalue`, `padj`,
`method`, `method_label`, `method_version`.

### `de_engine: local_welch` (documented local/test engine)

An explicitly selected deterministic engine for local tests and P3 smoke
checks; it is never chosen silently. It supports only single-factor two-group
models (derived model name or `~ factor` formula, optional
`contrast: {factor, numerator, denominator}`), requires at least two samples
per group, normalizes by library size on the model samples, computes
`log2(CPM + 1)` and a two-sided Welch t-test per peak with BH adjustment.
Multi-predictor/continuous designs are rejected with an actionable error
suggesting `de_engine: r_bioc`. Choosing `local_welch` with `de_methods` set is
a validation error.

## Multiple-peaks-per-gene aggregation

Aggregation is deterministic and computed per model and method using the
mapped peaks. Outputs: `gene_aggregated_<method>.tsv` plus separate up/down
subsets `gene_aggregated_<method>_up.tsv` and
`gene_aggregated_<method>_down.tsv`. Per-gene columns include `n_peaks`,
`n_peaks_with_de`, `n_peaks_up`, `n_peaks_down`, `n_peaks_zero`,
`n_peaks_nonfinite`, `up_down_conflict` (both up and down peaks present),
`selected_peak_id`, aggregated `log2FoldChange`/`pvalue`/`padj`/`stat`,
`baseMean`, `direction` (`up`/`down`/`neutral`/`na`), the policy and the exact
tie rule string.

Policies:

- `most_significant` (default): select the peak with smallest `padj` (NA
  last), then smallest `pvalue`, then largest `|log2FoldChange|`, then
  lexicographically smallest `peak_id`;
- `max_abs_logfc`: select the peak with largest `|log2FoldChange|` (NA last),
  then smallest `padj`, then smallest `pvalue`, then lexicographically smallest
  `peak_id`;
- `average_logfc`: unweighted arithmetic mean of finite peak `log2FoldChange`
  values (non-finite peaks are counted explicitly in
  `n_peaks_nonfinite`); no gene-level p-value/statistic is invented
  (`pvalue`/`padj`/`stat` are NA and an explicit informational warning
  `aggregation_average_no_pvalues` is recorded). `baseMean` is the mean of
  finite peak `baseMean` values.

Up/down summaries are recorded both per gene (`n_peaks_up`/`n_peaks_down`/
`up_down_conflict`/`direction`) and per model/method in the model manifest
(`aggregation_summaries`) and summary table, so conflicting directions within a
gene are never hidden.

## Enrichment inputs (`by_peaks` vs `by_genes`)

Using the configured primary peak DE method (first requested method by default
for `r_bioc`, `local_welch` for the local engine), thresholds
`enrichment_padj_threshold` (default 0.05) and `enrichment_lfc_threshold`
(default 1.0), each model writes:

- `enrichment_input_by_peaks.tsv`: significant peak-level rows (`padj <=
  threshold` and `|log2FoldChange| >= threshold`, direction `up` when
  `log2FoldChange >= threshold`, `down` when `<= -threshold`) with
  `mapped_gene_ids` listing mapped genes;
- `enrichment_input_by_genes.tsv`: significant aggregated gene rows from the
  configured aggregation policy;
- `enrichment_input.tsv` (selected `enrichment_cut`) plus
  `enrichment_input_up.tsv` and `enrichment_input_down.tsv`.

Both cuts are always written; the manifest records counts for both (total/up/
down), thresholds, cut mode, primary method, hashes, and diagnostic consistency
counts comparing mapped selected peaks with the aggregated gene-level
direction (`peak_gene_direction_agree`, `peak_gene_direction_conflict`,
`peak_gene_direction_missing_or_na`, `selected_peaks_unmapped_to_gene`). These
are explicit counts, not a claim that both cuts select the same feature space;
with `aggregation: average_logfc` the `by_genes` cut has no p-values and
selects no genes unless inferential p-values exist. Downstream KEGG/GO
enrichment consumes these manifest-declared tables; the module does not
silently substitute one cut for the other.

## Outputs and manifests

All outputs live under `results/peaks_de/`:

- `peaks_de.manifest.json` and `peaks_de_summary.tsv`
- `peak_gene_mapping.tsv`, `unmapped_peaks.tsv`, `multi_mapping_peaks.tsv`,
  `overlapping_peaks.tsv`
- `models/<slug>/peak_de_<method>.tsv`,
  `models/<slug>/gene_aggregated_<method>.tsv` (+ `_up`/`_down`),
  `models/<slug>/enrichment_input*.tsv`,
  `models/<slug>/peaks_de_model.manifest.json`

The top-level manifest records status/status_detail, engine/methods/parameters,
aggregation tie rules, inputs with SHA-256 (peak table, GTF, samples), mapping
counts (mapped/unmapped/multi-gene/overlaps/antisense/nested, chromosome
normalization/mismatch counts, unmapped reasons), model summaries, file lists,
sizes and SHA-256 checksums, warnings and the interpretation caveat.
`bin/check_results.py`, `run_manifest.json` and the offline `overview`
(`results/index.html`) discover the step through the analysis plan, manifest
warnings and summary table when enabled; disabled/absent config produces none
of these outputs.

## Running and verification

```bash
python bin/check_config.py config/config.yaml
snakemake peaks_de_all --cores 1
python bin/check_results.py --config config/config.yaml
```

Python tests: `tests/test_peaks_de.py`. R engine tests: `tests/test_peaks_de.R`
(Bioconductor methods run when limma/edgeR/DESeq2 are installed; the R test
also covers parser/design helpers that need only standard test dependencies).

## Limitations for comparative peak analyses

- Peaks are not called, merged or re-quantified by this module: input peak
  definitions, coordinate conventions and filters must be identical/compatible
  across comparative datasets. Comparing differential peaks called separately
  per condition is not a valid replacement for a common peak set.
- Mapping depends entirely on the supplied GTF and documented promoter/strand
  assumptions; unstranded genes use the `+` TSS convention with a warning.
- Overlapping/nested peaks and multi-gene assignments can count the same
  genomic signal for multiple genes; they are reported explicitly, and
  aggregation policies are deterministic summaries, not formal gene-level
  hypothesis tests (especially `average_logfc`, which has no p-values).
- Peak-level p-values come from the stated engine/method; gene-level p-values
  are those of the selected peak for `most_significant`/`max_abs_logfc`
  policies and are intentionally absent for `average_logfc`.
- `local_welch` is a documented local/test engine limited to two-group designs;
  production comparative analyses should use `de_engine: r_bioc` with recorded
  versions. `deseq2` requires integer counts; `limma_voom`/`edger_ql` accept
  non-negative numeric abundances.
- Enrichment cut consistency counts are diagnostics; `by_peaks` and `by_genes`
  select different feature spaces (peaks vs genes) and must be interpreted with
  the recorded thresholds, mapping and multi-mapping counts.
