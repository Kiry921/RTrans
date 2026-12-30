# Correlation-aware gene-set tests (`camera`, `fry`, `roast`, `kegga`, `goana`)

**Status:** opt-in (issue #77). These features are registered in
`modern_de.features`, but are never enabled implicitly when
`modern_de.features` is omitted; add them explicitly to the list. They run in
the existing `modern_de_genesets` stage and remain separate from the default
`fgsea`, `GSVA` and `ssGSEA` outputs.

Related documents: [methods and limitations](methods_and_limitations.md) ·
[configuration reference](configuration_reference.md) ·
[developer architecture](developer_architecture.md).

## Configuration

```yaml
modern_de:
  features:
    - deseq2
    - limma_voom
    - limma_trend
    - fgsea
    - camera
    - fry
    - roast
    - kegga
    - goana
    - plots
  gene_sets: [H]
```

`camera`, `fry` and `roast` use the configured `modern_de.gene_sets`
collections (MSigDB for `msigdb: true` animals or organism-profile/custom
TERM2GENE collections). `kegga` and `goana` do not use `gene_sets`; they use
an applicable organism KEGG/OrgDb mapping and the declared inferential DE
table. `python bin/gen_config_reference.py --check` and
`python bin/check_config.py config/config.yaml` validate the schema enum.

## Shared DGEList and tested effect

The `modern_de_genesets` stage builds **one** TMM-normalized `DGEList` per
model when at least one of `camera`/`fry`/`roast` is requested (and the model is
not in two-sample descriptive log2FC-only mode):

1. counts are the validated `counts_nz` matrix restricted to the active design
   samples (`rownames(meta2)`);
2. library sizes are normalized with `edgeR::normLibSizes(method = "TMM")`
   when available, with a guarded `edgeR::calcNormFactors(method = "TMM")`
   fallback for older edgeR versions (the actually used API is recorded in
   `geneset_settings.dge_list.normalization_api`);
3. dispersions are estimated once with `edgeR::estimateDisp(y, design)` for the
   edgeR DGEList test methods;
4. the active design matrix and the active tested effect are used exactly as in
   the DE stage: factor contrast (`contrast_vec`), explicit coefficient
   (`coef_col`, including interaction terms) or the single unambiguous
   coefficient. The effect vector and effect metadata are recorded in the
   manifest.

Singular/rank-deficient designs, designs without residual degrees of freedom,
missing active samples, or a non-estimable tested effect are **not** run
silently: the stage records explicit `skipped (...)` collection statuses and
reasons, sets `geneset_settings` status/reason, and writes no result table for
the affected analysis. Two-sample descriptive models skip all five opt-in
features with `skipped (two-sample log2FC-only mode)`.

## Methods

### `camera`

- Competitive gene-set test (`edgeR::camera.DGEList` from limma/edgeR) using
  the same active design/contrast as DE and the z-scored null-model residuals.
- Inter-gene correlation is estimated per set (`inter.gene.cor = NA`) and the
  estimated correlation is exported as the per-set `statistic`/`effect`;
  `use.ranks = FALSE`, `allow.neg.cor = FALSE`, `sort = FALSE`.
- Output: `camera_<collection>.tsv`.
- `direction` is `Up`/`Down`/`Mixed`/`NA`; `pvalue`/`padj` are limma's
  two-sided competitive p-value and BH FDR.

### `fry`

- Fast rotation-based competitive gene-set test (`edgeR::fry.DGEList`) using
  the same DGEList/design/contrast. `set.seed(42)` is applied and the seed is
  recorded in tables and manifest; output sorting is `directional`.
- limma `fry` returns p-values/direction (and mixed-direction p-values) but no
  per-set effect statistic; `statistic`/`effect` are therefore explicit `NA`
  with `statistic_type = "not_returned_by_limma_fry"` rather than invented.
- Output: `fry_<collection>.tsv`; includes `pvalue`/`padj`,
  `pvalue_mixed`/`padj_mixed` and `direction`.

### `roast`

- Self-contained rotation gene-set test (`edgeR::roast.DGEList` /
  `limma::roast`) with a deterministic seed (`42`), `nrot = 1999` and
  `set.statistic = "mean"` (recorded in every row and in the manifest).
- Output: `roast_<collection>.tsv`; includes `prop_up`, `prop_down`,
  `direction`, `pvalue`/`padj`, `pvalue_mixed`/`padj_mixed` and `nrot`.
- **Caveats:** `roast` tests a self-contained hypothesis on the tested set and
  is not equivalent to gene-sampling GSEA/fgsea. Its p-value resolution is
  bounded by `nrot` (minimum non-zero permutation p-value ~ `1/(nrot + 1)`),
  results depend on the rotation count and on inter-gene correlation, and the
  method can be slow for many large collections. Prefer `camera`/`fry` for
  large competitive scans and report `nrot`.

### Set-size filtering

All `camera`/`fry`/`roast` collections are mapped to the tested count universe
before testing. Explicit limits are applied: minimum set size 5 for cached
organism/custom collections and 15 for MSigDB or `go*` collections; maximum
500 genes (`minsize`/`maxsize` recorded in `geneset_settings` and collection
status rows). Sets smaller than the minimum, larger than the maximum, or empty
after mapping are excluded; the numbers excluded and the number of collection
genes missing from the tested universe are recorded (`n_below_min`,
`n_above_max`, `n_genes_missing`). Tables keep both `n_genes` (mapped tested
genes used) and `set_size` (raw collection set size).

### `kegga`

- ORA-like over-representation test via `limma::kegga` (the edgeR/limma
  `kegga` API). It is **only** applicable when the organism profile provides a
  usable KEGG source and the annotation has valid IDs:
  - first, an organism-specific cached `kegg` TERM2GENE collection
    (`resources/annotation_cache/<code>/sets/kegg.tsv.gz`) is used when it
    overlaps the tested universe (explicit count gene IDs, release/source from
    `annotation.manifest.json`);
  - otherwise, if `organism$kegg.code` is configured with `mode: rest` and
    `ann` maps tested genes to Entrez IDs, KEGG REST mappings are fetched with
    `limma::getGeneKEGGLinks`/`limma::getKEGGPathwayNames` for that
    `species.KEGG` code and passed explicitly to `limma::kegga` with
    `restrict.universe = TRUE`.
- If no organism KEGG source/species mapping, no Entrez IDs, or required
  packages are available, the stage records
  `skipped (not applicable: ...)`; it never defaults to human (`Hs`) or any
  other species. KEGG REST failures are recorded as explicit skipped statuses
  with the error reason.
- Output: `kegga_<contrast>.tsv`.

### `goana`

- ORA-like over-representation test via `limma::goana`. It is only applicable
  when `ann` maps tested genes to Entrez IDs and the organism has a supported
  Entrez OrgDb mapping (`org.<Sp>.eg.db`, e.g. `org.Hs.eg.db`, `org.Mm.eg.db`,
  `org.Rn.eg.db`, `org.Dm.eg.db`, `org.Pt.eg.db`) plus `GO.db` and
  `AnnotationDbi` installed. Organisms whose profile uses a non-`org.*.eg.db`
  package (for example `org.At.tair.db`, `org.Sc.sgd.db`) or a custom profile
  get `skipped (not applicable: ...)`, never a silent human fallback.
- Output: `goana_<contrast>.tsv`.

### DE table selection and ORA assumptions

`kegga` and `goana` use inferential DE statistics from a declared DE table
chosen deterministically in this order: edgeR QL > DESeq2 > limma-voom >
limma-trend. The table, method and statistic column are recorded in the
tables and `geneset_settings`; undeclared/missing tables or missing required
columns yield explicit skips. A gene is classified as `Up`/`Down` at
`padj/FDR < 0.05` with the sign of its log2 fold change (the threshold is
recorded in every row and in the manifest). If no DE gene passes the threshold,
`kegga`/`goana` are skipped with an explicit reason instead of writing an
all-p<1 table.

**Important:** `kegga` and `goana` are thresholded hypergeometric
over-representation tests (ORA-like). They ignore effect sizes, assume gene
independence and test enrichment of a selected DE list against a chosen
universe; they are **not** equivalent to `fgsea`/`camera`/`fry` and cannot be
compared numerically to them as if they were the same test.

## Formulas and interpretation summary

- **`camera` (competitive):** per-gene moderated statistics are compared for a
  set of `m` genes against the rest of the universe of `G` genes. The variance
  inflation factor for set correlation `r` is `VIF = 1 + (m - 1) * r`; with
  `inter.gene.cor = NA` the correlation is estimated from the set residuals
  (reported per set as `statistic`/`effect`), and with `allow.neg.cor = FALSE`
  the test uses `vif = max(1, VIF)`. Correct null calibration requires
  independent samples, a valid design/contrast and enough residual degrees of
  freedom; set-level correlations can be unstable for very small sets.
- **`fry` (competitive, rotation-based):** uses the same linear-model effects
  as `camera` and estimates p-values by rotating residual effects across genes
  (competitive null, accounting for inter-gene correlation); the returned
  `Direction` is the sign of the set's moderated mean effect and
  `PValue.Mixed` ignores direction. No per-set effect statistic is returned by
  `limma::fry`.
- **`roast` (self-contained, rotation-based):** tests whether the genes in the
  set are differentially expressed using `nrot` rotations; the minimum
  achievable non-zero p-value is approximately `1/(nrot + 1)`, and `PropUp` /
  `PropDown` summarize the rotation direction proportions. It is not a
  gene-sampling GSEA statistic and does not test the same null as `camera` or
  `fry`.
- **`kegga`/`goana` (ORA-like):** after thresholding the selected DE table at
  `FDR/padj < 0.05`, the probability of observing at least `k` DE genes in a
  term of size `N` from a universe of `N_universe` genes with `n_DE` DE genes
  is computed by a hypergeometric tail probability (`limma::kegga`/`goana`
  `P.DE`, `P.Up`, `P.Down`; BH-adjusted to `FDR`/`FDR.Up`/`FDR.Down`).
  Threshold choice, gene-ID mapping completeness, universe definition and
  annotation coverage all affect results; results are not effect-size aware and
  multiple testing is performed within the returned term table.

## Harmonized output columns

Correlation-aware tables (`camera_<collection>.tsv`, `fry_<collection>.tsv`,
`roast_<collection>.tsv`) share these columns:

`method`, `collection`, `collection_source`, `collection_version`, `set_id`,
`term`, `term_name`, `contrast`, `factor`, `numerator`, `denominator`,
`effect_description`, `effect_type`, `n_genes`, `set_size`, `direction`,
`statistic`, `effect`, `statistic_type`, `pvalue`, `padj`, `pvalue_mixed`,
`padj_mixed`, `prop_up`, `prop_down`, `rotation_seed`, `nrot`, `status`,
`reason`.

ORA-like tables (`kegga_<contrast>.tsv`, `goana_<contrast>.tsv`) share:

`method`, `collection`, `collection_source`, `collection_version`, `set_id`,
`term`, `term_name`, `ontology`, `contrast`, `factor`, `numerator`,
`denominator`, `effect_description`, `effect_type`, `de_method`, `de_table`,
`de_statistic_column`, `de_statistic_type`, `fdr_threshold`, `set_size`,
`n_genes`, `overlap`, `de_count`, `de_up`, `de_down`, `direction`,
`statistic`, `effect`, `statistic_type`, `pvalue`, `padj`, `pvalue_up`,
`pvalue_down`, `padj_up`, `padj_down`, `gene_ids`, `genes`, `status`,
`reason`, plus conventional aliases `ID`, `Term`, `ONTOLOGY`, `N`, `DE`, `Up`,
`Down`, `P.DE`, `P.Up`, `P.Down`, `FDR`, `FDR.Up`, `FDR.Down` (p-values are
limma `P.DE`/`P.Up`/`P.Down`; `FDR*` are BH-adjusted within the output table).
`gene_ids`/`genes` are the DE genes per term (Entrez or explicit count IDs and
available annotation symbols).

## Manifests and provenance

- Stage and final manifests list every new table in `files`/`file_sizes` and
  keep the outputs separate from `fgsea`/`gsva`/`ssgsea`.
- `collections` rows are emitted for each requested analysis/collection
  (`camera`, `fry`, `roast`, `kegga`, `goana`) with `status` (`ok`,
  `skipped (...)`), counts, source/version, size-filter counts and reasons.
- `geneset_settings` (stage manifest, final `modern_de.manifest.json`) records
  per-analysis status/reason, effect/contrast metadata, DGEList normalization
  API/dispersion, `camera` inter-gene correlation/rank settings, `fry` seed,
  `roast` seed/`nrot`/statistic, ORA DE-selection order/table/statistic/FDR
  threshold/applicability source, set-size limits and package versions
  (`limma`, `edgeR`, `fgsea`, `GSVA`, `msigdbr`, `GO.db`, `AnnotationDbi`,
  `KEGGREST`).
- `modern_de_genesets` transactionally owns all `camera_*.tsv`,
  `fry_*.tsv`, `roast_*.tsv`, `kegga_*.tsv` and `goana_*.tsv` tables, so stale
  files are removed on rerun and failed runs preserve the previous canonical
  outputs.
- Publication facts surface skipped/not-applicable collection statuses through
  the existing `geneset_collection_status`/`geneset_collection_fallback`
  records, and credit successful `camera`/`fry`/`roast`/`kegga`/`goana`
  methods from actually present files/collections (plus `GO.db`, `AnnotationDbi`
  and the OrgDb package for `goana`).

## Tests

- Lightweight R tests (r-tests dependency set, no Bioconductor):
  `tests/test_correlation_genesets.R` — size filters, missing genes, effect/
  contrast metadata, singular design rejection, ORA DE selection order and
  column harmonization, applicability decisions and two-sample explicit skips.
- Bioconductor integration: `tests/test_correlation_genesets_bioc.R` — real
  `camera`/`fry`/`roast` on deterministic counts (factor contrast, coefficient,
  interaction, small/missing sets, determinism, singular design), applicable
  cached `kegga` and `goana` (when `org.Hs.eg.db`/`GO.db` are installed), an
  optional KEGG REST smoke test (`RTRANS_TEST_KEGG_REST=1`) and a
  non-applicable organism explicit-skip check.
- Python wiring/schema/registry tests: `tests/test_correlation_genesets.py`.

Run on a server/R environment with the Bioconductor packages, for example:

```bash
Rscript tests/test_correlation_genesets.R
Rscript tests/test_correlation_genesets_bioc.R
python -m unittest tests.test_correlation_genesets -v
```
