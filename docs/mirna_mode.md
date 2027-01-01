# miRNA / small-RNA input mode (`input_type`, `mirna_mode`)

Status: **implemented** (issue #91). The canonical configuration keys are
`input_type: mrna|mirna` (explicit) and the George-compatible
`mirna_mode: auto|true|false` alias. Both keys are optional; when both are
omitted the deterministic auto detector runs over the configured count-matrix
feature IDs and defaults to historical mRNA behaviour for gene/transcript IDs.
Conflicting explicit values (for example `input_type: mrna` together with
`mirna_mode: true`) are rejected by `bin/check_config.py` and at Snakemake
parse time with an actionable validation error.

The purpose of this mode is to support small-RNA count matrices (mature
miRNAs, pre-miRNAs and pri-miRNAs) safely: incompatible mRNA annotation, GO/
pathway gene-set, orthology and gene-family assumptions are bypassed and
recorded as explicit `skipped` / `not_applicable` / `unavailable` statuses
instead of being fabricated or causing a crash. miRNA target prediction and
target-gene enrichment are **out of scope** (see below).

## Configuration

Minimal explicit mode:

```yaml
input_type: mirna          # mrna | mirna; omit for auto detection
mirna_mode: auto           # auto | true | false (YAML booleans accepted)
```

Equivalent explicit forms:

```yaml
input_type: mrna
```

```yaml
mirna_mode: false          # equivalent to input_type: mrna
```

```yaml
mirna_mode: true           # equivalent to input_type: mirna
```

Auto detection with configurable rules, thresholds and patterns:

```yaml
mirna_mode: auto
mirna_detection:
  threshold: 0.7                 # fraction >= threshold resolves miRNA
  ambiguous_min_fraction: 0.1    # ambiguous band lower bound for species: other
  minimum_features: 1            # fewer feature IDs -> unavailable
  patterns:                      # optional custom regexes per identifier class
    mature:
      - '^(?:[a-z]{2,5}-)?(?:miR|let)-[0-9]+[A-Za-z0-9*-]*(?:-[A-Za-z0-9*]+)*$'
    precursor:
      - '^(?:[a-z]{2,5}-)?(?:pre-mi(?:R|r)|mir)-[0-9]+[A-Za-z0-9*-]*(?:-[A-Za-z0-9*]+)*$'
    primary:
      - '^(?:[a-z]{2,5}-)?pri-(?:miR|mir|let)-[0-9]+[A-Za-z0-9*-]*(?:-[A-Za-z0-9*]+)*$'
```

`patterns` may also be a flat list of regex strings (treated as mature miRNA
patterns replacing the defaults). Patterns are case-sensitive so mouse gene
symbols such as `Mir21` are not mislabelled as mature `miR` identifiers.

### Detection contract

- Input inspected: the first configured count file (sorted deterministic order
  for `counts.dir` globs, or `counts.table`), first column feature IDs. No
  annotation/biomaRt resource is consulted.
- Detection method: deterministic `feature_id_pattern_fraction`. Every feature
  ID is matched against the configured classes in precedence order `primary`
  (pri-miRNA), `precursor` (pre-miRNA), `mature`; the original ID is preserved
  verbatim and never collapsed or renamed.
- Threshold rule: `fraction >= threshold` (default `0.70`, matching the
  George >70% convention; boundary equal resolves miRNA) -> `mode: mirna`;
  `fraction < threshold` -> `mode: mrna`.
- Minimum features: if fewer feature IDs than `minimum_features` are available
  the detection status is `unavailable` and explicit mode is recommended.
- `species: other` / custom profile: auto detection never switches to miRNA
  merely because biomaRt/OrgDB/annotation resources are absent. In auto mode a
  missing/non-decisive feature set emits a warning
  (`input_mode_unsupported_organism_auto`). If the observed miRNA fraction is
  in `[ambiguous_min_fraction, threshold)` the mode is **ambiguous** and
  validation fails, requiring an explicit `input_type` or `mirna_mode:
  true|false`. Clear majorities (`>= threshold`) resolve with a warning
  recorded in the plan/manifest; explicit mode is recommended for
  reproducibility.
- Explicit overrides always disable auto detection and record `source:
  explicit` with a detection reason.

The resolved mode, source (`explicit`/`auto`), detection status, threshold,
fraction, observed identifier class counts/examples, feature source file and
reason are stored in `analysis_plan.json` (`input_mode`), `run_manifest.json`,
per-step manifests (where applicable), report params and overview/dashboard
payloads.

## Identifier conventions (mature vs pre-miRNA vs pri-miRNA)

RTrans recognises and preserves separate small-RNA identifier classes:

| Class | Examples | Notes |
| --- | --- | --- |
| `mature` | `hsa-miR-21-5p`, `mmu-miR-29b-3p`, `hsa-let-7a-5p`, `miR-21` | mature miRNA / let-7 products (case-sensitive `miR`/`let`) |
| `precursor` | `hsa-mir-21`, `hsa-pre-mir-21`, `pre-miR-21` | pre-miRNA stem-loop names (lowercase `mir` or explicit `pre-`) |
| `primary` | `hsa-pri-mir-21`, `pri-miR-21` | pri-miRNA primary transcripts |
| `other` | gene symbols, Ensembl IDs, unrecognised IDs | not classified as miRNA |

Pre-miRNA and mature identifiers are **not** collapsed, mapped to each other
or given a unified ID. `mirna_annotation` tables may provide an explicit
`type_column` (values `mature`, `precursor`, `primary`, `other`); when absent,
types are inferred from the configured patterns. Conflicting types for the same
duplicate identifier in an annotation table are a validation error.

## Annotation behavior in miRNA mode

mRNA annotation assumptions are bypassed explicitly:

- Legacy gene-centric steps (`prepare`, `de`, `heatmaps`, `indetails`,
  `kegg_viz`, legacy `enrichment_*`, legacy `profile_*`, `summaries`) are
  disabled with plan skip code `not_applicable_for_input_mode`.
- Modern DE gene-set features (`fgsea`, `gsva`, `ssgsea`, `camera`, `fry`,
  `roast`, `kegga`, `goana`) and `modern_de.gene_sets` are emptied/skipped;
  DE inference (`deseq2`, `limma_voom`, `limma_trend`, `edger_ql`, plots)
  still runs on the miRNA feature IDs. Skipped features are listed in
  `inputs.modern_de.skipped_features`.
- `enrichplot_viz`, `annotation_coverage`, `wikipathways_gmt`,
  `gene_families`, `gene_panels` and mRNA-specific advanced steps
  (`enrichment_modules`, `pathway_activity_de`, `plant_annotation`,
  `regulator_activity`, `external_validation`, `isoform_dtu`) are skipped with
  `not_applicable_for_input_mode`.
- `annotation_resources` is enabled only when miRNA annotation is configured.
  Otherwise it is skipped with `annotation_unavailable_in_mirna_mode` and the
  reason explicitly states that biomaRt/Ensembl/OrgDb/GO/gene sets are
  bypassed and no miRNA annotation table is configured. Missing miRNA
  annotation is recorded as unavailable in the plan, annotation/DE manifests
  and reports, never fabricated.
- mRNA annotation sources (biomaRt, Ensembl GTF/GTF-derived tables, OrgDb,
  GO/KEGG/Reactome/WikiPathways gene sets, orthology/ID mappings) are never
  queried or used to populate miRNA annotation in miRNA mode.

### Accepted miRNA / custom annotation inputs

```yaml
mirna_annotation:
  format: mirbase_tsv          # mirbase_tsv | custom_tsv
  table:                       # path/URL string or mapping {path|url, sha256?, release?}
    path: resources/mirna/mirbase_mature_precursor.tsv
    sha256: null               # optional 64-hex SHA-256 pin (mismatch is fatal)
    release: "mirBase v22.1"   # optional release label recorded in provenance
  id_column: mirna_id          # required column in table (default mirna_id)
  type_column: mirna_type      # optional; auto-detected from mirna_type/type/id_type
  symbol_column: symbol        # optional; absent -> NA (not fabricated)
  sequence_column: sequence    # optional; preserved as metadata
  target_genes:                # optional target gene -> miRNA mapping (label gene -> miRNA)
    path: resources/mirna/targets.tsv
    gene_column: gene
    mirna_column: mirna
    direction: gene_to_mirna   # only accepted direction
  direct_annotation:           # optional separate direct miRNA annotation table
    path: resources/mirna/mirna_direct_terms.tsv
    mirna_column: mirna_id
    term_column: term_id
```

The existing `organism.annotation_tsv` table is also accepted as a custom
miRNA annotation source in miRNA mode when `mirna_annotation.table` is absent
(the same ID/type rules apply). Custom tables are validated for required
columns, allowed types, duplicate conflicting IDs, local file existence and
optional SHA-256 pins. Local table/target/direct files are declared Snakemake
inputs and snapshotted with SHA-256 in `run_manifest.json`.

When configured, the annotation cache (`resources/annotation_cache/<code>/`)
contains a normalized `annotation.tsv` whose `biotype` records
`mirna_mature`/`mirna_precursor`/`mirna_primary`/`mirna_other`, a preserved
`mirna_annotation.tsv`, and `annotation.manifest.json` with `input_mode:
mirna`, identifier class counts, source provenance and explicit skipped status
for every mRNA collection/ID mapping.

### Target genes vs direct miRNA annotation

- `mirna_annotation.target_genes` maps **target gene -> miRNA** and is labelled
  `gene -> miRNA` in plans, manifests and reports (`target_genes.direction:
  gene_to_mirna`). It is a target association, not direct miRNA annotation.
- `mirna_annotation.direct_annotation` is a separate optional table for direct
  miRNA annotation (for example miRNA -> term). Direct miRNA GO enrichment is
  reported as `unavailable_no_direct_mirna_annotation` when no such table is
  configured, and as `configured_not_evaluated` when configured.
- Target-gene enrichment / target prediction is **not computed** by RTrans.
  Statuses are explicit: `not_computed_out_of_scope` or
  `not_computed_out_of_scope_target_table_configured`. Enrichment labels keep
  target-gene enrichment distinct from direct miRNA annotation
  (`enrichment_policy` in plan/manifests/reports).
- The `gene -> miRNA` label is locale-aware (Russian locale uses
  `ген -> miRNA`).

## Reports, Excel, HTML, dashboard and overview

- `de_excel` workbooks record `input_mode` in manifests and add Summary rows
  for `input_mode`, `feature_label` (`gene -> miRNA` in miRNA mode),
  detection reason and miRNA annotation status.
- The offline overview (`results/index.html`, `overview_data.json`,
  `overview/overview.manifest.json`) and dashboard (`dashboard.html`,
  `dashboard_data.json`, `dashboard/dashboard.manifest.json`) embed the
  resolved `input_mode` metadata and display the `gene -> miRNA` / miRNA mode
  banner and caveat distinguishing target-gene enrichment from direct miRNA
  annotation.
- Quarto report params (`report_params.json`) carry the same `input_mode`
  metadata (mode/source/labels/detection/annotation) so reports can label
  feature context without changing machine data keys (`gene_id` file columns
  remain stable for downstream tools).
- `run_manifest.json` records `input_mode` (mode, source, detection reason/
  thresholds, labels, annotation metadata and skipped mRNA-only resources) and
  emits an explicit `input_mode_mirna` info warning.

## Limitations and non-goals

- **Target prediction is out of scope**: RTrans does not run miRanda/TargetScan
  or infer miRNA-target networks; only configured `target_genes` tables are
  accepted as provenance/annotation and are never presented as predicted
  targets or as direct miRNA GO enrichment.
- No automatic conversion between mature, precursor and primary identifiers;
  count matrices must use the identifiers to be analysed and reported verbatim.
- miRNA mode does not run mRNA GO/KEGG/Reactome/WikiPathways/MSigDB gene-set
  enrichment or orthology/gene-family steps; deliberately opt-in mRNA-oriented
  outputs are skipped rather than approximated.
- The default DE methods and modern DE output contracts remain gene-centric in
  column names (`gene_id`, `symbol`, `gene_universe_hash`, ...); only
  labels/metadata and report text adapt to miRNA mode. Downstream consumers
  that require a particular ID namespace must map IDs explicitly.
- `species: other` auto detection is intentionally conservative: ambiguous
  feature mixtures fail validation and require an explicit mode choice; this
  is designed to prevent surprising implicit miRNA switches.
- Auto detection inspects feature IDs, not sequence length, genome annotation
  or read lengths; short-RNA libraries with non-miRNA-like IDs must set
  `input_type` explicitly.
- Synthetic/unit R tests cover identifier classification, annotation cache
  construction, modern DE design and QC manifest metadata; full statistical
  DE (DESeq2/limma) and Quarto HTML rendering of miRNA datasets should be
  validated in the server/Bioconductor environment.
