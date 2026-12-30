# Unified results overview and gene families

**Status:** implemented (`gene_families`, `overview`, and gene-family
membership in `gene_lookup`; issues #60, #61, #62).

The default entry point for a finished run is **`results/index.html`**. It is a
self-contained offline page (inline CSS/JS/data, no CDN or network access)
that connects the detailed reports and adds two study-level views on top of
them: a unified **findings** feed with biological and QC/method findings, and
a browser of **gene families** grouped by external family sources. The
existing detailed reports (`dashboard`, `gene_lookup`, `summary_report`,
`model_report`, `qc_report`, `cross_model`, `annotation_coverage`,
`de_comparison`, `de_excel`, optional `survival`/`time_course`, `publication`)
remain available and are linked from the overview when their steps ran.

## Gene-family sources (`gene_families`)

`workflow/scripts/gene_families.py` (rule `gene_families`, target
`gene_families_all`, flag `steps.gene_families`, default `true`) resolves
external gene-family assignments, caches raw downloads, and writes normalized
manifest-declared tables:

- `results/gene_families/gene_families.tsv` — long membership table with
  columns `family_id, family_name, family_source, family_source_version,
  gene_id, gene_symbol` (one gene may belong to multiple families/sources);
- `results/gene_families/family_index.tsv` — one row per family;
- `results/gene_families/gene_families.manifest.json` — sources, statuses,
  URL/archive, release/version, fetch date, SHA-256, tool version, mapped and
  unmapped counts, warnings, files and file sizes.

### Built-in sources

| Organism | Automatic source(s) (`sources: auto`) | Notes |
| --- | --- | --- |
| human | `hgnc_gene_groups` (add `ensembl_paralogues` explicitly if needed) | HGNC complete set `gene_group`/`gene_group_id` (pipe-separated multi-membership). Full-genome human BioMart paralogue queries can be slow, so they are not part of `auto` |
| mouse, rat, chimp, zebrafish (Ensembl main) | `ensembl_paralogues` | BioMart within-species paralogues grouped into connected components |
| arabidopsis, medicago (Ensembl Plants) | `ensembl_paralogues` (+ `mapman_bin` when the MapMan collection exists) | MapMan bins are labelled as functional bins, not evolutionary families |
| fly, worm (Ensembl Metazoa) | `ensembl_paralogues` | metazoa BioMart datasets |
| aspergillus, neurospora, candida, yeast (Ensembl Fungi) | `ensembl_paralogues` | fungi BioMart datasets |
| amaranthus | `eggnog_og`, `pfam`, `mapman_bin` | parsed from the already-downloaded AmaranthusGDB eggNOG-mapper TSV and MapMan bins; no extra network download |
| linum, custom | none by default | explicit `custom_table` / `import_orthogroups` (or an explicit source list) is required; otherwise status is `unavailable` |

For Ensembl BioMart the recorded manifest includes the mart host, database,
display name, release, dataset, attributes, request URL and SHA-256 of the
returned TSV. Set `gene_families.ensembl_release` to pin an expected release:
a mismatch is reported as an explicit source error instead of silently
mixing releases.

Other supported source ids:

- `custom_table` — local path or URL to a TSV (`family_id`, `family_name`,
  `gene_id`) or GMT file for any organism;
- `import_orthogroups` — local path or URL to an OrthoFinder wide
  `Orthogroups.tsv` (including single-species 2-column files), a long
  `family_id`/`gene_id` TSV, or an eggNOG-mapper annotation TSV (real
  `#query` header accepted); all paths use the same annotation-ID resolution,
  ambiguous/unmapped counters and manifest statuses;
- `mapman_bin` — MapMan bins from the annotation cache when the collection is
  available;
- `shared_orthofinder_db` — direct lookup in a versioned shared OrthoFinder
  database for registered organisms;
- `shared_orthofinder_db_diamond` — DIAMOND projection of an unregistered
  organism's proteome onto the shared database (best hit + explicit
  ambiguity/unmapped counts);
- `diamond_self_clusters` — optional de novo DIAMOND all-vs-all + MCL (or
  connected-components fallback) clusters for genes left unmapped by previous
  sources;
- `hgnc_gene_groups`, `ensembl_paralogues`, `eggnog_og`, `pfam`.

When `gene_families.shared_db` is configured, `sources: auto` resolves the
shared database first: direct lookup for registered organisms, otherwise
DIAMOND projection plus optional de novo fallback; a proteome SHA-256 mismatch
or zero mapped direct rows triggers an explicit DIAMOND fallback recorded in
manifest warnings/fields, while explicit `sources` lists do not fall back
automatically. Build and validate the database with
`bin/rtrans-gene-family-db` (empty databases/membership-free imports are
rejected); see [docs/gene_family_db.md](gene_family_db.md) for the database
layout, configuration, caching and limitations.

Example configuration:

```yaml
gene_families:
  sources: auto            # or explicit list, e.g. [hgnc_gene_groups] or [ensembl_paralogues]
  custom_table: null       # path/URL to a family TSV or GMT
  import_orthogroups: null # path/URL to OrthoFinder/long/eggNOG-mapper TSV
  ensembl_release: null    # optional release pin (e.g. 116)
  refresh: false           # true ignores cached raw downloads
  timeout: 120             # per-download socket timeout, seconds
  min_family_size: 1       # minimum mapped members kept per family
```

### Cache and offline reuse

Raw downloads are cached under
`resources/annotation_cache/<code>/families/` with `<source>.meta.json`
sidecars containing the request fingerprint, URL/path, fetched timestamp,
SHA-256 and (for Ensembl) release metadata. A second run reuses the cached raw
file without network access; deleting a local custom table still works from
its cached copy with an explicit warning. Reports and `gene_lookup` read only
the manifest-declared normalized tables and never access the network.

Unmapped or ambiguous identifiers are counted explicitly in the manifest; they
are never silently assigned to an arbitrary gene. If the annotation cache is
missing, all organized sources are marked `unavailable` with the reason.
Single-member families are kept by default because they can still be useful
context on a gene card; set `min_family_size: 2` to remove them.

## Unified overview (`overview`)

`workflow/scripts/overview.py` and `workflow/scripts/overview_template.html`
(rule `overview`, target `overview_all`, flag `steps.overview`, default `true`)
generate:

- `results/index.html` — the single offline entry point;
- `results/overview/overview.manifest.json` — status, counters, source files,
  limits, truncation, warnings and file sizes;
- `results/overview/overview_data.json` — machine-readable compact payload;
- `results/overview/findings.tsv` and `findings.json` — normalized findings;
- `results/overview/family_summary.tsv` — per-family evidence summary across
  active models.

Only active manifest-declared outputs are read (`analysis_plan.json`, model
manifests, `gene_lookup` tables, `gene_families`, `cross_model`, `qc`,
`annotation_coverage`, and linked report files that actually exist). Missing
or disabled inputs become explicit statuses/notes; no directory scanning or
zero-filling is performed.

### Findings

Each finding has a stable `finding_id`, `type`, `severity`
(`info`/`notable`/`warning`/`error`), subject, affected models, evidence,
caveat, source manifest/file and deep link:

- **Biological (inferential models only):** `shared_hit`/`robust_hit` (a gene
  significant in at least `min_models` inferential models or all tested
  models; concordant/opposite direction is recorded; when consensus evidence
  is available, `consensus_qualified` and per-model `consensus_by_model`
  annotate the finding without changing the significance rule), `top_effect`,
  `method_disagreement` (per-pair findings plus deduplicated model-level
  consensus `direction_conflict`/`method_disagreement` findings, issue #76),
  and `family_candidate` (families ranked by counts and fractions of
  significant members, without new statistical tests).
- **QC/data/method:** `qc_warning`, `design_warning`, `comparability_issue`,
  `annotation_gap`, `missing_or_skipped_source`, `family_source_unavailable`,
  `truncation_note`.

Descriptive two-sample models (`two_sample_log2fc_only`, no p-values) never
produce significance or top-effect findings. Within a model, methods are
deduplicated for gene-level findings using the priority `deseq2_apeglm >
deseq2_mle > limma_voom > limma_trend`; all method evidence remains available
in the gene lookup card and `findings.json`. Shared hits across methods/models
on the same samples are not independent replication; this caveat is recorded
on findings and in the overview.

Thresholds and explicit caps live in the `overview:` configuration block
(`padj_threshold` 0.05, `lfc_threshold` 1.0, `min_models` 2,
`max_gene_findings` 200, `max_family_findings` 100, `max_qc_findings` 200,
`max_families_embedded` 2000, `max_family_members_embedded` 50000). Every cap/truncation is reported in
`overview.manifest.json`.

### Sections of `results/index.html`

1. **Overview** — organism, run/status, samples, models (inferential,
   descriptive, unavailable), gene/finding counts, key caveats.
2. **Findings** — filters by type/severity/model/family, search, evidence
   details, TSV export.
3. **Gene families** — source switcher, family table with measured/significant
   counts, fraction and top genes, and a family card with member genes,
   per-model effects and links to `gene_lookup/gene_lookup.html?gene=<id>`.
4. **Models and results** — compact status/method summary and links to the
   detailed reports.
5. **Report navigation** — local links to existing detailed HTML/workbook
   outputs.
6. **Data quality and limitations** — QC/design/comparability/annotation notes,
   skipped sources, truncation and provenance.
7. **Static fallback** (`<noscript>`) for environments without JavaScript.

## Gene card integration (`gene_lookup`)

`gene_lookup` reads the optional `gene_families` manifest-declared tables and
adds a **Gene families** section to each gene card: source, family name/id,
source version and a link to the corresponding family anchor in
`../index.html#family-<sha1(source + "\x1f" + family_id)[:12]>`. It also writes
`results/gene_lookup/gene_families.tsv` and includes per-gene `families` in
`gene_lookup_data.json`. When the family step was disabled or produced no
usable data, the card shows an explicit unavailable status; when families are
available but a gene has no membership, it states that explicitly. Existing
gene lookup search/deep-link/descriptive-separation contracts are unchanged.

`gene_lookup` also reads manifest-declared `de_comparison/de_consensus.tsv` /
`de_consensus_summary.tsv` (strict declared-file/size validation; legacy
manifests without consensus are explicit `not_declared`), attaches consensus
records/status/per-method evidence to gene/model data and the gene card
(`Method consensus` section), and writes
`results/gene_lookup/gene_consensus.tsv` with columns `gene_id`, `symbol`,
`model_slug`, `model_name`, `model_class`, `consensus_status`,
`consensus_direction`, `n_methods_available`, `n_methods_significant`,
`n_methods_significant_up`, `n_methods_significant_down`,
`n_methods_agreeing`, `min_padj`, `max_abs_log2fc`, `consensus_score`,
`consensus_rank`, `significant_methods`, `significant_up_methods`,
`significant_down_methods`, `missing_methods`, `method_evidence`,
`source_file`, `summary_source_file`. Manifest records consensus status,
per-model counts/sources and `counts.n_gene_consensus_rows`.
`gene_model_status.tsv` adds additive `consensus_status`/`consensus_reason`
columns. Consensus columns/statuses/caveat: [consensus_de.md](consensus_de.md).

## Limitations and reproducibility

- External resources change over time: family memberships depend on the
  recorded source release/SHA-256; keep the cache/manifest (and issue #37
  annotation pinning) for reproducible re-runs. A changed release or source
  file triggers a new fingerprint and fresh provenance.
- Ensembl paralogue families are connected components of within-species
  paralogue pairs with generated labels (`Paralogue group <smallest gene_id>`),
  not curated names; HGNC group names come from HGNC.
- Different sources use different family concepts (curated gene groups,
  paralogue components, orthogroups, protein domains, functional bins).
  Sources are never merged; the overview switches between them explicitly.
- Family candidate counts are descriptive aggregations and are not enrichment
  p-values; large families have a size bias and denominators are always shown.
- Amaranthus eggNOG/PFAM parsing uses the already-cached AmaranthusGDB archive;
  for other non-model organisms provide `custom_table` or
  `import_orthogroups` (for example an OrthoFinder run).
