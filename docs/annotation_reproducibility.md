# Reproducibility of external annotation resources (issue #37)

Status: **implemented**. This note documents how RTrans snapshots and pins
genome annotations, GO/KEGG/WikiPathways/Plant Reactome/PLAZA/custom
collections, and how to reproduce a run offline from a checksummed bundle.

## Manifest provenance in `annotation.manifest.json`

Every run of the `annotation_resources` rule writes
`resources/annotation_cache/<code>/annotation.manifest.json`. In addition to
the existing collection statuses, the manifest records:

- `pins.configured` (raw profile pins), `pins.ensembl_release`,
  `pins.ensembl_url`;
- `annotation.sha256` for `annotation.tsv`, plus `annotation.sources` (the
  Ensembl/custom GTF, `annotation_tsv`, OrgDb, RefSeq and functional archive
  provenance used to build the table);
- for every collection (including `go_bp`, `go_cc`, `go_mf`, `kegg`,
  `plant_reactome`, `mapman`, `wikipathways`, InterPro, built-in GO and every
  declarative custom collection) a `provenance` block
  with `source_url`/`source_urls`, `source_api`, `release` +
  `release_source`, `fetched_utc` (+ `fetched_utc_source`), source `sha256`
  values, `collection_file`, `collection_sha256` (SHA-256 of the generated
  `sets/<collection>.tsv.gz`), `tool_version`/`tool_versions` and the full
  `sources` list;
- `id_mappings.<id>.provenance` with the same fields for mapping tables and
  DIAMOND source/target FASTAs;
- `tool_versions` (R/RTrans versions and data.table/jsonlite/digest/GO.db/
  AnnotationDbi versions) and `provenance_policy` describing mismatch
  semantics.

Fetch dates and source checksums come from `_raw/<file>.meta.json` sidecars
written on download; for existing caches without a sidecar the fetch date is
recorded as the file mtime (`fetched_utc_source = "file_mtime"`). Nothing is
silently imputed: missing fields are `null`, and tool versions name the
packages actually loaded.

## Pin model

Pins live in the organism profile (built-in `workflow/organisms.yaml` or a
config override) and are optional, so existing profiles keep working.
Inline keys are accepted alongside the `pins:` mapping:

```yaml
organism:
  profile: custom
  code: myplant
  ensembl:
    source: custom
    url: "https://example.org/releases/release-115/myplant.release-115.gtf.gz"
    release: "115"              # Ensembl / Ensembl Genomes release number
    sha256: "<64 hex chars>"    # checksum of the GTF/archive before extraction
  annotation_tsv: "inputs/myplant.annotation.tsv"
  annotation_tsv_sha256: "<64 hex chars>"
  go_gaf:
    - url: "https://example.org/go/release-2026-01/myplant.gaf.gz"
      sha256: "<64 hex chars>"
      release: "2026-01"
  ko_tsv:
    - url: "https://example.org/ko/myplant.ko.tsv"
      sha256: "<64 hex chars>"
  kegg: {code: null, mode: ko}
  custom_gene_sets:
    - id: project_sets
      path: inputs/project_sets.gmt
      format: gmt
      sha256: "<64 hex chars>"
      release: "2026-01"
    - id: GO.custom
      format: go_annotation          # alias: gene_go
      annotation: inputs/myplant.go_annotation.tsv
      annotation_sha256: "<64 hex chars>"
      descriptions: inputs/myplant.go_descriptions.tsv
      descriptions_sha256: "<64 hex chars>"
      namespace: GO
      release: "2026-01"
  pins:
    ensembl_release: "115"          # alias of ensembl.release (conflicts => error)
    urls:
      ensembl: "https://example.org/releases/release-115/myplant.release-115.gtf.gz"
      plant_reactome: "https://plantreactome.gramene.org/download/release-90/Ensembl2PlantReactome.txt"
    sha256:
      plant_reactome: "<64 hex chars>"
      wikipathways: "<64 hex chars>"
      "https://example.org/go/release-2026-01/myplant.gaf.gz": "<64 hex chars>"
      GO.custom: "<64 hex chars>"              # annotation table
      "GO.custom:descriptions": "<64 hex chars>"
    release:
      kegg: "2026-01"
      wikipathways: "20260102"
      project_sets: "2026-01"
      GO.custom: "2026-01"
```

Rules enforced by `workflow/scripts/annotation_resources.R` and
`workflow/scripts/config_validation.py`:

- `pins.ensembl_release` / `ensembl.release` switches Ensembl FTP URLs from
  `current/` to `release-<N>/`; the selected GTF filename must carry the
  release token. Pinning a release that cannot be confirmed from the
  filename/URL is an explicit error.
- A SHA-256 pin (`ensembl.sha256`, `annotation_tsv_sha256`, per-entry
  `sha256`/`annotation_sha256`/`descriptions_sha256`, `pins.sha256`, or
  `custom_gene_sets`/`id_mappings` `sha256`, `query_sha256`,
  `subject_sha256`) is verified before use, including cached files. A mismatch
  raises a fatal `rtrans_pin_error`; no fallback source is used and no
  collection is silently dropped.
- URL pins in `pins.urls` must not contradict a URL or local path configured
  in the profile (for example `ensembl.url`, `annotation_tsv`,
  `plant_reactome`, `go_gaf`, `go_tsv`, `ko_tsv`, `custom_gene_sets` ids);
  for `go_annotation` entries `pins.urls.<id>`/`pins.urls."<id>:annotation"`
  pin the annotation file and `pins.urls."<id>:descriptions"` pins the
  optional description file. A contradiction is a validation/pin error.
- Release pins are recorded for every source; where the source exposes an
  observable release (Ensembl filenames/listings, WikiPathways metadata
  release date) a mismatch with the pin is fatal.
- Inline and `pins.*` values must agree; conflicting pins are rejected by
  `python bin/check_config.py` (`annotation_pins_config` check) and at build
  time.

## Gene-to-GO annotation collections (`GO.custom`, issue #83)

For non-model organisms and manually curated annotations, a
`custom_gene_sets` entry with `format: go_annotation` (alias `gene_go`) adapts
the George RTrans 1.73a `custom.GO.annotation.file` /
`custom.GO.terms.descr.file` two-file format to the same normalized
TERM2GENE/TERM2NAME cache used by modern DE gene-set enrichment, enrichplot
ORA and expression profiles:

```yaml
organism:
  profile: custom
  code: myplant
  gene_sets: [GO.custom]
  custom_gene_sets:
    - id: GO.custom               # stable collection id (sets/GO.custom.tsv.gz)
      label: "Curated GO annotation"
      format: go_annotation
      namespace: GO               # optional, default GO for go_annotation
      annotation: inputs/myplant.go_annotation.tsv
      annotation_sha256: "<64 hex chars>"
      descriptions: inputs/myplant.go_descriptions.tsv
      descriptions_sha256: "<64 hex chars>"
      release: "2026-01"
      id_map: ref_to_target       # optional organism.id_mappings projection
```

Input files are George-compatible plain text (CRLF/LF, whitespace, UTF-8 BOM,
optional header and `#` comments are handled):

```text
# annotation: gene<TAB>GO:0000001,GO:0000002
G1	GO:0000001,GO:0000002
G2	GO:0000003

# descriptions: term<TAB>description (optional file)
GO:0000001	photosynthesis
GO:0000002	response to drought
```

Configuration details:

- `annotation` (or `annotation: {path|url, filename?, sha256?}`) is required
  and may be a local path or an `http(s)` URL; `descriptions` (alias
  `description`, same string/mapping form) is optional. `path`/`url` can be
  used as an alias for `annotation` when `annotation` is omitted.
- Optional parser controls: `sep` (annotation field separator, default tab),
  `term_sep` (GO separator inside the annotation field, default comma),
  `header` / `descriptions_header` (boolean; otherwise a recognised header row
  is auto-detected), `gene_id_column` / `term_id_column` (with a header),
  `descriptions_sep`, `timeout`, `id_map`/`id_mapping`, `release` and checksum
  pins (`sha256`/`annotation_sha256`, `descriptions_sha256`/
  `description_sha256`, or `pins.sha256` keys `<id>` and
  `<id>:descriptions`/`<id>:description`). URL pins use `pins.urls.<id>` or
  `pins.urls."<id>:annotation"` and `pins.urls."<id>:descriptions"`; URL
  downloads go through the same `_raw` cache, `.meta.json` sidecar and SHA-256
  verification as other sources.
- Local files are declared Snakemake inputs (`annotation_resources`, plan,
  gene panels, run manifest) and are included in the profile fingerprint with
  path, size, mtime and SHA-256, so edits invalidate caches.
- Parsing normalizes `go:` prefixes to uppercase, trims and deduplicates GO
  terms, validates identifiers against `^GO:[0-9]{7}$`, and records row-level
  warnings with line numbers for malformed rows, empty genes, empty term
  lists and invalid GO identifiers. Invalid rows/terms are skipped and counted
  (`n_invalid_rows`, `n_empty_genes`, `n_empty_terms`, `n_invalid_go_ids`,
  `n_duplicate_terms`), never silently converted.
- Missing term descriptions fall back to the GO identifier as `term_name`
  (`n_terms_missing_description` / `missing_description_examples`);
  descriptions for terms absent from the annotation are counted as
  `n_descriptions_unused`.
- Identifier mapping/orthology works exactly like other custom collections:
  with `id_map`, source gene IDs are projected through `id_mappings/<id>.tsv`
  before the existing annotation lookup maps target IDs to canonical
  `annotation.tsv` `gene_id`s. The manifest records `n_source_genes`,
  `n_mapped_source_genes`, `n_unmapped_source_genes`, `mapping_fraction`,
  `unmapped_examples`, `n_terms`/`n_genes`/`n_pairs`, both source file
  checksums/mtimes and provenance records (`go_annotation_source`,
  `go_descriptions_source`, and `id_mapping_projection` when projected).
- The normalized collection is written to
  `resources/annotation_cache/<code>/sets/<id>.tsv.gz` with columns
  `term_id, term_name, namespace, gene_id`, so `load_gene_set_collection()`
  and all downstream consumers (`modern_de.gene_sets`, `gene_sets`,
  enrichplot ORA, expression profiles) consume it transparently. Selection is
  by the stable collection id (for example `GO.custom`); collection ids
  starting with `GO` use the GO/MSigDB minimum set size (15) in modern DE,
  and enrichplot ORA uses the GO minimum input overlap (10).

Over-representation limitations with a custom background: ORA (`enricher` /
`modern_de` fgsea/GSVA) tests the supplied gene list against the annotated
gene universe actually present in the run (`annotation.tsv`/counts genes) and
the uploaded custom collection. It does not propagate GO hierarchy (ancestors
are not inferred unless explicitly present in the annotation file), does not
perform multiple-testing correction across unrelated custom collections beyond
the nominal collection, and depends entirely on the completeness and
identifier space of the user-provided annotation/description files. Custom
backgrounds or non-standard gene universes therefore change p-values and
should be documented with the run; the annotation manifest records the exact
source files, counts and mapping fractions needed to reproduce them.

## Drift policy

External annotation providers rotate `current/` URLs and releases without
notice. RTrans separates two situations:

1. **Unpinned sources** (legacy profiles without pins): runs still succeed,
   but the manifest records the URL/API, observed release, fetch date and
   SHA-256 of every source and collection. Comparing
   `annotation.manifest.json` (or exporting bundles) between runs makes drift
   visible and auditable; it is not silently accepted as identical.
2. **Pinned sources** (recommended for publication/validation runs): any
   checksum or observable release mismatch aborts the run with an explicit
   `rtrans_pin_error`. Drift is treated as a failure, not as a reason to
   substitute a new file.

Policy for reproducible runs: add pins to the organism profile (or profile
override) for the Ensembl release/GTF, `annotation_tsv`, and every external
GO/KEGG/Plant Reactome/PLAZA/WikiPathways/custom source; export a bundle
after the annotation rule succeeds; archive the bundle and the profile commit
with the run.

## Exporting and importing a checksummed bundle

Use the CLI wrapper `bin/rtrans-annotation-bundle.py` (implementation in
`workflow/scripts/rtrans_core/annotation_bundle.py`, standard library only):

```bash
# Export the annotation cache + referenced raw downloads for organism code hsa
python bin/rtrans-annotation-bundle.py export --organism hsa \
    --out bundles/hsa-annotation-2026-01.tar.gz

# Verify archive inventory and manifest collection checksums without writing
python bin/rtrans-annotation-bundle.py verify --bundle bundles/hsa-annotation-2026-01.tar.gz

# Import into a clean checkout / clean resources cache (offline)
python bin/rtrans-annotation-bundle.py import \
    --bundle bundles/hsa-annotation-2026-01.tar.gz --root /path/to/checkout
```

Bundle layout:

- `bundle.json`: schema `rtrans.annotation_bundle/v1`, organism code/profile,
  source manifest path/SHA-256, pins, per-file `{path, sha256, bytes, role}`
  inventory, `content_sha256` over the sorted inventory, and warnings;
- `files/<project-relative path>`: the organism cache directory
  (`annotation.tsv`, `sets/*.tsv.gz`, `id_mappings/*`, `annotation.manifest.json`,
  `organism_profile.json`) plus every source file referenced by manifest
  provenance (raw downloads under `resources/annotation_cache/_raw/`, their
  `.meta.json` sidecars, and referenced resources such as
  `resources/wikipathways/*`). Export fails if a manifest checksum does not
  match the cached file or if a referenced `_raw` file is missing; paths
  outside `resources/`, `inputs/`, or `annotations/` are reported as warnings
  and not bundled.

Import verifies the archive inventory, per-file SHA-256 and byte sizes, the
bundled manifest checksum, and the manifest's collection/annotation checksums
before writing any file. Files are written atomically; existing files with
different content are refused unless `--force` is passed. Imported files
already identical to the bundle are skipped, so repeated imports are
idempotent.

### Offline clean-cache recreation

```bash
# After importing a bundle into a fresh checkout (or after deleting resources/annotation_cache):
rm -rf resources/annotation_cache
python bin/rtrans-annotation-bundle.py import --bundle bundles/hsa-annotation-2026-01.tar.gz
# The restored cache satisfies the annotation_resources rule directly; to rebuild
# from raw downloads offline, keep _raw restored by the bundle and re-run the
# annotation rule with pinned URLs (explicit pins.urls.ensembl /
# pins.urls.* URLs avoid network directory listings):
snakemake annotation_resources --cores 1
```

A clean cache can be recreated offline because the bundle carries the raw
source files and sidecars and the profile pins/checksums make every cached
file verifiable without network access. The tests
`tests/test_annotation_bundle.py` (export/import/tamper checks and clean-cache
file identity) and `tests/test_annotation_pins.R` (R pin verification,
provenance manifest and offline rebuild from restored raw files with a pinned
bundle) cover this path.

## Update pins deliberately

Never edit a pin merely to make a run pass without reviewing the change:

1. Identify the new release/URL/checksum from the provider (for example
   Ensembl release notes or the new file URL).
2. Update the organism profile (or override YAML) with the new
   `ensembl.release`/`pins.ensembl_release`, URL and `sha256`, and update
   `pins.release` labels for non-Ensembl sources. Keep inline and `pins.*`
   values consistent.
3. Validate the configuration:
   `python bin/check_config.py` (the `annotation_pins_config` check must pass).
4. Rebuild annotation resources and inspect
   `resources/annotation_cache/<code>/annotation.manifest.json` for the new
   source URL/release/fetch date/SHA-256 and collection checksums.
5. Run the annotation/coverage tests, export a new bundle with
   `python bin/rtrans-annotation-bundle.py export --organism <code> --out ...`,
   and commit the profile change, manifest/bundle checksum, and a short note
   describing why the pin moved.
6. Never overwrite an existing bundle in place to hide a mismatch; export a
   new bundle filename/version and archive the old one for traceability.
