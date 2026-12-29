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
  pins:
    ensembl_release: "115"          # alias of ensembl.release (conflicts => error)
    urls:
      ensembl: "https://example.org/releases/release-115/myplant.release-115.gtf.gz"
      plant_reactome: "https://plantreactome.gramene.org/download/release-90/Ensembl2PlantReactome.txt"
    sha256:
      plant_reactome: "<64 hex chars>"
      wikipathways: "<64 hex chars>"
      "https://example.org/go/release-2026-01/myplant.gaf.gz": "<64 hex chars>"
    release:
      kegg: "2026-01"
      wikipathways: "20260102"
      project_sets: "2026-01"
```

Rules enforced by `workflow/scripts/annotation_resources.R` and
`workflow/scripts/config_validation.py`:

- `pins.ensembl_release` / `ensembl.release` switches Ensembl FTP URLs from
  `current/` to `release-<N>/`; the selected GTF filename must carry the
  release token. Pinning a release that cannot be confirmed from the
  filename/URL is an explicit error.
- A SHA-256 pin (`ensembl.sha256`, `annotation_tsv_sha256`, per-entry
  `sha256`, `pins.sha256`, or `custom_gene_sets`/`id_mappings` `sha256`,
  `query_sha256`, `subject_sha256`) is verified before use, including cached
  files. A mismatch raises a fatal `rtrans_pin_error`; no fallback source is
  used and no collection is silently dropped.
- URL pins in `pins.urls` must not contradict a URL or local path configured
  in the profile (for example `ensembl.url`, `annotation_tsv`,
  `plant_reactome`, `go_gaf`, `go_tsv`, `ko_tsv`); a contradiction is a
  validation/pin error.
- Release pins are recorded for every source; where the source exposes an
  observable release (Ensembl filenames/listings, WikiPathways metadata
  release date) a mismatch with the pin is fatal.
- Inline and `pins.*` values must agree; conflicting pins are rejected by
  `python bin/check_config.py` (`annotation_pins_config` check) and at build
  time.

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
