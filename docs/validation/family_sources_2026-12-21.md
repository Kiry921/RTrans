# Gene-family sources validation (2026-12-21)

Scope: provider validation for the `gene_families` step (issue #60) before
merging into `snakemake`. All repository tests run offline with mocked/local
fixtures; the checks below are additional real-source smoke tests.

## Environment

- Date: 2026-12-21
- Host: developer workstation (outbound HTTPS allowed; no R required for this step)
- `eimb2` SSH was unreachable from this workstation during the session
  (connection timed out), so server-side runs were not performed for #60.
  The Linux CI jobs (`python-tests`, `e2e-fixture`, `snakemake-dry-run`) cover
  the offline/deterministic paths.

## Real HGNC complete set (`hgnc_gene_groups`)

- URL: `https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt`
- Downloaded size: 17,077,322 bytes; SHA-256 recorded in the source cache
  (`resources/annotation_cache/hsa/families/hgnc_gene_groups.meta.json`).
- Test annotation: 60 genes with non-empty `gene_group_id`/`ensembl_gene_id`
  from the file.
- Result: source status `ok`; 27 families, 78 memberships, 60 mapped genes;
  28,804 unmapped HGNC rows (expected: annotation subset only).
- Verified fields: pipe-separated multi-membership (`gene_group`/
  `gene_group_id`), source version `sha256:<prefix>`, manifest provenance
  (`source_url`, `fetched_at`, SHA-256, mapped/unmapped counts).

## Real Ensembl BioMart (`ensembl_paralogues`)

- Organism: Saccharomyces cerevisiae (`saccharomyces_cerevisiae`,
  `fungi_mart`, dataset `scerevisiae_eg_gene`).
- Registry: `https://fungi.ensembl.org/biomart/martservice?type=registry`
  reported `fungi_mart_63` / "Ensembl Fungi Genes 63" (release recorded as 63).
- BioMart query: `ensembl_gene_id` + `scerevisiae_eg_paralog_ensembl_gene` +
  `scerevisiae_eg_paralog_orthology_type`, all genes; response cached with
  SHA-256.
- Result: `20,367` paralogue rows, `16,332` edges, `1` family group mapped to
  a 2-gene test annotation; source status `ok`; release/dataset/attributes
  recorded in `gene_families.manifest.json`.

## Automated test coverage

`tests/test_gene_families.py` covers mocked HGNC, Ensembl registry+paralogy
connected components, release mismatch error, AmaranthusGDB tar archive
eggNOG/PFAM parsing, MapMan bins, custom TSV/GMT with offline cached copy,
OrthoFinder wide/long imports, unavailable sources, config validation, plan
wiring, real generator → `gene_lookup` and `overview` contract alignment, and
`check_results` scan-mode checks for `gene_families`/`overview`.
