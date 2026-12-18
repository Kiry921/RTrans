# Multi-omics feasibility fixture (issue #26)

Small deterministic, fully synthetic matched/unmatched example used by
`tests/test_feasibility_multi_omics.py` and the scoping validator
`workflow/scripts/multi_omics_feasibility.py`.  It is **not** a real
integration dataset and contains no imputation or zero-fill: explicit `NA`
cells stay `NA` and are reported in the missing-data mask.

## Scenario

Canonical RNA-seq sample registry (`samples.tsv`): 5 samples from 5 subjects
(`RNA_S1..RNA_S5`), one timepoint `V1`, two conditions (`control`, `treated`),
balanced batches `B1`/`B2`.  `RNA_S1` has registered aliases
`RNA-S1|R1_RNA`; `RNA_S2` has alias `RNA-S2`.

Second assay (`assay_metadata.tsv`: `proteomics`) has its own sample sheet
`assay_proteomics.samples.tsv` with 5 assay samples:

- `P01` -> `RNA_S1` (direct canonical match);
- `P02` -> `RNA-S2` (resolved via registered alias of `RNA_S2`);
- `P03` -> `RNA_S3` (direct match);
- `P04` -> `RNA_S4` (direct match);
- `P_EXT` -> explicit `NA` `rna_sample_id` (unmatched assay sample, subject
  `S6`; retained with explicit unmatched status, never silently dropped).

Consequences (expected validator output):

- matched samples: 4 (`RNA_S1`, `RNA_S2`, `RNA_S3`, `RNA_S4`);
- RNA-only samples: 1 (`RNA_S5`) with explicit missing-assay mask
  `["proteomics"]`;
- proteomics-only samples: 1 (`P_EXT`);
- alias resolution: `P02` / `RNA-S2` -> `RNA_S2`;
- explicit missing feature values: `G4`/`RNA_S5` and `PROT3`/`P04` are `NA`
  and preserved (no zero-fill/imputation);
- feature mapping (`feature_mapping_proteomics.tsv`, version `map-v1.0`):
  `PROT1->G1`, `PROT2->G2`, `PROT3->G3` mapped; `PROT4` ambiguous with
  candidates `G4|G9`; `PROT5` unmapped.  Ambiguous/unmapped features stay in
  the matrix with explicit masks and are excluded from the linked feature set.

## Files

| File | Contract |
| --- | --- |
| `samples.tsv` | canonical sample registry: `sample_id`, `subject_id`, `timepoint`, `condition`, `batch`, optional `aliases` (`|`-separated; `NA` = none) |
| `assay_metadata.tsv` | one row per assay: `assay_id`, `assay_type`, `platform`, `feature_type`, `units`, `processing`, `batch_variable`, `matrix_file`, `sample_sheet`, `mapping_file` (`NA` for the reference assay) |
| `assay_rna_seq.tsv` | reference assay matrix: `feature_id` (gene) x canonical `sample_id` columns; explicit `NA` for missing values |
| `assay_proteomics.samples.tsv` | assay sample sheet: `assay_sample_id`, `rna_sample_id` (canonical ID, registered alias, or explicit `NA`), `subject_id`, `timepoint`, `condition`, `batch` |
| `assay_proteomics.tsv` | proteomics matrix: `feature_id` (protein group) x `assay_sample_id` columns |
| `feature_mapping_proteomics.tsv` | feature mapping: `feature_id`, `source_feature_type`, `target_feature_type`, `target_feature_id`, `mapping_status` (`mapped`/`ambiguous`/`unmapped`), `mapping_version`, `candidate_target_ids`, `note` |
| `provenance.json` | provenance block: pipeline/source run IDs, per-assay metadata/software/parameters and `files` SHA-256 checksums (text files hashed after CRLF->LF normalization so Windows/Linux checkouts agree) |

## Validation contract

The validator checks sample identity (uniqueness, alias collisions, duplicate
mappings, subject/timepoint/condition conflicts), assay metadata completeness,
feature mappings (missing/duplicate/invalid rows, ambiguous/unmapped targets,
absent target features), matrix shape/types and explicit `NA` handling,
batch-condition confounding, and provenance checksums.  The test suite copies
this directory to a temporary location and mutates individual files to assert
explicit error/warning diagnostics (duplicate sample, alias collision, subject
conflict, unresolved sample ID, duplicate mapping, checksum mismatch, invalid
matrix value, missing mapping, confounding, etc.).

## Provenance checksum convention

`provenance.json` stores, for every declared data file, the hex SHA-256 of the
UTF-8 text content with `\r\n`/`\r` normalized to `\n`.  This matches the
`normalize_newlines=True` convention in `workflow/scripts/config_validation.py`
and makes the fixture portable across git `core.autocrlf` settings.
