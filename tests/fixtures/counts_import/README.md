# featureCounts counts import fixture (issue #47)

Small, deterministic, fully synthetic fixture for the optional standalone
`bin/rtrans-import-counts.py` / `workflow/scripts/counts_import.py` adapter
tested by `tests/test_counts_import.py`.  It is **not** biological data and
does not contain FASTQ/BAM files: raw-read processing is external and only
the featureCounts gene-level outputs are imported.

## Contents

- `annotation.tsv` — synthetic gene annotation/ID table
  (`gene_id`, `gene_name`, `biotype`) with 8 genes (`SYN_GENE_001`..`SYN_GENE_008`).
- `featurecounts_matrix.txt` — combined featureCounts output (standard
  `Geneid, Chr, Start, End, Strand, Length, <count columns>` header plus a
  featureCounts comment line reporting version `v2.0.6` and command).
  Count columns are `s1.bam`..`s4.bam`; values are non-negative integers.
- `samples_mapping.tsv` — mapping between RTrans sample names
  (`SYN_S1`..`SYN_S4`), matrix count columns (`count_column`) and metadata
  columns (`Condition`, `Batch`).
- `featurecounts_tables/` — equivalent per-sample featureCounts outputs
  (`sample_s1.txt`..`sample_s4.txt`) with one count column each.
- `samples_mapping_tables.tsv` — mapping for the per-sample table route
  (`File names` relative to `featurecounts_tables/`).

All four samples share the same 8 genes in the same order and the same counts
in both routes (`s1`..`s4` correspond to `SYN_S1`..`SYN_S4`).  The fixture is
synthetic (`SYN_` prefix) so it cannot be confused with real identifiers.
Tests copy and mutate these files to verify explicit failures (sample mapping
errors, duplicate/unknown IDs, annotation mismatches, NA/negative/fractional
counts and fractional rounding).
