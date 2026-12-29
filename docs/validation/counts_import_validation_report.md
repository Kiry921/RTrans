# featureCounts adapter realistic validation (issue #58)

- Status: **experimental validation** (issue #58); the counts import adapter
  remains an optional standalone pre-processing CLI (opt-in, not wired into
  the Snakemake DAG), pending review.
- Generated (UTC): 2026-12-29T23:44:38Z
- Software: Python 3.12.10; adapter rtrans-import-counts v1.0.0.
- Fixture: `tests/fixtures/validation/featurecounts` (synthetic versioned
  Ensembl-style IDs, multi-sample matrix + per-sample tables, annotation
  with extra columns, annotation-only genes, comment variants, fractional
  and version-mismatch edge cases; not biological data).

## Cases

| case | scenario | expected | observed | passed |
|---|---|---|---|---|
| realistic_matrix | combined featureCounts v2.0.6 matrix with comments, versioned IDs and extra metadata | imports 10 genes x 6 samples, records 2 annotation-only genes explicitly, preserves metadata columns | 10 genes x 6 samples; version=2.0.6; annotation-only=2; warnings=1 | true |
| realistic_tables | 6 per-sample featureCounts tables with matching genes and counts | imports identically to combined matrix (same total counts) and gene consistency check passes | 6 per-sample tables, 10 genes each; version=2.0.6; total_counts=19135 | true |
| annotation_version_mismatch | versioned counts IDs vs unversioned annotation IDs | fatal error, no silent version stripping, diagnostic names affected pairs, no output created | explicit error with version-suffix diagnostic; no output written | true |
| fractional_reject_default | featureCounts --fraction style fractional values (default policy) | rejects fractional values explicitly with affected values listed, no output | explicit fractional rejection (2 values); no output written | true |
| fractional_round_explicit | same fractional matrix with --fractional-policy round | rounds explicitly (419.5->420, 82.25->82), records action/examples and warning | action=rounded; n_affected=2; warning present | true |
| mixed_comment_versions | per-sample tables reporting mixed featureCounts v2.0.6 and v2.0.8 comments | records versions_observed=[2.0.6, 2.0.8], leaves single tool_version null, imports successfully | versions_observed=['2.0.6', '2.0.8']; tool_version=None | true |
| ambiguous_annotation_duplicate | annotation table with duplicate gene_id rows | explicit fatal duplicate ID error, no output | explicit duplicate annotation gene ID error; no output written | true |
| extra_count_files_explicit | counts directory with an unreferenced extra file and --allow-extra-count-files | ignores extra file only with explicit flag, records path and warning | ignored=['unreferenced.txt']; warning present=True | true |

## Summary

- Cases: 8; passed: 8; failed: 0.

## Limits

- featureCounts outputs are synthetic fixtures; real BAM/GTF runs and
  upstream alignment/quantification are external and not validated here.
- Exact identifier matching is intentional: version suffixes are never
  stripped/remapped automatically (mismatch errors include a diagnostic
  naming candidate version-suffix pairs only).
- Only gene-level featureCounts outputs are supported; transcript-level
  tximport/Salmon/kallisto routes and trust in featureCounts accounting
  settings (strandness, multimapping/fraction) remain external.
