# featureCounts adapter realistic validation (issue #58)

**Status: experimental validation (issue #58), pending review.** The optional
featureCounts counts import adapter (`bin/rtrans-import-counts.py`,
`workflow/scripts/counts_import.py`) remains an **opt-in** standalone
pre-processing CLI. It is not part of the Snakemake DAG, `snakemake all`, the
config schema or the default install/runtime.

## Realistic fixture

`tests/fixtures/validation/featurecounts/` is generated deterministically by
`benchmarks/validation_fixtures.py` (verified byte-for-byte; offline, no
network). It is synthetic (`ENSG_SYN*` identifiers, not biological data) and
exercises realistic featureCounts layouts and annotation/version edge cases:

- `featurecounts_matrix.txt` — combined 6-sample featureCounts v2.0.6 matrix
  with standard `Geneid, Chr, Start, End, Strand, Length` annotation columns,
  multiple leading `#` comment lines (one with the featureCounts program/
  command, one non-program comment) and versioned IDs (`ENSG_SYN00001.19`).
- `per_sample/per_sample_1.txt` … `per_sample_6.txt` — equivalent per-sample
  featureCounts tables with one count column each and header comments.
- `annotation.tsv` — versioned IDs with extra columns (`gene_name`, `biotype`,
  `description`) plus two annotation-only genes with no counts.
- `annotation_unversioned.tsv` — same annotation without `.NN` version
  suffixes; explicit version-mismatch edge case (ids are never auto-stripped).
- `samples_mapping.tsv` / `samples_mapping_tables.tsv` — mappings with extra
  metadata columns (`Condition`, `Batch`, `Subject`, `Tissue`).
- `featurecounts_matrix_fractional.txt` — `--fraction`-style fractional values
  (`419.5`, `82.25`) for explicit reject/round policy checks.

## Validation cases and results

`benchmarks/featurecounts_validation.py` runs the adapter on the fixture and
records 8 cases in `docs/validation/counts_import_validation.tsv`,
`docs/validation/counts_import_validation.json` and
`docs/validation/counts_import_validation_report.md` (all 8 passed on
2026-12-30 local run):

| Case | Covered behaviour | Result |
|---|---|---|
| `realistic_matrix` | combined matrix, v2.0.6 comment parsing, versioned IDs, extra annotation/metadata columns, 2 annotation-only genes written to sidecar and reported as warning | passed |
| `realistic_tables` | 6 per-sample tables, identical gene set/order, same total counts as matrix | passed |
| `annotation_version_mismatch` | versioned counts vs unversioned annotation is a fatal error; error includes an explicit version-suffix diagnostic naming candidate pairs and states no automatic version stripping; no output written | passed |
| `fractional_reject_default` | default policy rejects 2 fractional values with values listed; no output written | passed |
| `fractional_round_explicit` | `--fractional-policy round` rounds explicitly, records `n_affected=2`, examples, and `fractional_counts_rounded` warning | passed |
| `mixed_comment_versions` | per-sample tables with mixed v2.0.6/v2.0.8 comments record `versions_observed=[2.0.6, 2.0.8]`, leave single `tool_version=null`, import succeeds | passed |
| `ambiguous_annotation_duplicate` | duplicate annotation `gene_id` rows fail explicitly, no output | passed |
| `extra_count_files_explicit` | unreferenced extra table requires `--allow-extra-count-files`; ignored file path and warning recorded | passed |

Unit tests in `tests/test_counts_import.py` continue to cover the full adapter
contract (CLI `--json`, exit codes, report, SHA-256 provenance, no-overwrite,
sample mapping errors, NA/negative/non-numeric values, etc.), and
`tests/test_validation_issue58.py` adds assertions on these realistic fixtures
and artifacts.

## Adapter change for version edge cases

Identifiers are still matched **exactly** and are never version-stripped,
aliased or remapped automatically. To make version-suffix mismatches explicit
rather than opaque, `counts_import.py` now appends a diagnostic to the fatal
annotation-compatibility error when an unknown count ID matches an annotation
ID only after removing a trailing `.<digits>` version suffix. The diagnostic
names affected pairs (for example `ENSG_SYN00001.19 -> ENSG_SYN00001`) and
still fails the import.

## Reproduce

Run the deterministic validation script, fixture verification and the relevant
unit tests:

```bash
python benchmarks/featurecounts_validation.py --out-dir docs/validation
python benchmarks/validation_fixtures.py verify --out-dir tests/fixtures/validation
python -m unittest discover -s tests -p "test_counts_import.py" -v
python -m unittest discover -s tests -p "test_validation_issue58.py" -v
```

## Artifacts

- `tests/fixtures/validation/featurecounts/` — realistic fixtures.
- `docs/validation/counts_import_validation.tsv` — per-case results.
- `docs/validation/counts_import_validation.json` — machine-readable case
  details (featureCounts provenance summary, fractional tracker, hashes).
- `docs/validation/counts_import_validation_report.md` — readable report.

## Limits

- Fixtures are synthetic; raw-read processing (FASTQ alignment, BAM/GTF
  handling, running featureCounts) stays external and is not validated here.
- Gene-level featureCounts outputs only: transcript-level `tximport`,
  Salmon/kallisto `quant.sf`, `lengthScaledTPM` and SAF/other non-standard
  layouts are not implemented or approximated.
- featureCounts accounting settings (strandness, multimapping/fraction,
  annotation used) are trusted externally; header command provenance is
  recorded but not interpreted against an expected invocation.
- Exact ID space/version matching is required; annotation-only genes are
  reported/sidecar-listed but never zero-filled.
- Status remains **experimental/opt-in** until reviewed; no workflow wiring or
  dependency changes were made.
