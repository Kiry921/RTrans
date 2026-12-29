# Importing featureCounts outputs into RTrans (optional adapter, issue #47)

`bin/rtrans-import-counts.py` is an optional, standalone adapter that imports
external **featureCounts gene-level** results into the validated raw-counts
contract consumed by RTrans (`workflow/scripts/count_io.R`).

RTrans itself still starts from raw-count matrices/files and **does not process
FASTQ/BAM reads**. Alignment and featureCounts run externally; this adapter only
validates and converts their outputs. It is **not** part of the Snakemake DAG,
`snakemake all` or the default install/runtime, and it adds **no dependencies**
(pure Python standard library + the repository's pure-Python `rtrans_core`
helpers). No R/tximport code is invoked.

## Supported routes

Two input shapes from the standard `featureCounts` program are supported:

| `--format` | `--counts` | Description |
| --- | --- | --- |
| `featurecounts-matrix` (default) | one file | Combined featureCounts output with multiple BAM/sample count columns (e.g. `featureCounts -a annotation.gtf -o featurecounts.txt *.bam`). |
| `featurecounts-tables` | directory | One featureCounts output table per sample (one sample count column each, e.g. `-o sample.txt sample.bam`). |

Expected featureCounts table layout:

- optional leading `#` comment lines (parsed for provenance, e.g.
  `# Program:featureCounts v2.0.6; Command:"featureCounts" ...`);
- header: `Geneid` optionally followed by the standard annotation columns
  `Chr, Start, End, Strand, Length`, then one or more count columns
  (`Geneid` followed directly by count columns is also accepted);
- one row per gene; tab-separated; count cells must be finite non-negative
  numbers (integers by default, see fractional policy below).

Any other header/metadata layout is rejected explicitly. The adapter does not
re-interpret BAM/GTF inputs; the featureCounts command string from the header
comment is recorded in the manifest when present (otherwise the tool version is
recorded as unavailable, never invented).

## Required inputs

### 1. Samples mapping TSV (`--samples`)

A TSV with a header row containing:

- `Sample names` (configurable with `--sample-column`) — RTrans sample names;
- `count_column` for `featurecounts-matrix` or `File names` for
  `featurecounts-tables` (override with `--source-column`).

Additional columns (e.g. `Condition`, `Batch`, `Subject`) are copied unchanged
to the normalized `samples.tsv`. The source column itself is removed from the
output samples table.

- In `featurecounts-matrix` mode every matrix count column must be mapped to
  exactly one sample and every mapping source must exist in the matrix (no
  silent dropping of samples/columns).
- In `featurecounts-tables` mode `File names` are paths relative to the
  `--counts` directory; each mapped file must exist, must contain exactly one
  sample count column, and all tables must have identical gene IDs in identical
  order. Unreferenced files in the directory are an error unless
  `--allow-extra-count-files` is passed explicitly (then they are listed in the
  manifest warning).
- Sample names must be non-empty, unique, safe as file names (no path
  separators/control characters), and must not collide only by letter case.
- Do not use commas in sample names with the default RTrans
  `merge_samples_separator: ","`; emitted direct files `<sample><suffix>`
  nevertheless take precedence over merged parts.

### 2. Gene annotation/ID table (`--annotation`)

A TSV with a `gene_id` column (override with `--annotation-gene-column`) that
defines the expected gene identifier universe — normally exported from the same
GTF/annotation used to run featureCounts. Example:

```tsv
gene_id	gene_name	biotype
ENSG00000000003	TSPAN6	protein_coding
ENSG00000000005	TNMD	protein_coding
```

This is a **gene annotation table**, not the RTrans sample/heatmap annotations
file `config/annotations.tsv`. Optional `gene_name` values are copied to the
`unmapped_annotation_genes.tsv` sidecar when present.

Identifier validation is exact string matching: count gene IDs missing from the
annotation are a fatal error; identifiers are never version-stripped, aliased or
remapped automatically. Annotation genes with no counts are never zero-filled:
they are written to `unmapped_annotation_genes.tsv`, listed in the manifest
(`annotation.unmapped_annotation_genes`) and reported as an explicit warning.
Pass `--require-all-annotation-genes` to make any uncovered annotation gene a
fatal error instead.

### 3. Counts fraction policy

Matches `workflow/scripts/count_io.R` / `counts.fractional_policy`:

- `--fractional-policy reject` (default): fractional count values are rejected
  with the affected count/values in the error message;
- `--fractional-policy round`: fractional values are rounded to the nearest
  integer (R/Python IEEE round-half-to-even, tolerance `1e-8` like
  `count_io.R`) and the number, action and examples are recorded in
  `import_manifest.json` (`validation.fractional_counts`) and a
  `fractional_counts_rounded` warning.

NA/empty/NaN/Inf, non-numeric and negative values are always rejected; missing
values are never converted to zero.

## Example

```bash
python bin/rtrans-import-counts.py \
  --format featurecounts-matrix \
  --counts tests/fixtures/counts_import/featurecounts_matrix.txt \
  --samples tests/fixtures/counts_import/samples_mapping.tsv \
  --annotation tests/fixtures/counts_import/annotation.tsv \
  --out-dir imported_counts \
  --report report.html \
  --json

# Per-sample featureCounts tables instead of a combined matrix:
python bin/rtrans-import-counts.py \
  --format featurecounts-tables \
  --counts tests/fixtures/counts_import/featurecounts_tables \
  --samples tests/fixtures/counts_import/samples_mapping_tables.tsv \
  --annotation tests/fixtures/counts_import/annotation.tsv \
  --out-dir imported_tables
```

Output directory (must not exist or be empty; existing files are never
overwritten):

```
imported_counts/
  counts/
    <sample>.txt             # two tab-separated columns: gene_id, integer count; no header
  samples.tsv                # 'Sample names' + metadata columns (source column removed)
  import_manifest.json       # provenance, SHA-256, parameters, validation, outputs
  unmapped_annotation_genes.tsv  # only when annotation genes have no counts
  report.html                # optional --report (relative paths are inside --out-dir)
```

Use the imported directory in `config.yaml`:

```yaml
samples: imported_counts/samples.tsv
counts:
  dir: imported_counts/counts
  suffix: .txt
  table: null
  fractional_policy: reject   # imported values are already integers
```

The manifest also records this reference under `rtrans_config`. Add your
model/design metadata columns to the samples mapping (they are carried into
`samples.tsv`) before running `python bin/check_config.py config.yaml`.

## Validation and provenance

All validation happens before any output file is written; failures exit with
code 1 (CLI usage errors exit 2) and leave `--out-dir` untouched:

- input paths/types, non-empty/non-overwriting `--out-dir`;
- samples mapping required columns, non-empty unique safe sample names and
  source values, one-to-one mapping to matrix count columns or per-sample files;
- featureCounts header (`Geneid`, metadata prefix, count columns), rectangular
  rows, unique non-empty gene IDs, identical gene order across tables;
- numeric finite non-negative counts, no NA/empty/Inf values, fractional policy;
- annotation table required column, unique non-empty gene IDs, count-gene
  coverage (unknown count IDs fail), explicit unmapped annotation list;
- output contract: per-sample integer files `<sample><suffix>` compatible with
  `count_io.R`, `samples.tsv` with first column `Sample names`.

`import_manifest.json` (`kind: rtrans_counts_import`, `schema_version: 1`)
records:

- adapter tool name/version/Python version and UTC `created_at`;
- source format, input counts path, featureCounts tool name/version/command
  parsed from header comment lines (or explicit unavailable status);
- input files with role, path, byte size and SHA-256 (samples mapping,
  annotation, matrix or each count table);
- all parameters (columns, fractional policy/tolerance, suffix, flags);
- per-sample source, output file, gene count, library size, SHA-256/size;
- annotation coverage counts, unmapped examples/file reference;
- count summary (`n_genes`, `n_samples`, `total_counts`, `zero_count_values`,
  `genes_sha256`, layout);
- validation checks, fractional policy report, warnings, empty errors list;
- output files with SHA-256/size and `rtrans_config` reference.

With `--json` the full manifest is printed to stdout (errors print
`{"status": "error", "error": ...}` and exit 1). Outputs are deterministic:
identical inputs yield byte-identical count files, `samples.tsv` and manifest
(apart from `created_at`). `--report` optionally writes a self-contained HTML
summary.

## Limitations

- **No raw-read processing.** FASTQ alignment, BAM generation and featureCounts
  are external; RTrans does not run them and this adapter does not either.
- **featureCounts gene-level outputs only in this adapter.** Salmon/kallisto
  `quant.sf` / tx2gene transcript-to-gene aggregation and R `tximport`
  (e.g. `lengthScaledTPM`) are not implemented or approximated here; use an
  external quantification/import route and feed gene-level counts through this
  adapter (or a future adapter) explicitly.
- **Exact identifiers only.** No automatic Ensembl version stripping, symbol
  aliasing or case normalization; count and annotation identifiers must match
  exactly. Annotation-only genes are reported, not zero-filled.
- **Trusts featureCounts accounting settings.** Multimapping/fractional mode
  (`--fraction`), strandness and annotation used must be chosen externally; the
  header comment command is recorded as provenance but not interpreted or
  validated against an expected invocation.
- **Strict sample mapping.** Matrix mode requires a complete one-to-one mapping
  of matrix count columns; tables mode requires one count column per table and
  rejects unreferenced files unless `--allow-extra-count-files` is explicit.
- **Not wired into the workflow.** There is no Snakemake rule, no `snakemake
  all` integration, and no environment/lockfile change; the adapter is a
  standalone pre-processing CLI.
- **Guarded against overwriting.** A non-empty `--out-dir` is rejected; choose a
  new directory or remove the old one explicitly.

## Fixture and tests

A small synthetic end-to-end fixture lives in
`tests/fixtures/counts_import/` (4 synthetic samples, 8 synthetic genes, both
matrix and per-sample table routes plus annotation and mappings). Tests in
`tests/test_counts_import.py` cover happy paths, existing config-validation
compatibility, sample-mapping errors, identifier/annotation mismatches,
NA/negative/non-numeric/fractional values, explicit fractional rounding,
provenance SHA-256, CLI `--json`/exit codes/report, deterministic output and
no-overwrite behaviour.

## Validation status (issue #58)

**Experimental validation, pending review.** Realistic synthetic featureCounts
fixtures with versioned IDs, extra annotation/metadata columns, comment
variants and annotation/version/fraction edge cases live in
`tests/fixtures/validation/featurecounts/`; results and limits are documented
in [featurecounts_validation.md](featurecounts_validation.md) with artifacts
under `docs/validation/counts_import_validation_*`.
