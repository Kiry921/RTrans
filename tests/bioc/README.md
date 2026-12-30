# Bioconductor integration / numerical regression tests (issue #8)

These tests exercise the real statistical stack on a small deterministic
fixture (`tests/fixtures/bioc/`) in the separate pinned Linux CI job
`bioc-integration` (environment: `workflow/envs/rtrans-bioc-ci.yaml`,
R 4.5 / Bioconductor 3.22).

## What is covered

- **DESeq2 + apeglm** (`step_modern_de.R`): forward contrast
  (`Condition: treatment vs control`) applies `apeglm` and records the
  `DESeq2 + apeglm` label/output file; the reversed contrast
  (`control vs treatment`) uses the same named coefficient with sign `-1`
  and flips the effect direction. Shrinkage is verified to change at least
  some log2FC values versus MLE.
- **limma-voom / limma-trend**: output tables, contrast/effect label,
  significant up/down genes and effect direction agree with the fixture
  design and the reviewed baseline.
- **edgeR QL F-test (`edger_ql`, issue #73)**: `de_edger_ql.tsv` contract
  columns, forward/reverse contrast direction and exact sign flip, explicit
  coefficient and interaction-design coefficient mapping, no-signal fixture
  behaviour, no-silent-fallback manifest metadata (edgeR version/provenance,
  TMM/`normLibSizes`, `estimateDisp(robust=TRUE)`,
  `glmQLFit(robust=TRUE, legacy=FALSE)`, `glmQLFTest`, BH unsorted
  `topTags`), volcano/MA plots and legacy CPM parity.
- **WGCNA** (`step_wgcna.R`): module detection on the same validated counts,
  eigengenes, module-trait correlations (Condition/Batch) and module
  assignments are produced; repeated runs are deterministic within tolerance.
- **Quarto rendering**: `tests/bioc/write_report_params.py` writes validated
  `report_params.json` / `summary_report_params.json` via
  `workflow/scripts/report_params.py`, then `model_report.qmd` and
  `summary_report.qmd` are rendered and checked for method labels, contrast
  direction and skipped steps.
- **Clean and repeated runs**: stale files/plots are removed on rerun;
  numerical TSV outputs are compared within `repeated_run_abs`; switching to
  a subset of features removes the now-skipped outputs and records only the
  requested features (with `deseq2_shrinkage` null when DESeq2 is skipped).
- **Missing artifacts/inputs**: missing counts table, missing WGCNA groups
  and an artifact deleted after a run must fail explicitly (`check_results.py`
  reports the missing manifest file instead of silently substituting it).
- **Legacy parity**: the legacy `results/CPMs.tsv` + raw-counts alignment path
  is compared against the plain modern path on the same fixture within
  `legacy_parity_abs` (all fixture genes present, no silent zero-fill or
  dropped raw genes).
- **Correlation-aware gene sets (issue #77):**
  `tests/test_correlation_genesets_bioc.R` runs real `camera`/`fry`/`roast`
  (factor contrast, coefficient, interaction, size filters/missing genes,
  determinism, singular-design skip), applicable cached `kegga` and `goana`
  (when the OrgDb/GO packages are installed), an optional KEGG REST smoke test
  (`RTRANS_TEST_KEGG_REST=1`), and explicit non-applicable organism skips; see
  [docs/correlation_aware_genesets.md](../../docs/correlation_aware_genesets.md).

## Running

```bash
# inside workflow/envs/rtrans-bioc-ci.yaml (Linux):
Rscript tests/test_bioc_integration.R
```

Diagnostics are written under `--artifacts-dir` (default:
`$RTRANS_BIOC_ARTIFACT_DIR`, otherwise a temporary directory):
`work/logs/*.log`, generated results, `observed_metrics.json`,
`session_info.txt`, `baseline.json` and, on failure,
`failure_diagnostics.txt`. CI archives the whole directory with
`actions/upload-artifact` using `if: always()` so failed runs retain logs,
results, observed-vs-expected metric diffs and manifest diagnostics.

## Updating baselines

`tests/reference/bioc/baseline.json` stores reviewed reference metrics,
tolerances and structural thresholds:

- `expected` — expected medians of the log2 effects for the synthetic
  4x up / 0.25x down design (DESeq2+apeglm forward/reverse, limma-voom,
  limma-trend, edgeR QL forward/reverse);
- `tolerances` — `log2fc_abs`, `cross_method_abs`, `legacy_parity_abs`,
  `repeated_run_abs`;
- `thresholds` — minimum direction fraction, significant gene counts, WGCNA
  module/soft-power/gene ranges;
- `labels` — reviewed method/effect labels.

Update only after a deliberate fixture, method or pinned-environment change
(and after reviewing the CI artifacts/diff):

```bash
Rscript tests/bioc/update_baselines.R
# review:
git diff tests/reference/bioc/baseline.json
```

The helper runs `tests/test_bioc_integration.R --update-baselines`, which
re-runs the full suite and writes the observed metrics into `expected` while
preserving tolerances/thresholds and updating `reviewed.date`. Do not accept
the new JSON blindly: check `failure_diagnostics.txt` / `observed_metrics.json`
from the failed run, confirm the change is scientifically expected, and
commit the baseline together with the fixture or environment change.

## Fixture provenance

`tests/fixtures/bioc/generate_fixture.py` regenerates `samples.tsv`,
`wgcna_groups.tsv`, `counts.tsv` and `legacy/CPMs.tsv` deterministically
(seed `20261218`, 80 genes x 8 samples, 10 up and 10 down genes, three
co-expression blocks). Committed fixture files are the source of truth; run
the generator only when intentionally changing the fixture and update the
baseline afterwards.
