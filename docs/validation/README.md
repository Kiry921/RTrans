# Validation reports

This directory stores reproducible validation/benchmark reports produced on the
`eimb2` server in the production env (R 4.5.3, limma 3.68.5):

- `concordance_report.md`, `concordance_metrics.tsv`,
  `concordance_summary.json` — time-course OLS vs limma-trend concordance
  (issue #40); reproduce with
  `Rscript benchmarks/time_course_limma_concordance.R --root . --out-dir <dir>`.
- `paired_design_scaling.md`, `paired_design_scaling.tsv`,
  `paired_design_scaling.json` — fixed subject-effect design growth and
  `limma::duplicateCorrelation` assessment (issue #41); reproduce with
  `Rscript benchmarks/paired_design_scaling.R --root . --out-dir <dir>`.
- `paired_random_effects_assessment.md` — decision note on fixed vs
  random/correlated-block subject effects and inference scope (issue #41).
- `inferential_e2e_fixture.md` — offline deterministic inferential Snakemake
  end-to-end CI fixture (`ci_inferential`, issue #55): profile contract,
  local reproduction commands, verifier expectations and failure artifacts.
- `representative_workload_summary.md` and `representative_workload/` —
  representative 24-sample/3-model/2000-gene workload benchmark and resource
  calibration evidence (issue #34); snapshot in
  `benchmarks/baselines/representative_measured_2026-12-20.yaml`.
- `time_course_realistic_report.md`, `time_course_realistic_metrics.tsv`,
  `time_course_realistic_summary.json`,
  `time_course_realistic_diagnostics.tsv` — realistic longitudinal fixture
  validation (RTrans OLS vs limma-trend, sensitivity diagnostics; issue #58);
  reproduce with
  `Rscript benchmarks/time_course_realistic_validation.R --root . --out-dir <dir>`.
- `power_validation_report.md`, `power_validation_results.tsv`,
  `power_validation_summary.json` — prospective power validation against an
  independent analytic delta-method reference (issue #58); reproduce with
  `python benchmarks/power_reference_validation.py --out-dir <dir>`.
- `power_server_reference_report.md`, `power_server_reference.tsv`,
  `power_server_reference.json` — independent R Monte-Carlo and edgeR
  count-GLM power reference run on `eimb2` (issue #58); reproduce with
  `Rscript benchmarks/power_reference_benchmark.R --root . --out-dir <dir>`.
- `counts_import_validation_report.md`, `counts_import_validation.tsv`,
  `counts_import_validation.json` — featureCounts adapter validation on
  realistic multi-sample matrix/per-sample tables and annotation/version edge
  cases (issue #58); reproduce with
  `python benchmarks/featurecounts_validation.py --out-dir <dir>`.

- `real_atlant_baseline_refresh.md` — refreshed real-data Atlant baseline
  comparison (issue #56): same 184 samples/13 models and DE counts, added
  `gene_families`/`overview` outputs and manifest/metadata/artifact changes.
- `robustness_batch_edger_sensitivity.md` — validation record for issue #80
  (registry-driven `de_uncertainty` with edgeR QL explicit NA CI, opt-in
  robustness edgeR QL LOO / voom sample weights / paired correlated-block
  sensitivity, opt-in batch `count_model: edgeR_ql` separate outputs).

These are reproducible benchmark artifacts, not analytical fixtures used by the
pipeline; pipeline tests remain deterministic and lightweight. Issue #58
validation reports are **experimental validation** artifacts pending review
(see `docs/time_course_validation.md`, `docs/power_validation.md` and
`docs/featurecounts_validation.md`).
