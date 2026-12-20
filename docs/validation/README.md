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
- `representative_workload_summary.md` and `representative_workload/` —
  representative 24-sample/3-model/2000-gene workload benchmark and resource
  calibration evidence (issue #34); snapshot in
  `benchmarks/baselines/representative_measured_2026-12-20.yaml`.

These are reproducible benchmark artifacts, not analytical fixtures used by the
pipeline; pipeline tests remain deterministic and lightweight.
