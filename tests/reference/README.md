# Test reference fixtures

- `repo_analysis_plan.json` — drift-check snapshot of the analysis plan generated
  from the tracked repository configuration and profiles
  (`config/config.yaml` + `workflow/organisms.yaml`) in a clean checkout with no
  generated `resources/` caches. It is **not** a runtime artifact and not the
  canonical runtime plan: Snakemake rule `analysis_plan` writes
  `<results_dir>/analysis_plan.json` (and the converter writes an informational
  `<out-dir>/analysis_plan.json` next to generated `config.yaml`).
  `tests/test_analysis_plan.py` regenerates the plan from the repository inputs
  and compares it to this fixture using line-ending-normalized SHA-256.
  Regenerate only after reviewing config/profile changes, from a clean checkout:

  ```bash
  python workflow/scripts/analysis_plan.py --root . --config config/config.yaml \
    --out tests/reference/repo_analysis_plan.json
  ```

- `bioc/baseline.json` — reviewed reference metrics for the Bioconductor
  integration fixture (see `tests/test_bioc_ci.py`).

- `real_atlant_2026/` — compact recipe, configuration snapshot and baseline
  (metrics, manifest checksums, environment/run provenance, refresh policy) of
  the full real-data Linum Atlant reference run covering the expanded workflow
  (`snakemake all`, `check_results`, `check_run`), issue #42, refreshed on the
  current code per #56. Raw counts and annotation tables are not stored in
  git; see its `README.md`, `tests/test_real_reference_run.py` and
  `tests/reference/refresh_real_atlant_baseline.py`. Pre-release freshness is
  checked by `python bin/check_release_readiness.py --require-fresh`.
