# edgeR/limma robustness and sensitivity validation (issue #80)

## Scope

Validation of the issue #80 extensions:

- `de_uncertainty` includes `edger_ql` via the canonical DE method registry and
  reports an explicit `NA` CI for edgeR QL (the committed `de_edger_ql.tsv`
  contract has `logFC`, `logCPM`, `F`, `pvalue`, `padj` but no per-gene
  SE/df.total). Consensus adapts to the number of available methods while
  preserving `all3`/`majority2`/`any`/`none` for three-method fixtures.
- `robustness` opt-in paths: edgeR QL full fit + leave-one-sample-out sign
  stability (`edger_ql_loo`, with `edger_ql_max_loo_samples` guard),
  voom sample/quality-weight sensitivity (`voom_sample_weights`), and paired
  correlated-block sensitivity (`correlated_subject_sensitivity`,
  `limma::duplicateCorrelation` + `lmFit(block=subject, correlation=consensus)`).
- `batch_sensitivity` opt-in `count_model: edgeR_ql` with separate exploratory
  `batch_sensitivity_count_{design,summary,genes}.tsv` outputs, preserving all
  OLS outputs/columns and never modifying counts.

## Environment and commands

Server `eimb2`, production R environment `/local/klimovKA/envs/rtrans`
(R 4.5.3, limma 3.68.5, edgeR 4.10.7):

```bash
Rscript tests/test_de_method_registry.R
Rscript tests/test_advanced_steps.R
Rscript tests/test_batch_sensitivity.R
Rscript bin/check_r_syntax.R
```

Local Python (Python 3.12):

```bash
python -m unittest discover -s tests -p "test_de_method_registry.py" -v
python -m unittest discover -s tests -p "test_advanced_steps.py" -v
python -m unittest discover -s tests -p "test_advanced_steps_wiring.py" -v
python -m unittest discover -s tests -p "test_batch_sensitivity.py" -v
python bin/check_config.py config/config.yaml
python bin/gen_config_reference.py --check
```

## Observed outcomes (2026-12-30)

- All four R commands completed with exit code 0:
  - DE registry drift tests passed (including the updated
    `de_uncertainty` consumer subset with `edger_ql`);
  - advanced R step tests passed, including the 3-subject x 2-condition paired
    fixture (`paired_correlated_status=ok`, finite consensus correlation,
    LOO sample guard keeping the full edgeR QL fit while skipping LOO, and the
    missing-subject paired guard);
  - batch sensitivity tests passed, including `count_model: edgeR_ql` on the
    synthetic unconfounded/confounded fixtures (count outputs written,
    `known_batch` rank-deficient guard explicit, OLS tables unchanged);
  - `bin/check_r_syntax.R` reported `OK: R syntax valid for 70 files`.
- All Python unit test modules above passed; `check_config.py` validated the
  repository config; `gen_config_reference.py --check` matched the regenerated
  configuration reference.

## Limitations / follow-up

- CI R tests without Bioconductor packages still exercise the guarded
  unavailable/skip branches; the full edgeR/voom positive paths are validated
  in the server production environment above.
- The correlated-block path is a sensitivity diagnostic with a different
  estimand (population-level exchangeable subject effects vs conditional
  fixed-subject effects); primary `modern_de` models remain fixed-subject.
- A dedicated end-to-end production `modern_de` + advanced-step run with real
  edgeR/limma fixtures is recommended before release tagging; the current
  validation uses deterministic synthetic fixtures.
