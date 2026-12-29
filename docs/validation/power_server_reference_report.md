# Power validation: independent R Monte-Carlo and edgeR reference (issue #58)

- Status: **experimental validation** (issue #58), run on `eimb2`.
- Generated (UTC): 2026-12-29T23:46:56Z
- R: R version 4.5.3 (2026-03-11); edgeR: 4.10.7; jsonlite: 2.0.0
- R Monte-Carlo: independent vectorised `rnbinom` / gamma-Poisson simulation with the same `log2(count+1)` OLS/paired t test.
- edgeR reference: `edgeR::glmFit` + `edgeR::glmLRT` on simulated raw counts with fixed dispersion and equal library offsets (edgeR/DESeq2-style NB GLM count test; paired design uses subject fixed effects).

## Per-scenario comparison

| scenario | design | disp | n | rtrans | R MC | diff vs R MC | edgeR | diff vs edgeR |
|---|---|---|---|---|---|---|---|---|
| two_group_lowdisp_smallfc_n8 | two_group | 0.02 | 8 | 0.9637 | 0.9645 | -0.0008 | 0.9820 | -0.0182 |
| two_group_moddisp_largefc_n8 | two_group | 0.1 | 8 | 0.9567 | 0.9605 | -0.0038 | 0.9890 | -0.0323 |
| two_group_highdisp_modfc_n16 | two_group | 0.3 | 16 | 0.8858 | 0.8732 | 0.0125 | 0.9270 | -0.0413 |
| two_group_lowcount_pseudocount_n12 | two_group | 0.1 | 12 | 0.8377 | 0.8445 | -0.0068 | 0.8980 | -0.0603 |
| two_group_large_n_subtlefc_n30 | two_group | 0.05 | 30 | 0.9643 | 0.9653 | -0.0010 | 0.9720 | -0.0077 |
| paired_moddisp_lfc0.6_n6 | paired | 0.1 | 6 | 0.9992 | 0.9998 | -0.0005 | 1.0000 | -0.0008 |
| paired_highdisp_lfc0.8_n10 | paired | 0.2 | 10 | 0.9998 | 0.9998 | 0.0000 | 1.0000 | -0.0002 |
| multi_group_contrast_disp0.08_n8 | multi_group | 0.08 | 8 | 0.9995 | 0.9995 | 0.0000 | 1.0000 | -0.0005 |

## Summary

- Scenarios: 8; with rtrans-power values: 8; with edgeR values: 8.
- Max |rtrans - R MC|: 0.0125.
- Max |rtrans - edgeR|: 0.06025.

## Limits

- The R Monte-Carlo reference validates implementation/independence of the same log2(count+1) test scale; it does not validate that the test scale is optimal for count data.
- edgeR uses a raw-count NB GLM log-mean contrast (different estimand/scale, no pseudocount) and asymptotic LRT; systematic differences from `log2(count+1)` OLS are expected and recorded, not tuned away.
- Paired edgeR reference uses subject fixed effects with conditional Poisson dispersion=0 because the simulated shared gamma frailty is absorbed by subject intercepts; this matches the conditional model but not an arbitrary real paired dataset with additional biological overdispersion.
- No FDR/multi-gene simulation, library-size normalization or unequal group sizes are covered; rtrans-power remains experimental/opt-in.

