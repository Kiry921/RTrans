# Time-course validation: RTrans OLS vs limma-trend (issue #40)

- Generated (UTC): 2026-12-20T18:25:11Z
- R: R version 4.5.3 (2026-03-11); limma: 3.68.5
- Expression scale: log2(CPM + 1); library_size = sum of raw counts per sample
- RTrans: base R OLS per gene on log2(CPM+1), BH FDR within hypothesis family.
- Reference: limma::lmFit + limma::eBayes(trend = TRUE, robust = FALSE) on the same design matrix and expression matrix, BH FDR within hypothesis family.

## Dataset summaries

<table border='1' cellpadding='4' cellspacing='0'>
<tr><th>dataset</th><th>genes</th><th>samples</th><th>contrasts</th><th>pearson_effect_median</th><th>pearson_effect_min</th><th>direction_agreement_min</th></tr>
<tr><td>fixture_reference_6genes_12samples</td><td>6</td><td>12</td><td>9</td><td>1</td><td>1</td><td>1</td></tr>
<tr><td>synthetic_realistic_1500genes_36samples</td><td>1500</td><td>36</td><td>9</td><td>1</td><td>1</td><td>1</td></tr>
</table>

## Per-contrast concordance

<table border='1' cellpadding='4' cellspacing='0'>
<tr><th>dataset</th><th>hypothesis</th><th>contrast</th><th>n_compared</th><th>pearson_effect</th><th>spearman_effect</th><th>pearson_statistic</th><th>median_abs_effect_diff</th><th>direction_agreement</th><th>significant_ours</th><th>significant_limma</th><th>significant_overlap</th><th>jaccard_significant</th></tr>
<tr><td>fixture_reference_6genes_12samples</td><td>time_effect</td><td>time_trend</td><td>4</td><td>1</td><td>1</td><td>0.99999998587944</td><td>2.91433543964104e-15</td><td>1</td><td>3</td><td>3</td><td>3</td><td>1</td></tr>
<tr><td>fixture_reference_6genes_12samples</td><td>group_by_time</td><td>B_vs_A</td><td>4</td><td>1</td><td>0.8</td><td>0.999998510737201</td><td>8.85876189553731e-15</td><td>1</td><td>1</td><td>1</td><td>1</td><td>1</td></tr>
<tr><td>fixture_reference_6genes_12samples</td><td>within_subject_time_effect</td><td>within_subject_time_trend</td><td>4</td><td>1</td><td>1</td><td>0.999999991873592</td><td>2.94209101525666e-15</td><td>1</td><td>3</td><td>2</td><td>2</td><td>0.666666666666667</td></tr>
<tr><td>fixture_reference_6genes_12samples</td><td>timepoint_contrasts</td><td>6_vs_0</td><td>4</td><td>1</td><td>1</td><td>0.999999727901438</td><td>1.0325074129014e-14</td><td>1</td><td>3</td><td>3</td><td>3</td><td>1</td></tr>
<tr><td>fixture_reference_6genes_12samples</td><td>timepoint_contrasts</td><td>12_vs_0</td><td>4</td><td>1</td><td>1</td><td>0.999999946574395</td><td>4.66293670342566e-15</td><td>1</td><td>4</td><td>3</td><td>3</td><td>0.75</td></tr>
<tr><td>fixture_reference_6genes_12samples</td><td>time_effect</td><td>(pooled)</td><td>4</td><td>1</td><td>1</td><td>0.99999998587944</td><td>2.91433543964104e-15</td><td>1</td><td>3</td><td>3</td><td>3</td><td>1</td></tr>
<tr><td>fixture_reference_6genes_12samples</td><td>group_by_time</td><td>(pooled)</td><td>4</td><td>1</td><td>0.8</td><td>0.999998510737201</td><td>8.85876189553731e-15</td><td>1</td><td>1</td><td>1</td><td>1</td><td>1</td></tr>
<tr><td>fixture_reference_6genes_12samples</td><td>within_subject_time_effect</td><td>(pooled)</td><td>4</td><td>1</td><td>1</td><td>0.999999991873592</td><td>2.94209101525666e-15</td><td>1</td><td>3</td><td>2</td><td>2</td><td>0.666666666666667</td></tr>
<tr><td>fixture_reference_6genes_12samples</td><td>timepoint_contrasts</td><td>(pooled)</td><td>8</td><td>1</td><td>1</td><td>0.999999870213678</td><td>7.35522753814166e-15</td><td>1</td><td>7</td><td>6</td><td>6</td><td>0.857142857142857</td></tr>
<tr><td>synthetic_realistic_1500genes_36samples</td><td>time_effect</td><td>time_trend</td><td>1475</td><td>1</td><td>1</td><td>0.998902522762598</td><td>2.66453525910038e-15</td><td>1</td><td>290</td><td>279</td><td>275</td><td>0.935374149659864</td></tr>
<tr><td>synthetic_realistic_1500genes_36samples</td><td>group_by_time</td><td>B_vs_A</td><td>1475</td><td>1</td><td>1</td><td>0.998378465779463</td><td>4.66293670342566e-15</td><td>1</td><td>70</td><td>67</td><td>66</td><td>0.929577464788732</td></tr>
<tr><td>synthetic_realistic_1500genes_36samples</td><td>within_subject_time_effect</td><td>within_subject_time_trend</td><td>1475</td><td>1</td><td>1</td><td>0.99720458225325</td><td>2.55351295663786e-15</td><td>1</td><td>288</td><td>284</td><td>275</td><td>0.925925925925926</td></tr>
<tr><td>synthetic_realistic_1500genes_36samples</td><td>timepoint_contrasts</td><td>2_vs_0</td><td>1475</td><td>1</td><td>1</td><td>0.998787239538373</td><td>2.27595720048157e-15</td><td>1</td><td>55</td><td>60</td><td>53</td><td>0.854838709677419</td></tr>
<tr><td>synthetic_realistic_1500genes_36samples</td><td>timepoint_contrasts</td><td>7_vs_0</td><td>1475</td><td>1</td><td>1</td><td>0.998828299065214</td><td>2.27595720048157e-15</td><td>1</td><td>236</td><td>239</td><td>231</td><td>0.94672131147541</td></tr>
<tr><td>synthetic_realistic_1500genes_36samples</td><td>time_effect</td><td>(pooled)</td><td>1475</td><td>1</td><td>1</td><td>0.998902522762598</td><td>2.66453525910038e-15</td><td>1</td><td>290</td><td>279</td><td>275</td><td>0.935374149659864</td></tr>
<tr><td>synthetic_realistic_1500genes_36samples</td><td>group_by_time</td><td>(pooled)</td><td>1475</td><td>1</td><td>1</td><td>0.998378465779463</td><td>4.66293670342566e-15</td><td>1</td><td>70</td><td>67</td><td>66</td><td>0.929577464788732</td></tr>
<tr><td>synthetic_realistic_1500genes_36samples</td><td>within_subject_time_effect</td><td>(pooled)</td><td>1475</td><td>1</td><td>1</td><td>0.99720458225325</td><td>2.55351295663786e-15</td><td>1</td><td>288</td><td>284</td><td>275</td><td>0.925925925925926</td></tr>
<tr><td>synthetic_realistic_1500genes_36samples</td><td>timepoint_contrasts</td><td>(pooled)</td><td>2950</td><td>1</td><td>1</td><td>0.998842921613425</td><td>2.27595720048157e-15</td><td>1</td><td>291</td><td>299</td><td>284</td><td>0.928104575163399</td></tr>
</table>

## Interpretation

- Effect sizes and t-statistics are compared on matched gene/contrast rows; Pearson/Spearman correlations quantify agreement.
- Significance overlap uses BH FDR <= 0.05 and is expected to differ most at small n / low counts because limma-trend borrows variance information across genes while RTrans uses per-gene OLS.
- The deterministic synthetic dataset is generated with negative-binomial counts and explicit time, group and group-by-time effects; it is a reproducibility benchmark, not a biological validation dataset.
- Limitations: linear trend only (spline block F-tests are not covered by the limma contrast comparison), fixed subject effects, no random/mixed models, independent errors assumed by both methods.

