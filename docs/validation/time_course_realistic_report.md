# Time-course realistic longitudinal validation (issue #58)

- Status: **experimental validation** (issue #58); time-course OLS remains
  opt-in/experimental decision support, not production-validated.
- Generated (UTC): 2026-12-29T23:48:29Z
- R: R version 4.5.3 (2026-03-11); limma: 3.68.5
- Fixture: deterministic synthetic negative-binomial realistic longitudinal design (2 groups x 4 subjects x timepoints 0/3/14 days = 24 samples, 200 genes; `tests/fixtures/validation/time_course`). Not biological data.
- Expression scale: log2(CPM+1) with library size = sum of validated raw counts per sample.
- RTrans: base R OLS per gene, fixed subject effects, BH FDR within each hypothesis family.
- Reference: limma::lmFit + limma::eBayes(trend = TRUE, robust = FALSE) on same design/expression matrix, BH FDR within each hypothesis family.

## Dataset summary

- Model-valid samples: 24; genes: 200; limma rows: 1000; RTrans ok rows: 960; contrasts: 9.
- Effect Pearson min/median: 1.0000 / 1.0000; Spearman min: 1.0000.
- t-statistic Pearson min: 0.9973; direction agreement min: 1.0000; max median |effect diff|: 6.54e-15.
- Significant rows (pooled across hypotheses): RTrans 99, limma 106, overlap 98; Jaccard min: 0.8846.
- Sensitivity diagnostics warnings: 0 (); inferential support: standard_caution.

## Per-contrast concordance

<table border='1' cellpadding='4' cellspacing='0'>
<tr><th>hypothesis</th><th>contrast</th><th>n_compared</th><th>pearson_effect</th><th>spearman_effect</th><th>pearson_statistic</th><th>median_abs_effect_diff</th><th>direction_agreement</th><th>significant_ours</th><th>significant_limma</th><th>significant_overlap</th><th>jaccard_significant</th></tr>
<tr><td>time_effect</td><td>time_trend</td><td>192</td><td>1</td><td>1</td><td>0.999285403709931</td><td>2.80331313717852e-15</td><td>1</td><td>24</td><td>24</td><td>23</td><td>0.92</td></tr>
<tr><td>group_by_time</td><td>B_vs_A</td><td>192</td><td>1</td><td>1</td><td>0.998398013677085</td><td>6.43929354282591e-15</td><td>1</td><td>34</td><td>37</td><td>34</td><td>0.918918918918919</td></tr>
<tr><td>within_subject_time_effect</td><td>within_subject_time_trend</td><td>192</td><td>1</td><td>1</td><td>0.997283776011746</td><td>5.29611077215719e-15</td><td>1</td><td>23</td><td>26</td><td>23</td><td>0.884615384615385</td></tr>
<tr><td>timepoint_contrasts</td><td>3_vs_0</td><td>192</td><td>1</td><td>1</td><td>0.999047192958979</td><td>6.53643805748061e-15</td><td>1</td><td>1</td><td>1</td><td>1</td><td>1</td></tr>
<tr><td>timepoint_contrasts</td><td>14_vs_0</td><td>192</td><td>1</td><td>1</td><td>0.999261556972869</td><td>3.87190279838023e-15</td><td>1</td><td>17</td><td>18</td><td>17</td><td>0.944444444444444</td></tr>
<tr><td>time_effect</td><td>(pooled)</td><td>192</td><td>1</td><td>1</td><td>0.999285403709931</td><td>2.80331313717852e-15</td><td>1</td><td>24</td><td>24</td><td>23</td><td>0.92</td></tr>
<tr><td>group_by_time</td><td>(pooled)</td><td>192</td><td>1</td><td>1</td><td>0.998398013677085</td><td>6.43929354282591e-15</td><td>1</td><td>34</td><td>37</td><td>34</td><td>0.918918918918919</td></tr>
<tr><td>within_subject_time_effect</td><td>(pooled)</td><td>192</td><td>1</td><td>1</td><td>0.997283776011746</td><td>5.29611077215719e-15</td><td>1</td><td>23</td><td>26</td><td>23</td><td>0.884615384615385</td></tr>
<tr><td>timepoint_contrasts</td><td>(pooled)</td><td>384</td><td>1</td><td>1</td><td>0.99923596494029</td><td>5.22498710964214e-15</td><td>1</td><td>18</td><td>19</td><td>18</td><td>0.947368421052632</td></tr>
</table>

## Sensitivity diagnostics on the realistic and sparse designs

<table border='1' cellpadding='4' cellspacing='0'>
<tr><th>dataset</th><th>code</th><th>severity</th><th>metric</th><th>value</th><th>threshold</th><th>detail</th></tr>
<tr><td>realistic_fixture_200genes_24samples</td><td>low_residual_df</td><td>info</td><td>min_residual_df</td><td>15</td><td>&lt; 3 residual df</td><td>minimum residual df across estimable models is 15</td></tr>
<tr><td>realistic_fixture_200genes_24samples</td><td>minimal_timepoint_coverage</td><td>info</td><td>n_model_timepoints</td><td>3</td><td>&gt; min_timepoints=2</td><td>3 model-valid timepoints (&gt; min_timepoints=2)</td></tr>
<tr><td>realistic_fixture_200genes_24samples</td><td>sparse_or_missing_timepoints</td><td>info</td><td>sparse_timepoints;missing_timepoints</td><td>0;0</td><td>0;0</td><td>no sparse or missing requested timepoints (sparse=0, missing=0)</td></tr>
<tr><td>realistic_fixture_200genes_24samples</td><td>sparse_or_missing_group_cells</td><td>info</td><td>sparse_group_cells;missing_group_cells</td><td>0;0</td><td>0;0</td><td>no sparse or missing group x timepoint cells (sparse=0, missing=0)</td></tr>
<tr><td>realistic_fixture_200genes_24samples</td><td>small_timepoint_sample_size</td><td>info</td><td>min_observed_timepoint_samples</td><td>8</td><td>&lt; 3 samples</td><td>minimum observed samples per timepoint is 8 (&gt;= 3)</td></tr>
<tr><td>realistic_fixture_200genes_24samples</td><td>small_sample_size</td><td>info</td><td>n_model_valid</td><td>24</td><td>&lt; max(min_samples=6, 6)</td><td>24 model-valid samples (&gt;= 6)</td></tr>
<tr><td>realistic_fixture_200genes_24samples</td><td>few_tested_genes</td><td>info</td><td>genes_tested</td><td>192/200</td><td>&gt;= 1 tested gene</td><td>192/200 genes contributed at least one estimable test (960 ok gene-contrast rows)</td></tr>
<tr><td>realistic_fixture_200genes_24samples</td><td>inferential_interpretation</td><td>info</td><td>sensitivity_warnings</td><td>0</td><td>0 warnings</td><td>design passes minimum sensitivity checks; inferential results remain associational (OLS on log2(CPM+1), fixed subject effects, independent errors) and require biological validation</td></tr>
<tr><td>sparse_reference_6genes_9samples</td><td>low_residual_df</td><td>info</td><td>min_residual_df</td><td>4</td><td>&lt; 3 residual df</td><td>minimum residual df across estimable models is 4</td></tr>
<tr><td>sparse_reference_6genes_9samples</td><td>minimal_timepoint_coverage</td><td>info</td><td>n_model_timepoints</td><td>3</td><td>&gt; min_timepoints=2</td><td>3 model-valid timepoints (&gt; min_timepoints=2)</td></tr>
<tr><td>sparse_reference_6genes_9samples</td><td>sparse_or_missing_timepoints</td><td>warning</td><td>sparse_timepoints;missing_timepoints</td><td>2;1</td><td>0;0</td><td>2 sparse and 1 missing requested timepoint(s): trajectories/cells remain flagged and are not imputed</td></tr>
<tr><td>sparse_reference_6genes_9samples</td><td>sparse_or_missing_group_cells</td><td>warning</td><td>sparse_group_cells;missing_group_cells</td><td>1;1</td><td>0;0</td><td>1 sparse and 1 missing group x timepoint cell(s): group-specific trends rely on unequal support</td></tr>
<tr><td>sparse_reference_6genes_9samples</td><td>small_timepoint_sample_size</td><td>warning</td><td>min_observed_timepoint_samples</td><td>2</td><td>&lt; 3 samples</td><td>minimum observed samples per timepoint is 2 (&lt; 3): means/variances at that timepoint are unstable</td></tr>
<tr><td>sparse_reference_6genes_9samples</td><td>small_sample_size</td><td>info</td><td>n_model_valid</td><td>9</td><td>&lt; max(min_samples=4, 6)</td><td>9 model-valid samples (&gt;= 6)</td></tr>
<tr><td>sparse_reference_6genes_9samples</td><td>few_tested_genes</td><td>info</td><td>genes_tested</td><td>4/6</td><td>&gt;= 1 tested gene</td><td>4/6 genes contributed at least one estimable test (20 ok gene-contrast rows)</td></tr>
<tr><td>sparse_reference_6genes_9samples</td><td>inferential_interpretation</td><td>warning</td><td>sensitivity_warnings</td><td>3</td><td>0 warnings</td><td>3 sensitivity check(s) flagged small/sparse/unbalanced design: p-values/FDR are exploratory decision support, not confirmatory inference; descriptive trajectories remain available with explicit flags</td></tr>
</table>

## Interpretation and limits

- Coefficient estimates agree on matched gene/contrast rows because both methods use the same design and expression scale; the realistic fixture exercises repeated measures with fixed subject effects and multiple timepoints.
- limma-trend moderates residual variance across genes (empirical Bayes), so t-statistics, p-values and significant-gene Jaccard are expected to differ, most at small n/low counts; RTrans OLS is not claimed to replace a count-aware/empirical-Bayes framework.
- The clean realistic design passes sensitivity checks (`standard_caution`); the sparse reference fixture triggers explicit sensitivity warnings and `exploratory_only` support, validated in `time_course_realistic_diagnostics.tsv`.
- Limitations: fixture is synthetic (realistic published-style counts/design, not a real biological/public dataset offline); linear-trend single-coefficient hypotheses only; spline block F-tests, nonlinear trajectories, random/mixed subject effects and count-aware GLM/limma-voom are outside this benchmark.

