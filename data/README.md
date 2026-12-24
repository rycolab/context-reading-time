# Schütt bootstrap results

This guide describes the files produced by the [two-factor bootstrap](../analysis_disagg_schutt.R).
The [input CSVs](../merged_data_no_zero_disagg/) contain the observations.
A local run writes tables and aggregate draws to `results_schutt/` and
figures to `images_schutt/`. The checkpoint files are for resuming an
individual run and may contain reader identifiers.

| File | Contents |
| --- | --- |
| `dll_tests.csv` | 360 comparisons across 11 languages and the pooled sample, with three reading-time measures and ten contrasts per measure |
| `schutt_draws.rds` | Original cross-validation scores and 9,900 bootstrap draws |
| `lmg_4pred_schutt_ci.csv` | 176 gaze-duration variance contributions for four predictors |
| `lmg_6pred_schutt_ci.csv` | 264 contributions including current and previous word length |
| `lmg_orthfreq_schutt_ci.csv` | 88 contributions for the frequency orthogonalization analysis |
| `images_schutt/` | Two log-likelihood figures and three LMG figures |

## Reading the tables

In `dll_tests.csv`, `mean` is the mean held-out log-likelihood difference
in nats per word. Positive values favor the target model. Contrasts ending
in `-vs-freq` measure the gain over frequency alone. The other seven use
an intercept-only baseline. `surp`, `pmi`, `osurp` and `freq` denote
surprisal, pointwise mutual information, orthogonalized surprisal and
frequency. `firstfix_rt`, `gaze_rt` and `total_rt` are first fixation,
gaze duration and total fixation duration. `All` pools languages by
observation count.

The LMG tables report the contribution of each predictor to model
R-squared in `m`. The `name` column distinguishes current and previous
word predictors. In all four tables, `lower` and `upper` are pointwise
95% confidence limits. The log-likelihood tests report two-sided p-values
in `ptest_pval` with Holm adjustment within each ten-comparison family.

`variance_raw` is the corrected variance before bounding. `variance_lower`
and `variance_upper` record the finite-sample lower bound and joint cap.
`variance` is the value used for inference. `variance_rule` records which
bound applied. When estimated bounds cross, `upper_conflict` indicates
that the joint cap took precedence. See the [method description](../README.md#schütt-two-factor-bootstrap).

## Verifying the analysis

After running the analysis, use these checks from the repository root.
They use base R to recompute the per-language and pooled tests from the
aggregate scores, check the LMG intervals and verify that the five PDFs
are present. Set `SCHUTT_RES` and `SCHUTT_IMG` if you chose custom paths.

```sh
Rscript --vanilla tests/test_schutt_inference.R
Rscript --vanilla tests/check_schutt_data.R
```

Each of the 33 language and measure combinations in `schutt_draws.rds`
stores four original cycles in `orig`. The `draws` list contains arrays
for readers (`P`), articles (`S`) and both (`PS`). Each array holds
100 draws × two cross-validation cycles × eight models. The model order
is `surp`, `freq`, `pmi`, `pmi+freq`, `surp+freq`, `baseline`, `osurp`,
`osurp+freq`. LMG uses 500 draws per factor combination and saves the
estimates and intervals.

The [analysis script](../analysis_disagg_schutt.R) used seed 444, ten
workers and four reader groups crossed with four article groups. It ran
with R 4.6.2, dplyr 1.2.1, tidyr 1.3.2, ggplot2 4.0.4, relaimpo 2.2.7
and mgcv 1.9.4. See the [run instructions](../README.md#schütt-two-factor-bootstrap) for the full procedure.
