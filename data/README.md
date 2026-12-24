# Saved Schütt results

[Run the test](../schutt/README.md) · [Download the 360 comparisons](dll_tests.csv) · [Check file integrity](SHA256SUMS)

The archived run used [this script](https://github.com/rycolab/context-reading-time/blob/d71758202e0705bf0b1efb22fcc8238669b8f5be/analysis_disagg_schutt.R).
They contain aggregate scores and estimates. The [manual](../schutt/README.md)
explains the procedure and shows how to read a Dutch example.

| Table | Rows | Figures |
| --- | ---: | --- |
| [Log-likelihood gains](dll_tests.csv) | 360 | [Gaze duration](figures/results_agg_all_langs.pdf) · [All three measures](figures/results_gd.pdf) |
| [LMG with four predictors](lmg_4pred_schutt_ci.csv) | 176 | [Four predictors](figures/orthogonalized_comparison_lmg.pdf) |
| [LMG with word length](lmg_6pred_schutt_ci.csv) | 264 | [Six predictors](figures/orthogonalized_comparison_lmg_length.pdf) |
| [LMG with orthogonalized frequency](lmg_orthfreq_schutt_ci.csv) | 88 | [Frequency](figures/orthogonalized_frequency_comparison_lmg.pdf) |

## Log-likelihood gains

| Column | Meaning |
| --- | --- |
| `lang` | du Dutch, en English, fi Finnish, ge German, gr Greek, he Hebrew, it Italian, ko Korean, ru Russian, sp Spanish, tr Turkish, All pooled |
| `psychometric` | `firstfix_rt` first fixation, `gaze_rt` gaze duration, `total_rt` total fixation duration |
| `comp` | Target model against an intercept. The suffix `-vs-freq` changes the reference to frequency alone. |
| `mean` | Target minus reference in nats per reader–word observation |
| `tstat`, `nu` | t statistic and degrees of freedom |
| `ptest_pval`, `sig` | Two-sided Holm-adjusted p-value and stars for p below 0.05, 0.01 and 0.001 |

The model labels use `surp` for surprisal, `freq` for negative log₂ word
frequency, `pmi` for `freq − surp` and `osurp` for surprisal orthogonalized
against frequency. The `model` column identifies mGPT with long context.

## Bootstrap scores

[schutt_draws.rds](schutt_draws.rds) contains 33 language–measure combinations
and 9,900 draws. Each entry records language (`lang`), measure (`ps`), counts
of observations (`n`), readers (`R`) and articles (`S`), and these scores.

| Field | Dimensions |
| --- | --- |
| `orig` | 4 original cycles × 8 models |
| `draws$P`, `draws$S`, `draws$PS` | Each has 100 draws × 2 cycles × 8 models for readers, articles or both |

The model order is `surp`, `freq`, `pmi`, `pmi+freq`, `surp+freq`, `baseline`,
`osurp`, `osurp+freq`.

## Intervals and variance bounds

All four tables report pointwise 95% limits in `lower` and `upper`.
`variance_raw` gives the corrected variance before bounding.
`variance_lower` and `variance_upper` give the bounds, and `variance` is the
value used. The `variance_rule` column records `interior`, `lower`, `upper`
or `upper_conflict` when the joint cap is below the lower bound.

The LMG tables report each predictor's contribution to gaze-duration R²
in `m`. The columns `name`, `surp` and `orthogonalized` identify the predictor,
whether the model uses surprisal or PMI, and whether it uses orthogonalization.
These summaries used 500 draws per scheme, with the projections recomputed
in every draw. Only the prediction draws are stored.
