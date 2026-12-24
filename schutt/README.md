# Schütt test for reading-time prediction

The test asks whether one model predicts reading times better than another
for **new readers reading new articles**. Use the saved scores to reproduce
all 360 comparisons in base R. Run all commands from the repository root.

```sh
Rscript --vanilla schutt/run.R
```

The command writes `output/dll_tests.csv` and leaves [the archive](../data/)
unchanged. There are ten comparisons for each of three measures in eleven
languages, plus thirty comparisons pooled across languages.

## Read one result

In R, select the gain from adding surprisal to frequency for Dutch gaze duration.

```r
results <- read.csv("output/dll_tests.csv")
subset(results, lang == "du" & psychometric == "gaze_rt" &
                comp == "surp+freq-vs-freq",
       select = c(mean, lower, upper, ptest_pval, variance_rule))
```

| Gain in nats per reader–word observation | Pointwise 95% CI | Holm-adjusted p | Bound used |
| --- | --- | --- | --- |
| 0.001643 | [0.000658, 0.002629] | 0.01844 | Lower |

The positive gain favors the model with surprisal. The interval describes a
single contrast. The p-value accounts for all ten Dutch gaze-duration tests.
The [data guide](../data/README.md) defines the other labels and columns.

## How the test works

1. **Score the models.** Cross four reader groups with four article groups.
   Each fold trains on rows outside both held-out groups and scores their
   intersection. Every observation is scored once per cycle. Average the
   paired log-likelihood difference over four cycles.
2. **Resample.** Draw readers (`P`), whole articles (`S`), or both (`PS`)
   with replacement. Give repeated levels distinct positions. For each of
   100 draws per scheme, rerun two independent cross-validation cycles.
   Refit the models and estimate orthogonalization slopes on training rows.
3. **Estimate variance.** Within each scheme, take the covariance across
   draws between the two cycles' paired differences. Denote these estimates
   by `vP`, `vS`, and `vPS`. With `g = n / (n − 1)` for each factor,
   [inference.R](inference.R) computes the following quantities.

   ```text
   raw      = gP × vP + gS × vS + gP × gS × (vP + vS − vPS)
   lower    = max(gP × vP, gS × vS)
   variance = min(vPS, max(lower, raw))
   ```

   The joint cap takes precedence if the bounds cross. A nonpositive final
   variance produces a warning and missing test and interval values.
4. **Test the difference.** Divide the gain by the square root of the bounded
   variance. Use a two-sided t test with `min(readers, articles) − 1` degrees
   of freedom and apply Holm's correction within each set of ten comparisons.

For `All`, [comparisons.R](comparisons.R) averages scores across languages
within each draw and cycle using fixed observation-count weights. It then
applies the same procedure with summed reader and article counts. Degrees
of freedom are 11 per language and 131 for the pooled results.

The correction follows [Schütt et al. (2023), p. 5 and Eqs. 8 and 15](https://doi.org/10.7554/eLife.82566).
The finite-sample lower bounds follow [rsatoolbox](https://rsatoolbox.readthedocs.io/en/stable/_modules/rsatoolbox/util/inference_util.html)
with both sample sizes supplied.

## Verify the saved results

```sh
Rscript --vanilla tests/schutt.R
shasum -a 256 -c data/SHA256SUMS
```

The R checks cover the bounds, resampling and every field in the saved
comparison table. The checksums cover all ten archived files.

## Optional full refit

This step takes hours. It uses the repository's MECO and mGPT inputs,
`dplyr` and `mgcv` on macOS or Linux. The saved run used R 4.6.2, dplyr 1.2.1,
mgcv 1.9.4, seed 444, L'Ecuyer-CMRG and ten workers. Keep the worker count
and job order fixed to preserve the random streams.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
Rscript --vanilla schutt/refit.R
Rscript --vanilla schutt/run.R output/schutt_draws.rds
```

[prepare.R](prepare.R) keeps individual reader–word observations with all
three measures and positive frequencies for the current and two preceding
words. It joins by language, article and word position. [bootstrap.R](bootstrap.R)
fits Gaussian additive models with cubic regression splines (`k = 6`) on
the current and preceding word, plus an intercept-only reference.
The optional refit regenerates the prediction scores. The LMG summaries
and PDFs are saved outputs.
