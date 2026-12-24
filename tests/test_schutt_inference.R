# Run from the repository root with Rscript --vanilla tests/test_schutt_inference.R
source("schutt_inference.R")

# Four readers and three blocks give correction factors 4/3 and 3/2.
# With P=3 and S=2, Eq. 15 reduces to 17 - 2*PS and the lower bound is 4.
# Cover both signs below the floor, the interior, the cap and crossed bounds.
v <- schutt_variance(rep(3, 5), rep(2, 5), c(10, 7, 6, 5, 3), 4, 3)
stopifnot(isTRUE(all.equal(v$variance_raw, c(-3, 3, 5, 7, 11))),
          isTRUE(all.equal(v$variance, c(4, 4, 5, 5, 3))),
          identical(v$variance_rule, c("lower", "lower", "interior", "upper", "upper_conflict")),
          schutt_variance(1, 4, 12, 4, 3)$variance == 6)

# The two CV cycles have sample covariance v for the paired difference.
# Common fluctuations in both models must cancel before estimating variance.
draws <- lapply(list(P = 3, S = 2, PS = 10), function(v) {
  x <- c(-1, 0, 1)
  base <- cbind(5 * x, -3 * x)
  array(c(base + cbind(x, v * x), base), dim = c(3, 2, 2))
})
orig <- cbind(c(4, 6), c(3, 3))
t <- schutt_test(orig, draws, 4, 3, 2, 1, 2)
stopifnot(t$mean == 2, t$variance == 4, t$tstat == 1,
          t$lower == 2 - 2 * qt(.975, 2), t$upper == 2 + 2 * qt(.975, 2),
          t$ptest_pval == 2 * pt(-1, 2))

# A nonpositive joint covariance must never become an epsilon-sized error bar.
draws$PS[] <- 0
missing <- suppressWarnings(schutt_test(orig, draws, 4, 3, 2, 1, 2))
stopifnot(missing$variance_rule == "unavailable", is.na(missing$ptest_pval),
          is.na(missing$lower), is.na(missing$upper), is.na(missing$tstat),
          inherits(try(schutt_variance(1, 2, NA_real_, 4, 3), silent = TRUE), "try-error"))
cat("Schütt variance and paired-test checks passed.\n")
