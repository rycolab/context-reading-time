# Schütt et al. (2023), https://doi.org/10.7554/eLife.82566, p. 5 and Eq. 15.
# Use the finite-sample version of the lower bounds as in rsatoolbox's
# _dual_bootstrap with both sample sizes supplied. Inputs may be vectors
# (one value per LMG predictor) or scalars (one paired model contrast).
schutt_variance <- function(var_p, var_s, var_ps, n_readers, n_blocks) {
  stopifnot(length(n_readers) == 1L, length(n_blocks) == 1L,
            is.finite(n_readers), is.finite(n_blocks), n_readers > 1, n_blocks > 1,
            length(var_p) == length(var_s), length(var_s) == length(var_ps),
            all(is.finite(var_p)), all(is.finite(var_s)), all(is.finite(var_ps)))

  gp <- n_readers / (n_readers - 1)
  gs <- n_blocks / (n_blocks - 1)
  raw <- gp * var_p + gs * var_s + gp * gs * (var_p + var_s - var_ps)
  lower <- pmax(gp * var_p, gs * var_s)
  # Apply the joint upper bound last, including when sampling noise
  # makes a one-factor estimate exceed the two-factor estimate.
  bounded <- pmin(var_ps, pmax(lower, raw))
  rule <- ifelse(lower > var_ps, "upper_conflict",
                 ifelse(raw < lower, "lower", ifelse(raw > var_ps, "upper", "interior")))

  # Cross-cycle covariances can be nonpositive. A nonpositive final
  # variance cannot support a t test or interval.
  invalid <- bounded <= 0
  if (any(invalid)) {
    warning("Nonpositive bounded variance. Omitting the affected intervals and tests.")
    bounded[invalid] <- NA_real_
    rule[invalid] <- "unavailable"
  }
  data.frame(variance_raw = raw, variance_lower = lower, variance_upper = var_ps,
             variance = bounded, variance_rule = rule, row.names = NULL)
}

schutt_test <- function(orig, draws, R, S, nu, a_i, b_i) {
  delta <- mean(orig[, a_i] - orig[, b_i])
  # Correct for CV partition variability on the paired difference (Eq. 8).
  s2 <- vapply(c("P", "S", "PS"), function(what) {
    x <- draws[[what]]
    stopifnot(dim(x)[2] == 2L, dim(x)[1] >= 2L)
    d <- x[, , a_i] - x[, , b_i]
    cov(d[, 1], d[, 2])
  }, numeric(1))
  bounds <- schutt_variance(s2[["P"]], s2[["S"]], s2[["PS"]], R, S)
  se <- sqrt(bounds$variance)
  tstat <- delta / se
  data.frame(mean = delta,
             lower = delta - qt(0.975, nu) * se,
             upper = delta + qt(0.975, nu) * se,
             ptest_pval = 2 * pt(-abs(tstat), df = nu),
             tstat = tstat, nu = nu, bounds)
}
