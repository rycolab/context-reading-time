# Schütt et al. (2023), Eq. 15 and p. 5. The finite-sample factors
# apply to the one-factor bounds as in rsatoolbox's _dual_bootstrap.
schutt_variance <- function(reader, article, joint, n_readers, n_articles) {
  stopifnot(length(n_readers) == 1L, length(n_articles) == 1L,
            is.finite(n_readers), is.finite(n_articles),
            n_readers > 1, n_articles > 1,
            length(reader) == 1L, length(article) == 1L, length(joint) == 1L,
            all(is.finite(c(reader, article, joint))))

  gp <- n_readers / (n_readers - 1)
  gs <- n_articles / (n_articles - 1)
  raw <- gp * reader + gs * article + gp * gs * (reader + article - joint)
  lower <- max(gp * reader, gs * article)

  # The joint cap takes priority if noisy estimates make the bounds cross.
  variance <- min(joint, max(lower, raw))
  rule <- "interior"
  if (raw < lower) rule <- "lower"
  if (raw > joint) rule <- "upper"
  if (lower > joint) rule <- "upper_conflict"

  if (variance <= 0) {
    warning("Nonpositive bounded variance. The test and interval are unavailable.")
    variance <- NA_real_
    rule <- "unavailable"
  }
  data.frame(variance_raw = raw, variance_lower = lower, variance_upper = joint,
             variance = variance, variance_rule = rule)
}

# Each input holds paired target minus reference scores. The original
# scores form a vector. Each bootstrap matrix has one row per draw and
# one column per independent cross-validation cycle on that draw.
schutt_test <- function(original, reader, article, joint, n_readers, n_articles) {
  stopifnot(is.numeric(original), length(original) > 0L, all(is.finite(original)))

  # With two cycles the partition correction in Eq. 8 is a covariance.
  covariance <- function(scores) {
    stopifnot(is.matrix(scores), nrow(scores) >= 2L, ncol(scores) == 2L,
              all(is.finite(scores)))
    cov(scores[, 1], scores[, 2])
  }
  bounds <- schutt_variance(covariance(reader), covariance(article),
                            covariance(joint), n_readers, n_articles)
  delta <- mean(original)
  df <- min(n_readers, n_articles) - 1
  se <- sqrt(bounds$variance)
  half_width <- qt(0.975, df) * se
  statistic <- delta / se
  data.frame(mean = delta, lower = delta - half_width, upper = delta + half_width,
             ptest_pval = 2 * pt(-abs(statistic), df), tstat = statistic,
             nu = df, bounds)
}
