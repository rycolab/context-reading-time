# Run from the repository root with Rscript --vanilla tests/schutt.R
source("schutt/inference.R")
source("schutt/comparisons.R")
source("schutt/bootstrap.R")

# Four readers and three articles give gP = 4/3, gS = 3/2.
# For vP = 3 and vS = 2 the raw variance is 17 - 2*vPS and the floor is 4.
bounds <- do.call(rbind, lapply(c(10, 7, 6, 5, 3), function(joint) {
  schutt_variance(3, 2, joint, 4, 3)
}))
stopifnot(all.equal(bounds$variance_raw, c(-3, 3, 5, 7, 11)),
          all.equal(bounds$variance, c(4, 4, 5, 5, 3)),
          identical(bounds$variance_rule,
                    c("lower", "lower", "interior", "upper", "upper_conflict")),
          schutt_variance(1, 4, 12, 4, 3)$variance == 6)

# Cross-cycle covariance is v, whereas the second column's variance is v^2.
cycles <- function(v) cbind(-1:1, v * (-1:1))
result <- schutt_test(c(1, 3), cycles(3), cycles(2), cycles(10), 4, 3)
stopifnot(result$mean == 2, result$variance == 4, result$tstat == 1,
          result$lower == 2 - 2 * qt(.975, 2), result$upper == 2 + 2 * qt(.975, 2),
          result$ptest_pval == 2 * pt(-1, 2))
invalid <- suppressWarnings(schutt_test(1, cycles(3), cycles(2), cycles(0), 4, 3))
stopifnot(invalid$variance_rule == "unavailable", is.na(invalid$ptest_pval),
          is.na(invalid$lower), is.na(invalid$upper), is.na(invalid$tstat))

# Repeated levels must have distinct positions. A missing pair contributes
# no rows, and the word order within every sampled pair is preserved.
toy <- expand.grid(word = 1:2, trialid = 1:4, subid = 1:5)
toy <- subset(toy, !(subid == 2 & trialid == 3))
toy$token <- seq_len(nrow(toy))
resample <- make_resampler(toy)
for (scheme in schemes) {
  set.seed(444)
  readers <- if (scheme == "S") 1:5 else sample(1:5, replace = TRUE)
  articles <- if (scheme == "P") 1:4 else sample(1:4, replace = TRUE)
  set.seed(444)
  rows <- resample(scheme)
  stopifnot(all(toy$subid[rows$token] == readers[rows$subid]),
            all(toy$trialid[rows$token] == articles[rows$trialid]))
  for (i in seq_along(readers)) {
    for (j in seq_along(articles)) {
      expected <- toy$word[toy$subid == readers[i] & toy$trialid == articles[j]]
      stopifnot(identical(rows$word[rows$subid == i & rows$trialid == j], expected))
    }
  }
}

# Compare every field, including the pooled scores and Holm adjustments.
cells <- readRDS("data/schutt_draws.rds")
actual <- run_tests(cells)
saved <- read.csv("data/dll_tests.csv")
stopifnot(nrow(actual) == 360, identical(names(actual), names(saved)),
          all.equal(actual, saved, tolerance = 1e-11))
stopifnot(inherits(try(check_scores(cells[-1]), silent = TRUE), "try-error"))
cat("Passed variance, resampling and all 360 saved comparisons.\n")
