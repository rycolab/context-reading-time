# Column order of the eight model scores in data/schutt_draws.rds.
models <- c("surp", "freq", "pmi", "pmi+freq", "surp+freq", "baseline",
            "osurp", "osurp+freq")
schemes <- c("P", "S", "PS")
measures <- c("total_rt", "gaze_rt", "firstfix_rt")
languages <- c("du", "en", "fi", "ge", "gr", "he", "it", "ko", "sp", "tr", "ru")

# The first seven comparisons use an intercept. The last three measure
# the additional value of contextual information given frequency.
comparisons <- rbind(
  data.frame(target = setdiff(models, "baseline"), reference = "baseline"),
  data.frame(target = c("surp+freq", "pmi+freq", "osurp+freq"), reference = "freq")
)

check_scores <- function(cells) {
  expected <- as.vector(outer(languages, measures, paste))
  keys <- vapply(cells, function(x) paste(x$lang, x$ps), "")
  if (anyDuplicated(keys) || !setequal(keys, expected)) {
    stop("Expected one set of scores per language and measure.")
  }
  for (x in cells) {
    counts <- c(x$n, x$R, x$S)
    stopifnot(length(counts) == 3L, all(is.finite(counts)),
              x$n > 0, x$R > 1, x$S > 1,
              identical(dim(x$orig), c(4L, length(models))), all(is.finite(x$orig)),
              identical(names(x$draws), schemes))
    for (draws in x$draws) {
      stopifnot(identical(dim(draws), c(100L, 2L, length(models))),
                all(is.finite(draws)))
    }
  }
}

# Average scores within the same draw and cycle across languages before
# estimating any variance. The weights stay fixed across bootstrap draws.
pool_languages <- function(group) {
  counts <- function(field) vapply(group, function(x) x[[field]], numeric(1))
  weights <- counts("n") / sum(counts("n"))
  pool <- function(arrays) Reduce("+", Map("*", arrays, weights))

  draws <- lapply(schemes, function(key) {
    pool(lapply(group, function(x) x$draws[[key]]))
  })
  list(lang = "All", ps = group[[1]]$ps, R = sum(counts("R")), S = sum(counts("S")),
       orig = pool(lapply(group, function(x) x$orig)), draws = setNames(draws, schemes))
}

test_family <- function(x) {
  compare <- function(target, reference) {
    a <- match(target, models)
    b <- match(reference, models)
    difference <- function(scores) scores[, , a] - scores[, , b]
    result <- schutt_test(x$orig[, a] - x$orig[, b],
                          difference(x$draws$P), difference(x$draws$S),
                          difference(x$draws$PS), x$R, x$S)
    result$comp <- if (reference == "baseline") target else paste0(target, "-vs-freq")
    result
  }

  tests <- Map(compare, comparisons$target, comparisons$reference)
  family <- do.call(rbind, unname(tests))
  family$lang <- x$lang
  family$psychometric <- x$ps
  family$model <- "mgpt_lc"
  family$ptest_pval <- p.adjust(family$ptest_pval, "holm", n = nrow(family))
  family$sig <- cut(family$ptest_pval, c(0, .001, .01, .05, Inf),
                    labels = c("***", "**", "*", " "), right = FALSE)
  family$sig <- as.character(family$sig)
  family
}

run_tests <- function(cells) {
  check_scores(cells)
  pooled <- lapply(measures, function(measure) {
    pool_languages(Filter(function(x) x$ps == measure, cells))
  })
  do.call(rbind, lapply(unname(c(cells, pooled)), test_family))
}
