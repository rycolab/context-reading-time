# Refit the eight models used in the paired log-likelihood comparisons.
# Their order must match the saved score arrays.
model_formulas <- function(response) {
  smooth_pair <- function(variable) {
    sprintf("s(%s, bs = 'cr', k = 6)", c(variable, paste0("prev_", variable)))
  }
  build <- function(model) {
    if (model == "baseline") return(reformulate("1", response))
    predictors <- strsplit(model, "+", fixed = TRUE)[[1]]
    reformulate(unlist(lapply(predictors, smooth_pair)), response)
  }
  setNames(lapply(models, build), models)
}

orthogonalize <- function(data, train) {
  slope <- cov(train$freq, train$surp) / var(train$freq)
  lag_slope <- cov(train$prev_freq, train$prev_surp) / var(train$prev_freq)
  data$osurp <- data$surp - slope * data$freq
  data$prev_osurp <- data$prev_surp - lag_slope * data$prev_freq
  data
}

score_fold <- function(train, test, response, formulas) {
  test <- orthogonalize(test, train)
  train <- orthogonalize(train, train)
  vapply(names(formulas), function(model) {
    formula <- formulas[[model]]
    fit <- if (model == "baseline") lm(formula, data = train) else gam(formula, data = train)
    predicted <- predict(fit, newdata = test)
    sum(dnorm(test[[response]], as.numeric(predicted), sigma(fit), log = TRUE))
  }, numeric(1))
}

assign_folds <- function(ids) {
  levels <- unique(ids)
  sample(rep_len(1:4, length(levels)))[match(ids, levels)]
}

cv_cycle <- function(data, response, formulas) {
  reader <- assign_folds(data$subid)
  article <- assign_folds(data$trialid)
  scores <- numeric(length(formulas))
  for (i in 1:4) {
    for (j in 1:4) {
      # Train on neither held-out group and score only their intersection.
      test <- data[reader == i & article == j, ]
      if (nrow(test) == 0L) next
      train <- data[reader != i & article != j, ]
      scores <- scores + score_fold(train, test, response, formulas)
    }
  }
  stopifnot(all(is.finite(scores)))
  unname(scores / nrow(data))
}

# Index once per set of draws. Each sampled position is a distinct level,
# including repeated readers or articles. Missing pairs contribute no rows.
make_resampler <- function(data) {
  readers <- unique(data$subid)
  articles <- unique(data$trialid)
  keys <- paste(data$subid, data$trialid, sep = "|")
  rows <- split(seq_len(nrow(data)), keys)

  function(scheme) {
    stopifnot(scheme %in% schemes)
    p <- if (scheme == "S") readers else sample(readers, replace = TRUE)
    s <- if (scheme == "P") articles else sample(articles, replace = TRUE)
    # Vary article fastest, preserving the original order within each pair.
    pairs <- expand.grid(article = seq_along(s), reader = seq_along(p))
    keys <- paste(p[pairs$reader], s[pairs$article], sep = "|")
    indices <- rows[keys]
    sampled <- data[unlist(indices, use.names = FALSE), ]
    sampled$subid <- rep(pairs$reader, lengths(indices))
    sampled$trialid <- rep(pairs$article, lengths(indices))
    sampled
  }
}

fit_cell <- function(data, language, measure, n_draws = 100L) {
  formulas <- model_formulas(measure)
  resample <- make_resampler(data)
  score <- function(x) cv_cycle(x, measure, formulas)
  original <- t(replicate(4, score(data)))
  bootstrap <- function(scheme) {
    draws <- array(NA_real_, c(n_draws, 2L, length(formulas)))
    for (b in seq_len(n_draws)) {
      sampled <- resample(scheme)
      draws[b, , ] <- t(replicate(2, score(sampled)))
    }
    draws
  }
  list(lang = language, ps = measure, n = nrow(data),
       R = length(unique(data$subid)), S = length(unique(data$trialid)),
       orig = original, draws = setNames(lapply(schemes, bootstrap), schemes))
}
