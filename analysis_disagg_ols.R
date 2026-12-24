#!/usr/bin/env Rscript
# ==========================================================================
# Re-analysis of "On the Role of Context in Reading Time Prediction"
# (Opedal, Chodroff, Cotterell & Wilcox, EMNLP 2024), with four changes:
#
#   1. OLS everywhere: the GAMs of Experiment 2 are replaced by linear
#      models fit with lm(); no mixed effects.
#   2. Disaggregated data: one row per (reader, word), i.e., reading times
#      are NOT averaged over participants. Input CSVs come from
#      preprocess_disagg.R -> merged_data_no_zero_disagg/.
#   3. Significance: crossed (reader x item) "pigeonhole" bootstrap
#      (Owen, 2007, Ann. Appl. Stat.; Owen & Eckles, 2012), two-sided
#      p-values, Holm-Bonferroni corrected within each
#      (psychometric x language) family. The bootstrap CIs also replace
#      the +-1.96*SE-over-words error bars in the delta-LL figures, since
#      per-word SEs ignore the reader/item clustering that disaggregation
#      introduces.
#   4. Figures regenerated following the plotting code of analysis.Rmd,
#      written to images_disagg/ (originals in images/ are untouched).
#
# Outputs:
#   images_disagg/orthogonalized_comparison_lmg.pdf
#   images_disagg/orthogonalized_comparison_lmg_length.pdf
#   images_disagg/orthogonalized_frequency_comparison_lmg.pdf
#   images_disagg/results_agg_all_langs.pdf
#   images_disagg/results_gd.pdf
#   results_disagg/lmg_4pred.csv, lmg_6pred_length.csv, lmg_orthfreq.csv
#   results_disagg/dll_tests.csv   (bootstrap CIs + Holm-corrected p)
# ==========================================================================

shhh <- suppressPackageStartupMessages
shhh(library(dplyr))
shhh(library(tidyr))
shhh(library(ggplot2))
shhh(library(relaimpo))
shhh(library(plotrix))

theme_set(theme_bw())
options(digits = 4)
options(dplyr.summarise.inform = FALSE)

set.seed(444)

langs <- c("du", "en", "fi", "ge", "gr", "he", "it", "ko", "sp", "tr", "ru")
models <- c("mgpt_lc")
psychometrics <- c("total_rt", "gaze_rt", "firstfix_rt")
NUM_FOLDS <- 10
B_BOOT <- 1000

dir.create("images_disagg", showWarnings = FALSE)
dir.create("results_disagg", showWarnings = FALSE)

# --------------------------------------------------------------------------
# Data loading. Same filters/transforms as analysis.Rmd, but from the
# disaggregated per-reader CSVs, and with explicit removal of rows whose
# response is NA (= word skipped by that reader; the aggregated pipeline
# excluded skippers from the per-word average, this is the per-reader
# analogue).
# --------------------------------------------------------------------------

load_lang <- function(l, response_cols) {
  df <- read.csv(paste0("./merged_data_no_zero_disagg/", l, ".csv")) %>%
    filter(freq > 0, prev_freq > 0, prev2_freq > 0) %>%
    mutate(freq = -log2(freq), prev_freq = -log2(prev_freq),
           prev2_freq = -log2(prev2_freq),
           pmi = freq - surp,
           prev_pmi = prev_freq - prev_surp,
           prev2_pmi = prev2_freq - prev2_surp,
           item = paste(trialid, ianum, sep = "_")) %>%
    drop_na(all_of(c(response_cols, "surp", "prev_surp", "freq", "prev_freq",
                     "pmi", "prev_pmi", "len", "prev_len")))
  # sanity: report model/eye-tracking token mismatches (kept, as in the
  # original pipeline, which computed but never dropped them)
  mm <- mean(df$model_ia != df$ia)
  cat(sprintf("[data] %s: %d rows, %d readers, %d items, token mismatch rate %.4f\n",
              l, nrow(df), n_distinct(df$subid), n_distinct(df$item), mm))
  df
}

# --------------------------------------------------------------------------
# Experiment 1: relative importance (LMG) of predictors in OLS models,
# 10-fold, following get_model_importance() in analysis.Rmd. All
# orthogonalized predictors are computed from the covariances of the
# training fold only. Mean-centering as in the original (LMG is invariant
# to scaling, so centering-only matches the original exactly).
# --------------------------------------------------------------------------

center_and_orthogonalize <- function(trainData) {
  td <- trainData %>%
    mutate(freq = freq - mean(freq), prev_freq = prev_freq - mean(prev_freq),
           surp = surp - mean(surp), prev_surp = prev_surp - mean(prev_surp),
           pmi = pmi - mean(pmi), prev_pmi = prev_pmi - mean(prev_pmi),
           len = len - mean(len), prev_len = prev_len - mean(prev_len))
  td %>%
    mutate(orthogonal_surp = surp - (cov(td$freq, td$surp) / cov(td$freq, td$freq)) * freq,
           prev_orthogonal_surp = prev_surp - (cov(td$prev_freq, td$prev_surp) / cov(td$prev_freq, td$prev_freq)) * prev_freq,
           orthogonal_pmi = pmi - (cov(td$freq, td$pmi) / cov(td$freq, td$freq)) * freq,
           prev_orthogonal_pmi = prev_pmi - (cov(td$prev_freq, td$prev_pmi) / cov(td$prev_freq, td$prev_freq)) * prev_freq,
           orthogonal_len = len - (cov(td$freq, td$len) / cov(td$freq, td$freq)) * freq,
           prev_orthogonal_len = prev_len - (cov(td$prev_freq, td$prev_len) / cov(td$prev_freq, td$prev_freq)) * prev_freq,
           orthogonal_freq = freq - (cov(td$surp, td$freq) / cov(td$surp, td$surp)) * surp,
           prev_orthogonal_freq = prev_freq - (cov(td$prev_surp, td$prev_freq) / cov(td$prev_surp, td$prev_surp)) * prev_surp)
}

get_model_importance <- function(form, df, num_folds = NUM_FOLDS) {
  folds <- cut(seq(1, nrow(df)), breaks = num_folds, labels = FALSE)
  metrics <- data.frame()
  for (i in 1:num_folds) {
    testIndexes <- which(folds == i, arr.ind = TRUE)
    trainData <- center_and_orthogonalize(df[-testIndexes, ])
    model <- lm(as.formula(form), data = trainData)
    res <- calc.relimp(model, type = c("lmg"))
    metrics <- rbind(metrics, c(R2 = res$R2, res$lmg))
    # sanity: orthogonalized surprisal must be decorrelated from frequency
    stopifnot(abs(cor(trainData$orthogonal_surp, trainData$freq)) < 1e-10)
    # sanity: LMG shares must sum to R2
    stopifnot(abs(sum(res$lmg) - res$R2) < 1e-8)
  }
  metrics
}

run_lmg_experiment <- function(forms_by_variant, columnnames, lang_dfs) {
  # forms_by_variant: named list, e.g. list(`surp_std` = "...", ...)
  # with names encoding variant: <surp|pmi|freqmod>_<std|orth>
  out <- data.frame()
  for (variant in names(forms_by_variant)) {
    form <- forms_by_variant[[variant]]
    toggles <- strsplit(variant, "_")[[1]]
    for (l in langs) {
      cat(sprintf("[lmg] %s | %s\n", variant, l))
      lmg_df <- get_model_importance(form, df = lang_dfs[[l]])
      colnames(lmg_df) <- columnnames
      out <- rbind(out, lmg_df %>%
                     mutate(lang = l, model = models[1],
                            orthogonalized = toggles[2] == "orth",
                            surp = toggles[1] == "surp"))
    }
  }
  out
}

# --------------------------------------------------------------------------
# Owen pigeonhole bootstrap for the LMG shares themselves: readers and items
# are resampled independently; each replicate recomputes the weighted
# covariance matrix of all raw variables, re-derives the orthogonalization
# slopes from it (so their sampling uncertainty propagates), and computes
# LMG directly from the transformed covariance matrix
# (calc.relimp accepts a covariance matrix; verified identical to the
# lm-based path). Point estimates use the full-data covariance.
# --------------------------------------------------------------------------

RAW_VARS <- c("gaze_rt", "surp", "prev_surp", "freq", "prev_freq",
              "len", "prev_len", "pmi", "prev_pmi")

unitv <- function(var) {
  v <- numeric(length(RAW_VARS)); v[match(var, RAW_VARS)] <- 1; v
}

# coefficient vector for x orthogonalized against z, slopes from cov matrix C
orthv <- function(C, x, z) {
  v <- unitv(x); v[match(z, RAW_VARS)] <- -C[x, z] / C[z, z]; v
}

# defs for every model variant: named list (first element = response) of
# coefficient vectors over RAW_VARS; names must match the plot columnnames
make_variant_defs <- function(C, with_len) {
  std_tail <- list(`frequency` = unitv("freq"), `previous frequency` = unitv("prev_freq"))
  len_std <- if (with_len) list(`length` = unitv("len"), `previous length` = unitv("prev_len")) else list()
  len_orth <- if (with_len) list(`length` = orthv(C, "len", "freq"), `previous length` = orthv(C, "prev_len", "prev_freq")) else list()
  list(
    surp_std = c(list(resp = unitv("gaze_rt"),
                      `surp OR pmi` = unitv("surp"), `previous surp OR pmi` = unitv("prev_surp")),
                 std_tail, len_std),
    pmi_std = c(list(resp = unitv("gaze_rt"),
                     `surp OR pmi` = unitv("pmi"), `previous surp OR pmi` = unitv("prev_pmi")),
                std_tail, len_std),
    surp_orth = c(list(resp = unitv("gaze_rt"),
                       `surp OR pmi` = orthv(C, "surp", "freq"), `previous surp OR pmi` = orthv(C, "prev_surp", "prev_freq")),
                  std_tail, len_orth),
    pmi_orth = c(list(resp = unitv("gaze_rt"),
                      `surp OR pmi` = orthv(C, "pmi", "freq"), `previous surp OR pmi` = orthv(C, "prev_pmi", "prev_freq")),
                 std_tail, len_orth)
  )
}

make_variant_defs_of <- function(C, with_len = FALSE) {
  list(
    surp_std = list(resp = unitv("gaze_rt"),
                    `surp` = unitv("surp"), `previous surp` = unitv("prev_surp"),
                    `frequency` = unitv("freq"), `previous frequency` = unitv("prev_freq")),
    surp_orth = list(resp = unitv("gaze_rt"),
                     `surp` = unitv("surp"), `previous surp` = unitv("prev_surp"),
                     `frequency` = orthv(C, "freq", "surp"), `previous frequency` = orthv(C, "prev_freq", "prev_surp"))
  )
}

lmg_from_cov <- function(C, defs) {
  A <- do.call(rbind, defs)
  Ct <- A %*% C %*% t(A)
  rownames(Ct) <- colnames(Ct) <- names(defs)
  res <- calc.relimp(Ct, type = c("lmg"))
  res$lmg
}

lmg_pigeonhole_ci <- function(df, defs_maker, with_len, B = B_BOOT) {
  M <- as.matrix(df[, RAW_VARS])
  dimnames(M)[[2]] <- RAW_VARS
  rf <- as.integer(factor(df$subid)); nR <- max(rf)
  itf <- as.integer(factor(df$item)); nI <- max(itf)
  C0 <- cov(M); dimnames(C0) <- list(RAW_VARS, RAW_VARS)
  defs0 <- defs_maker(C0, with_len)
  point <- lapply(defs0, function(d) lmg_from_cov(C0, d))
  reps <- lapply(names(defs0), function(v) matrix(NA_real_, B, length(point[[v]]),
                                                  dimnames = list(NULL, names(point[[v]]))))
  names(reps) <- names(defs0)
  for (b in 1:B) {
    cr <- tabulate(sample.int(nR, nR, replace = TRUE), nbins = nR)
    ci <- tabulate(sample.int(nI, nI, replace = TRUE), nbins = nI)
    w <- cr[rf] * ci[itf]
    Cb <- cov.wt(M, wt = w / sum(w), method = "ML")$cov
    dimnames(Cb) <- list(RAW_VARS, RAW_VARS)
    defsb <- defs_maker(Cb, with_len)
    for (v in names(defsb)) reps[[v]][b, ] <- lmg_from_cov(Cb, defsb[[v]])
  }
  out <- data.frame()
  for (v in names(defs0)) {
    toggles <- strsplit(v, "_")[[1]]
    out <- rbind(out, data.frame(
      name = names(point[[v]]),
      m = unname(point[[v]]),
      lower = apply(reps[[v]], 2, quantile, 0.025),
      upper = apply(reps[[v]], 2, quantile, 0.975),
      orthogonalized = toggles[2] == "orth",
      surp = toggles[1] == "surp",
      row.names = NULL))
  }
  out
}

run_lmg_ci <- function(lang_dfs, defs_maker, with_len) {
  out <- data.frame()
  for (l in langs) {
    cat(sprintf("[lmg-ci] %s (with_len=%s)\n", l, with_len))
    out <- rbind(out, lmg_pigeonhole_ci(lang_dfs[[l]], defs_maker, with_len) %>%
                   mutate(lang = l, model = models[1]))
  }
  out
}

cat("=== Loading data (gaze only, Experiment 1) ===\n")
lang_dfs_gaze <- setNames(lapply(langs, load_lang, response_cols = "gaze_rt"), langs)

## ---- Experiment 1a: 4 predictors (no length) --------------------------
cat("=== Experiment 1a: LMG, surp/pmi + freq + spillover ===\n")
columnnames2 <- c("R2", "surp OR pmi", "previous surp OR pmi", "frequency", "previous frequency")

xlang_lmg_df <- run_lmg_experiment(list(
  surp_std = "gaze_rt ~ surp + prev_surp + freq + prev_freq",
  pmi_std  = "gaze_rt ~ pmi + prev_pmi + freq + prev_freq",
  surp_orth = "gaze_rt ~ orthogonal_surp + prev_orthogonal_surp + freq + prev_freq",
  pmi_orth  = "gaze_rt ~ orthogonal_pmi + prev_orthogonal_pmi + freq + prev_freq"
), columnnames2, lang_dfs_gaze)

write.csv(xlang_lmg_df, "results_disagg/lmg_4pred.csv", row.names = FALSE)

# Plotting (code from analysis.Rmd; point estimates and 95% CIs now from the
# crossed reader x item pigeonhole bootstrap instead of SEs across CV folds)
lmg_ci_4 <- run_lmg_ci(lang_dfs_gaze, make_variant_defs, with_len = FALSE)
write.csv(lmg_ci_4, "results_disagg/lmg_4pred_owen_ci.csv", row.names = FALSE)

coeff_plotting_df <- lmg_ci_4 %>%
  filter((surp == TRUE & orthogonalized == TRUE) | (surp == TRUE & orthogonalized == FALSE) | (surp == FALSE & orthogonalized == FALSE)) %>%
  mutate(position = case_when(
    name %in% c("frequency", "surp OR pmi") ~ "0",
    name %in% c("previous frequency", "previous surp OR pmi") ~ "1",
  )) %>%
  mutate(lmodel = case_when(
    orthogonalized == FALSE & surp == TRUE ~ "Surprisal",
    orthogonalized == FALSE & surp == FALSE ~ "PMI",
    orthogonalized == TRUE & surp == TRUE ~ "Orth. Surprisal",
  )) %>%
  mutate(predictor = case_when(
    name %in% c("frequency", "previous frequency") ~ "Frequency",
    name %in% c("surp OR pmi", "previous surp OR pmi") ~ "Context",
  )) %>%
  mutate(lmodel = factor(lmodel, levels = c("Surprisal", "PMI", "Orth. Surprisal"))) %>%
  mutate(predictor = factor(predictor, levels = c("Frequency", "Context"), labels = c("Frequency", "Context (Surprisal / PMI / Orthogonalized Surprisal)"))) %>%
  mutate(position = factor(position, labels = c("w t", "w t-1"), levels = c("0", "1")))

coeff_plotting_df %>%
  mutate(lang = factor(lang, levels = c("du", "en", "fi", "ge", "gr", "he", "it", "ko", "ru", "sp", "tr"),
                       labels = c("Dutch", "English", "Finnish", "German", "Greek", "Hebrew", "Italian", "Korean", "Russian",
                                  "Spanish", "Turkish"))) %>%
  ggplot(aes(x = position, y = m, fill = predictor)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.9)) +
  geom_errorbar(aes(ymin = lower, ymax = upper), position = position_dodge(width = 0.9), width = 0.1) +
  geom_hline(yintercept = 0, color = "black") +
  ylab("Explained Variance (LMG)") +
  facet_grid(lmodel ~ lang, scales = "free_y") +
  scale_x_discrete(labels = c(bquote(w[t]), bquote(w[t - 1]))) +
  theme(
    text = element_text(family = "serif", size = 14),
    axis.title.x = element_blank(),
    legend.position = "bottom"
  )
ggsave("./images_disagg/orthogonalized_comparison_lmg.pdf", width = 9, height = 5)

## ---- Experiment 1b: 6 predictors (with length; main paper figure) -----
cat("=== Experiment 1b: LMG with length ===\n")
columnnames6 <- c("R2", "surp OR pmi", "previous surp OR pmi", "frequency", "previous frequency", "length", "previous length")

xlang_lmg_len_df <- run_lmg_experiment(list(
  surp_std = "gaze_rt ~ surp + prev_surp + freq + prev_freq + len + prev_len",
  pmi_std  = "gaze_rt ~ pmi + prev_pmi + freq + prev_freq + len + prev_len",
  surp_orth = "gaze_rt ~ orthogonal_surp + prev_orthogonal_surp + freq + prev_freq + orthogonal_len + prev_orthogonal_len",
  pmi_orth  = "gaze_rt ~ orthogonal_pmi + prev_orthogonal_pmi + freq + prev_freq + orthogonal_len + prev_orthogonal_len"
), columnnames6, lang_dfs_gaze)

write.csv(xlang_lmg_len_df, "results_disagg/lmg_6pred_length.csv", row.names = FALSE)

lmg_ci_6 <- run_lmg_ci(lang_dfs_gaze, make_variant_defs, with_len = TRUE)
write.csv(lmg_ci_6, "results_disagg/lmg_6pred_owen_ci.csv", row.names = FALSE)

coeff_plotting_df <- lmg_ci_6 %>%
  filter((surp == TRUE & orthogonalized == TRUE) | (surp == TRUE & orthogonalized == FALSE) | (surp == FALSE & orthogonalized == FALSE)) %>%
  mutate(position = case_when(
    name %in% c("frequency", "surp OR pmi", "length") ~ "0",
    name %in% c("previous frequency", "previous surp OR pmi", "previous length") ~ "1",
  )) %>%
  mutate(lmodel = case_when(
    orthogonalized == FALSE & surp == TRUE ~ "Surprisal",
    orthogonalized == FALSE & surp == FALSE ~ "PMI",
    orthogonalized == TRUE ~ "Orthogonalized",
  )) %>%
  mutate(predictor = case_when(
    name %in% c("frequency", "previous frequency") ~ "Frequency",
    name %in% c("surp OR pmi", "previous surp OR pmi") ~ "Context",
    name %in% c("length", "previous length") ~ "Length",
  )) %>%
  mutate(lmodel = factor(lmodel, levels = c("Surprisal", "PMI", "Orthogonalized"))) %>%
  mutate(predictor = factor(predictor, levels = c("Frequency", "Context", "Length"), labels = c("Frequency (Unigram Surprisal)", "Context (Contextual Surprisal / PMI / Orthogonalized Surprisal)", "Length / Orthogonalized Length"))) %>%
  mutate(position = factor(position, labels = c("w t", "w t-1"), levels = c("0", "1")))

coeff_plotting_df %>%
  mutate(lang = factor(lang, levels = c("du", "en", "fi", "ge", "gr", "he", "it", "ko", "ru", "sp", "tr"),
                       labels = c("Dutch", "English", "Finnish", "German", "Greek", "Hebrew", "Italian", "Korean", "Russian",
                                  "Spanish", "Turkish"))) %>%
  ggplot(aes(x = position, y = m, fill = predictor)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.9)) +
  geom_errorbar(aes(ymin = lower, ymax = upper), position = position_dodge(width = 0.9), width = 0.1) +
  geom_hline(yintercept = 0, color = "black") +
  ylab("Explained Variance (LMG)") +
  facet_grid(lmodel ~ lang, scales = "free_y") +
  scale_x_discrete(labels = c(bquote(w[t]), bquote(w[t - 1]))) +
  theme(
    text = element_text(family = "serif", size = 11),
    axis.title.x = element_blank(),
    legend.position = "bottom"
  )
ggsave("./images_disagg/orthogonalized_comparison_lmg_length.pdf", width = 9, height = 5)

## ---- Experiment 1c: orthogonalized frequency ---------------------------
cat("=== Experiment 1c: LMG with orthogonalized frequency ===\n")
# NB: predictor names here must not collide with the variant flag columns
# (surp/orthogonalized) that run_lmg_experiment appends
columnnamesF <- c("R2", "surprisal", "previous surprisal", "frequency", "previous frequency")

xlang_lmg_of_df <- run_lmg_experiment(list(
  surp_std  = "gaze_rt ~ surp + prev_surp + freq + prev_freq",
  surp_orth = "gaze_rt ~ surp + prev_surp + orthogonal_freq + prev_orthogonal_freq"
), columnnamesF, lang_dfs_gaze)

write.csv(xlang_lmg_of_df, "results_disagg/lmg_orthfreq.csv", row.names = FALSE)

lmg_ci_of <- run_lmg_ci(lang_dfs_gaze, make_variant_defs_of, with_len = FALSE)
write.csv(lmg_ci_of, "results_disagg/lmg_orthfreq_owen_ci.csv", row.names = FALSE)

coeff_plotting_df <- lmg_ci_of %>%
  mutate(position = case_when(
    name %in% c("frequency", "surp") ~ "0",
    name %in% c("previous frequency", "previous surp") ~ "1",
  )) %>%
  mutate(lmodel = case_when(
    orthogonalized == FALSE ~ "Frequency",
    orthogonalized == TRUE ~ "Orth. Frequency",
  )) %>%
  mutate(predictor = case_when(
    name %in% c("frequency", "previous frequency") ~ "Frequency",
    name %in% c("surp", "previous surp") ~ "Surprisal",
  )) %>%
  mutate(lmodel = factor(lmodel, levels = c("Frequency", "Orth. Frequency"))) %>%
  mutate(predictor = factor(predictor, levels = c("Frequency", "Surprisal"), labels = c("Frequency (Frequency / Orthogonalized Frequency)", "Context (Surprisal)"))) %>%
  mutate(position = factor(position, labels = c("w t", "w t-1"), levels = c("0", "1")))

coeff_plotting_df %>%
  mutate(lang = factor(lang, levels = c("du", "en", "fi", "ge", "gr", "he", "it", "ko", "ru", "sp", "tr"),
                       labels = c("Dutch", "English", "Finnish", "German", "Greek", "Hebrew", "Italian", "Korean", "Russian",
                                  "Spanish", "Turkish"))) %>%
  ggplot(aes(x = position, y = m, fill = predictor)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.9)) +
  geom_errorbar(aes(ymin = lower, ymax = upper), position = position_dodge(width = 0.9), width = 0.1) +
  geom_hline(yintercept = 0, color = "black") +
  ylab("Explained Variance (LMG)") +
  facet_grid(lmodel ~ lang, scales = "free_y") +
  scale_x_discrete(labels = c(bquote(w[t]), bquote(w[t - 1]))) +
  theme(
    text = element_text(family = "serif", size = 14),
    axis.title.x = element_blank(),
    legend.position = "bottom"
  )
ggsave("./images_disagg/orthogonalized_frequency_comparison_lmg.pdf", width = 9, height = 5)

# --------------------------------------------------------------------------
# Experiment 2: predictive power (delta log-likelihood), OLS instead of
# GAMs. Per-row held-out log-likelihoods are kept together with reader and
# item identifiers for the crossed bootstrap.
# --------------------------------------------------------------------------

cat("=== Loading data (all psychometrics, Experiment 2) ===\n")
lang_dfs_all <- setNames(
  lapply(langs, load_lang, response_cols = c("total_rt", "gaze_rt", "firstfix_rt")),
  langs)

regression_names <- c("surp", "freq", "pmi", "pmi+freq", "surp+freq", "baseline",
                      "opmi", "osurp", "opmi+freq", "osurp+freq")

make_forms <- function(ps) c(
  paste(ps, "~ surp + prev_surp"),
  paste(ps, "~ freq + prev_freq"),
  paste(ps, "~ pmi + prev_pmi"),
  paste(ps, "~ pmi + prev_pmi + freq + prev_freq"),
  paste(ps, "~ surp + prev_surp + freq + prev_freq"),
  paste(ps, "~ 1"),
  paste(ps, "~ orthogonal_pmi + prev_orthogonal_pmi"),
  paste(ps, "~ orthogonal_surp + prev_orthogonal_surp"),
  paste(ps, "~ orthogonal_pmi + prev_orthogonal_pmi + freq + prev_freq"),
  paste(ps, "~ orthogonal_surp + prev_orthogonal_surp + freq + prev_freq")
)

# orthogonalization for train AND test using training-fold covariances only
# (raw scale, as in model_cross_val() in analysis.Rmd)
add_orth_raw <- function(d, tr) {
  d %>% mutate(
    orthogonal_surp = surp - (cov(tr$freq, tr$surp) / cov(tr$freq, tr$freq)) * freq,
    prev_orthogonal_surp = prev_surp - (cov(tr$prev_freq, tr$prev_surp) / cov(tr$prev_freq, tr$prev_freq)) * prev_freq,
    orthogonal_pmi = pmi - (cov(tr$freq, tr$pmi) / cov(tr$freq, tr$freq)) * freq,
    prev_orthogonal_pmi = prev_pmi - (cov(tr$prev_freq, tr$prev_pmi) / cov(tr$prev_freq, tr$prev_freq)) * prev_freq)
}

model_cross_val_ols <- function(form, df, d_var, num_folds = NUM_FOLDS) {
  folds <- cut(seq(1, nrow(df)), breaks = num_folds, labels = FALSE)
  estimates <- rep(NA_real_, nrow(df))
  for (i in 1:num_folds) {
    testIndexes <- which(folds == i, arr.ind = TRUE)
    trainRaw <- df[-testIndexes, ]
    trainData <- add_orth_raw(trainRaw, trainRaw)
    testData <- add_orth_raw(df[testIndexes, ], trainRaw)
    model <- lm(as.formula(form), data = trainData)
    stdev <- sigma(model)
    # log = TRUE avoids the underflow to log(0) = -Inf that the original
    # log(dnorm(...)) produced on extreme observations (the original then
    # silently dropped those rows; here every observation is kept)
    estimates[testIndexes] <-
      dnorm(testData[[d_var]], mean = predict(model, newdata = testData), sd = stdev, log = TRUE)
  }
  estimates
}

cat("=== Experiment 2: OLS delta log-likelihood ===\n")
loglik_store <- list()  # one wide data.frame per (lang, psychometric)
for (lang in langs) {
  df_eval <- lang_dfs_all[[lang]]
  for (ps in psychometrics) {
    cat(sprintf("[dll] %s | %s\n", lang, ps))
    wide <- df_eval %>% dplyr::select(subid, item) %>% mutate(lang = lang, psychometric = ps)
    forms <- make_forms(ps)
    for (k in seq_along(regression_names)) {
      wide[[regression_names[k]]] <- model_cross_val_ols(forms[k], df_eval, d_var = ps)
    }
    loglik_store[[paste(lang, ps, sep = "|")]] <- wide
  }
}
loglik_df <- bind_rows(loglik_store)
stopifnot(!any(is.na(loglik_df$baseline)))

# --------------------------------------------------------------------------
# The crossed (reader x item) pigeonhole bootstrap (Owen 2007; Owen &
# Eckles 2012). Readers and items are resampled independently with
# replacement; each observation enters a bootstrap replicate with weight
# (# times its reader was drawn) x (# times its item was drawn). The
# statistic is the weighted mean of per-observation delta-LL.
# --------------------------------------------------------------------------

pigeonhole_boot <- function(d, reader, item, B = B_BOOT) {
  rf <- as.integer(factor(reader)); nR <- max(rf)
  itf <- as.integer(factor(item)); nI <- max(itf)
  out <- numeric(B)
  for (b in 1:B) {
    cr <- tabulate(sample.int(nR, nR, replace = TRUE), nbins = nR)
    ci <- tabulate(sample.int(nI, nI, replace = TRUE), nbins = nI)
    w <- cr[rf] * ci[itf]
    sw <- sum(w)
    out[b] <- if (sw > 0) sum(w * d) / sw else NA_real_
  }
  out[!is.na(out)]
}

boot_test <- function(d, reader, item) {
  bs <- pigeonhole_boot(d, reader, item)
  B <- length(bs)
  p_low <- (1 + sum(bs <= 0)) / (B + 1)
  p_high <- (1 + sum(bs >= 0)) / (B + 1)
  data.frame(mean = mean(d),
             lower = unname(quantile(bs, 0.025)),
             upper = unname(quantile(bs, 0.975)),
             ptest_pval = min(1, 2 * min(p_low, p_high)))
}

comps <- c("surp", "freq", "pmi", "pmi+freq", "surp+freq", "osurp", "osurp+freq")

cat("=== Pigeonhole bootstrap tests (per language) ===\n")
dll_xlang_surp_df <- data.frame()
for (l in langs) {
  for (ps in psychometrics) {
    cat(sprintf("[boot] %s | %s\n", l, ps))
    sub <- loglik_df %>% filter(lang == l, psychometric == ps)
    fam <- data.frame()
    for (cmp in comps) {
      d <- sub[[cmp]] - sub$baseline
      res <- boot_test(d, sub$subid, sub$item)
      fam <- rbind(fam, res %>% mutate(comp = cmp, lang = l, psychometric = ps, model = models[1]))
    }
    fam$ptest_pval <- p.adjust(fam$ptest_pval, method = "holm")  # Holm-Bonferroni within family
    dll_xlang_surp_df <- rbind(dll_xlang_surp_df, fam)
  }
}

cat("=== Pigeonhole bootstrap tests (all languages pooled) ===\n")
dll_agg_surp_df <- data.frame()
for (ps in psychometrics) {
  cat(sprintf("[boot] All | %s\n", ps))
  sub <- loglik_df %>% filter(psychometric == ps)
  reader_all <- paste(sub$lang, sub$subid, sep = "_")
  item_all <- paste(sub$lang, sub$item, sep = "_")
  fam <- data.frame()
  for (cmp in comps) {
    d <- sub[[cmp]] - sub$baseline
    res <- boot_test(d, reader_all, item_all)
    fam <- rbind(fam, res %>% mutate(comp = cmp, lang = "All", psychometric = ps, model = models[1]))
  }
  fam$ptest_pval <- p.adjust(fam$ptest_pval, method = "holm")
  dll_agg_surp_df <- rbind(dll_agg_surp_df, fam)
}

dll_tests <- rbind(dll_xlang_surp_df, dll_agg_surp_df) %>%
  mutate(sig = case_when(ptest_pval >= 0.05 ~ " ",
                         ptest_pval < 0.05 & ptest_pval >= 0.01 ~ "*",
                         ptest_pval < 0.01 & ptest_pval >= 0.001 ~ "**",
                         ptest_pval < 0.001 ~ "***"))
write.csv(dll_tests, "results_disagg/dll_tests.csv", row.names = FALSE)

# --------------------------------------------------------------------------
# Delta-LL figures (plotting code from analysis.Rmd; error bars are now the
# 95% pigeonhole-bootstrap CIs computed above)
# --------------------------------------------------------------------------

## per-language figure (gaze duration)
dll_xlang_surp_df %>%
  rename(target = comp) %>%
  mutate(sig = case_when(ptest_pval >= 0.05 ~ " ",
                         ptest_pval < 0.05 & ptest_pval >= 0.01 ~ "*",
                         ptest_pval < 0.01 & ptest_pval >= 0.001 ~ "**",
                         ptest_pval < 0.001 ~ "***")) %>%
  filter(psychometric == "gaze_rt") %>%
  mutate(psychometric = case_when(psychometric == "gaze_rt" ~ "Gaze Duration")) %>%
  mutate(model = case_when(model == "mgpt_lc" ~ "mGPT",
                           model == "monot_all" ~ "monoT")) %>%
  mutate(model = factor(model, levels = c("mGPT", "monoT"))) %>%
  mutate(target = factor(target, levels = c("freq", "surp", "pmi", "osurp", "surp+freq", "pmi+freq", "osurp+freq"), labels = c("Freq.", "Surp.", "PMI", "Orthog.\nSurp.", "Surp.\n& Freq.", "PMI\n& Freq.", "Orthog.\nSurp.\n& Freq."))) %>%
  ggplot(aes(x = target, y = mean, color = lang)) +
  geom_hline(yintercept = 0, color = "black", linetype = "dashed", alpha = 0.5) +
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.1, position = position_dodge(width = 0.8), alpha = 0.3) +
  geom_label(aes(label = lang, group = lang), size = 2.5, position = position_dodge(width = 0.8), label.padding = unit(0.5, "mm")) +
  ylab("Delta Log Likelihood \n (average  per word)") +
  xlab("") +
  facet_grid(. ~ target, scales = "free", space = "free") +
  labs(color = "") +
  guides(color = guide_legend(ncol = 2)) +
  theme(
    strip.background = element_blank(),
    strip.text.x = element_blank(),
    text = element_text(family = "serif"),
    legend.position = "none",
    axis.title.x = element_blank(),
    panel.spacing = unit(0.1, "lines"),
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)
  )
ggsave("./images_disagg/results_agg_all_langs.pdf", device = "pdf", width = 6, height = 3)

## combined figure (all psychometrics x languages)
dll_surp_plotting_df <- rbind(dll_xlang_surp_df, dll_agg_surp_df)
options(scipen = 999)

dll_surp_plotting_df %>%
  mutate(lang = factor(lang, levels = c("All", "du", "en", "fi", "ge", "gr", "he", "it", "ko", "ru", "sp", "tr"),
                       labels = c("All", "Dutch", "English", "Finnish", "German", "Greek", "Hebrew", "Italian", "Korean", "Russian", "Spanish", "Turkish"))) %>%
  filter(model %in% c("mgpt_lc", "monot_all")) %>%
  rename(target = comp) %>%
  mutate(sig = case_when(ptest_pval >= 0.05 ~ " ",
                         ptest_pval < 0.05 & ptest_pval >= 0.01 ~ "*",
                         ptest_pval < 0.01 & ptest_pval >= 0.001 ~ "**",
                         ptest_pval < 0.001 ~ "***")) %>%
  mutate(psychometric = case_when(psychometric == "firstfix_rt" ~ "First Fixation",
                                  psychometric == "gaze_rt" ~ "Gaze Duration",
                                  psychometric == "total_rt" ~ "Total Fixation")) %>%
  mutate(model = case_when(model == "mgpt_lc" ~ "mGPT",
                           model == "monot_all" ~ "monoT")) %>%
  mutate(model = factor(model, levels = c("mGPT", "monoT"))) %>%
  mutate(target = factor(target, levels = c("freq", "surp", "pmi", "osurp", "surp+freq", "pmi+freq", "osurp+freq"))) %>%
  ggplot(aes(x = target, y = mean, color = target)) +
  geom_hline(yintercept = 0, color = "black", linetype = "dashed", alpha = 0.5) +
  geom_point(position = position_dodge(width = 0.6), size = 2) +
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.1, position = position_dodge(width = 0.6)) +
  ylab("Delta Log Liklihood (average  per word)") +
  xlab("") +
  facet_grid(psychometric ~ lang) +
  labs(color = "Eye Movement Measure") +
  theme(
    text = element_text(family = "serif"),
    legend.position = "bottom",
    axis.title.x = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )
ggsave("./images_disagg/results_gd.pdf", device = "pdf", width = 11.5, height = 6)

cat("=== Summary: mean R2 by model variant (6-predictor, gaze) ===\n")
print(xlang_lmg_len_df %>% group_by(lang, surp, orthogonalized) %>%
        summarise(R2 = mean(R2)) %>% pivot_wider(names_from = c(surp, orthogonalized), values_from = R2))

cat("=== Summary: delta-LL tests (gaze duration) ===\n")
print(dll_tests %>% filter(psychometric == "gaze_rt") %>%
        dplyr::select(lang, comp, mean, lower, upper, ptest_pval, sig) %>%
        arrange(lang, comp), row.names = FALSE)

cat("DONE\n")
