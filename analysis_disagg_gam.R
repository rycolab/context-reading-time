#!/usr/bin/env Rscript
# ==========================================================================
# GAM variant of the disaggregated re-analysis (Experiment 2 / delta-LL).
# Identical to analysis_disagg_ols.R except that the predictive models are
# the generalized additive models of the original analysis.Rmd (spline
# smooths, bs = "cr", k = 6, fit with mgcv; intercept-only baseline fit
# with lm, as in the original), fit on the DISAGGREGATED per-reader data.
# Inference is unchanged: crossed (reader x item) pigeonhole bootstrap
# (Owen 2007; Owen & Eckles 2012) with Holm-Bonferroni correction.
#
# Outputs (overwrite the OLS versions used by the paper):
#   results_disagg/dll_tests.csv (the OLS version is kept as dll_tests_ols.csv)
#   images_disagg/results_agg_all_langs.pdf
#   images_disagg/results_gd.pdf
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

shhh(library(mgcv))
cat("=== Loading data (all psychometrics, Experiment 2) ===\n")
lang_dfs_all <- setNames(
  lapply(langs, load_lang, response_cols = c("total_rt", "gaze_rt", "firstfix_rt")),
  langs)

regression_names <- c("surp", "freq", "pmi", "pmi+freq", "surp+freq", "baseline",
                      "opmi", "osurp", "opmi+freq", "osurp+freq")

# GAM formulas exactly as in analysis.Rmd (cubic regression splines, k = 6)
make_forms <- function(ps) c(
  paste(ps, "~ s(surp, bs = 'cr', k = 6) + s(prev_surp, bs = 'cr', k = 6)"),
  paste(ps, "~ s(freq, bs = 'cr', k = 6) + s(prev_freq, bs = 'cr', k = 6)"),
  paste(ps, "~ s(pmi, bs = 'cr', k = 6) + s(prev_pmi, bs = 'cr', k = 6)"),
  paste(ps, "~ s(pmi, bs = 'cr', k = 6) + s(prev_pmi, bs = 'cr', k = 6) + s(freq, bs = 'cr', k = 6) + s(prev_freq, bs = 'cr', k = 6)"),
  paste(ps, "~ s(surp, bs = 'cr', k = 6) + s(prev_surp, bs = 'cr', k = 6) + s(freq, bs = 'cr', k = 6) + s(prev_freq, bs = 'cr', k = 6)"),
  paste(ps, "~ 1"),
  paste(ps, "~ s(orthogonal_pmi, bs = 'cr', k = 6) + s(prev_orthogonal_pmi, bs = 'cr', k = 6)"),
  paste(ps, "~ s(orthogonal_surp, bs = 'cr', k = 6) + s(prev_orthogonal_surp, bs = 'cr', k = 6)"),
  paste(ps, "~ s(orthogonal_pmi, bs = 'cr', k = 6) + s(prev_orthogonal_pmi, bs = 'cr', k = 6) + s(freq, bs = 'cr', k = 6) + s(prev_freq, bs = 'cr', k = 6)"),
  paste(ps, "~ s(orthogonal_surp, bs = 'cr', k = 6) + s(prev_orthogonal_surp, bs = 'cr', k = 6) + s(freq, bs = 'cr', k = 6) + s(prev_freq, bs = 'cr', k = 6)")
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

model_cross_val_gam <- function(form, df, d_var, num_folds = NUM_FOLDS) {
  folds <- cut(seq(1, nrow(df)), breaks = num_folds, labels = FALSE)
  estimates <- rep(NA_real_, nrow(df))
  is_baseline <- !grepl("s(", form, fixed = TRUE)
  for (i in 1:num_folds) {
    testIndexes <- which(folds == i, arr.ind = TRUE)
    trainRaw <- df[-testIndexes, ]
    trainData <- add_orth_raw(trainRaw, trainRaw)
    testData <- add_orth_raw(df[testIndexes, ], trainRaw)
    model <- if (is_baseline) lm(as.formula(form), data = trainData)
             else gam(as.formula(form), data = trainData)
    stdev <- sigma(model)
    # log = TRUE avoids underflow to log(0) = -Inf on extreme observations
    estimates[testIndexes] <-
      dnorm(testData[[d_var]], mean = as.numeric(predict(model, newdata = testData)),
            sd = stdev, log = TRUE)
  }
  estimates
}

cat("=== Experiment 2: GAM delta log-likelihood ===\n")
loglik_store <- list()  # one wide data.frame per (lang, psychometric)
for (lang in langs) {
  df_eval <- lang_dfs_all[[lang]]
  for (ps in psychometrics) {
    cat(sprintf("[dll-gam] %s | %s\n", lang, ps)); flush.console()
    wide <- df_eval %>% dplyr::select(subid, item) %>% mutate(lang = lang, psychometric = ps)
    forms <- make_forms(ps)
    for (k in seq_along(regression_names)) {
      wide[[regression_names[k]]] <- model_cross_val_gam(forms[k], df_eval, d_var = ps)
    }
    loglik_store[[paste(lang, ps, sep = "|")]] <- wide
  }
}
loglik_df <- bind_rows(loglik_store)
stopifnot(!any(is.na(loglik_df$baseline)))
saveRDS(loglik_df, "results_disagg/loglik_gam.rds")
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

# Each comparison is a pair of per-row log-likelihood columns (a - b). The
# first block tests every model against the intercept-only baseline (these
# rows feed the figures). The second block is the claim-critical increment:
# does context improve held-out likelihood over frequency ALONE? Under OLS
# this increment is exactly invariant to orthogonalization (surp+freq,
# pmi+freq and osurp+freq span the same column space); under GAMs it is
# near-invariant, and all three variants are reported to show this.
comp_defs <- rbind(
  data.frame(name = comps, a = comps, b = "baseline"),
  data.frame(name = c("surp+freq-vs-freq", "pmi+freq-vs-freq", "osurp+freq-vs-freq"),
             a = c("surp+freq", "pmi+freq", "osurp+freq"),
             b = "freq"))

cat("=== Pigeonhole bootstrap tests (per language) ===\n")
dll_xlang_surp_df <- data.frame()
for (l in langs) {
  for (ps in psychometrics) {
    cat(sprintf("[boot] %s | %s\n", l, ps))
    sub <- loglik_df %>% filter(lang == l, psychometric == ps)
    fam <- data.frame()
    for (j in seq_len(nrow(comp_defs))) {
      d <- sub[[comp_defs$a[j]]] - sub[[comp_defs$b[j]]]
      res <- boot_test(d, sub$subid, sub$item)
      fam <- rbind(fam, res %>% mutate(comp = comp_defs$name[j], lang = l, psychometric = ps, model = models[1]))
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
  for (j in seq_len(nrow(comp_defs))) {
    d <- sub[[comp_defs$a[j]]] - sub[[comp_defs$b[j]]]
    res <- boot_test(d, reader_all, item_all)
    fam <- rbind(fam, res %>% mutate(comp = comp_defs$name[j], lang = "All", psychometric = ps, model = models[1]))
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
  filter(comp %in% comps) %>%   # figures show the vs-baseline comparisons only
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
  filter(comp %in% comps) %>%   # figures show the vs-baseline comparisons only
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
cat("=== Summary: delta-LL tests (gaze duration) ===\n")
print(dll_tests %>% filter(psychometric == "gaze_rt") %>%
        dplyr::select(lang, comp, mean, lower, upper, ptest_pval, sig) %>%
        arrange(lang, comp), row.names = FALSE)

cat("DONE\n")
