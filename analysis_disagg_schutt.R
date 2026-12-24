#!/usr/bin/env Rscript
# ==========================================================================
# Disaggregated re-analysis with the crossed test of Schuett et al. (2023,
# eLife 12:e82566), as generalized to psycholinguistic data by Kiegeland et
# al. (REPLICA). Differences from the pigeonhole (Owen) versions:
#
#   * Sampling factors: participants (subid) x stimulus BLOCKS (trialid;
#     the 12 MECO articles). Blocks replace words as the item unit, so
#     within-article dependence between words is respected.
#   * Delta-LL experiments: two-factor cross-validation. Participants are
#     partitioned into KP groups and blocks into KS groups; each of the
#     KP x KS folds trains on observations from NEITHER held-out group and
#     scores the held-out participants' responses to the held-out blocks.
#     Every observation is scored exactly once per cycle; the point
#     estimate averages C_ORIG independent cycles.
#   * Bootstrap: for each factor subset T in {P}, {S}, {P,S}, levels are
#     resampled with replacement and duplicates relabeled as new levels;
#     the ENTIRE two-factor CV (including model refitting and re-
#     orthogonalization) is rerun inside each draw, for C_BOOT cycles.
#   * Partition-corrected per-subset variance (Kiegeland et al., Eq.
#     "bootstrap-partition"; equals Schuett et al. Eq. 8):
#       sigma2_T = (1/(C(C-1))) sum_{l != l'} cov_d(D^(l)_{T,d}, D^(l')_{T,d})
#     which for C_BOOT = 2 is cov_d(D^(1)_{T,d}, D^(2)_{T,d}).
#   * Corrected crossed variance (Schuett et al. Eq. 15; Kiegeland et al.,
#     Eq. "bootstrap-crossed"), with g_f = n_f / (n_f - 1):
#       v = gP(1+gS) sigma2_P + gS(1+gP) sigma2_S - gP gS sigma2_PS
#     Bound v below by max(gP sigma2_P, gS sigma2_S) and then above
#     by sigma2_PS. See schutt_inference.R for the same correction in LMG.
#   * Test: t = mean / sqrt(v) against t_nu with nu = min(R-1, S-1);
#     95% CI = mean +- qt(.975, nu) sqrt(v); Holm-Bonferroni within each
#     (language x psychometric) family. Pooled ("All") statistics combine
#     the per-language draws with fixed weights n_l / sum(n_l) (languages
#     are independent), with nu = min(sum R_l, sum S_l) - 1.
#   * LMG experiment (gaze): the point estimate is the full-sample
#     covariance-based LMG; each bootstrap draw reweights the covariance
#     matrix by the resampled reader/block counts and re-derives the
#     orthogonalization slopes, so their uncertainty propagates. There is
#     no cross-validation in this statistic, so sigma2_T is the plain
#     variance over draws; v and the t_nu CIs are as above.
#
# Delta-LL models are the GAMs of analysis.Rmd (bs = "cr", k = 6, mgcv),
# with an lm intercept-only baseline. Run from the repository root.
# By default, results_schutt/ holds checkpoints, schutt_draws.rds,
# dll_tests.csv and three LMG tables. images_schutt/ holds the five PDFs.
# ==========================================================================

shhh <- suppressPackageStartupMessages
shhh(library(dplyr))
shhh(library(tidyr))
shhh(library(ggplot2))
shhh(library(relaimpo))
shhh(library(mgcv))
shhh(library(parallel))
source("schutt_inference.R")

theme_set(theme_bw())
options(digits = 4)
options(dplyr.summarise.inform = FALSE)

RNGkind("L'Ecuyer-CMRG")
set.seed(444)

langs <- c("du", "en", "fi", "ge", "gr", "he", "it", "ko", "sp", "tr", "ru")
models <- c("mgpt_lc")
psychometrics <- c("total_rt", "gaze_rt", "firstfix_rt")

KP <- 4L       # participant groups per CV cycle
KS <- 4L       # block groups per CV cycle
C_ORIG <- 4L   # CV cycles on the original data (point estimate)
C_BOOT <- 2L   # CV cycles inside each bootstrap draw
B_T    <- as.integer(Sys.getenv("SCHUTT_BT", "100"))   # draws per factor subset
B_LMG  <- as.integer(Sys.getenv("SCHUTT_BLMG", "500")) # LMG draws per subset
N_CORES <- as.integer(Sys.getenv("SCHUTT_CORES", "10"))
RES_DIR <- Sys.getenv("SCHUTT_RES", "results_schutt")
IMG_DIR <- Sys.getenv("SCHUTT_IMG", "images_schutt")
if (nzchar(Sys.getenv("SCHUTT_LANGS"))) langs <- strsplit(Sys.getenv("SCHUTT_LANGS"), ",")[[1]]

stopifnot(B_T >= 2L, B_LMG >= 2L, N_CORES >= 1L)
dir.create(IMG_DIR, showWarnings = FALSE)
dir.create(RES_DIR, showWarnings = FALSE)

# --------------------------------------------------------------------------
# Data loading (as in the previous disaggregated scripts)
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
  mm <- mean(df$model_ia != df$ia)
  cat(sprintf("[data] %s: %d rows, %d readers, %d blocks, token mismatch rate %.4f\n",
              l, nrow(df), n_distinct(df$subid), n_distinct(df$trialid), mm))
  df
}

# --------------------------------------------------------------------------
# Delta-LL: models (GAMs as in analysis.Rmd) and two-factor CV
# --------------------------------------------------------------------------

model_names <- c("surp", "freq", "pmi", "pmi+freq", "surp+freq", "baseline",
                 "osurp", "osurp+freq")

make_forms <- function(ps) c(
  paste(ps, "~ s(surp, bs = 'cr', k = 6) + s(prev_surp, bs = 'cr', k = 6)"),
  paste(ps, "~ s(freq, bs = 'cr', k = 6) + s(prev_freq, bs = 'cr', k = 6)"),
  paste(ps, "~ s(pmi, bs = 'cr', k = 6) + s(prev_pmi, bs = 'cr', k = 6)"),
  paste(ps, "~ s(pmi, bs = 'cr', k = 6) + s(prev_pmi, bs = 'cr', k = 6) + s(freq, bs = 'cr', k = 6) + s(prev_freq, bs = 'cr', k = 6)"),
  paste(ps, "~ s(surp, bs = 'cr', k = 6) + s(prev_surp, bs = 'cr', k = 6) + s(freq, bs = 'cr', k = 6) + s(prev_freq, bs = 'cr', k = 6)"),
  paste(ps, "~ 1"),
  paste(ps, "~ s(orthogonal_surp, bs = 'cr', k = 6) + s(prev_orthogonal_surp, bs = 'cr', k = 6)"),
  paste(ps, "~ s(orthogonal_surp, bs = 'cr', k = 6) + s(prev_orthogonal_surp, bs = 'cr', k = 6) + s(freq, bs = 'cr', k = 6) + s(prev_freq, bs = 'cr', k = 6)")
)

add_orth_raw <- function(d, tr) {
  d %>% mutate(
    orthogonal_surp = surp - (cov(tr$freq, tr$surp) / cov(tr$freq, tr$freq)) * freq,
    prev_orthogonal_surp = prev_surp - (cov(tr$prev_freq, tr$prev_surp) / cov(tr$prev_freq, tr$prev_freq)) * prev_freq)
}

# one two-factor CV cycle: returns the per-observation mean log-likelihood
# of each model over the whole data set (every row scored exactly once)
cv_cycle <- function(df, d_var, forms) {
  rl <- unique(df$rid); bl <- unique(df$bid)
  rg <- setNames(sample(rep_len(1:KP, length(rl))), rl)
  bg <- setNames(sample(rep_len(1:KS, length(bl))), bl)
  gr <- rg[as.character(df$rid)]
  gb <- bg[as.character(df$bid)]
  ll_sum <- numeric(length(forms)); n_scored <- 0L
  for (p in 1:KP) for (s in 1:KS) {
    te <- which(gr == p & gb == s)
    if (!length(te)) next
    trainRaw <- df[gr != p & gb != s, ]
    trainData <- add_orth_raw(trainRaw, trainRaw)
    testData <- add_orth_raw(df[te, ], trainRaw)
    for (k in seq_along(forms)) {
      is_base <- !grepl("s(", forms[k], fixed = TRUE)
      m <- if (is_base) lm(as.formula(forms[k]), data = trainData)
           else gam(as.formula(forms[k]), data = trainData)
      ll <- dnorm(testData[[d_var]], mean = as.numeric(predict(m, newdata = testData)),
                  sd = sigma(m), log = TRUE)
      ll_sum[k] <- ll_sum[k] + sum(ll)
    }
    n_scored <- n_scored + length(te)
  }
  ll_sum / n_scored
}

# resample levels of the factors in `what`, relabeling duplicates as new
# pseudo-levels, and return the bootstrap data set with rid/bid columns
resample_data <- function(df, idx_by_cell, readers, blocks, what) {
  rd <- if (grepl("P", what)) sample(readers, replace = TRUE) else readers
  bd <- if (grepl("S", what)) sample(blocks, replace = TRUE) else blocks
  idx <- vector("list", length(rd) * length(bd))
  rid <- integer(length(idx)); bid <- integer(length(idx)); k <- 0L
  for (i in seq_along(rd)) for (j in seq_along(bd)) {
    cell <- idx_by_cell[[paste(rd[i], bd[j], sep = "|")]]
    if (is.null(cell)) next
    k <- k + 1L
    idx[[k]] <- cell
    # Record both positions in the same order as the rows, including
    # repeated readers/blocks and skipping missing combinations.
    rid[k] <- i
    bid[k] <- j
  }
  idx <- idx[seq_len(k)]
  lens <- lengths(idx)
  out <- df[unlist(idx), ]
  out$rid <- rep(rid[seq_len(k)], lens)
  out$bid <- rep(bid[seq_len(k)], lens)
  stopifnot(all(out$subid == rd[out$rid]), all(out$trialid == bd[out$bid]))
  out
}

run_cell <- function(cell) {
  l <- cell$lang; ps <- cell$ps
  df <- lang_dfs_all[[l]]
  forms <- make_forms(ps)
  df$rid <- df$subid; df$bid <- df$trialid
  readers <- unique(df$subid); blocks <- unique(df$trialid)
  idx_by_cell <- split(seq_len(nrow(df)), paste(df$subid, df$trialid, sep = "|"))
  path <- file.path(RES_DIR, "checkpoints", paste0(l, "-", ps, ".rds"))
  factors <- c("P", "S", "PS")
  config <- list(l, ps, forms, KP, KS, C_ORIG, C_BOOT, B_T, N_CORES, nrow(df), readers, blocks)
  if (file.exists(path)) {
    state <- readRDS(path)
    stopifnot(identical(state$config, config))
    orig <- state$orig
    draws <- state$draws
    done <- state$done
    stopifnot(done >= 0L, done <= length(factors) * B_T)
    cat(sprintf("[schutt] loaded %s %s: %d saved draws\n", l, ps, done))
    assign(".Random.seed", state$seed, envir = .GlobalEnv)
  } else {
    orig <- t(replicate(C_ORIG, cv_cycle(df, ps, forms)))
    stopifnot(all(is.finite(orig)))
    draws <- setNames(lapply(factors, function(x)
      array(NA_real_, dim = c(B_T, C_BOOT, length(forms)))), factors)
    done <- 0L
  }
  checkpoint <- function() {
    tmp <- paste0(path, ".tmp")
    saveRDS(list(config = config, orig = orig, draws = draws, done = done,
                 seed = .GlobalEnv$.Random.seed), tmp, compress = FALSE)
    stopifnot(file.rename(tmp, path))
    if (done %% 10L == 0L || done == 1L) {
      cat(sprintf("[%s] %s %s %d/%d draws saved (pid %d)\n",
                  format(Sys.time()), l, ps, done, length(factors)*B_T, Sys.getpid()))
      flush(stdout())
    }
  }
  if (done == 0L) checkpoint()
  for (i in seq_along(factors)) {
    what <- factors[i]
    for (b in seq_len(B_T)) {
      if ((i - 1L) * B_T + b <= done) next
      dfb <- resample_data(df, idx_by_cell, readers, blocks, what)
      for (cc in seq_len(C_BOOT)) {
        fit <- cv_cycle(dfb, ps, forms)
        stopifnot(all(is.finite(fit)))
        draws[[what]][b, cc, ] <- fit
      }
      done <- done + 1L
      checkpoint()
    }
  }
  cat(sprintf("[schutt] done %s | %s\n", l, ps))
  list(lang = l, ps = ps, n = nrow(df), R = length(readers), S = length(blocks),
       orig = orig, draws = draws)
}

# --------------------------------------------------------------------------
# Run all cells in parallel
# --------------------------------------------------------------------------

cat("=== Loading data (all psychometrics) ===\n")
lang_dfs_all <- setNames(
  lapply(langs, load_lang, response_cols = c("total_rt", "gaze_rt", "firstfix_rt")),
  langs)

cells <- do.call(rbind, lapply(langs, function(l)
  data.frame(lang = l, ps = psychometrics, stringsAsFactors = FALSE)))
cells <- split(cells, seq_len(nrow(cells)))

cat(sprintf("=== Delta-LL: Schuett crossed test, %d cells, B_T = %d, cores = %d ===\n",
            length(cells), B_T, N_CORES))
dir.create(file.path(RES_DIR, "checkpoints"), showWarnings = FALSE)
safe_cell <- function(cell) tryCatch(run_cell(cell), error = function(e) {
  cat(sprintf("[%s] ERROR %s %s: %s\n", format(Sys.time()), cell$lang, cell$ps,
              conditionMessage(e)), file = stderr())
  stop(e)
})
cell_res <- mclapply(cells, safe_cell, mc.cores = N_CORES, mc.set.seed = TRUE)
stopifnot(length(cell_res) == length(cells),
          all(vapply(cell_res, function(x) is.list(x) && !is.null(x$orig) &&
            length(x$draws) == 3L && all(is.finite(unlist(x$draws))), logical(1))))
saveRDS(cell_res, file.path(RES_DIR, "schutt_draws.rds"))

# --------------------------------------------------------------------------
# Tests: per-language and pooled
# --------------------------------------------------------------------------

comp_defs <- rbind(
  data.frame(name = c("surp", "freq", "pmi", "pmi+freq", "surp+freq", "osurp", "osurp+freq"),
             a = c("surp", "freq", "pmi", "pmi+freq", "surp+freq", "osurp", "osurp+freq"),
             b = "baseline"),
  data.frame(name = c("surp+freq-vs-freq", "pmi+freq-vs-freq", "osurp+freq-vs-freq"),
             a = c("surp+freq", "pmi+freq", "osurp+freq"),
             b = "freq"))

cat("=== Schuett tests (per language) ===\n")
dll_xlang_surp_df <- data.frame()
for (res in cell_res) {
  nu <- min(res$R - 1, res$S - 1)
  fam <- data.frame()
  for (j in seq_len(nrow(comp_defs))) {
    a_i <- match(comp_defs$a[j], model_names); b_i <- match(comp_defs$b[j], model_names)
    out <- schutt_test(res$orig, res$draws, res$R, res$S, nu, a_i, b_i)
    fam <- rbind(fam, out %>% mutate(comp = comp_defs$name[j], lang = res$lang,
                                     psychometric = res$ps, model = models[1]))
  }
  fam$ptest_pval <- p.adjust(fam$ptest_pval, method = "holm", n = nrow(fam))
  dll_xlang_surp_df <- rbind(dll_xlang_surp_df, fam)
}

cat("=== Schuett tests (all languages pooled) ===\n")
dll_agg_surp_df <- data.frame()
for (ps in psychometrics) {
  sub <- Filter(function(r) r$ps == ps, cell_res)
  w <- sapply(sub, `[[`, "n"); w <- w / sum(w)
  R_all <- sum(sapply(sub, `[[`, "R")); S_all <- sum(sapply(sub, `[[`, "S"))
  nu <- min(R_all, S_all) - 1
  # pooled original cycles and pooled draws: fixed weights across languages
  orig <- Reduce(`+`, Map(function(r, wl) wl * r$orig[seq_len(C_ORIG), , drop = FALSE], sub, w))
  draws <- list()
  for (what in c("P", "S", "PS"))
    draws[[what]] <- Reduce(`+`, Map(function(r, wl) wl * r$draws[[what]], sub, w))
  fam <- data.frame()
  for (j in seq_len(nrow(comp_defs))) {
    a_i <- match(comp_defs$a[j], model_names); b_i <- match(comp_defs$b[j], model_names)
    out <- schutt_test(orig, draws, R_all, S_all, nu, a_i, b_i)
    fam <- rbind(fam, out %>% mutate(comp = comp_defs$name[j], lang = "All",
                                     psychometric = ps, model = models[1]))
  }
  fam$ptest_pval <- p.adjust(fam$ptest_pval, method = "holm", n = nrow(fam))
  dll_agg_surp_df <- rbind(dll_agg_surp_df, fam)
}

dll_tests <- rbind(dll_xlang_surp_df, dll_agg_surp_df) %>%
  mutate(sig = case_when(ptest_pval >= 0.05 ~ " ",
                         ptest_pval < 0.05 & ptest_pval >= 0.01 ~ "*",
                         ptest_pval < 0.01 & ptest_pval >= 0.001 ~ "**",
                         ptest_pval < 0.001 ~ "***"))
cat("[schutt] Delta-LL variance bounds applied\n")
print(table(dll_tests$variance_rule))
write.csv(dll_tests, file.path(RES_DIR, "dll_tests.csv"), row.names = FALSE)

# --------------------------------------------------------------------------
# LMG with Schuett-corrected CIs (gaze duration)
# --------------------------------------------------------------------------

RAW_VARS <- c("gaze_rt", "surp", "prev_surp", "freq", "prev_freq",
              "len", "prev_len", "pmi", "prev_pmi")

unitv <- function(var) {
  v <- numeric(length(RAW_VARS)); v[match(var, RAW_VARS)] <- 1; v
}

orthv <- function(C, x, z) {
  v <- unitv(x); v[match(z, RAW_VARS)] <- -C[x, z] / C[z, z]; v
}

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

lmg_schutt_ci <- function(df, defs_maker, with_len, B = B_LMG) {
  M <- as.matrix(df[, RAW_VARS]); dimnames(M)[[2]] <- RAW_VARS
  rf <- as.integer(factor(df$subid)); nR <- max(rf)
  bf <- as.integer(factor(df$trialid)); nS <- max(bf)
  nu <- min(nR - 1, nS - 1)
  C0 <- cov(M); dimnames(C0) <- list(RAW_VARS, RAW_VARS)
  defs0 <- defs_maker(C0, with_len)
  point <- lapply(defs0, function(d) lmg_from_cov(C0, d))
  reps <- list()
  for (what in c("P", "S", "PS")) {
    rp <- lapply(names(defs0), function(v) matrix(NA_real_, B, length(point[[v]]),
                                                  dimnames = list(NULL, names(point[[v]]))))
    names(rp) <- names(defs0)
    for (b in 1:B) {
      cr <- if (grepl("P", what)) tabulate(sample.int(nR, nR, replace = TRUE), nbins = nR) else rep(1L, nR)
      cb <- if (grepl("S", what)) tabulate(sample.int(nS, nS, replace = TRUE), nbins = nS) else rep(1L, nS)
      w <- cr[rf] * cb[bf]
      Cb <- cov.wt(M, wt = w / sum(w), method = "ML")$cov
      dimnames(Cb) <- list(RAW_VARS, RAW_VARS)
      defsb <- defs_maker(Cb, with_len)
      for (v in names(defsb)) rp[[v]][b, ] <- lmg_from_cov(Cb, defsb[[v]])
    }
    reps[[what]] <- rp
  }
  out <- data.frame()
  for (v in names(defs0)) {
    toggles <- strsplit(v, "_")[[1]]
    s2P <- apply(reps[["P"]][[v]], 2, var)
    s2S <- apply(reps[["S"]][[v]], 2, var)
    s2PS <- apply(reps[["PS"]][[v]], 2, var)
    bounds <- schutt_variance(s2P, s2S, s2PS, nR, nS)
    se <- sqrt(bounds$variance)
    out <- rbind(out, data.frame(
      name = names(point[[v]]),
      m = unname(point[[v]]),
      lower = unname(point[[v]]) - qt(0.975, nu) * se,
      upper = unname(point[[v]]) + qt(0.975, nu) * se,
      orthogonalized = toggles[2] == "orth",
      surp = toggles[1] == "surp",
      bounds, row.names = NULL))
  }
  out
}

run_lmg_ci <- function(lang_dfs, defs_maker, with_len) {
  out <- data.frame()
  for (l in langs) {
    cat(sprintf("[lmg-schutt] %s (with_len=%s)\n", l, with_len))
    out <- rbind(out, lmg_schutt_ci(lang_dfs[[l]], defs_maker, with_len) %>%
                   mutate(lang = l, model = models[1]))
  }
  out
}

lang_dfs_gaze <- lang_dfs_all  # same rows; gaze_rt present in all

cat("=== LMG (4 predictors) ===\n")
lmg_ci_4 <- run_lmg_ci(lang_dfs_gaze, make_variant_defs, with_len = FALSE)
write.csv(lmg_ci_4, file.path(RES_DIR, "lmg_4pred_schutt_ci.csv"), row.names = FALSE)

cat("=== LMG (6 predictors, with length) ===\n")
lmg_ci_6 <- run_lmg_ci(lang_dfs_gaze, make_variant_defs, with_len = TRUE)
write.csv(lmg_ci_6, file.path(RES_DIR, "lmg_6pred_schutt_ci.csv"), row.names = FALSE)

cat("=== LMG (orthogonalized frequency) ===\n")
lmg_ci_of <- run_lmg_ci(lang_dfs_gaze, make_variant_defs_of, with_len = FALSE)
write.csv(lmg_ci_of, file.path(RES_DIR, "lmg_orthfreq_schutt_ci.csv"), row.names = FALSE)

# --------------------------------------------------------------------------
# Figures (plotting code from analysis.Rmd; error bars are the Schuett-
# corrected 95% CIs computed above)
# --------------------------------------------------------------------------

lang_labels <- c("Dutch", "English", "Finnish", "German", "Greek", "Hebrew",
                 "Italian", "Korean", "Russian", "Spanish", "Turkish")
lang_levels <- c("du", "en", "fi", "ge", "gr", "he", "it", "ko", "ru", "sp", "tr")

## LMG figure, 4 predictors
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
  mutate(lang = factor(lang, levels = lang_levels, labels = lang_labels)) %>%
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
ggsave(file.path(IMG_DIR, "orthogonalized_comparison_lmg.pdf"), width = 9, height = 5)

## LMG figure, 6 predictors (main paper)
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
  mutate(lang = factor(lang, levels = lang_levels, labels = lang_labels)) %>%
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
ggsave(file.path(IMG_DIR, "orthogonalized_comparison_lmg_length.pdf"), width = 9, height = 5)

## LMG figure, orthogonalized frequency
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
  mutate(lang = factor(lang, levels = lang_levels, labels = lang_labels)) %>%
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
ggsave(file.path(IMG_DIR, "orthogonalized_frequency_comparison_lmg.pdf"), width = 9, height = 5)

## per-language delta-LL figure (gaze duration)
comps_plot <- c("freq", "surp", "pmi", "osurp", "surp+freq", "pmi+freq", "osurp+freq")

dll_xlang_surp_df %>%
  filter(comp %in% comps_plot) %>%
  rename(target = comp) %>%
  filter(psychometric == "gaze_rt") %>%
  mutate(psychometric = case_when(psychometric == "gaze_rt" ~ "Gaze Duration")) %>%
  mutate(model = case_when(model == "mgpt_lc" ~ "mGPT",
                           model == "monot_all" ~ "monoT")) %>%
  mutate(model = factor(model, levels = c("mGPT", "monoT"))) %>%
  mutate(target = factor(target, levels = comps_plot, labels = c("Freq.", "Surp.", "PMI", "Orthog.\nSurp.", "Surp.\n& Freq.", "PMI\n& Freq.", "Orthog.\nSurp.\n& Freq."))) %>%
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
ggsave(file.path(IMG_DIR, "results_agg_all_langs.pdf"), device = "pdf", width = 6, height = 3)

## combined delta-LL figure (all psychometrics x languages)
rbind(dll_xlang_surp_df, dll_agg_surp_df) %>%
  filter(comp %in% comps_plot) %>%
  mutate(lang = factor(lang, levels = c("All", "du", "en", "fi", "ge", "gr", "he", "it", "ko", "ru", "sp", "tr"),
                       labels = c("All", "Dutch", "English", "Finnish", "German", "Greek", "Hebrew", "Italian", "Korean", "Russian", "Spanish", "Turkish"))) %>%
  filter(model %in% c("mgpt_lc", "monot_all")) %>%
  rename(target = comp) %>%
  mutate(psychometric = case_when(psychometric == "firstfix_rt" ~ "First Fixation",
                                  psychometric == "gaze_rt" ~ "Gaze Duration",
                                  psychometric == "total_rt" ~ "Total Fixation")) %>%
  mutate(model = case_when(model == "mgpt_lc" ~ "mGPT",
                           model == "monot_all" ~ "monoT")) %>%
  mutate(model = factor(model, levels = c("mGPT", "monoT"))) %>%
  mutate(target = factor(target, levels = comps_plot)) %>%
  ggplot(aes(x = target, y = mean, color = target)) +
  geom_hline(yintercept = 0, color = "black", linetype = "dashed", alpha = 0.5) +
  geom_point(position = position_dodge(width = 0.6), size = 2) +
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.1, position = position_dodge(width = 0.6)) +
  ylab("Delta Log Likelihood (average  per word)") +
  xlab("") +
  facet_grid(psychometric ~ lang) +
  labs(color = "Eye Movement Measure") +
  theme(
    text = element_text(family = "serif"),
    legend.position = "bottom",
    axis.title.x = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )
ggsave(file.path(IMG_DIR, "results_gd.pdf"), device = "pdf", width = 11.5, height = 6)

cat("=== Summary: Schuett delta-LL tests (gaze duration) ===\n")
print(dll_tests %>% filter(psychometric == "gaze_rt") %>%
        dplyr::select(lang, comp, mean, lower, upper, tstat, ptest_pval, sig) %>%
        arrange(lang, comp), row.names = FALSE)

cat("DONE\n")
