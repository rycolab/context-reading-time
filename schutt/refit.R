#!/usr/bin/env Rscript
# Optional slow step. Rebuild the scores for schutt/run.R from MECO and mGPT.
suppressPackageStartupMessages({
  library(mgcv)
  library(dplyr)
})
source("schutt/comparisons.R")
source("schutt/prepare.R")
source("schutt/bootstrap.R")

options(dplyr.summarise.inform = FALSE)
data <- prepare_data()
jobs <- expand.grid(ps = measures, lang = languages, stringsAsFactors = FALSE)
dir.create("output", showWarnings = FALSE)

fit_job <- function(i) {
  lang <- jobs$lang[i]
  measure <- jobs$ps[i]
  message("Fitting ", lang, " / ", measure)
  fit_cell(data[[lang]], lang, measure)
}

# Keep the original job order and static assignment to ten random streams.
RNGkind("L'Ecuyer-CMRG")
set.seed(444)
scores <- parallel::mclapply(seq_len(nrow(jobs)), fit_job, mc.cores = 10L)
if (any(vapply(scores, function(x) is.null(x) || inherits(x, "try-error"), logical(1)))) {
  stop("A worker failed. No scores were written.")
}
check_scores(scores)
saveRDS(scores, "output/schutt_draws.rds")
message("Wrote scores to output/schutt_draws.rds")
