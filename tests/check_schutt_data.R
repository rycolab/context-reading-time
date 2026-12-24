# Run from the repository root. No refits or external packages are needed.
source("schutt_inference.R")
results <- Sys.getenv("SCHUTT_RES", "results_schutt")
figures <- Sys.getenv("SCHUTT_IMG", "images_schutt")
cells <- readRDS(file.path(results, "schutt_draws.rds"))
langs <- c("du", "en", "fi", "ge", "gr", "he", "it", "ko", "sp", "tr", "ru")
measures <- c("total_rt", "gaze_rt", "firstfix_rt")
keys <- vapply(cells, function(x) paste(x$lang, x$ps), "")
stopifnot(length(cells) == 33L, setequal(keys, as.vector(outer(langs, measures, paste))))
for (x in cells) {
  stopifnot(identical(dim(x$orig), c(4L, 8L)), all(is.finite(x$orig)),
            identical(names(x$draws), c("P", "S", "PS")))
  for (a in x$draws) stopifnot(identical(dim(a), c(100L, 2L, 8L)), all(is.finite(a)))
}

check_table <- function(name, rows) {
  x <- read.csv(file.path(results, name))
  v <- pmin(x$variance_upper, pmax(x$variance_lower, x$variance_raw))
  stopifnot(nrow(x) == rows, !anyNA(x),
            all(is.finite(as.matrix(x[vapply(x, is.numeric, TRUE)]))),
            all(x$variance > 0), isTRUE(all.equal(x$variance, v)),
            all(x$lower <= x$upper), all(x$variance_rule != "unavailable"))
  x
}

# Recreate the seven intercept comparisons and three increments over frequency.
dll <- check_table("dll_tests.csv", 360L)
models <- c("surp", "freq", "pmi", "pmi+freq", "surp+freq", "baseline", "osurp", "osurp+freq")
a <- c(1:5, 7:8, 5, 4, 8)
b <- c(rep(6, 7), rep(2, 3))
contrasts <- ifelse(b == 6, models[a], paste0(models[a], "-vs-freq"))
check_family <- function(x) {
  rows <- dll[dll$lang == x$lang & dll$psychometric == x$ps, ]
  stopifnot(nrow(rows) == 10, setequal(rows$comp, contrasts))
  rows <- rows[match(contrasts, rows$comp), ]
  expected <- do.call(rbind, lapply(seq_along(a), function(i)
    schutt_test(x$orig, x$draws, x$R, x$S, min(x$R, x$S) - 1, a[i], b[i])))
  expected$ptest_pval <- p.adjust(expected$ptest_pval, "holm")
  for (field in names(expected)) {
    stopifnot(isTRUE(all.equal(rows[[field]], expected[[field]], tolerance = 1e-9)))
  }
}
for (cell in cells) check_family(cell)
for (ps in measures) {
  group <- Filter(function(x) x$ps == ps, cells)
  n <- vapply(group, function(x) x$n, numeric(1))
  pool <- function(arrays) Reduce("+", Map("*", arrays, n / sum(n)))
  pooled <- list(lang = "All", ps = ps, R = sum(sapply(group, function(x) x$R)),
                 S = sum(sapply(group, function(x) x$S)),
                 orig = pool(lapply(group, function(x) x$orig)))
  pooled$draws <- list()
  for (key in c("P", "S", "PS"))
    pooled$draws[[key]] <- pool(lapply(group, function(x) x$draws[[key]]))
  check_family(pooled)
}

gaze <- Filter(function(x) x$ps == "gaze_rt", cells)
df <- setNames(vapply(gaze, function(x) min(x$R, x$S) - 1, numeric(1)),
               vapply(gaze, function(x) x$lang, ""))
sizes <- c("4pred" = 176, "6pred" = 264, "orthfreq" = 88)
for (kind in names(sizes)) {
  tab <- check_table(paste0("lmg_", kind, "_schutt_ci.csv"), sizes[[kind]])
  stopifnot(setequal(tab$lang, langs), !anyDuplicated(tab[c("lang", "name", "orthogonalized", "surp")]))
  half <- qt(.975, unname(df[tab$lang])) * sqrt(tab$variance)
  stopifnot(isTRUE(all.equal(tab$m - half, tab$lower)),
            isTRUE(all.equal(tab$m + half, tab$upper)))
}
pdfs <- list.files(figures, pattern = "[.]pdf$", full.names = TRUE)
stopifnot(length(pdfs) == 5L, all(file.size(pdfs) > 1000))
cat("Checked 9,900 draws, 360 tests, 528 LMG intervals and five figure files.\n")
