#!/usr/bin/env Rscript
# Run from the repository root. The archived scores are read-only inputs.
source("schutt/inference.R")
source("schutt/comparisons.R")

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) stop("Usage: Rscript schutt/run.R [scores.rds]")
input <- if (length(args)) args[[1]] else "data/schutt_draws.rds"
results <- run_tests(readRDS(input))

dir.create("output", showWarnings = FALSE)
write.csv(results, "output/dll_tests.csv", row.names = FALSE)
message("Wrote ", nrow(results), " comparisons to output/dll_tests.csv")
