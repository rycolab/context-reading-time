# Read the repository's MECO and mGPT files without writing reader data.
read_predictors <- function(language) {
  path <- file.path("mgpt_lc", paste0(language, "_preds.csv"))
  read.csv(path, sep = "\t") |>
    transmute(lang = language, trialid, ianum = ianum + 1,
              freq, surp, len = nchar(ia)) |>
    arrange(trialid, ianum) |>
    group_by(trialid) |>
    mutate(prev_surp = lag(surp), prev_freq = lag(freq),
           prev2_freq = lag(freq, 2), prev_len = lag(len)) |>
    ungroup()
}

prepare_data <- function() {
  # Apply the original alignment fixes in this function's environment.
  source("MECO_L1_fix.R", local = TRUE)
  responses <- joint.data |>
    filter(lang %in% languages) |>
    group_by(subid, lang, trialid, ianum, ia) |>
    summarise(total_rt = first(as.double(dur)),
              gaze_rt = first(as.double(firstrun.dur)),
              firstfix_rt = first(as.double(firstfix.dur)), .groups = "drop")

  predictors <- bind_rows(lapply(languages, read_predictors))
  # Match the archived run's CSV rounding without saving participant rows.
  predictors <- read.csv(text = capture.output(write.csv(predictors, row.names = FALSE)))
  rows <- merge(responses, predictors, by = c("lang", "trialid", "ianum")) |>
    filter(freq > 0, prev_freq > 0, prev2_freq > 0) |>
    mutate(freq = -log2(freq), prev_freq = -log2(prev_freq),
           pmi = freq - surp, prev_pmi = prev_freq - prev_surp) |>
    select(lang, subid, trialid, ianum, all_of(measures), surp, prev_surp,
           freq, prev_freq, pmi, prev_pmi, len, prev_len) |>
    arrange(trialid, ianum)
  rows <- rows[complete.cases(rows), ]
  split(rows, rows$lang)[languages]
}
