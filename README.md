# On The Role of Context in Reading Time Prediction

This repository contains the code used for the paper ["On The Role of Context in Reading Time Prediction"](https://arxiv.org/abs/2409.08160), accepted to EMNLP 2024 as a main conference short paper.

## Data preprocessing 

We use version 1.2 of the MECO dataset, stored in `joint_data_trimmed.rda`. However, an off-by-one issue was detected in the trial, sentence and word (interest area) ID
scheme for some of the tokens, which would lead to incorrect data when averaging across subjects. This is corrected in `preprocessing.R`. The corrected data is then merged with the surprisal estimates from mGPT, which are taken from [this project](https://github.com/wilcoxeg/xlang-processing) and given in `mgtp_lc/`. This script writes the csv files in `merged_data/`.

Our analysis uses the L1 (native speakers) data. For the sake of convenience for researchers who might be interested in using corrected L2 (second language learners) data, we provide code that performs the same correction in `MECO_L2_fix.R`. 

## Analysis

The analyses discussed in the paper can be found in `analysis.Rmd`. 

### Schütt two-factor bootstrap

The [data guide](data/README.md) describes the output files, model order
and checks for the completed analysis.

Run `Rscript --vanilla analysis_disagg_schutt.R` from the repository root with
`dplyr`, `tidyr`, `ggplot2`, `relaimpo` and `mgcv` installed. The script reads
`merged_data_no_zero_disagg/` and writes tables and checkpoints to
`results_schutt/` and five figures to `images_schutt/`. Set `SCHUTT_RES` and
`SCHUTT_IMG` to choose other directories.

The default run uses 10 workers, 100 draws per factor combination for the
log-likelihood comparisons and 500 for LMG. Override these with
`SCHUTT_CORES`, `SCHUTT_BT` and `SCHUTT_BLMG`. Set `SCHUTT_LANGS` to a
comma-separated subset such as `du,en,fi`. Running the same command again
restores each saved cross-validation draw and random seed. Use a fresh
results directory if the inputs, language selection or fitting settings change.

For each contrast, the script estimates variance across readers, articles
and both together. It applies [Schütt et al. (2023), p. 5 and Eq. 15](https://doi.org/10.7554/eLife.82566)
to each language, the pooled comparisons and the LMG intervals. Following
[the finite-sample implementation in rsatoolbox](https://rsatoolbox.readthedocs.io/en/stable/_modules/rsatoolbox/util/inference_util.html),
the larger of the two single-factor variances, each scaled by its own
`n/(n-1)`, provides the lower bound. The joint variance caps the result.
The tables include both bounds, the raw and final variance, and the rule
applied. When the bounds cross, the joint cap takes precedence
(`upper_conflict`). A nonpositive final variance yields missing uncertainty
estimates (`unavailable`). Holm adjustment keeps all 10 comparisons in
each language and reading-time measure family.

Run `Rscript --vanilla tests/test_schutt_inference.R` to test the bounds
and paired model contrasts without fitting models.

## Citation

Please cite our work as:

```
@inproceedings{opedal2024role,
  title = {On the Role of Context in Reading Time Prediction},
  author = {Opedal, Andreas and Chodroff, Eleanor and Cotterell, Ryan and Wilcox, Ethan},
  booktitle = {Proceedings of the 2024 Conference on Empirical Methods in Natural Language Processing},
  month = nov,
  year = {2024},
  publisher = {Association for Computational Linguistics},
  address = {Miami, Florida, USA},
  url = {https://arxiv.org/abs/2409.08160},
}
```
