# Example dataset

A simulated label-free experiment in the *Generic* wide format, read by the "Load example dataset"
button of the app and used in the vignettes: 1,500 proteins and 800 phosphosites, two conditions
(control, treated) with four samples each, the same samples in both tables.

* `protein.tsv`: `protein_id`, `gene`, `intensity_<sample>` (raw intensities, NA = missing)
* `ptm.tsv`: `feature_id`, `protein_ids`, `gene`, `stripped_sequence`, `modified_sequence`,
  `residue`, `position`, `localization_prob`, `ptm_type`, `intensity_<sample>`
* `annotation.tsv`: `sample`, `condition`

Generated with `simulate_ptm_features()` by `inst/scripts/make_example_dataset.R` (seed 1). The variances are
close to those of real datasets: the residual standard deviation of the proteins is about 0.1 log2 unit, the
variance of a site is about five times that of its protein, the variances differ from site to site, and the
median effective site-protein correlation is below 0.1. 10 % of the sites change in usage, 10 % with their
protein only, and 5 % are compensated (the usage changes, the intensity does not).
