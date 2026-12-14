# DiffPTM 0.1.0

First release.

* Import of site and protein tables from MaxQuant, Spectronaut, Proteome Discoverer, FragPipe, DIA-NN and a generic
  wide format (`import_table()`, `check_scale()`, `locate_sites()`, `merge_redundant_ptm()`), into one data model
  (`ptm_experiment`) with a processing log.
* Design proposed from the data and the run names (`suggest_design()`, `split_factors()`), editable in the interface.
* Matching of each site to its protein by identifier or by peptide sequence (`match_ptm_to_protein()`). A site that
  matches several quantified protein groups keeps its abundance (DPA) test and gets no usage (DPU) test
  (`shared = "exclude"`, the default).
* Normalisation (`normalise()`, global median centering by default) and its diagnostics
  (`normalisation_diagnostics()`, `centring_sensitivity()`).
* Single models of usage, fitted with limma: the per-site paired model (default, `blocking = "auto"` or
  `"fixed"`), the consensus model (`blocking = "random"`) and the unpaired model (`blocking = "none"`), the last two on
  complete site-protein pairs by default (`complete_pairs = TRUE`). The unpaired model can be given degrees of freedom
  corrected for each site (`blocking = "none_corrected"`): the Satterthwaite approximation for a variance pooled over a
  site and its protein, computed from their moderated variances. MSstatsPTM and msqrob2PTM run on the same
  summaries through `run_methods()`, with a common result schema (degrees of freedom and 95 % confidence intervals).
* Check of the sample pairing before any test: `pairing_map()` lists which PTM sample is paired with which proteome
  sample, with the group of each in its table and the number of quantified features, and warns about samples present
  in one fraction only, paired samples whose condition differs, duplicated sample names and conditions with fewer
  than two paired samples. The Design step of the interface shows this map, and the workbook holds it (sheet
  `pairing_map`).
* Diagnostics of the design: `dpu_diagnostics()` (within-sample correlation, variance ratio and its spread),
  `site_protein_correlation()`, `effective_correlation_spread()` and `pairing_advice()` (effective correlation, the
  threshold above which pairing gains power over the unpaired model, the same threshold when this model is given the
  degrees of freedom of its pooled variance, the 95 % interval of the median effective correlation obtained by
  resampling proteins, and the consequence for the analysis in each of the three situations that the two thresholds
  define).
* Reporting aids: `usage_summary()` (flags per significant site, protein-level screening test), `usage_beta_check()` (significant sites robust
  to a protein coefficient of 0.8 and 1.2), `methods_paragraph()`.
* The exported workbook carries the definitions needed to read it alone: usage and the direction of the contrasts, the
  effective correlation with its threshold and the p-value cutoff used (`pairing_advice`), and what each analysis does
  with the data (`method_data_usage()`: values used, estimate, variance, moderation). Its sheet `settings` is a
  machine-readable record of the analysis (`analysis_settings()`): software versions, input files with their SHA-256
  checksum (`file_checksum()`), processing steps, design, model and pairing diagnostic, one row per setting.
* Shiny interface over the exported functions, with quality control, results, and exports to Excel (with column
  descriptions and a Materials & Methods draft), PowerPoint and PDF.
* Simulation of site and protein data (`simulate_ptm_features()`) and the benchmark scripts of the accompanying
  article (`inst/benchmark`).
