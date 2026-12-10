# DiffPTM 0.1.0

* `effective_correlation_spread()` and `plot_effective_correlation()`: spread of the effective site-protein correlation
  over the sites of a dataset (median, quartiles, spread expected from sampling error alone, estimated shares of sites
  above the pairing threshold and below zero). The Statistics step of the interface shows the plot and a note, and the
  exported workbook has a sheet `site_protein_correlation` with the per-site values.

* `site_protein_correlation()`: per-site residual variances of a site and its protein, their correlation and the
  effective correlation (the share of the variance of an unpaired usage estimate that pairing removes), for the analysis
  of the site-protein correlation in the article.

* The unpaired single model (`blocking = "none"` or `pair_by_sample = FALSE`) is now fitted on complete
  site-protein pairs by default, as the consensus model (`complete_pairs = TRUE`): with every observed value, its pooled
  variance understated the uncertainty of sites that have fewer values than their protein. `complete_pairs = FALSE`
  gives the previous behaviour.
* `pairing_advice()` also returns the median variance ratio of the dataset (`variance_ratio`) and the factor by which
  an unpaired model with one pooled variance overstates its degrees of freedom at this ratio
  (`unpaired_df_overstatement`, 1 when site and protein vary alike and up to 2). When pairing is expected to cost
  sites, the advice now depends on the number of complete pairs per condition. With five or more, the per-site model
  remains the suggested analysis. With three or four, it states the two options of the article: the per-site model
  when the error rate must be the one announced (its variance estimate does not depend on the correlation or on the variance ratio),
  or the unpaired model on complete pairs when sensitivity comes first, at a stricter nominal level because its
  actual error rate was about twice its nominal FDR.
* `pairing_advice()`: the effective correlation of the dataset is now the median over sites of the per-site estimates
  (`effective_correlation_median`, a new column of `dpu_diagnostics()`), which is close to median-unbiased at any number of
  replicates; the previous value, computed from the median correlation and the median variance ratio, was too high by
  about 10 % with three or four samples per condition.
* `pairing_advice()`: the pairing threshold now uses the residual degrees of freedom of the per-site model
  (`residual_df`, a new column of `dpu_diagnostics()`), so that it also applies to designs with more than two
  conditions or with TMT mixtures; for two conditions without mixture it is unchanged.
* `dpu_diagnostics()` no longer fails on a design with fewer than six samples (for example 2 vs 2): the pooled
  correlation is then reported in place of the median of the per-site correlations.
* New function `pairing_advice()`: from the output of `dpu_diagnostics()`, the effective correlation of the
  dataset, the threshold above which pairing gains power over an unpaired model, and one sentence on the
  consequence. The Statistics step of the interface displays it after every fit. It describes the design and does
  not change the model that is fitted.
* Wording of two messages on sites replicated across TMT mixtures ("reported first" instead of "primary result").
* The quick-start listing of the article and of the README is now run as a test
  (`tests/testthat/test-quickstart.R`); the README notes that the results of msqrob2PTM depend on the version of
  msqrob2. No function of the package changed.
* Benchmark scripts (`inst/benchmark`): the arms that fit the consensus model on every observed value now state
  `blocking = "random", complete_pairs = FALSE` instead of relying on a former default (`run_simulation_v2.R`,
  `run_sensitivity.R`, `run_combination.R`, `run_factorial.R`, `run_consensus_mechanism.R`). No function of the
  package changed. The package is tested with limma 4.0.0, MSstatsPTM 2.16.0 and msqrob2 1.22.0 (Bioconductor 3.24)
  and with the releases of Bioconductor 3.18; with msqrob2 1.22.0, `method_msqrob2ptm()` also returns tests for sites
  quantified in a single TMT mixture, which `usage_summary()` flags like those of the other forms.
* `dpu_diagnostics()` returns a `note` column: when the consensus model is suggested (two replicates) but the spread
  of the variance ratio is within 0.1 of its threshold, it recommends keeping the per-site model as the primary
  analysis. The help page summarises the simulations with variance ratios of 1-3.
* Interface, Statistics step: the range of the protein-coefficient check is a setting (default 20 %, i.e. 0.8 and 1.2),
  with a note that 20 % is the departure seen in one spike-in, to be set from control data of the protocol; the
  summary after the fit asks to report the check with the calls. Processing step: the normalisation diagnostic is
  labelled as a descriptive suggestion, with the centering of the analysis plan as the primary analysis.
* `match_ptm_to_protein()`: new default `shared = "exclude"`. A PTM feature that matches several quantified protein
  groups keeps its abundance (DPA) test but gets no parent protein, hence no usage (DPU) test, because the protein
  that carries the site is unknown. `shared = "mean"` (the former default) still averages the proteins, now with a
  warning giving the number of features concerned. The interface option "Exclude from the usage test" now does
  what it says (it used to remove the feature from both analyses) and is the default.
* Interface, Statistics step: `usage_beta_check()` (protein coefficient 0.8 and 1.2) runs after every usage fit of
  the single model; the number of calls robust to it is shown and the result is written to the workbook (sheet
  `beta_sensitivity`). Benjamini-Hochberg is the default multiple-testing adjustment; the adaptive versions of
  cp4p remain available.
* Interface, Design step: a warning that every sample counts as a biological replicate and that technical
  replicates must be averaged before import.
* New `centring_sensitivity()`: the usage (DPU) analysis of the single model repeated with the other centering
  (per-condition instead of global, or the reverse), with the calls common to both. `normalise()` now keeps the
  per-sample offsets between the two centerings (`x$centring`), so nothing is reprocessed. The interface runs it
  whenever `normalisation_diagnostics()` finds a shift of the PTM assay between conditions, shows the result after
  the fit and writes it to the workbook (sheets `centring_sensitivity`, `centring_sites`).
* `normalisation_diagnostics()` returns a `suggestion` (still available as `recommendation`): it is a diagnostic,
  not a validated decision procedure, and its messages say so.
* `usage_summary()`: new flag `few_pairs` (fewer than three complete site-protein pairs in a group of the contrast),
  and a protein-level screening test in the `proteins` table (`simes_pvalue`: Simes combination of the usage
  p-values of the sites of a protein; `protein_adj_pvalue`: adjusted over the proteins of the contrast). The FDR of
  the usage test applies to sites; use `protein_adj_pvalue` for statements about proteins.
* Interface, Statistics step: warning when a condition has two samples (results are exploratory); number of calls
  that rest on fewer than three complete pairs; reminder that the FDR applies to sites, with the number of proteins
  significant in the protein-level test. The README sheet of the workbook explains how to read the usage results.
* The Materials & Methods draft states the p-value adjustment that was actually selected (it reported the adaptive
  procedure whenever cp4p was installed) and the unit of inference; the interface labels it as a draft.
* `simulate_ptm_features()`: `site_clustering` also accepts the numbers of sites (or weights) of the proteins, and
  `class_by_protein = TRUE` gives all the sites of a protein the same class. The default simulation is unchanged.
* Help of the interface: what "paired" means, what a usage result is and is not.
* Package sticker (`man/figures/logo.png`, source `man/figures/logo.svg`), shown in the README.
* New `usage_summary()`: flags to report with every usage (DPU) call, and a summary per protein. For each
  tested site it gives the protein change on the complete site-protein pairs (calls on sites whose protein
  changes more than two-fold depend most on the unit protein coefficient), the complete pairs per group and,
  with several TMT mixtures, the number of mixtures in which the site is quantified (a site in a single
  mixture is tested without replication of the mixture). The Excel workbook of the interface has three new
  sheets (`usage_counts`, `usage_per_protein`, `usage_site_flags`), and the Statistics step reports the number
  of single-mixture tests and of calls with a large protein change. For designs with several TMT mixtures,
  `counts` separates the calls on sites replicated across mixtures (the primary result, also given with the
  Benjamini-Hochberg adjustment recomputed over these sites) from the calls on single-mixture sites
  (exploratory). These tables are reporting aids, not error-control procedures.
* Interface, Processing step: the normalisation diagnostic is displayed as a warning whenever the PTM assay
  is shifted between conditions, including a shift of the whole distribution, which the data cannot
  attribute to loading or to biology. The message then reminds that a centering chosen from the data that
  are tested makes the FDR conditional on that choice.
* The Methods paragraph and the column descriptions of the Excel workbook now state that usage (DPU) is a unit-slope protein-corrected change on the normalised scales, a proxy for relative occupancy and not a stoichiometry.

First public development version. Changes with respect to the earlier, unreleased development
versions:


* Default change: the usage (DPU) model now pairs a site with its protein through a fixed sample
  effect when the two assays share sample names (`blocking = "auto"` is the *per-site paired single
  model*, equivalent to limma on the within-sample site-minus-protein differences). The consensus
  model (random sample effect, `blocking = "random"`) pools the residual variances of the site and of
  its protein and shares one correlation between sites; in the real datasets of the benchmark the
  residual variance of a site was 3-9 times its protein's and this ratio varied between sites, and in
  simulations with such variances the consensus model was anti-conservative while the per-site model
  stayed closest to the nominal level. The consensus model remains available.
* Interface, Design step: the design is proposed automatically (`suggest_design()`), from the
  data and the structure of the run names rather than keywords: runs without values are not
  used; in a combined search the PTM-enriched runs are recognised by their number of sites; PTM
  and proteome runs of the same sample are paired after removing the parts of the names that only
  mark the fraction (or by the most similar name); conditions are read from the names wherever
  the replicate number is. Each table shows the run, its sample name and its condition, all
  editable; a summary gives samples and pairs per condition.
* Interface, after first use: the Import page confirms that both tables were imported (files, sizes) or
  shows why not; the Design step finds two crossed factors in the condition names (e.g. mock / SARS_COV2 x
  6h / 24h, a time-like part being the second factor) and lets the user compare the conditions within each
  time point, the other way round, or all groups as one factor (`split_factors()`); the Processing page
  explains each option (matching by identifier or sequence, when the FASTA is needed, sites matching
  several proteins, normalisation methods and how to choose); the Statistics step runs as soon as Run is
  clicked and reports the number of calls (it waited for the Results page to be opened), with the
  measured running time of each model form; the Results page shows an UpSet plot of the agreement between
  methods (`plot_method_overlap()`); the downloads start on the first click.
* Materials & Methods text: names the input files with their size and modification date (date of the
  file on the user's computer when imported through the interface) and the import date; cites the
  workflow DiffPTM extends (Giai Gianetto, Methods Mol Biol 2023;2426:267-302) and ends with the full
  references cited (`methods_paragraph(references = TRUE)`). The chapter is also in `citation("DiffPTM")`
  and in the help page, where it describes the single model and the detection profiles.
* Quality control, as in the original app: overlap of the features detected in the samples
  (`plot_detection_overlap()`: UpSet plot for all samples, Venn diagram for the two to four samples of a
  condition; features, or modified proteins for the PTM table; `plot_upset()`, `plot_venn()`), hierarchical
  clustering of the samples on the Pearson correlation and on the Jaccard index (`plot_dendrogram()`),
  variance explained by the principal components (`plot_pca_scree()`), lowest correlation between samples
  and within conditions on the correlation matrices (`plot_jaccard_matrix()`). Results: mean intensity in
  the two groups of each contrast, per feature (`plot_condition_means()`); the Excel result sheets give the
  mean log2 intensity per group (and, for usage, that of the matched protein). All are in the interface
  and in the PowerPoint and PDF exports, quality control first.
* New `normalisation_diagnostics()`, shown at the Processing step: on the filtered, unnormalised data it
  tests the shift between the compared conditions of each assay and compares the median and the mode of
  the fold changes. It recommends per-condition centering when the PTM assay is shifted but the bulk of
  its sites is not (a change of a subset of sites, which global centering would spread to every site),
  and global centering otherwise, saying whether the proteome of the same samples moved alike (loading).
  Evaluated in simulations (technical shifts and loading offsets: global chosen in 100 of 100 datasets;
  25 % of the sites changing in one direction: per-condition chosen in 20 of 20, mean FDP 0.03 instead of
  0.11-0.16). The recommendation is written to the Methods paragraph.
* Normalisation guidance states the assumption of each centering (global: the bulk of the features does
  not change between conditions; per-condition: all conditions were loaded and enriched equally).
* Quality-control plots always show the sample names (smaller with many samples); the correlation and
  Jaccard matrices are square.
* Quality control: correlation matrix between samples (`plot_correlation_matrix()`), for the proteome and
  the PTM table, in the interface and the exports; figure exports start with the heatmaps and the other
  quality-control plots, then the results.
* Excel export: a `column_descriptions` sheet explains every column of every sheet (also as comments on
  the column headers of the result sheets); the Materials & Methods text names the input files and the
  design, and can be edited in the interface before export (`write_results_xlsx(methods_text = )`).
* MaxQuant SILAC tables: each label of each experiment is a sample (`L_3`, `H_3`, ...), instead of
  the label totals and experiment totals.
* New `set_run_names()`.
* New `dpu_diagnostics()`: within-sample correlation, site/protein variance ratio and its spread
  over sites, replicates and prior degrees of freedom, with a recommended pairing.
  The spread is the excess of the observed variance of the log variance ratio over its sampling
  expectation, which accounts for the residual correlation of site and protein (Monte Carlo with a
  fixed internal seed; the user's random stream is unchanged); `rho_obs_pooled` and
  `log_var_ratio_excess` are reported.
* New `usage_beta_check()`: refits the usage model with the protein term scaled by `beta`
  (default 0.8 and 1.2) and flags the calls that are not robust to a departure from the unit
  protein coefficient; also returns the protein log2 fold change of each site.
* `method_limma(blocking = "random")` stops with an explicit message when the consensus
  correlation cannot be estimated (too few residual degrees of freedom).
* `simulate_ptm_features(site_sd_factor = )`: site sample effects with a larger SD than the
  protein's (default 1, unchanged).
* `methods_paragraph()` and `write_results_xlsx()` describe the pairing that was used (`blocking`).
* Default change: the consensus-correlation usage model (`method_limma()`, sample as a random
  effect) is now fitted on complete site-protein pairs only (`complete_pairs = TRUE`). With the
  previous all-observation fit, a sample with only the site or only the protein informed the
  other component through the shared correlation; in simulations this made the test
  anti-conservative for sites with unpaired values (mean FDP up to 0.12 at a nominal 0.05),
  whereas the complete-pairs fit was calibrated like the per-site paired model
  (`blocking = "fixed"`). `complete_pairs = FALSE` restores the previous behaviour.
* Default change: `normalise()` now centres each assay on the global median of all samples
  (`"global_median"`, as MSstats and MSstatsTMT). The previous default, per-condition median
  centering (`"median"`), preserves a difference of mean loading between conditions, which the
  usage test attributes to every site; it remains available.
* `simulate_ptm_features()` gains options for sensitivity analyses: site clustering on proteins,
  condition-specific correlation, heterogeneous variances, unmodelled batches, PTM loading offsets,
  outlying values, unbalanced designs (`n_rep = c(n_A, n_B)`) and unbalanced missingness; the
  default simulation is unchanged.

* Result tables now carry the degrees of freedom (`df`) of each method's test and a 95 % confidence
  interval (`ci_lo`, `ci_hi`; `add_confidence_interval()`), exported in the Excel workbook and shown in
  the app; `method_msqrob2ptm(robust = FALSE)` fits ordinary least squares instead of M-estimation.
* Naming: the single model with a random sample term (one consensus within-sample correlation)
  is the *consensus single model*; `blocking = "fixed"` gives the *per-site paired single model*;
  `pair_by_sample = FALSE` the *unpaired single model*. The article and the app use these names.
* Documentation of the single model corrected: when the two assays share sample names,
  the sample term is fitted as a *random* effect with one consensus within-sample correlation
  (`limma::duplicateCorrelation`), not as a fixed effect; the fixed effect (exact per-site pairing,
  as in msqrob2PTM) is `blocking = "fixed"`. `method_limma(moderate = FALSE)` returns ordinary
  t-statistics (used in the benchmark to separate pairing from moderation).
* `simulate_ptm_features()` accepts a per-site `rho` and a protein coefficient `beta` (sites
  following their protein with a coefficient other than one); new benchmark scripts
  `inst/benchmark/run_factorial.R` (pairing x moderation with one estimator) and
  `run_sensitivity.R` (unit coefficient, heterogeneous correlation, summarisation filter) and
  `run_combination.R` (per-site calls of all strategies, to evaluate intersection/union/majority rules),
  `run_extra_seeds.R` (additional MSstatsPTM seeds; robust vs non-robust msqrob2PTM).
* Importers checked on real MaxQuant (combined search) and Spectronaut (pivot report) exports and
  on example exports of Proteome Discoverer, FragPipe (label-free and TMT) and DIA-NN
  (`inst/extdata/formats/`, built by `inst/scripts/make_format_fixtures.R`); one vignette per
  software plus an overview of the interface.
* Fixed: MaxQuant intensities above 2^31 were read as `integer64` and transformed to nonsense;
  Spectronaut exports with semicolons and decimal commas were read as missing.
* `import_table()` detects the decimal comma; `check_scale()` warns when the scale of the values
  does not match `log2_transform`; `rename_samples()` / `keep_samples()` select and rename the
  samples of an assay (combined searches, re-acquired runs); `guess_annotation()` accepts token
  ranges (`"1-2"`) and `-1` (all tokens but the last); `make_contrasts(type = "vs_reference")`.
* `locate_sites()` fills residues and protein positions of peptidoform tables (DIA-NN precursors,
  FragPipe modified peptides) from the modified sequence and the FASTA; Proteome Discoverer sites
  are parsed from "Modifications in Master Proteins"; Spectronaut `PTM.SiteAA`, `PTM.Multiplicity`
  and `PTM.FlankingRegion` are read; a short `label` (gene + site) is built for every feature.
* App: new title; design step with sample-name patterns, token ranges and exclusion of unassigned
  samples; example dataset shipped (`inst/extdata/example`); processing step merges redundant
  site rows and locates sites of peptide tables; QC adds features observed per sample and intensity
  distributions; reference-based contrasts; results page with gene/site labels, counts per method
  and a filtered discordance table; a common plot theme (`theme_diffptm()`), PCA, counts and
  distribution plots (`plot_pca()`, `plot_counts()`, `plot_intensity_distributions()`,
  `plot_detected_per_sample()`).
* `filter_min_observed()`: `min_n` is now the second argument (`assay` moved after `min_pct`).

* The statistical approaches are now called "methods" everywhere (previously "engines"):
  `run_methods()`, `method_limma()`, `method_msstatsptm()`, `method_msstatsptm_native()`,
  `method_msqrob2ptm()`, `available_methods()`, `compare_methods()`; the result column is `method`.
* `merge_redundant_ptm()` merges site rows reported once per protein accession with identical
  quantities (Spectronaut PTM site reports).

* Rewritten as an R package; the Shiny app is a thin layer over the exported API.
* One data model (`ptm_experiment`) with per-assay sample annotation, `subject` for paired /
  blocked designs and a processing log that generates the Materials & Methods paragraph.
* Importers for MaxQuant, Spectronaut, Proteome Discoverer, FragPipe, DIA-NN and a generic
  wide format; column specifications are data and can be overridden in the app.
* PTM-to-protein matching by identifier or by peptide sequence (FASTA, I/L-equivalent),
  shared peptides averaged; no NA-to-zero conversion.
* Site collapsing and FragPipe-style multisite features.
* Three statistical methods with a common result schema: limma single model (DPA + DPU),
  MSstatsPTM, msqrob2PTM; method concordance and consensus calls.
* Missing values tolerated by the limma method (imputation optional); detection-profile
  discordance between PTM features and their parent protein.
* Reports: Excel with README + Methods, editable PowerPoint, PDF, session `.rds`.
