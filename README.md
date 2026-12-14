# DiffPTM <img src="man/figures/logo.png" align="right" height="139" alt="DiffPTM logo" />

<!-- badges: start -->
[![License: GPL-3](https://img.shields.io/badge/license-GPL--3-blue.svg)](LICENSE.md)
<!-- badges: end -->

**Differential analysis of post-translational modifications (PTMs), corrected for protein abundance.**

A modified site can change because the modification changes or because its protein changes.
DiffPTM separates the two:

* **differential PTM abundance (DPA)**: does the site intensity change?
* **differential PTM usage (DPU)**: does the site change *relative to its protein*?

It runs three statistical model forms for the usage test on the same processed data —
a single linear model of site and protein (limma), model-then-correct (MSstatsPTM) and
correct-then-model (msqrob2PTM) — and reports diagnostics that tell which one your data
support. Everything is available from a graphical interface that runs on your own computer
(no data leave it) and from R functions.

> **Version 0.1.0.** DiffPTM is actively maintained and the accompanying article is in
> preparation. Functions and defaults may still change; see [NEWS.md](NEWS.md).

## Installation

DiffPTM needs R ≥ 4.2. Some dependencies come from Bioconductor, so install through
`BiocManager`:

```r
install.packages(c("BiocManager", "remotes"))
BiocManager::install("Jacky11/DiffPTM", update = FALSE)
```

Install in a fresh R session (in RStudio: *Session → Restart R*): if DiffPTM is already
loaded, R reports that the package "is in use" and does not replace it. `update = FALSE` skips
the offer to update every other installed package; check afterwards with
`packageVersion("DiffPTM")`.

This installs DiffPTM and its required dependencies. The optional packages that add the
MSstatsPTM and msqrob2PTM model forms, imputation, sequence-based site-to-protein matching and
the PowerPoint export can be installed with:

```r
BiocManager::install(c("MSstatsPTM", "msqrob2", "QFeatures", "SummarizedExperiment",
                       "sva", "Biostrings"))
install.packages(c("imp4p", "cp4p", "AhoCorasickTrie", "rvg", "plotly", "ggrepel",
                   "ggdendro", "ggridges", "readxl", "markdown"))
```

To install with the vignettes (slower):

```r
BiocManager::install("Jacky11/DiffPTM", build_vignettes = TRUE, dependencies = TRUE, update = FALSE)
```

Without R: a Docker image serves the interface on <http://localhost:3838>
(build it from this repository: `docker build -t diffptm . && docker run -p 3838:3838 diffptm`).

## Quick start: the interface

```r
DiffPTM::run_app()
```

The interface opens in your browser and guides you through six steps: import (MaxQuant,
Spectronaut, Proteome Discoverer, FragPipe, DIA-NN or a generic table), sample annotation,
processing (filtering, site-to-protein matching, normalisation), quality control, statistics
(DPA and DPU, with any of the three model forms) and export (Excel workbook with an
automatically written Methods paragraph, PowerPoint and PDF). The **Load example dataset**
button on the first page loads a small simulated experiment to try every step.

## Quick start: R

```r
library(DiffPTM)
ex <- system.file("extdata", "example", package = "DiffPTM")
prot <- import_protein(file.path(ex, "protein.tsv"), "Generic")
ptm  <- import_ptm(file.path(ex, "ptm.tsv"), "Generic")
ann  <- read_annotation(file.path(ex, "annotation.tsv"))   # columns: sample, condition

x <- new_ptm_experiment(prot, ptm, annotation = list(protein = ann, ptm = ann)) |>
  filter_localization(0.75) |>
  filter_min_observed(min_n = 2) |>
  normalise(method = "global_median") |>
  match_ptm_to_protein("id")

dpu_diagnostics(x)                      # which pairing do the data support?
pairing_map(x)                          # which PTM sample is paired with which proteome sample
pairing_advice(x)$advice                # effective correlation; does pairing gain power here?
ctr <- make_contrasts(x)
res <- run_methods(x, ctr, methods = "limma")
head(res[res$analysis == "ptm_DPU", ])  # usage = site minus protein
usage_beta_check(x, ctr)                # significant sites sensitive to the unit protein coefficient
usage_summary(x, res, ctr)$counts       # flags on the significant sites; protein-level test in $proteins
centring_sensitivity(x, ctr)$summary    # significant sites that remain with the other centering
write_results_xlsx(x, res, "results.xlsx")
cat(methods_paragraph(x, "limma"))
analysis_settings(x, res)               # the same settings, one row each, for a program
```

To compare the three model forms (requires MSstatsPTM and msqrob2):

```r
res3 <- run_methods(x, ctr, methods = c("limma", "msstatsptm", "msqrob2ptm"))
compare_methods(res3, fdr = 0.05, min_log2fc = 0)
```

The results of the external packages depend on their versions. In particular, the robust fits of
msqrob2PTM changed with msqrob2 1.22.0 (Bioconductor 3.24): in our simulations they were conservative
with msqrob2 1.22.0 and slightly liberal with msqrob2 1.10.0. Record the versions with your results
(`sessionInfo()`; the Methods paragraph written by DiffPTM states them).

One vignette per input software shows the import of real exports
(`browseVignettes("DiffPTM")` after installing with vignettes); small example exports of each
software are in `inst/extdata/formats/`.

## Statistical defaults, in brief

* **Usage model.** When the PTM-enriched and total-proteome samples share their names, each site
  is paired with its protein sample by sample (`blocking = "auto"`: the *per-site* paired model,
  equivalent to limma on the within-sample site-minus-protein differences). The consensus model
  (`blocking = "random"`) gains degrees of freedom but assumes that sites and proteins vary alike;
  `dpu_diagnostics()` reports when that holds. The unpaired model (`blocking = "none"`) ignores the
  pairing, and `blocking = "none_corrected"` gives its pooled variance the degrees of freedom that it has
  when the site and protein variances differ (Satterthwaite approximation for each site).
* **Normalisation.** Each assay is centred on the global median of all samples
  (`method = "global_median"`), which assumes that the bulk of the features does not change
  between conditions. Per-condition centring (`method = "median"`) keeps a global shift between
  conditions and assumes instead that all conditions were loaded and enriched equally.
  `normalisation_diagnostics(x)`, run before `normalise()`, suggests one; it is a diagnostic, not a
  validated decision, and a shift of the whole enriched fraction cannot be attributed to loading or
  to biology without independent controls. Choose the centring before the analysis when you can;
  `centring_sensitivity()` gives the significant usage sites with the other centring (the interface runs it
  whenever the diagnostic finds a shift).
* **Missing values.** Tests use the observed values; imputation is optional.
* **Unit protein coefficient.** Every usage test assumes that, without a usage change, a site
  follows its protein one to one; `usage_beta_check()` flags significant sites that depend on it.
* **What to report with a significant usage site.** `usage_summary()` adds to every usage test the protein
  change, the number of complete site-protein pairs and, for several TMT mixtures, whether the
  site was quantified in a single mixture; it flags tests that rest on fewer than three complete
  pairs in a condition. The Excel workbook contains these tables.
* **Traceability.** The workbook also holds a sheet `settings`, written by `analysis_settings()`:
  software versions, input files with their size, date and SHA-256 checksum (`file_checksum()`),
  processing steps, design, model, contrasts and pairing diagnostic, one row per setting. The
  prior degrees of freedom used by `pairing_advice()` are estimated from the data and are reported
  there (`prior_df_per_site`). The record states the design and the contrast of the usage model, the
  values used and the moderation, and the sheet `pairing_map` (`pairing_map()`) lists the sample
  pairs on which the paired models rest.
* **Unit of inference.** The FDR applies to sites, not to the proteins, pathways or kinases behind
  them. For statements about proteins, `usage_summary()$proteins` gives a protein-level test
  (`protein_adj_pvalue`: Simes combination of the site p-values, adjusted over proteins).
* **Replicates.** Three or more biological replicates per condition are recommended. With two, a
  test can be computed but the results are exploratory. Technical replicates of one sample are not
  biological replicates: average them before the analysis.
* **Paired.** In the usage test, *paired* means that the site and its protein are measured in the
  same biological sample (shared sample names). Samples of one subject across conditions are
  declared in the `subject` column, TMT mixtures in the `mixture` column.
* **Multiple testing.** Benjamini-Hochberg, or its adaptive versions with an estimate of the
  proportion of true null hypotheses (cp4p) when that package is installed; the benchmark of the
  article uses Benjamini-Hochberg (`pi0_method = "bh"`).

## Repository layout

```
R/               package code: importers, data model, processing, model forms, reports, interface
tests/testthat/  unit tests (simulated experiments with known truth, every importer)
vignettes/       interface walkthrough and one vignette per input software
inst/extdata/    example dataset and small example exports of each software
inst/benchmark/  simulation and spike-in benchmarks of the accompanying article
inst/app/        help page of the interface
Dockerfile       image serving the interface without installing R
```

## Citation

If you use DiffPTM, please cite the package (`citation("DiffPTM")`); the article is in preparation.

## Contributing and support

Bug reports and feature requests: [issues](https://github.com/Jacky11/DiffPTM/issues).
Please include the output of `sessionInfo()` and, if possible, a small example that
reproduces the problem.

## License

GPL-3. See [LICENSE.md](LICENSE.md).
