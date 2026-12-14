#' Materials & Methods paragraph generated from the processing log
#'
#' Every function that changes the data appends one sentence to `x$log`; this function
#' assembles them with package versions so the text always matches what was run.
#'
#' @param x a `ptm_experiment`.
#' @param methods methods used (for citations).
#' @param blocking the `blocking` option of the usage analysis (`"auto"`, the per-site paired
#'   model, by default; `"random"` for the consensus single model; `"none"` for the unpaired one;
#'   `"none_corrected"` for the unpaired one with degrees of freedom corrected for each site).
#' @param references append the full references cited in the paragraph.
#' @param pi0_method the p-value adjustment that was used (`"bh"` or a `cp4p` estimator of the
#'   proportion of true null hypotheses, see [adjust_pvalues()]); `NULL` (default) assumes the
#'   package default, i.e. the adaptive procedure when `cp4p` is installed.
#' @details The paragraph is a draft: check it and complete it with the sample preparation, the
#'   acquisition and the search parameters, which DiffPTM does not know.
#' @export
methods_paragraph <- function(x, methods = "limma", blocking = "auto", references = TRUE, pi0_method = NULL) {
  ver <- function(p) tryCatch(as.character(utils::packageVersion(p)), error = function(e) "n/a")
  cites <- c(limma = sprintf("limma v%s (Ritchie et al., 2015)", ver("limma")),
             msstatsptm = sprintf("MSstatsPTM v%s (Kohler et al., 2023)", ver("MSstatsPTM")),
             msqrob2ptm = sprintf("msqrob2PTM v%s (Demeulemeester et al., 2024)", ver("msqrob2")))
  imputed <- any(grepl("imp4p", x$log))
  cp <- requireNamespace("cp4p", quietly = TRUE) && !identical(pi0_method, "bh")
  txt <- paste0(
    input_files_sentence(x),
    "Data were processed with DiffPTM v", ver("DiffPTM"), " (R ", R.version$major, ".", R.version$minor,
    "), which extends the workflow of Giai Gianetto (2023) for the quality control, the detection profiles and the ",
    "differential analysis of PTMs relative to their protein across several biological conditions. ",
    paste(x$log, collapse = " "),
    design_sentence(x),
    " Differential analyses were performed with ", paste(cites[methods], collapse = ", "),
    ".",
    if ("limma" %in% methods) paste0(" In the single model (Giai Gianetto, 2023), site and matched protein intensities were fitted together (component x condition design)",
      if (!is.null(x$ptm$protein_intensity) && setequal(colnames(x$ptm$intensity), colnames(x$ptm$protein_intensity))) switch(blocking,
        random = "; the sample was included as a random effect with a consensus within-sample correlation (limma::duplicateCorrelation; consensus single model), and only samples in which both the site and its protein were quantified entered the usage model (complete pairs)",
        none = "; without a sample term (unpaired single model)",
        none_corrected = "; without a sample term (unpaired single model) and on the samples in which both the site and its protein were quantified (complete pairs), the residual degrees of freedom of the variance pooled over site and protein being replaced, for each site, by their Satterthwaite approximation computed from the moderated site and protein variances (an approximate correction supported by simulations, not an exact distribution of the moderated statistic)",
        "; the sample was included as a fixed effect (per-site paired single model), so that each site's usage test is the paired analysis of its within-sample site-minus-protein differences") else "",
      "; differential usage was tested as the component x condition interaction with moderated t-statistics (robust empirical Bayes). Usage is the site log2 fold change minus the protein log2 fold change on the normalised scales (a unit-slope protein correction): a proxy for a change in relative occupancy, not a measure of stoichiometry.") else "",
    if (imputed) paste0(" Missing values were imputed with imp4p v", ver("imp4p"), " (Giai Gianetto et al., 2020).") else "",
    if (cp) paste0(" P-values were adjusted with an adaptive Benjamini-Hochberg procedure, the proportion of true null hypotheses being estimated with the ",
                   if (is.null(pi0_method)) "pounds" else pi0_method, " method (cp4p v", ver("cp4p"), ", Giai Gianetto et al., 2016).")
    else " P-values were adjusted with the Benjamini-Hochberg procedure.",
    " The false discovery rate applies to the sites of each contrast, not to the proteins or pathways that carry them.")
  if (!references) return(txt)
  refs <- c(
    paste0("Giai Gianetto Q, Salhi Z. DiffPTM: differential abundance and usage analysis of post-translational modifications. ",
           "R package version ", ver("DiffPTM"), ". https://github.com/Jacky11/DiffPTM"),
    paste0("Giai Gianetto Q. Statistical Analysis of Post-Translational Modifications Quantified by Label-Free Proteomics Across ",
           "Multiple Biological Conditions with R: Illustration from SARS-CoV-2 Infected Cells. In: Burger T (ed.), Statistical ",
           "Analysis of Proteomic Data. Methods Mol Biol. 2023;2426:267-302. doi:10.1007/978-1-0716-1967-4_12"),
    if ("limma" %in% methods) "Ritchie ME, Phipson B, Wu D, Hu Y, Law CW, Shi W, Smyth GK. limma powers differential expression analyses for RNA-sequencing and microarray studies. Nucleic Acids Res. 2015;43:e47. doi:10.1093/nar/gkv007",
    if ("msstatsptm" %in% methods) "Kohler D, Tsai T-H, Verschueren E, et al. MSstatsPTM: statistical relative quantification of posttranslational modifications in bottom-up mass spectrometry-based proteomics. Mol Cell Proteomics. 2023;22:100477. doi:10.1016/j.mcpro.2022.100477",
    if ("msqrob2ptm" %in% methods) "Demeulemeester N, G\u00e9belin M, Caldi Gomes L, et al. msqrob2PTM: differential abundance and differential usage analysis of MS-based proteomics data at the posttranslational modification and peptidoform level. Mol Cell Proteomics. 2024;23:100708. doi:10.1016/j.mcpro.2023.100708",
    if (imputed) "Giai Gianetto Q, Wieczorek S, Cout\u00e9 Y, Burger T. A peptide-level multiple imputation strategy accounting for the different natures of missing values in proteomics data. bioRxiv. 2020. doi:10.1101/2020.05.29.122770",
    if (cp) "Giai Gianetto Q, Combes F, Ramus C, Bruley C, Cout\u00e9 Y, Burger T. Calibration plot for proteomics: a graphical tool to visually check the assumptions underlying FDR control in quantitative experiments. Proteomics. 2016;16:29-32. doi:10.1002/pmic.201500189")
  paste0(txt, "\n\nReferences\n", paste0("- ", refs, collapse = "\n"))
}

#' Write results and QC tables to an Excel workbook
#'
#' One sheet per table plus a `README` sheet with sheet descriptions and the Methods
#' paragraph (replaces the `*_descriptions.txt` files of the original app).
#'
#' @param x a `ptm_experiment`.
#' @param res tidy results from [run_methods()].
#' @param path output `.xlsx`.
#' @param extra named list of additional data.frames (e.g. `compare_methods()$wide`).
#' @param blocking the pairing option of the usage analysis, for the Methods paragraph (see [methods_paragraph()]).
#' @param pi0_method the p-value adjustment used, for the Methods paragraph (see [methods_paragraph()]).
#' @param methods_text Materials & Methods text written to the README sheet (default:
#'   [methods_paragraph()]; the interface passes the text as edited by the user).
#' @details Every column of every sheet is explained in the `column_descriptions` sheet, and in
#'   a comment on its header cell in the result sheets.
#' @export
write_results_xlsx <- function(x, res, path, extra = list(), blocking = "auto", methods_text = NULL, pi0_method = NULL) {
  wb <- openxlsx::createWorkbook()
  desc <- list(); coldesc <- list()
  add <- function(name, df, description, samples = NULL, comments = FALSE) {
    name <- substr(gsub("[\\[\\]\\*\\?/\\\\:]", "_", name), 1, 31)
    openxlsx::addWorksheet(wb, name)
    df <- as.data.frame(df)
    openxlsx::writeDataTable(wb, name, df)
    desc[[length(desc) + 1]] <<- data.frame(sheet = name, description = description)
    cd <- describe_columns(names(df), samples)
    cdd <- data.frame(sheet = name, column = names(df), description = cd)
    if (!is.null(samples)) {                       # one row for all the sample columns
      isS <- cdd$column %in% names(samples)
      cdd <- rbind(cdd[!isS, ], data.frame(sheet = name, column = sprintf("one column per sample (%s%s)", paste(utils::head(names(samples), 3), collapse = ", "), if (length(samples) > 3) ", ..." else ""),
                                           description = sub("sample \\S+", "this sample", samples[[1]])))
    }
    coldesc[[length(coldesc) + 1]] <<- cdd
    if (comments) for (j in seq_along(cd)) if (nzchar(cd[j]))
      openxlsx::writeComment(wb, name, col = j, row = 1, comment = openxlsx::createComment(cd[j], author = "DiffPTM", width = 3, height = 4))
  }
  openxlsx::addWorksheet(wb, "README")
  for (a in c("protein", "ptm")) {
    if (is.null(x[[a]])) next
    smp <- colnames(x[[a]]$intensity)
    add(paste0(a, "_intensities"), cbind(x[[a]]$meta, x[[a]]$intensity),
        sprintf("Processed log2 intensities of the %s assay with feature metadata", a),
        samples = stats::setNames(sprintf("Processed log2 intensity in sample %s (after filtering and normalisation; empty = not observed)", smp), smp))
    add(paste0(a, "_detection"), cbind(feature_id = x[[a]]$meta$feature_id, qc_detection(x, a)),
        sprintf("Detection profile (1 = observed before imputation) of the %s assay", a),
        samples = stats::setNames(sprintf("1 if the feature was observed in sample %s (before any imputation), 0 if missing", smp), smp))
    add(paste0(a, "_jaccard"), cbind(sample = smp, as.data.frame(qc_jaccard(x, a))), "Jaccard index between samples on detection patterns",
        samples = stats::setNames(sprintf("Jaccard index with sample %s: features observed in both / features observed in either", smp), smp))
    add(paste0(a, "_pearson"), cbind(sample = smp, as.data.frame(qc_pearson(x, a))), "Pearson correlation between samples",
        samples = stats::setNames(sprintf("Pearson correlation of the log2 intensities with sample %s (features observed in both)", smp), smp))
  }
  for (an in unique(res$analysis)) for (e in unique(res$method)) {
    sub <- res[res$analysis == an & res$method == e, ]
    if (!nrow(sub)) next
    cols <- intersect(c("feature_id", "contrast", "log2FC", "se", "df", "ci_lo", "ci_hi", "pvalue", "adj_pvalue"), names(sub))
    wide <- stats::reshape(sub[, cols], idvar = "feature_id", timevar = "contrast", direction = "wide")
    meta <- if (an == "protein_DPA") x$protein$meta else x$ptm$meta
    m <- meta[match(wide$feature_id, meta$feature_id), , drop = FALSE]
    first <- intersect(c("feature_id", "label", "gene", "protein_ids", "residue", "position", "multiplicity", "localization_prob"), names(m))
    wide <- cbind(m[, c(first, setdiff(names(m), c(first, "feature_id"))), drop = FALSE], wide[, setdiff(names(wide), "feature_id"), drop = FALSE])
    a <- if (an == "protein_DPA") "protein" else "ptm"                 # mean log2 intensity per group, as in the original app
    gm <- group_means(x[[a]]$intensity, groups_of(x, a))
    wide <- cbind(wide, gm[match(wide$feature_id, rownames(x[[a]]$intensity)), , drop = FALSE])
    if (an == "ptm_DPU" && !is.null(x$ptm$protein_intensity)) {
      pm <- group_means(x$ptm$protein_intensity, groups_of(x, "protein")[match(colnames(x$ptm$protein_intensity), x$annotation$protein$sample)])
      names(pm) <- paste0("protein_", names(pm))
      wide <- cbind(wide, pm[match(wide$feature_id, rownames(x$ptm$intensity)), , drop = FALSE])
    }
    what <- c(protein_DPA = "differential protein abundance", ptm_DPA = "differential PTM abundance (site intensity, not corrected for its protein)",
              ptm_DPU = "differential PTM usage (site corrected for its protein)")[[an]]
    add(paste(an, e, sep = "_"), wide, sprintf("Results of %s with method %s, one block of columns per contrast: log2FC, standard error, degrees of freedom, 95 %% confidence interval, p-value, adjusted p-value (NA = not tested). See column_descriptions.", what, e),
        comments = TRUE)
  }
  known <- c(detection_discordance = "PTM features detected in samples where their protein was not (and the reverse), on the detection pattern before imputation",
             method_comparison = "Significant features and log2FC of every method side by side, per feature, analysis and contrast",
             usage_counts = "Significant usage (DPU) sites per contrast and method: sites tested and significant, proteins carrying them, significant sites whose protein changes more than two-fold (they depend most on the unit protein coefficient) and, with several TMT mixtures, sites quantified in a single mixture",
             usage_per_protein = "Significant usage (DPU) sites summarised per protein. The FDR of the usage sheets applies to sites, not to proteins: for statements about proteins use protein_adj_pvalue (Simes combination of the site p-values, adjusted over proteins); the count of proteins with a significant site does not control an error rate",
             centring_sensitivity = "Sensitivity of the significant usage (DPU) sites of the single model to the centering: significant sites per contrast with the centering used, with the other centering, and with both (written when the normalisation diagnostic found a shift of the PTM assay between conditions)",
             centring_sites = "Usage (DPU) estimate and adjusted p-value of every tested site under the two centerings",
             beta_sensitivity = "Sensitivity of the significant usage (DPU) sites of the single model to the unit protein coefficient: for every tested site, whether it is significant with the protein term scaled by 1 - x and 1 + x (x set in the Statistics step, 20 % by default; usage_beta_check()); robust_to_beta = significant in all three fits. A sensitivity analysis, not an estimate or a test of the coefficient",
             site_protein_correlation = "Effective site-protein correlation of every site with at least two complete site-protein pairs in every condition (site_protein_correlation(), effective_correlation_spread()): complete pairs, residual degrees of freedom, residual variances of the site and of its protein, their ratio, their Pearson correlation and the effective correlation 2 s_SP / (s_S^2 + s_P^2), the share of the variance of an unpaired usage estimate that pairing removes. The estimate of one site is imprecise: use the distribution over sites",
             usage_site_flags = "Flags on every usage (DPU) test: protein change of the site, complete site-protein pairs per group, number of TMT mixtures; report single-mixture sites separately and confirm significant sites with a large protein change")
  if ("ptm_DPU" %in% res$analysis) {
    # definitions that travel with the results: what each analysis does with the data, and the pairing diagnostic
    if (is.null(extra$method_data_usage)) extra$method_data_usage <- method_data_usage(unique(res$method), blocking, imputed = any(grepl("imp4p", x$log)))
    if (is.null(extra$pairing_advice) && !is.null(x$ptm$protein_intensity))
      extra$pairing_advice <- tryCatch(suppressWarnings(pairing_advice(x)), error = function(e) NULL)
  }
  known <- c(known,
             method_data_usage = "What each usage (DPU) analysis does with the data: values used, estimate, variance of the usage change, moderation, and whether its estimate is the paired difference of Eq. 3 of the article (site change minus protein change on the same samples)",
             pairing_advice = "Pairing diagnostic of the dataset (pairing_advice()): median effective site-protein correlation r, threshold r* above which pairing a site with its protein gains power over an unpaired model, the p-value cutoff at which r* is computed, and the advice shown in the interface. r* is a planning value for the expected power, not a decision rule with a guarantee")
  for (nm in names(extra)) if (!is.null(extra[[nm]])) add(nm, extra[[nm]], if (nm %in% names(known)) known[[nm]] else paste("Additional table:", nm), comments = TRUE)
  if (!is.null(x$annotation$ptm) && !is.null(x$annotation$protein))
    add("pairing_map", pairing_map(x), "Pairing of the PTM and proteome samples by sample name (pairing_map()): one row per sample, with its group in each table, the number of quantified features and its status", comments = TRUE)
  add("settings", analysis_settings(x, res, blocking = blocking, pi0_method = pi0_method),
      "Machine-readable record of the analysis (analysis_settings()): one row per setting, with the software versions, the input files and their checksums, the processing steps, the design, the model and the pairing diagnostic", comments = TRUE)
  cdf <- do.call(rbind, coldesc)
  openxlsx::addWorksheet(wb, "column_descriptions")
  openxlsx::writeDataTable(wb, "column_descriptions", cdf)
  openxlsx::setColWidths(wb, "column_descriptions", cols = 1:3, widths = c(28, 34, 120))
  if (is.null(methods_text)) methods_text <- methods_paragraph(x, unique(res$method), blocking, pi0_method = pi0_method)
  readme <- rbind(data.frame(sheet = "README", description = "Sheet descriptions and Materials & Methods"),
                  data.frame(sheet = "How to read the usage (DPU) results", description = paste(
                    "Unit of inference: the site. The adjusted p-values control the false discovery rate over the sites of one contrast and one method;",
                    "they say nothing about the error rate of statements on proteins, pathways, kinases or motifs built from the significant sites",
                    "(sites of one protein are not independent). For proteins, use protein_adj_pvalue in the sheet usage_per_protein.",
                    "A usage change is the site change minus the protein change on the normalised scales (unit-slope protein correction):",
                    "it depends on the normalisation of the two assays and on the assumption that a site follows its protein one to one, neither of which",
                    "two conditions can verify; it is not a stoichiometry. Flags to report with the significant sites (sheet usage_site_flags): single TMT mixture,",
                    "fewer than three complete pairs in a group, protein change above two-fold.",
                    "Definitions: usage log2FC = (site change) - (protein change), each change being the first minus the second group of the contrast;",
                    "effective correlation r = share of the variance of an unpaired usage estimate that pairing the site with its protein removes;",
                    "the sheets pairing_advice and method_data_usage give r, its threshold r* with the p-value cutoff used, and what each analysis does with the data.")),
                  do.call(rbind, desc),
                  data.frame(sheet = "column_descriptions", description = "Meaning of every column of every sheet (also shown as a comment on the column headers of the result sheets)"),
                  data.frame(sheet = "Methods", description = methods_text))
  openxlsx::writeData(wb, "README", readme)
  openxlsx::setColWidths(wb, "README", cols = 1:2, widths = c(30, 120))
  openxlsx::addStyle(wb, "README", openxlsx::createStyle(wrapText = TRUE, valign = "top"), rows = seq_len(nrow(readme) + 1), cols = 2, gridExpand = TRUE)
  openxlsx::worksheetOrder(wb) <- c(1, length(openxlsx::sheets(wb)), seq(2, length(openxlsx::sheets(wb)) - 1))
  openxlsx::saveWorkbook(wb, path, overwrite = TRUE)
  invisible(path)
}

#' Write figures to an editable PowerPoint (one slide per figure, vector graphics)
#'
#' @param figures named list of ggplot objects (names become slide titles).
#' @param path output file.
#' @param title title slide text.
#' @export
write_results_pptx <- function(figures, path, title = "DiffPTM report") {
  doc <- officer::read_pptx()
  doc <- officer::add_slide(doc, layout = "Title Slide", master = "Office Theme")
  doc <- officer::ph_with(doc, title, location = officer::ph_location_type(type = "ctrTitle"))
  for (nm in names(figures)) {
    doc <- officer::add_slide(doc, layout = "Title and Content", master = "Office Theme")
    doc <- officer::ph_with(doc, nm, location = officer::ph_location_type(type = "title"))
    if (requireNamespace("rvg", quietly = TRUE)) {
      doc <- officer::ph_with(doc, rvg::dml(ggobj = figures[[nm]]), location = officer::ph_location_type(type = "body"))
    } else {                       # fallback: raster image when rvg is not installed
      png <- tempfile(fileext = ".png"); ggplot2::ggsave(png, figures[[nm]], width = 8, height = 6, dpi = 150)
      doc <- officer::ph_with(doc, officer::external_img(png), location = officer::ph_location_type(type = "body"))
    }
  }
  print(doc, target = path)
  invisible(path)
}

#' Write figures to a PDF (one page per figure)
#' @inheritParams write_results_pptx
#' @param width,height page size in inches.
#' @export
write_results_pdf <- function(figures, path, width = 8, height = 7) {
  grDevices::pdf(path, width = width, height = height)
  on.exit(grDevices::dev.off())
  for (nm in names(figures)) print(figures[[nm]])
  invisible(path)
}

#' Mean log2 intensity per group (observed values)
#' @keywords internal
group_means <- function(M, g) {
  g <- factor(g, levels = unique(as.character(g)))
  out <- vapply(levels(g), function(l) rowMeans(M[, g == l, drop = FALSE], na.rm = TRUE), numeric(nrow(M)))
  out <- matrix(out, nrow(M)); out[is.nan(out)] <- NA
  stats::setNames(as.data.frame(out), paste0("mean_log2_", levels(g)))
}

#' What each usage analysis does with the data
#'
#' The usage (DPU) estimates of the analyses are the same number when every sample has both a site and a
#' protein value, the fits are least squares without robust weights and no value is imputed. This table states,
#' for each analysis that was run, which values it uses, how it estimates the usage change and its variance, and
#' whether it departs from these conditions, so that results compared across analyses can be read correctly.
#' [write_results_xlsx()] writes it to the sheet `method_data_usage`.
#'
#' @param methods methods that were run, among `"limma"`, `"msstatsptm"` and `"msqrob2ptm"`.
#' @param blocking pairing option of the single model (`"auto"` or `"fixed"`, `"random"`, `"none"`, `"none_corrected"`).
#' @param complete_pairs whether the consensus and unpaired single models were fitted on complete pairs (default).
#' @param imputed whether missing values were imputed before the analysis.
#' @return a data frame with one row per method: `method`, `analysis`, `values_used`, `estimate`,
#'   `variance_of_usage`, `moderation` and `same_estimate_as_paired_difference`.
#' @examples
#' method_data_usage(c("limma", "msqrob2ptm"))
#' @export
method_data_usage <- function(methods = "limma", blocking = "auto", complete_pairs = TRUE, imputed = FALSE) {
  lim <- switch(if (blocking %in% c("auto", "fixed")) "fixed" else blocking,
    fixed = c("per-site paired single model", "samples with both the site and its protein (complete pairs)",
              "variance of the within-sample site-minus-protein differences (paired)", "yes on complete pairs"),
    random = c("consensus single model", if (complete_pairs) "samples with both the site and its protein (complete pairs)" else "every observed site and protein value",
               "one variance pooled over site and protein, with one within-sample correlation shared by all sites", if (complete_pairs) "yes on complete pairs" else "no when values are missing"),
    none = c("unpaired single model", if (complete_pairs) "samples with both the site and its protein (complete pairs)" else "every observed site and protein value",
             "one variance pooled over site and protein, no covariance (unpaired)", if (complete_pairs) "yes on complete pairs" else "no when values are missing"),
    none_corrected = c("unpaired single model with corrected degrees of freedom", "samples with both the site and its protein (complete pairs)",
                       "one variance pooled over site and protein, no covariance (unpaired), with Satterthwaite degrees of freedom computed for each site from its moderated site and protein variances",
                       "yes on complete pairs"))
  rows <- list(
    limma = data.frame(method = "limma", analysis = lim[1], values_used = lim[2], estimate = "least squares", variance_of_usage = lim[3],
                       moderation = "empirical Bayes (limma, robust prior)", same_estimate_as_paired_difference = lim[4]),
    msstatsptm = data.frame(method = "msstatsptm", analysis = "MSstatsPTM, model-then-correct", values_used = "every observed site value and every observed protein value, in separate fits",
                            estimate = "least squares, site change minus protein change", variance_of_usage = "site variance plus protein variance, no covariance (unpaired), Satterthwaite degrees of freedom",
                            moderation = "none by default", same_estimate_as_paired_difference = "yes on complete pairs, no when the site and the protein are quantified in different samples"),
    msqrob2ptm = data.frame(method = "msqrob2ptm", analysis = "msqrob2PTM, correct-then-model", values_used = "samples with both the site and its protein (complete pairs)",
                            estimate = "robust regression (M-estimation) of the within-sample differences: samples are weighted", variance_of_usage = "variance of the within-sample differences (paired)",
                            moderation = "empirical Bayes (msqrob2)", same_estimate_as_paired_difference = "close, not identical: robust weights change the estimate"))
  out <- do.call(rbind, rows[intersect(c("limma", "msstatsptm", "msqrob2ptm"), tolower(methods))])
  if (is.null(out)) return(NULL)
  if (isTRUE(imputed)) out$values_used <- paste0(out$values_used, "; missing values were imputed before the analysis, which changes the estimates")
  rownames(out) <- NULL; out
}

#' Plain-language description of result and table columns
#' @param cols column names.
#' @param samples optional named character vector: descriptions of sample columns.
#' @return character vector of descriptions (`""` when unknown).
#' @keywords internal
describe_columns <- function(cols, samples = NULL) {
  rules <- list(
    "^feature_id$" = "Identifier of the feature (protein group, PTM site or peptidoform); the same in every sheet",
    "^pairs$" = "Number of samples in which both the site and its protein are quantified (complete site-protein pairs)",
    "^pairs_min_condition$" = "Fewest complete site-protein pairs in a condition",
    "^residual_df$" = "Residual degrees of freedom of the per-site estimates: complete pairs minus the number of condition (x mixture) cells",
    "^var_site$" = "Residual variance of the site log2 intensities around the mean of each condition (complete pairs)",
    "^var_protein$" = "Residual variance of the protein log2 intensities around the mean of each condition (complete pairs)",
    "^var_ratio$" = "var_site / var_protein",
    "^correlation$" = "Pearson correlation of the site and protein residuals (complete pairs)",
    "^effective_correlation$" = "Effective site-protein correlation 2 s_SP / (s_S^2 + s_P^2): share of the variance of an unpaired usage estimate that pairing the site with its protein removes (negative: an unpaired model understates the variance)",
    "^mean_site$" = "Mean log2 intensity of the site over the complete pairs",
    "^effective_correlation_lower$" = "Lower bound of the 95 % interval of the median effective correlation (500 resamplings of the proteins, the sites of a protein kept together)",
    "^effective_correlation_upper$" = "Upper bound of the 95 % interval of the median effective correlation",
    "^pairing_threshold$" = "Threshold r* of the effective correlation above which pairing gains power over an unpaired model: 1 - (t[d0 + 2 nu] / t[d0 + nu])^2, with t the critical values at p_value_cutoff, nu the residual degrees of freedom of the per-site model and d0 the prior degrees of freedom",
    "^pairing_threshold_corrected_df$" = "The same threshold when the unpaired model is given the degrees of freedom of its pooled variance at the median variance ratio of the dataset (Eq. 11 of the article) instead of 2 nu: the threshold against an unpaired test with corrected degrees of freedom",
    "^p_value_cutoff$" = "Two-sided p-value at which the pairing threshold is computed (0.001 by default: the cutoff of the Benjamini-Hochberg procedure at 5 % when 2 % of the sites are significant)",
    "^unpaired_variance_ratio$" = "1 / (1 - r): expected variance estimate of an unpaired model relative to the true variance of the usage estimate",
    "^variance_ratio$" = "Median over sites of the ratio of the site to the protein residual variance",
    "^unpaired_df_overstatement$" = "Factor by which a variance pooled over site and protein overstates its degrees of freedom at this variance ratio (1 to 2)",
    "^replicates_per_group$" = "Complete site-protein pairs per condition (median over sites)",
    "^prior_df_per_site$" = "Prior degrees of freedom d0 of the variance moderation of the per-site model, estimated from the residual variances of the within-sample differences of all sites (limma::squeezeVar); not chosen by the user",
    "^ptm_run$" = "Run of the PTM table that carries this sample name (the sample name itself when the run names are not kept)",
    "^proteome_run$" = "Run of the proteome table that carries this sample name",
    "^ptm_group$" = "Condition (and second factor) of the sample in the PTM table",
    "^proteome_group$" = "Condition (and second factor) of the sample in the proteome table",
    "^ptm_values$" = "Number of PTM features quantified in the sample",
    "^proteome_values$" = "Number of proteins quantified in the sample",
    "^status$" = "paired = one PTM run and one proteome run share this sample name and their condition; paired, groups differ = their conditions differ; PTM only or proteome only = no run of the other table has this name; duplicated sample name = several runs of one table share it",
    "^section$" = "Part of the analysis that the setting belongs to: software, input, processing, data, model, contrasts or pairing",
    "^setting$" = "Name of the setting",
    "^value$" = "Value of the setting (several values are separated by semicolons)",
    "^pairing$" = "gains power (r above the threshold r*), neutral (r within 0.05 of r*, or between the corrected threshold and r*), costs power (r below both thresholds) or needed (r below zero)",
    "^advice$" = "Text shown in the interface",
    "^values_used$" = "Values that enter the usage test of this analysis",
    "^estimate$" = "How the usage change is estimated",
    "^variance_of_usage$" = "How the variance of the usage change is estimated",
    "^moderation$" = "Variance moderation across sites",
    "^same_estimate_as_paired_difference$" = "Whether the usage estimate equals the change of the within-sample site-minus-protein differences (Eq. 3 of the article)",
    "^mean_protein$" = "Mean log2 intensity of the protein over the complete pairs",
    "^sample$" = "Sample",
    "^label$" = "Readable name of the feature (gene and site, e.g. GENE_S123, or protein)",
    "^gene$" = "Gene name(s), from the input table",
    "^protein_ids$" = "Protein accession(s), from the input table (several separated by ;)",
    "^stripped_sequence$" = "Peptide sequence without modifications",
    "^modified_sequence$" = "Peptide sequence with its modifications",
    "^residue$" = "Modified amino acid",
    "^position$" = "Position of the modified residue in the first protein",
    "^positions_within_proteins$" = "Position of the site in each protein of protein_ids",
    "^ptm_type$" = "Type of modification",
    "^localization_prob$" = "Localization probability of the site, from the software (1 = certain)",
    "^multiplicity$" = "Number of modifications on the measured peptide (MaxQuant ___1, ___2, ___3)",
    "^matched_protein$" = "feature_id of the proteome protein group(s) matched to this PTM feature; their abundance is used for the usage (DPU) correction",
    "^n_matched_protein$" = "Number of proteome protein groups matched to this PTM feature (0 = no usage test possible; more than 1 = ambiguous parent protein: no usage test by default, or the mean of these proteins if that option was chosen)",
    "^n_peptidoforms$" = "Number of peptidoforms summed into this site",
    "^multisite_key$" = "Key grouping the peptidoforms that carry the same set of sites",
    "^(Reverse|Potential\\.contaminant|Only\\.identified\\.by\\.site)$" = "Flag of the input table (TRUE = flagged by the software)",
    "^analysis$" = "protein_DPA = differential protein abundance; ptm_DPA = differential PTM abundance (site intensity); ptm_DPU = differential PTM usage (site corrected for its protein with a unit slope on the normalised scales; a proxy for relative occupancy, not a stoichiometry)",
    "^contrast$" = "Comparison: first group minus second group (B_vs_A = B minus A)",
    "^group$" = "Group (condition, and second factor if any)",
    "^n_samples$" = "Number of samples of the group",
    "^n_ptm_only$" = "Samples of the group where the PTM feature is observed and its protein is not",
    "^n_protein_only$" = "Samples of the group where the protein is observed and the PTM feature is not",
    "^n_both$" = "Samples of the group where both are observed",
    "^flag$" = "concordant; ptm_without_protein (the modification is seen where its protein is not: no usage test possible); protein_without_ptm; no_parent_protein (no matching protein in the proteome table)",
    "^n_methods_significant$" = "Number of methods calling the feature significant",
    "^method$" = "Statistical method (limma = DiffPTM single model)",
    "^usage_log2FC$" = "Usage (DPU) log2 fold change: site change minus protein change (unit-slope correction)",
    "^adj_pvalue$" = "Adjusted p-value (false discovery rate) of the usage test",
    "^significant$" = "TRUE if the adjusted p-value is below the chosen FDR",
    "^protein_log2FC$" = "log2 fold change of the matched protein: difference between the two groups of its mean log2 intensity over the samples in which both the site and the protein are quantified, i.e. the samples of the paired usage test (not the protein-level test; per protein: median over its sites)",
    "^large_protein_change$" = "TRUE if the protein changes more than two-fold (a reporting threshold, not a validated cut-off): the significant usage site then depends most on the assumption that a site follows its protein one to one (see usage_beta_check())",
    "^n_pairs_group1$" = "Samples of the first group of the contrast in which both the site and its protein are quantified (complete pairs)",
    "^n_pairs_group2$" = "Samples of the second group of the contrast in which both the site and its protein are quantified (complete pairs)",
    "^n_mixtures$" = "Number of TMT mixtures in which the site has complete pairs for this contrast (empty without mixtures)",
    "^few_pairs$" = "TRUE if a group of the contrast has fewer than three complete site-protein pairs: the variance of the site rests on very few values (two samples per condition: every test)",
    "^simes_pvalue$" = "Protein-level screening test: Simes combination of the usage p-values of the sites of this protein (null hypothesis: no site of the protein changes in usage)",
    "^protein_adj_pvalue$" = "simes_pvalue adjusted over the proteins of the contrast (Benjamini-Hochberg): use it for statements about proteins; relies on positive dependence between the sites of a protein",
    "^significant_few_pairs$" = "Significant sites tested with fewer than three complete pairs in a group",
    "^proteins_tested$" = "Proteins with at least one site tested for usage",
    "^proteins_significant$" = "Proteins significant in the protein-level screening test (protein_adj_pvalue below the FDR)",
    "^centring$" = "Centering used for the analysis",
    "^other_centring$" = "The other centering, used for the sensitivity analysis",
    "^usage_shift$" = "Median difference of the usage log2 fold changes between the two centerings (other minus chosen): the amount by which the centering moves every usage estimate of the contrast",
    "^significant_other$" = "Significant with the other centering",
    "^significant_both$" = "Significant with both centerings: significant sites that do not depend on the centering",
    "^usage_log2FC_other$" = "Usage log2 fold change with the other centering",
    "^adj_pvalue_other$" = "Adjusted p-value of the usage test with the other centering",
    "^robust_to_centring$" = "TRUE if the significant usage site is significant with both centerings",
    "^single_mixture$" = "TRUE if the site has complete pairs in a single TMT mixture: tested without replication of the mixture; report separately from the sites replicated across mixtures",
    "^n_sites_tested$" = "Sites of this protein tested for usage",
    "^n_sites_significant$" = "Sites of this protein with a significant usage change",
    "^n_usage_up$" = "Significant sites of this protein whose usage increases",
    "^n_usage_down$" = "Significant sites of this protein whose usage decreases",
    "^min_adj_pvalue$" = "Smallest adjusted p-value among the sites of this protein",
    "^significant_sites$" = "Labels of the significant sites of this protein",
    "^sites_tested$" = "Sites tested for usage in this contrast",
    "^sites_significant$" = "Sites with a significant usage change",
    "^proteins_with_significant_site$" = "Proteins carrying at least one significant site",
    "^significant_large_protein_change$" = "Significant sites whose protein changes more than two-fold",
    "^tested_replicated_mixtures$" = "Tested sites with complete pairs in at least two TMT mixtures",
    "^significant_replicated_mixtures$" = "Significant sites with complete pairs in at least two TMT mixtures: reported first in a multi-mixture experiment",
    "^significant_replicated_readjusted$" = "Significant sites among those replicated across mixtures when the Benjamini-Hochberg adjustment is recomputed over these sites only",
    "^tested_single_mixture$" = "Tested sites with complete pairs in a single TMT mixture",
    "^significant_single_mixture$" = "Significant sites with complete pairs in a single TMT mixture: exploratory, no replication of the mixture",
    "^protein_mean_log2_" = "Mean log2 intensity, in this group, of the protein matched to the PTM feature (observed values)",
    "^mean_log2_" = "Mean log2 intensity of the feature in this group (processed values, observed samples only)")
  out <- character(length(cols))
  for (i in seq_along(cols)) {
    v <- cols[i]
    if (!is.null(samples) && v %in% names(samples)) { out[i] <- samples[[v]]; next }
    hit <- which(vapply(names(rules), function(r) grepl(r, v, perl = TRUE), logical(1)))
    if (length(hit)) { out[i] <- rules[[hit[1]]]; next }
    m <- regmatches(v, regexec("^(log2FC|se|df|ci_lo|ci_hi|statistic|pvalue|adj_pvalue)[._](.+)$", v))[[1]]
    if (length(m)) {
      per <- if (substr(v, nchar(m[2]) + 1, nchar(m[2]) + 1) == ".") sprintf("contrast %s", m[3]) else sprintf("method %s", m[3])
      out[i] <- switch(m[2],
        log2FC = sprintf("log2 fold change, %s: first minus second group of the contrast; for usage (DPU), change of the site intensity relative to its protein (site minus protein, unit-slope correction; sites of the same protein are not independent findings)", per),
        se = sprintf("Standard error of the log2 fold change, %s", per),
        df = sprintf("Degrees of freedom of the test, %s (limma: residual plus prior degrees of freedom)", per),
        ci_lo = sprintf("Lower bound of the 95 %% confidence interval of the log2 fold change, %s", per),
        ci_hi = sprintf("Upper bound of the 95 %% confidence interval of the log2 fold change, %s", per),
        statistic = sprintf("Test statistic (moderated t), %s", per),
        pvalue = sprintf("Raw p-value, %s", per),
        adj_pvalue = sprintf("Adjusted p-value (false discovery rate), %s: the feature is significant when it is below the chosen FDR (e.g. 0.05)", per))
      next
    }
    m <- regmatches(v, regexec("^sig_(.+)$", v))[[1]]
    if (length(m)) { out[i] <- sprintf("TRUE if significant with method %s at the chosen FDR and fold-change thresholds", m[2]); next }
  }
  out
}

#' One sentence describing the groups of the design, for the Methods paragraph
#' @keywords internal
design_sentence <- function(x) {
  ann <- x$annotation$ptm %||% x$annotation$protein
  if (is.null(ann)) return("")
  cc <- unique(ann$condition)
  if ("factor" %in% names(ann) && !all(is.na(ann$factor)))
    sprintf(" Samples were annotated with a condition (%s) and a second factor (%s); contrasts compared conditions within each level of the second factor.",
            paste(cc, collapse = ", "), paste(unique(stats::na.omit(ann$factor)), collapse = ", "))
  else sprintf(" Samples were annotated with %d conditions (%s).", length(cc), paste(cc, collapse = ", "))
}

#' Sentence naming the input files, their size and modification date, for the Methods paragraph
#' @keywords internal
input_files_sentence <- function(x) {
  one <- function(src, what) {
    if (is.null(src) || !nrow(src)) return(NULL)
    sz <- src$size[1]
    size <- if (is.na(sz)) "" else if (sz >= 1024^2) sprintf("%.1f MB", sz / 1024^2) else sprintf("%.0f kB", sz / 1024)
    date <- if (is.na(src$modified[1])) "" else format(as.POSIXct(src$modified[1]), "%Y-%m-%d %H:%M")
    det <- paste(c(size, if (nzchar(date)) paste("modified", date)), collapse = ", ")
    sprintf("%s %s%s", what, src$name[1], if (nzchar(det)) sprintf(" (%s)", det) else "")
  }
  parts <- c(one(x$protein$source, "total proteome table"), one(x$ptm$source, "PTM table"), one(x$fasta_source, "FASTA"))
  if (!length(parts)) return("")
  src <- x$ptm$source %||% x$protein$source
  sw <- if (!is.null(src) && !is.na(src$software[1])) sprintf(", exported from %s", src$software[1]) else ""
  imp <- if (!is.null(src) && !is.null(src$imported)) sprintf(" and imported on %s", format(as.POSIXct(src$imported[1]), "%Y-%m-%d")) else ""
  sprintf("Input files%s%s: %s. ", sw, imp, paste(parts, collapse = "; "))
}

#' Machine-readable record of an analysis
#'
#' Returns the settings of an analysis as a table with one row per setting, so that they can be read by
#' a program, compared between two analyses or archived with the results. The same information is
#' worded for a reader by [methods_paragraph()]. [write_results_xlsx()] writes this table to the sheet
#' `settings` of the workbook.
#'
#' The record has seven sections: `software` (versions of R, of DiffPTM and of the packages that the
#' analyses call, when installed), `input` (name, size in bytes, modification date and checksum of each
#' input file, see [file_checksum()]), `processing` (the steps applied to the data, in order, as logged by
#' the functions that change them), `data` (numbers of samples, conditions, TMT mixtures, proteins, sites
#' and sites matched to a protein), `model` (analyses run, pairing of the usage model, use of complete
#' pairs, moderation and adjustment of the p-values), `contrasts` and `pairing` (the values returned by
#' [pairing_advice()], among them the effective correlation, its threshold and the prior degrees of
#' freedom from which the threshold is computed).
#'
#' @param x a `ptm_experiment`.
#' @param res tidy results from [run_methods()] (optional: gives the analyses and the contrasts).
#' @param blocking the `blocking` option of the usage analysis (see [method_limma()]).
#' @param pi0_method the p-value adjustment that was used (see [methods_paragraph()]).
#' @return a data frame with the columns `section`, `setting` and `value` (character).
#' @examples
#' sim <- simulate_ptm_features(n_rep = 3, n_proteins = 300, n_sites = 200, seed = 1)
#' x <- match_ptm_to_protein(filter_min_observed(sim_to_experiment(sim), min_n = 2), "id")
#' analysis_settings(x)
#' @seealso [methods_paragraph()], [write_results_xlsx()]
#' @export
analysis_settings <- function(x, res = NULL, blocking = "auto", pi0_method = NULL) {
  rows <- list()
  put <- function(section, setting, value) {
    if (is.null(value) || !length(value)) return(invisible())
    value <- if (inherits(value, "POSIXt")) format(value, "%Y-%m-%dT%H:%M:%S%z") else if (is.numeric(value)) format(value, digits = 6, trim = TRUE, scientific = FALSE) else as.character(value)
    rows[[length(rows) + 1]] <<- data.frame(section = section, setting = setting, value = paste(value, collapse = "; "), stringsAsFactors = FALSE)
  }
  ver <- function(p) tryCatch(as.character(utils::packageVersion(p)), error = function(e) NULL)
  put("software", "R", paste(R.version$major, R.version$minor, sep = "."))
  for (p in c("DiffPTM", "limma", "MSstatsPTM", "MSstats", "msqrob2", "imp4p", "cp4p", "sva")) put("software", p, ver(p))
  put("software", "record_written", Sys.time())
  src <- list(proteome_table = x$protein$source, ptm_table = x$ptm$source, fasta = x$fasta_source)
  for (nm in names(src)) {
    f <- src[[nm]]; if (is.null(f) || !nrow(f)) next
    put("input", paste0(nm, "_name"), f$name[1]); put("input", paste0(nm, "_size_bytes"), f$size[1])
    if (!is.na(f$modified[1])) put("input", paste0(nm, "_modified"), as.POSIXct(f$modified[1]))
    if (!is.null(f$software) && !is.na(f$software[1])) put("input", paste0(nm, "_software"), f$software[1])
    if (!is.null(f$checksum) && !is.na(f$checksum[1])) { put("input", paste0(nm, "_checksum_algorithm"), f$checksum_algorithm[1]); put("input", paste0(nm, "_checksum"), f$checksum[1]) }
  }
  for (i in seq_along(x$log)) put("processing", sprintf("step_%02d", i), x$log[i])
  ann <- x$annotation$ptm %||% x$annotation$protein
  if (!is.null(ann)) {
    put("data", "samples", nrow(ann)); put("data", "conditions", unique(ann$condition))
    put("data", "samples_per_condition", paste(names(table(ann$condition)), as.integer(table(ann$condition)), sep = "="))
    if ("mixture" %in% names(ann) && !all(is.na(ann$mixture))) put("data", "tmt_mixtures", length(unique(stats::na.omit(ann$mixture))))
    if ("factor" %in% names(ann) && !all(is.na(ann$factor))) put("data", "second_factor_levels", unique(stats::na.omit(ann$factor)))
  }
  if (!is.null(x$protein)) put("data", "proteins", nrow(x$protein$intensity))
  if (!is.null(x$ptm)) put("data", "ptm_features", nrow(x$ptm$intensity))
  if (!is.null(x$ptm$protein_intensity)) put("data", "ptm_features_matched_to_a_protein", sum(rowSums(!is.na(x$ptm$protein_intensity)) > 0))
  paired <- !is.null(x$ptm$protein_intensity) && setequal(colnames(x$ptm$intensity), colnames(x$ptm$protein_intensity))
  if (!is.null(res)) { put("model", "analyses", unique(res$analysis)); put("model", "methods", unique(res$method)) }
  put("model", "blocking", blocking)
  put("model", "usage_model", switch(blocking, random = "consensus single model", none = "unpaired single model", none_corrected = "unpaired single model with corrected degrees of freedom",
                                     fixed = "per-site single model", if (paired) "per-site single model" else "unpaired single model"))
  put("model", "site_and_protein_measured_in_the_same_samples", paired)
  has_mix <- !is.null(ann) && "mixture" %in% names(ann) && length(unique(stats::na.omit(ann$mixture))) > 1
  bl <- switch(blocking, random = "random", none = "none", none_corrected = "none", fixed = "fixed", if (paired) "fixed" else "none")
  put("model", "usage_design", paste0("log2 intensity ~ 0 + group:component", if (has_mix) " + mixture:component" else "", if (bl == "fixed") " + sample" else "",
                                      " (component = site or protein, stacked for each site)"))
  put("model", "usage_contrast", "(group1 - group2 of the site) - (group1 - group2 of the protein): the interaction of group and component, first group minus second group")
  put("model", "within_sample_correlation", switch(bl, fixed = "fixed sample term: each site is paired with its own protein", random = "one correlation for all sites (limma::duplicateCorrelation, block = sample)", "none (unpaired)"))
  put("model", "residual_degrees_of_freedom", if (identical(blocking, "none_corrected")) "Eq. 11 of the article, computed for each site from its moderated site and protein variances" else "those of the linear model of each site")
  put("model", "values_used", "complete pairs: a sample enters the usage model of a site when the site and its protein are both quantified in it")
  put("model", "minimum_complete_pairs_per_group", 2)
  put("model", "abundance_design", paste0("log2 intensity ~ 0 + group", if (has_mix) " + mixture" else "", ", contrast group1 - group2"))
  put("model", "variance_moderation", "robust empirical Bayes (limma::eBayes, robust = TRUE)")
  put("model", "imputation", if (any(grepl("imp4p", x$log))) "imp4p" else "none")
  put("model", "p_value_adjustment", if (requireNamespace("cp4p", quietly = TRUE) && !identical(pi0_method, "bh")) paste0("adaptive Benjamini-Hochberg (cp4p, pi0 method: ", if (is.null(pi0_method)) "pounds" else pi0_method, ")") else "Benjamini-Hochberg")
  put("model", "adjustment_scope", "sites tested in one contrast by one method")
  if (!is.null(res)) for (i in seq_along(unique(res$contrast))) put("contrasts", sprintf("contrast_%02d", i), unique(res$contrast)[i])
  pa <- if (!is.null(x$ptm$protein_intensity)) tryCatch(suppressWarnings(pairing_advice(x)), error = function(e) NULL) else NULL
  if (!is.null(pa)) for (nm in setdiff(names(pa), "advice")) if (!is.na(pa[[nm]][1])) put("pairing", nm, pa[[nm]][1])
  do.call(rbind, rows)
}

