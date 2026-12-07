# Adapters used in the DiffPTM article to run the linear models of prolfqua and the two usage analyses of prophosqua
# (github.com/prolfqua/prophosqua) on the site and protein summaries of a DiffPTM experiment. They are sourced by
# run_current_releases.R, run_prophosqua_correct_first.R, run_low_correlation.R and run_fdr_levels.R.
#
# Versions: written for, and run with, prolfqua 1.9.5 and prophosqua 0.3.0 (November 2026). prophosqua 0.3.2
# (7 December 2026) requires prolfqua >= 1.12.0, whose interface differs (for example, .cf_fit() now calls
# build_contrast_analysis(method = "lm_impute") and the estimate of a contrast is the column `estimate`). These adapters
# have not been run with those versions.
#
# Model-first analysis (model-then-correct):
#   prolfqua_dea(): one linear model per feature (prolfqua facade "lm": lm fit, contrasts, empirical-Bayes moderation of
#     the variances), as prophosqua's input analyses of the sites and of the proteins.
#   prophosqua_test_diff(): prophosqua's .test_diff_diff() (R/test_diff_diff.R, copied): difference of the two log2 fold
#     changes, SE = sqrt(se_site^2 + se_protein^2), Welch-Satterthwaite degrees of freedom, BH per contrast.
#
# Correct-first analysis (correct-then-model):
#   prophosqua's compute_cf_dea() reads the output folders of its pipeline; its statistics are two internal steps
#   (R/compute_cf_dea.R), reproduced here on data in memory:
#   .cf_corrected(): corrected value = site - protein of the same sample + median observed protein abundance of the sample;
#   .cf_fit():       one linear model per site on the corrected values, prolfqua's "lm_impute" (least squares, moderated
#                    variances; a site whose model cannot be fitted, or with fewer than two residual degrees of freedom,
#                    is refitted with its missing values at a limit of detection, here the lower quartile of the values
#                    seen once in a group, as in prophosqua).
#   Two variants, as in prophosqua: the correction with the observed protein values, and with protein values whose missing
#   cells are filled by the predictions of the protein's own lm_impute model (prolfqua::impute_from_model(), what
#   prolfquapp stores as "imputedData"); prophosqua reports the second.
#   prophosqua_cf_fit() is prophosqua's .cf_fit() copied without change; where prophosqua is installed, the scripts can
#   call prophosqua:::.cf_fit() itself (argument official = TRUE).
#
# The code copied from prophosqua (prophosqua_test_diff(), prophosqua_cf_fit()) is under the MIT licence:
#   Copyright (c) 2024 Jonas Grossmann, Witold Wolski
#   Permission is hereby granted, free of charge, to any person obtaining a copy of this software and associated
#   documentation files (the "Software"), to deal in the Software without restriction, including without limitation the
#   rights to use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies of the Software, and to permit
#   persons to whom the Software is furnished to do so, subject to the following conditions:
#   The above copyright notice and this permission notice shall be included in all copies or substantial portions of the
#   Software.
#   THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE
#   WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR
#   COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR
#   OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.

# ---- model-first ----
prolfqua_dea <- function(M, group, contrasts, mixture = NULL) {
  stopifnot(requireNamespace("prolfqua", quietly = TRUE))
  cfg <- prolfqua::sim_lfq_data_protein_config(n_proteins = 3, seed = 1)$config$clone(deep = TRUE)
  long <- data.frame(sample = rep(colnames(M), each = nrow(M)), sampleName = rep(colnames(M), each = nrow(M)),
                     group_ = rep(as.character(group), each = nrow(M)), protein_Id = rep(rownames(M), ncol(M)),
                     abundance = as.vector(M), qValue = 0, nrPeptides = 1, stringsAsFactors = FALSE)
  f <- "~ group_"
  if (!is.null(mixture) && length(unique(mixture)) > 1) { long$mixture_ <- rep(paste0("m", mixture), each = nrow(M)); cfg$factors[["mixture_"]] <- "mixture"
    cfg$factor_depth <- 2; f <- "~ group_ + mixture_" }
  lfq <- prolfqua::LFQData$new(tibble::as_tibble(long), cfg); lfq$rename_response("transformedIntensity")
  ctr <- stats::setNames(paste0("group_", contrasts$group1, " - group_", contrasts$group2), contrasts$name)
  fa <- prolfqua::build_contrast_analysis(lfq, f, ctr, method = "lm")
  r <- as.data.frame(fa$get_contrasts())
  data.table::data.table(feature_id = r$protein_Id, contrast = r$contrast, diff = r$diff, std.error = r$std.error, df = r$df,
                         std.error.unmoderated = r$std.error.unmoderated, df.unmoderated = r$df.unmoderated, p.value = r$p.value)
}
prophosqua_test_diff <- function(site, protein, site_to_protein, variant = c("moderated", "unmoderated")) {
  variant <- match.arg(variant); se <- if (variant == "moderated") "std.error" else "std.error.unmoderated"; df <- if (variant == "moderated") "df" else "df.unmoderated"
  s <- data.table::copy(site); s[, protein := site_to_protein[feature_id]]
  m <- merge(s[!is.na(protein) & nzchar(protein)], protein, by.x = c("protein", "contrast"), by.y = c("feature_id", "contrast"), suffixes = c(".site", ".protein"))
  se_a <- m[[paste0(se, ".site")]]; se_b <- m[[paste0(se, ".protein")]]; df_a <- m[[paste0(df, ".site")]]; df_b <- m[[paste0(df, ".protein")]]
  m[, `:=`(diff_diff = diff.site - diff.protein, SE_I = sqrt(se_a^2 + se_b^2), df_I = (se_a^2 + se_b^2)^2 / (se_a^4 / df_a + se_b^4 / df_b))]
  m[, tstatistic_I := diff_diff / SE_I]
  if (variant == "unmoderated") { bad <- !(is.finite(df_a) & df_a > 0 & is.finite(df_b) & df_b > 0); m[bad, `:=`(df_I = NA_real_, tstatistic_I = NA_real_)] }
  m[, pValue_I := 2 * stats::pt(abs(tstatistic_I), df_I, lower.tail = FALSE)]
  m[, FDR_I := stats::p.adjust(pValue_I, "BH"), by = contrast]
  m[, .(feature_id, analysis = "ptm_DPU", contrast, log2FC = diff_diff, se = SE_I, df = df_I, statistic = tstatistic_I, pvalue = pValue_I, adj_pvalue = FDR_I)]
}

# ---- correct-first ----
prolfqua_long <- function(M, group, mixture = NULL, key = "site", response = "abundance") {
  long <- data.frame(sample = rep(colnames(M), each = nrow(M)), sampleName = rep(colnames(M), each = nrow(M)),
                     group_ = rep(as.character(group), each = nrow(M)), id = rep(rownames(M), ncol(M)), value = as.vector(M), stringsAsFactors = FALSE)
  names(long)[names(long) == "id"] <- key; names(long)[names(long) == "value"] <- response
  f <- "~ group_"
  if (!is.null(mixture) && !all(is.na(mixture)) && length(unique(mixture)) > 1) { long$mixture_ <- rep(paste0("m", mixture), each = nrow(M)); f <- "~ group_ + mixture_" }
  list(long = long, formula = f)
}
prolfqua_lfqdata <- function(M, group, mixture = NULL, key = "site", response = "abundance") {
  stopifnot(requireNamespace("prolfqua", quietly = TRUE))
  pl <- prolfqua_long(M, group, mixture, key, response)
  pl$long$qValue <- 0; pl$long$nrPeptides <- 1
  cfg <- prolfqua::AnalysisConfiguration$new()
  cfg$file_name <- "sample"; cfg$nr_children <- "nrPeptides"; cfg$hierarchy[[key]] <- key
  cfg$factors <- if ("mixture_" %in% names(pl$long)) list(group_ = "group_", mixture_ = "mixture_") else list(group_ = "group_")
  cfg$factor_depth <- length(cfg$factors)
  cfg$set_response(response)
  list(lfq = prolfqua::LFQData$new(prolfqua::setup_analysis(tibble::as_tibble(pl$long), cfg), cfg), formula = pl$formula, config = cfg)
}
prolfqua_contrasts <- function(contrasts) stats::setNames(paste0("group_", contrasts$group1, " - group_", contrasts$group2), contrasts$name)

# prophosqua 0.3.0, R/compute_cf_dea.R, .cf_fit(): copied without change (MIT licence, notice at the top of this file)
prophosqua_cf_fit <- function(corrected, site_info, contrasts, modelstr) {
  ptm_data <- corrected$ptm_data
  lod <- prolfqua::MissingHelpers$new(ptm_data$data_long(), ptm_data$get_config(), prob = 0.25)$get_lod()
  facade <- prolfqua::ContrastsLMImputeFacade$new(ptm_data, modelstr, contrasts, lod = lod, weights = NULL)
  ctr_df <- facade$get_contrasts()
  results <- ctr_df |>
    dplyr::left_join(dplyr::select(site_info, -"protein_Id"), by = "site") |>
    dplyr::rename(diff.site = "diff", FDR.site = "FDR", statistic.site = "statistic") |>
    dplyr::left_join(corrected$n_protein_imputed, by = "site")
  stopifnot("no site-contrast pair could be estimated" = nrow(results) > 0)
  list(results = results, ptm_data = ptm_data, contrasts = contrasts, wide_data = corrected$wide_data, wide_annotation = corrected$wide_annotation,
       model_counts = dplyr::summarize(dplyr::group_by(results, .data$estimate_type), Site_contrast_pairs = dplyr::n()),
       n_before = nrow(results), n_protein_measurements = corrected$n_protein_measurements, n_site_measurements = corrected$n_site_measurements,
       n_merged_measurements = corrected$n_merged_measurements, n_models = nrow(facade$model$model_df), n_site_contrast = nrow(ctr_df))
}

# protein values with missing cells filled by the protein's own lm_impute model (prolfquapp's "imputedData")
prolfqua_impute_proteins <- function(P, group, contrasts, mixture = NULL) {
  pl <- prolfqua_lfqdata(P, group, mixture, key = "protein_Id")
  fa <- prolfqua::ContrastsLMImputeFacade$new(pl$lfq, pl$formula, prolfqua_contrasts(contrasts))
  filled <- prolfqua::impute_from_model(fa$model, fa$.lfqdata)
  W <- filled$lfqdata$data_wide(as.matrix = TRUE)$data
  out <- matrix(NA_real_, nrow(P), ncol(P), dimnames = dimnames(P)); r <- intersect(rownames(P), rownames(W)); out[r, ] <- W[r, colnames(P), drop = FALSE]
  attr(out, "route") <- table(filled$summary$route); out
}

# x: DiffPTM experiment after match_ptm_to_protein(); the site and protein assays have the same sample names
prophosqua_cf <- function(x, contrasts, protein = c("observed", "imputed"), official = FALSE) {
  protein <- match.arg(protein)
  S <- x$ptm$intensity; P <- x$protein$intensity; stopifnot(setequal(colnames(S), colnames(P)))
  matched <- strsplit(x$ptm$meta$matched_protein, ";", fixed = TRUE)
  Puse <- if (protein == "imputed") prolfqua_impute_proteins(P, groups_of(x, "protein"), contrasts, x$annotation$protein$mixture) else P
  Pm <- t(vapply(matched, function(id) { id <- id[id %in% rownames(Puse)]; if (!length(id)) return(rep(NA_real_, ncol(Puse)))
    if (length(id) == 1) Puse[id, ] else colMeans(Puse[id, , drop = FALSE], na.rm = TRUE) }, numeric(ncol(Puse))))
  Pm[is.nan(Pm)] <- NA_real_; dimnames(Pm) <- list(rownames(S), colnames(Puse)); Pm <- Pm[, colnames(S), drop = FALSE]
  Pobs <- x$ptm$protein_intensity[, colnames(S), drop = FALSE]
  med <- apply(P, 2, stats::median, na.rm = TRUE)[colnames(S)]                 # median observed protein abundance of each sample
  U <- S - Pm + matrix(med, nrow(S), ncol(S), byrow = TRUE)
  keep <- rowSums(!is.na(U)) > 0; U <- U[keep, , drop = FALSE]
  pl <- prolfqua_lfqdata(U, groups_of(x, "ptm"), x$annotation$ptm$mixture, key = "site", response = "ptm_usage")
  n_imp <- data.frame(site = rownames(U), n_protein_imputed = rowSums(!is.na(U) & is.na(Pobs[keep, , drop = FALSE])))
  corrected <- list(ptm_data = pl$lfq, n_protein_imputed = n_imp)
  site_info <- data.frame(site = rownames(U), protein_Id = x$ptm$meta$matched_protein[keep], stringsAsFactors = FALSE)
  fit <- if (official) get(".cf_fit", asNamespace("prophosqua")) else prophosqua_cf_fit
  r <- as.data.frame(fit(corrected, site_info, prolfqua_contrasts(contrasts), pl$formula)$results)
  data.frame(feature_id = r$site, analysis = "ptm_DPU", contrast = r$contrast, log2FC = r$diff.site, se = r$std.error, df = r$df, statistic = r$statistic.site,
             pvalue = r$p.value, adj_pvalue = r$FDR.site, estimate_type = r$estimate_type, n_protein_imputed = r$n_protein_imputed, stringsAsFactors = FALSE)
}
