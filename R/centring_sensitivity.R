#' Usage results with the other centering (sensitivity analysis)
#'
#' The centering of the two assays defines the reference scale of the usage test: a shift of the
#' enriched fraction between conditions that the normalisation keeps is attributed to usage at
#' every site, and a shift that it removes is lost. No analysis of one experiment can tell a
#' technical shift from a global biological change. This function therefore repeats the usage
#' (DPU) analysis of the single model with the *other* centering (per-condition median centering
#' if the data were centred globally, and the reverse) and reports, per contrast, how many significant sites
#' are common to the two centerings. The other centering differs from the chosen one by one
#' offset per sample and assay, stored by [normalise()]; the offsets are applied to the processed
#' data, so that filtering, imputation, site collapsing and matching are unchanged.
#'
#' This is a sensitivity analysis, not a choice between the centerings: significant sites that do not depend
#' on the centering can be reported as such, the others are conditional on the reference scale.
#'
#' @param x a `ptm_experiment` normalised with [normalise()] (`"global_median"` or `"median"`) and
#'   matched with [match_ptm_to_protein()].
#' @param contrasts contrasts, see [make_contrasts()].
#' @param fdr adjusted p-value threshold of significance.
#' @param ... arguments passed to [method_limma()] for both fits (e.g. `blocking`, `pi0_method`).
#' @return a list with `summary` (one row per contrast: the two centerings, the median change of
#'   the usage estimates between them, and the significant sites with each centering and with both), `sites`
#'   (one row per tested site and contrast, with the estimate and adjusted p-value under each
#'   centering and `robust_to_centring`), `centring` and `other`.
#' @examples
#' sim <- simulate_ptm_features(n_rep = 3, n_proteins = 300, n_sites = 200, seed = 1)
#' x <- normalise(filter_min_observed(sim_to_experiment(sim), min_n = 2))
#' x <- match_ptm_to_protein(x, "id")
#' centring_sensitivity(x, make_contrasts(x), pi0_method = "bh")$summary
#' @export
centring_sensitivity <- function(x, contrasts, fdr = 0.05, ...) {
  cen <- x$centring
  if (is.null(cen) || is.null(cen$ptm)) stop("No centering information: normalise() the data with method \"global_median\" or \"median\" first")
  if (is.null(x$ptm$protein_intensity)) stop("Run match_ptm_to_protein() first")
  shift <- function(M, off) { o <- off[colnames(M)]; o[is.na(o)] <- 0; sweep(M, 2, o, "+") }
  y <- x
  y$ptm$intensity <- shift(x$ptm$intensity, cen$ptm$other_offset)
  if (!is.null(cen$protein)) {
    y$protein$intensity <- shift(x$protein$intensity, cen$protein$other_offset)
    y$ptm$protein_intensity <- shift(x$ptm$protein_intensity, cen$protein$other_offset)
  }
  lab <- c(global_median = "global median centering", median = "per-condition median centering")
  fit <- function(z) { r <- method_limma(z, contrasts, analyses = "ptm_DPU", ...); r[r$analysis == "ptm_DPU" & !is.na(r$adj_pvalue), , drop = FALSE] }
  a <- fit(x); b <- fit(y)
  m <- match(paste(a$feature_id, a$contrast), paste(b$feature_id, b$contrast))
  sites <- data.frame(feature_id = a$feature_id, contrast = a$contrast, usage_log2FC = a$log2FC, adj_pvalue = a$adj_pvalue,
                      usage_log2FC_other = b$log2FC[m], adj_pvalue_other = b$adj_pvalue[m], stringsAsFactors = FALSE)
  sites$significant <- sites$adj_pvalue < fdr
  sites$significant_other <- !is.na(sites$adj_pvalue_other) & sites$adj_pvalue_other < fdr
  sites$robust_to_centring <- sites$significant & sites$significant_other
  meta <- x$ptm$meta
  if (!is.null(meta$label)) sites <- cbind(sites[, 1, drop = FALSE], label = meta$label[match(sites$feature_id, meta$feature_id)], sites[, -1, drop = FALSE])
  summary <- do.call(rbind, lapply(split(sites, factor(sites$contrast, levels = unique(sites$contrast))), function(d)
    data.frame(contrast = d$contrast[1], centring = lab[[cen$ptm$method]], other_centring = lab[[cen$ptm$other]], sites_tested = nrow(d),
               usage_shift = stats::median(d$usage_log2FC_other - d$usage_log2FC, na.rm = TRUE),
               significant = sum(d$significant), significant_other = sum(d$significant_other), significant_both = sum(d$robust_to_centring),
               stringsAsFactors = FALSE)))
  rownames(summary) <- NULL
  list(summary = summary, sites = sites, centring = lab[[cen$ptm$method]], other = lab[[cen$ptm$other]])
}
