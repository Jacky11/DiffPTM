#' Site-protein correlation, per site
#'
#' For every site with a matched protein, estimates from the within-condition residuals of the complete
#' site-protein pairs: the residual variances of the site and of its protein, their ratio, their
#' correlation, and the *effective correlation*
#' \deqn{r = \frac{2\,s_{SP}}{s_S^2 + s_P^2} = 1 - \frac{s_d^2}{s_S^2 + s_P^2},}
#' the share of the variance of an unpaired usage estimate that pairing the site with its protein
#' removes (\eqn{s_d^2} is the residual variance of the within-sample differences). \eqn{r} equals the
#' correlation times \eqn{2\sqrt{k}/(1+k)}, with \eqn{k} the variance ratio, so that it never exceeds
#' the correlation in magnitude; it is the concordance correlation of the two residual series.
#'
#' Residuals are taken around the means of each condition (and TMT mixture, when there are several).
#' With few samples, the estimate of one site is very uncertain (its standard error is about
#' \eqn{(1 - r^2)/\sqrt{\nu}} for \eqn{\nu} residual degrees of freedom): use the distribution over
#' sites, or groups of sites, rather than single values. [dpu_diagnostics()] and [pairing_advice()]
#' summarise the same quantities over the dataset.
#'
#' @param x A `ptm_experiment` after [match_ptm_to_protein()].
#' @param min_df Minimum residual degrees of freedom for a site to be reported (default 2).
#' @return A data frame with one row per site: `feature_id`, `protein`, `pairs` (complete site-protein
#'   pairs), `residual_df`, `var_site`, `var_protein`, `var_ratio`, `correlation`,
#'   `effective_correlation`, `mean_site` and `mean_protein` (mean log2 intensities over the pairs).
#' @examples
#' ex  <- system.file("extdata", "example", package = "DiffPTM")
#' ann <- read_annotation(file.path(ex, "annotation.tsv"))
#' x <- new_ptm_experiment(import_protein(file.path(ex, "protein.tsv"), "Generic"),
#'                         import_ptm(file.path(ex, "ptm.tsv"), "Generic"),
#'                         annotation = list(protein = ann, ptm = ann))
#' x <- match_ptm_to_protein(normalise(filter_min_observed(x, min_n = 2)), "id")
#' head(site_protein_correlation(x))
#' @export
site_protein_correlation <- function(x, min_df = 2) {
  if (is.null(x$ptm$protein_intensity)) stop("Run match_ptm_to_protein() first")
  S <- x$ptm$intensity; P <- x$ptm$protein_intensity[, colnames(S), drop = FALSE]
  a <- x$annotation$ptm
  grp <- paste(as.character(groups_of(x, "ptm")), if (!is.null(a$mixture) && !all(is.na(a$mixture))) a$mixture else "")
  ok <- !is.na(S) & !is.na(P); S[!ok] <- NA; P[!ok] <- NA
  mS <- rowMeans(S, na.rm = TRUE); mP <- rowMeans(P, na.rm = TRUE)
  cen <- function(M) { for (g in unique(grp)) { j <- grp == g; M[, j] <- M[, j] - rowMeans(M[, j, drop = FALSE], na.rm = TRUE) }; M }
  rS <- cen(S); rP <- cen(P)
  n_grp <- vapply(unique(grp), function(g) rowSums(ok[, grp == g, drop = FALSE]) > 0, logical(nrow(S)))
  if (is.null(dim(n_grp))) n_grp <- matrix(n_grp, nrow = nrow(S))
  nu <- rowSums(ok) - rowSums(n_grp)
  vS <- rowSums(rS^2, na.rm = TRUE) / nu; vP <- rowSums(rP^2, na.rm = TRUE) / nu; cSP <- rowSums(rS * rP, na.rm = TRUE) / nu
  keep <- which(nu >= min_df & vS > 0 & vP > 0)
  prot <- if (!is.null(x$ptm$meta$matched_protein)) x$ptm$meta$matched_protein else rep(NA_character_, nrow(S))
  data.frame(feature_id = rownames(S)[keep], protein = prot[keep], pairs = rowSums(ok)[keep], residual_df = nu[keep],
             var_site = vS[keep], var_protein = vP[keep], var_ratio = vS[keep] / vP[keep],
             correlation = cSP[keep] / sqrt(vS[keep] * vP[keep]), effective_correlation = 2 * cSP[keep] / (vS[keep] + vP[keep]),
             mean_site = mS[keep], mean_protein = mP[keep], row.names = NULL, stringsAsFactors = FALSE)
}
