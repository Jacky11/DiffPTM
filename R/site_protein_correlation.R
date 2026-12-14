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

#' Spread of the effective correlation over the sites of a dataset
#'
#' The median effective correlation (see [pairing_advice()]) summarises a dataset, but the effective correlation
#' differs between sites. This function describes its spread over the sites used by [dpu_diagnostics()] (sites
#' with at least two complete site-protein pairs in every condition): median and quartiles of the per-site estimates,
#' their standard deviation, the standard deviation expected from sampling error alone, and the estimated shares
#' of sites whose true effective correlation is above the pairing threshold \eqn{r^*} or below zero.
#'
#' The sampling spread is obtained by simulation: every site is given the median effective correlation of the
#' dataset, its own residual degrees of freedom and its own variance ratio (`n_sim` draws per site, with a fixed
#' internal seed that leaves the user's random stream unchanged). The standard deviation of the true values is the
#' square root of the difference between the observed and the sampling variances. The shares are those of a normal
#' distribution with this standard deviation, centred on the median: they are approximate, and the estimate of one
#' site remains too imprecise to choose a model site by site.
#'
#' @param x A `ptm_experiment` after [match_ptm_to_protein()].
#' @param diagnostics Optional output of [dpu_diagnostics()], to avoid computing it again.
#' @param alpha Two-sided level at which the pairing threshold is computed (as in [pairing_advice()]).
#' @param n_sim Number of simulated estimates per site for the sampling spread.
#' @return A list: `summary`, a one-row data frame (`sites`, `median`, `median_lower` and `median_upper` (95 % interval of
#'   the median, obtained by resampling proteins as in [pairing_advice()]), `q25`, `q75`, `sd_estimates`,
#'   `sd_sampling`, `sd_true`, `threshold`, `threshold_corrected_df`, `share_above_threshold`, `share_below_zero`,
#'   `observed_share_above_threshold`, `observed_share_below_zero`); `sites`, the per-site estimates of
#'   [site_protein_correlation()] for these sites, with `pairs_min_condition` (fewest complete pairs in a condition);
#'   `sampling`, the simulated estimates.
#' @examples
#' sim <- simulate_ptm_features(n_rep = 4, n_proteins = 300, n_sites = 200, seed = 1)
#' x <- match_ptm_to_protein(sim_to_experiment(sim), "id")
#' effective_correlation_spread(x)$summary
#' @export
effective_correlation_spread <- function(x, diagnostics = NULL, alpha = 0.001, n_sim = 20) {
  sp <- diagnostic_sites(x)                                       # the sites of dpu_diagnostics()
  pa <- tryCatch(pairing_advice(x, diagnostics, alpha = alpha), error = function(e) NULL)
  thr <- if (is.null(pa)) NA_real_ else pa$pairing_threshold
  thr_c <- if (is.null(pa)) NA_real_ else pa$pairing_threshold_corrected_df
  ci <- if (is.null(pa)) c(NA_real_, NA_real_) else c(pa$effective_correlation_lower, pa$effective_correlation_upper)
  r <- sp$effective_correlation
  if (length(r) < 3) stop("Fewer than three sites with two complete pairs in every condition")
  med <- stats::median(r)
  # sampling spread with a fixed internal seed; the global random stream is restored
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (had) old <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit(if (had) assign(".Random.seed", old, envir = globalenv()) else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv()))
  set.seed(20261210)
  nu <- rep(sp$residual_df, each = n_sim); k <- rep(sp$var_ratio, each = n_sim)
  samp <- numeric(length(nu))
  for (v in unique(nu)) {
    i <- which(nu == v); n <- length(i)
    rho <- pmax(pmin(med * (1 + k[i]) / (2 * sqrt(k[i])), 0.999), -0.999)   # correlation giving r = median at variance ratio k
    u <- matrix(stats::rnorm(n * v), n); w <- rho * u + sqrt(1 - rho^2) * matrix(stats::rnorm(n * v), n)
    s <- sqrt(k[i]) * u
    samp[i] <- 2 * rowSums(s * w) / (rowSums(s^2) + rowSums(w^2))
  }
  sd_obs <- stats::sd(r); sd_samp <- stats::sd(samp); sd_true <- sqrt(max(sd_obs^2 - sd_samp^2, 0))
  share <- function(z, upper) if (!is.finite(z)) NA_real_ else if (sd_true > 0) { p <- stats::pnorm((z - med) / sd_true); if (upper) 1 - p else p } else as.numeric(if (upper) med > z else med < z)
  summ <- data.frame(sites = length(r), median = med, median_lower = ci[1], median_upper = ci[2], q25 = unname(stats::quantile(r, 0.25)), q75 = unname(stats::quantile(r, 0.75)),
                     sd_estimates = sd_obs, sd_sampling = sd_samp, sd_true = sd_true, threshold = thr, threshold_corrected_df = thr_c,
                     share_above_threshold = share(thr, TRUE), share_below_zero = share(0, FALSE),
                     observed_share_above_threshold = if (is.finite(thr)) mean(r > thr) else NA_real_, observed_share_below_zero = mean(r < 0))
  list(summary = summ, sites = sp, sampling = samp)
}

# Sites used by dpu_diagnostics(): at least two complete site-protein pairs in every condition and two residual degrees of freedom.
diagnostic_sites <- function(x) {
  sp <- site_protein_correlation(x, min_df = 2)
  S <- x$ptm$intensity; P <- x$ptm$protein_intensity[, colnames(S), drop = FALSE]
  ok <- !is.na(S) & !is.na(P); cond <- as.character(groups_of(x, "ptm"))
  per <- vapply(unique(cond), function(g) rowSums(ok[, cond == g, drop = FALSE]), numeric(nrow(S)))
  if (is.null(dim(per))) per <- matrix(per, nrow = nrow(S))
  pmin_cond <- stats::setNames(apply(per, 1, min), rownames(S))
  sp$pairs_min_condition <- unname(pmin_cond[sp$feature_id])
  sp[sp$pairs_min_condition >= 2, , drop = FALSE]
}

# Interval of the median effective correlation of a dataset. The proteins are resampled with replacement and the sites of a
# protein are kept together, since they share its values. The internal seed is fixed and the user's random stream is restored.
median_r_interval <- function(sp, n_boot = 500, level = 0.95) {
  r <- sp$effective_correlation; prot <- as.character(sp$protein)
  keep <- is.finite(r); r <- r[keep]; prot <- prot[keep]
  if (length(r) < 10) return(c(NA_real_, NA_real_))
  alone <- is.na(prot) | !nzchar(prot); prot[alone] <- paste0("site without protein ", which(alone))
  idx <- split(seq_along(r), prot); m <- length(idx)
  if (m < 10) return(c(NA_real_, NA_real_))
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (had) old <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit(if (had) assign(".Random.seed", old, envir = globalenv()) else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv()))
  set.seed(20261214)
  b <- vapply(seq_len(n_boot), function(i) stats::median(r[unlist(idx[sample.int(m, m, replace = TRUE)], use.names = FALSE)]), numeric(1))
  unname(stats::quantile(b, c((1 - level) / 2, 1 - (1 - level) / 2)))
}
