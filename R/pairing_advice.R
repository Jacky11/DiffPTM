#' Does pairing gain or cost power in this dataset?
#'
#' Pairing each site with its own protein removes the variation that the two share, but halves the
#' residual degrees of freedom. From the output of [dpu_diagnostics()], this function computes the two
#' quantities that decide which effect dominates, and words the consequence:
#'
#' * the *effective correlation* of the dataset: the median over sites of the per-site estimates
#'   \eqn{2 s_{SP}/(s_S^2 + s_P^2)} (`effective_correlation_median` of [dpu_diagnostics()]); for a site,
#'   \eqn{r = \rho\, 2\sqrt{k}/(1 + k)}, with \eqn{\rho} the within-sample correlation and \eqn{k} the ratio of
#'   the site to the protein residual variance. The
#'   squared standard error of a model without pairing is too large by the factor \eqn{1/(1 - r)} when
#'   \eqn{r > 0}, and too small when \eqn{r < 0};
#' * the *pairing threshold* \eqn{r^* = 1 - (t_{d_0 + 2\nu} / t_{d_0 + \nu})^2}, where \eqn{t_m} is the
#'   two-sided critical value at level `alpha` with \eqn{m} degrees of freedom, \eqn{\nu} the residual
#'   degrees of freedom of the per-site paired model (\eqn{2n - 2} for two conditions of \eqn{n} complete
#'   pairs; `residual_df` of [dpu_diagnostics()]) and \eqn{d_0} the prior degrees of freedom of the moderated
#'   variances. An unpaired model has twice these residual degrees of freedom. Pairing gains power over an
#'   unpaired model when \eqn{r > r^*}.
#'
#' The threshold is indicative: it compares the two models on complete pairs, at one p-value level.
#' It is also an upper bound of what pairing costs. An unpaired model that pools the site and protein
#' residuals into one variance is credited with \eqn{2\nu} degrees of freedom, which is right only when
#' the site and its protein have the same variance. When their ratio is \eqn{k}, the pooled variance has
#' about \eqn{\nu (1 + k)^2/(1 + k^2)} degrees of freedom (Satterthwaite), fewer than \eqn{2\nu}, and the
#' p-values of the unpaired model are too small. The paired test on the within-sample differences does not
#' depend on the correlation or on the variance ratio (without moderation, it is the paired t test). `unpaired_df_overstatement` gives the factor by which
#' the unpaired model overstates its degrees of freedom at the median variance ratio of the dataset.
#'
#' The function describes the design; it does not change the model that is fitted, and it is not a
#' model-selection rule: a form chosen on the data that are then tested makes the error rate conditional
#' on that choice. The per-site paired model is the analysis whose error rate does not depend on these
#' quantities; the threshold tells what it costs or gains in sites called. When \eqn{r} is below the
#' threshold with three or four complete pairs per condition, the advice states the two options of the
#' article: the per-site model when the error rate must be the one announced, or the unpaired model on
#' complete pairs when sensitivity comes first, at a stricter nominal level because its actual error rate
#' was about twice its nominal FDR in the simulations and in comparisons without expected change.
#'
#' @param x a `ptm_experiment` after [match_ptm_to_protein()].
#' @param diagnostics the output of [dpu_diagnostics()] for `x` (computed when missing).
#' @param alpha p-value threshold at which the two critical values are compared; with thousands of
#'   sites, the Benjamini-Hochberg procedure at 5 % typically accepts p-values between 0.01 and 0.001.
#' @return a one-row data frame: `effective_correlation`, `pairing_threshold`, `unpaired_variance_ratio`
#'   (\eqn{1/(1 - r)}, the factor by which a model without pairing misstates the variance),
#'   `variance_ratio` (median ratio of the site to the protein residual variance), `unpaired_df_overstatement`
#'   (\eqn{2 (1 + k^2)/(1 + k)^2}, 1 when site and protein vary alike and up to 2),
#'   `replicates_per_group`, `residual_df`, `prior_df_per_site`, `pairing` (`"gains power"`, `"costs power"`, `"neutral"`
#'   when \eqn{r} is within 0.05 of the threshold, or `"needed"` when \eqn{r < 0}) and `advice`, a short
#'   text for the report.
#' @examples
#' sim <- simulate_ptm_features(n_rep = 3, n_proteins = 300, n_sites = 200, seed = 1)
#' x <- match_ptm_to_protein(filter_min_observed(sim_to_experiment(sim), min_n = 2), "id")
#' pairing_advice(x)
#' @seealso [dpu_diagnostics()], [method_limma()]
#' @export
pairing_advice <- function(x, diagnostics = NULL, alpha = 0.001) {
  d <- if (is.null(diagnostics)) dpu_diagnostics(x) else diagnostics
  rho <- d$rho_obs_median; k <- exp(d$log_var_ratio_median)
  n <- d$replicates_per_group; d0 <- d$prior_df_per_site
  # residual degrees of freedom of the per-site model: from the diagnostics, or 2n - 2 (two conditions of n pairs)
  nu <- if (!is.null(d$residual_df) && is.finite(d$residual_df)) d$residual_df else 2 * n - 2
  # dataset-level effective correlation: the median of the per-site estimates when the diagnostics provide it (median-unbiased
  # at any number of replicates); otherwise from the median correlation and the median variance ratio
  r <- if (!is.null(d$effective_correlation_median) && is.finite(d$effective_correlation_median)) d$effective_correlation_median else rho * 2 * sqrt(k) / (1 + k)
  thr <- NA_real_
  if (is.finite(nu) && nu >= 1) {
    d0u <- if (is.finite(d0)) d0 else 0
    tq <- function(m) if (is.finite(m)) stats::qt(1 - alpha / 2, m) else stats::qnorm(1 - alpha / 2)
    thr <- if (is.infinite(d0)) 0 else 1 - (tq(d0u + 2 * nu) / tq(d0u + nu))^2
  }
  state <- if (!is.finite(r) || !is.finite(thr)) NA_character_ else if (r < 0) "needed" else if (abs(r - thr) < 0.05) "neutral" else if (r > thr) "gains power" else "costs power"
  over <- if (is.finite(k)) 2 * (1 + k^2) / (1 + k)^2 else NA_real_          # claimed 2 nu over the Satterthwaite nu (1 + k)^2 / (1 + k^2)
  head <- sprintf("the median within-sample correlation is %.2f, the site variance %.1f times the protein's and the median effective correlation r = %.2f; with %g residual degrees of freedom (%g complete pairs per condition), pairing gains power over an unpaired model when r exceeds about %.2f.",
                  rho, k, r, nu, n, thr)
  tail <- if (is.na(state)) "" else switch(state,
    "gains power" = " Pairing is expected to gain power here: in our simulations the per-site model kept its nominal error rate and found more sites than an unpaired model.",
    "neutral" = " Here r is close to this threshold: pairing is expected to change power little, and the per-site model kept its nominal error rate in our simulations.",
    "costs power" = if (n < 3) " Here the per-site model is expected to call fewer sites than an unpaired model, and with fewer than three replicates no model form combined useful power with an error rate near its nominal level in our simulations: treat the results as exploratory." else if (n >= 5)
      " Here the per-site model is expected to call somewhat fewer sites than an unpaired model at the same nominal FDR. With five or more complete pairs per condition, the analyses called similar numbers of sites at the same actual error rate in our simulations, and the per-site model kept its nominal error rate: it remains the suggested analysis." else
      sprintf(" Here the per-site model is expected to call fewer sites than an unpaired model, and the choice depends on the aim. If the error rate must be the one announced, keep the per-site model: its variance estimate does not depend on the correlation or on the variance ratio (add replicates, or raise its FDR level in the analysis plan). If sensitivity comes first, the unpaired model on complete pairs finds more sites, but with one pooled variance it counts %.1f times the degrees of freedom that it has at this variance ratio: in our simulations and in comparisons without expected change its actual error rate was about twice its nominal FDR, so call at a stricter level (2 %% for 5 %%) or report it as such. Fix the analysis and its level before looking at the results.", over),
    "needed" = " The correlation is negative: a model without pairing would understate the variance.")
  data.frame(effective_correlation = r, pairing_threshold = thr, unpaired_variance_ratio = 1 / (1 - r),
             variance_ratio = k, unpaired_df_overstatement = over,
             replicates_per_group = n, residual_df = nu, prior_df_per_site = d0, pairing = state,
             advice = if (is.finite(r) && is.finite(thr)) paste0("Pairing: ", head, tail) else "Pairing: the diagnostics could not be computed for this design.",
             stringsAsFactors = FALSE)
}
