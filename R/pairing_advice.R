#' Does pairing gain or cost power in this dataset?
#'
#' Pairing each site with its own protein removes the variation that the two share, but halves the
#' residual degrees of freedom. From the output of [dpu_diagnostics()], this function computes the two
#' quantities that decide which effect dominates, and words the consequence:
#'
#' * the *effective correlation* \eqn{r = \rho\, 2\sqrt{k}/(1 + k)}, from the median within-sample
#'   correlation \eqn{\rho} and the median ratio \eqn{k} of the site to the protein residual variance. The
#'   squared standard error of a model without pairing is too large by the factor \eqn{1/(1 - r)} when
#'   \eqn{r > 0}, and too small when \eqn{r < 0};
#' * the *pairing threshold* \eqn{r^* = 1 - (t_{d_0 + 4n - 4} / t_{d_0 + 2n - 2})^2}, where \eqn{t_\nu} is the
#'   two-sided critical value at level `alpha` with \eqn{\nu} degrees of freedom, \eqn{n} the number of
#'   complete pairs per condition and \eqn{d_0} the prior degrees of freedom of the moderated variances.
#'   Pairing gains power over an unpaired model when \eqn{r > r^*}.
#'
#' The threshold is written for a comparison of two conditions without mixture effect and is indicative.
#' The function describes the design; it does not change the model that is fitted, and it is not a
#' model-selection rule: a form chosen on the data that are then tested makes the error rate conditional
#' on that choice.
#'
#' @param x a `ptm_experiment` after [match_ptm_to_protein()].
#' @param diagnostics the output of [dpu_diagnostics()] for `x` (computed when missing).
#' @param alpha p-value threshold at which the two critical values are compared; with thousands of
#'   sites, the Benjamini-Hochberg procedure at 5 % typically accepts p-values between 0.01 and 0.001.
#' @return a one-row data frame: `effective_correlation`, `pairing_threshold`, `unpaired_variance_ratio`
#'   (\eqn{1/(1 - r)}, the factor by which a model without pairing misstates the variance),
#'   `replicates_per_group`, `prior_df_per_site`, `pairing` (`"gains power"`, `"costs power"`, `"neutral"`
#'   when \eqn{r} is within 0.05 of the threshold, or `"needed"` when \eqn{r < 0}) and `advice`, one
#'   sentence for the report.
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
  r <- rho * 2 * sqrt(k) / (1 + k)
  thr <- NA_real_
  if (is.finite(n) && n >= 2) {
    d0u <- if (is.finite(d0)) d0 else 0
    tq <- function(nu) if (is.finite(nu)) stats::qt(1 - alpha / 2, nu) else stats::qnorm(1 - alpha / 2)
    thr <- if (is.infinite(d0)) 0 else 1 - (tq(d0u + 4 * n - 4) / tq(d0u + 2 * n - 2))^2
  }
  state <- if (!is.finite(r) || !is.finite(thr)) NA_character_ else if (r < 0) "needed" else if (abs(r - thr) < 0.05) "neutral" else if (r > thr) "gains power" else "costs power"
  head <- sprintf("median within-sample correlation %.2f and site variance %.1f times the protein's give an effective correlation r = %.2f; with %g complete pairs per condition, pairing gains power over an unpaired model when r exceeds about %.2f.",
                  rho, k, r, n, thr)
  tail <- if (is.na(state)) "" else switch(state,
    "gains power" = " Pairing is expected to gain power here.",
    "neutral" = " Here r is close to this threshold: pairing is expected to change power little.",
    "costs power" = if (n < 3) " Here the per-site model is expected to call fewer sites than an unpaired model, and with fewer than three replicates no model form combined useful power with an error rate near its nominal level in our simulations: treat the results as exploratory." else
      " Here pairing is expected to cost some power; the per-site model remains the form whose variance estimate does not depend on these quantities.",
    "needed" = " The correlation is negative: a model without pairing would understate the variance.")
  data.frame(effective_correlation = r, pairing_threshold = thr, unpaired_variance_ratio = 1 / (1 - r),
             replicates_per_group = n, prior_df_per_site = d0, pairing = state,
             advice = if (is.finite(r) && is.finite(thr)) paste0("Pairing: ", head, tail) else "Pairing: the diagnostics could not be computed for this design.",
             stringsAsFactors = FALSE)
}
