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
#' The user chooses none of these inputs. They are read from the data by [dpu_diagnostics()]: \eqn{r} is the
#' median of the per-site estimates, \eqn{\nu} the median residual degrees of freedom of the per-site model
#' over the tested sites, and \eqn{d_0} the prior degrees of freedom that `limma::squeezeVar()` estimates from
#' the residual variances of the within-sample differences of all these sites (`prior_df_per_site`). A large
#' \eqn{d_0} means that the sites have similar variances, so that moderation is strong and the threshold low.
#' An infinite estimate gives a threshold of 0. Only `alpha` is set by the user (0.001 by default).
#'
#' The threshold is indicative: it compares the two models on complete pairs, at one p-value level.
#' The first threshold is also an upper bound of what pairing costs, which is why a second threshold is given. An unpaired model that pools the site and protein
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
#' quantities; the threshold tells what it costs or gains in significant sites.
#'
#' The advice follows the suggestions of the article. The two thresholds described below define three situations.
#' Above the first threshold, pairing gains power (`pairing = "gains power"`). Between the two thresholds, pairing
#' is no longer expected to cost power once the degrees of freedom of the unpaired model are corrected
#' (`"neutral"`). Below both, pairing costs power (`"costs power"`). A median within 0.05 of the first threshold is
#' also reported as `"neutral"`, unless it lies below the second threshold. A median within 0.05 of the second
#' threshold is noted as uncertain in its place, without changing the suggestion, and a median within 0.05 of zero
#' is noted as possibly reflecting sites that follow only part of the variation of their protein (see
#' [usage_beta_check()]). The per-site model is suggested in the
#' first two situations. Below both
#' thresholds with four or more complete pairs per condition, it states the trade-off: the per-site model when
#' the nominal level must describe the error rate (calibration first), against the per-site model at a higher
#' nominal FDR or the unpaired model with degrees of freedom corrected for each site (`blocking = "none_corrected"`
#' of [method_limma()]), which found a few more true changes in the simulations of the article (sensitivity first). Below both thresholds with three complete pairs,
#' it states the same trade-off, suggests presenting the significant sites of the corrected unpaired model as
#' candidates to validate, and suggests a fourth replicate for a planned experiment. The text states the p-value cutoff at
#' which the threshold is computed and the medians of the complete pairs and of the residual degrees of freedom on
#' which it rests.
#'
#' The median of the effective correlation is an estimate. Its 95 % interval is obtained by resampling the
#' proteins with replacement (500 draws, the sites of a protein being kept together, with a fixed internal seed
#' that leaves the user's random stream unchanged). It is returned in `effective_correlation_lower` and
#' `effective_correlation_upper`, and quoted in the advice. It is not available when only `diagnostics` is given.
#'
#' The threshold of the article (Eq. 10) credits the unpaired model with twice the residual degrees of
#' freedom of the per-site model, which holds when a site and its protein have the same variance. When
#' they differ, a pooled variance has fewer degrees of freedom (Eq. 11), and the threshold is lower.
#' `pairing_threshold_corrected_df` is the threshold computed with these degrees of freedom at the
#' median variance ratio of the dataset: it compares the per-site model with an unpaired test whose
#' degrees of freedom are corrected. Between the two thresholds, the unpaired model is expected to report
#' more sites than the per-site model mainly because it overstates its degrees of freedom.
#'
#' @param x a `ptm_experiment` after [match_ptm_to_protein()].
#' @param diagnostics the output of [dpu_diagnostics()] for `x` (computed when missing).
#' @param alpha p-value threshold at which the two critical values are compared; with thousands of
#'   sites, the Benjamini-Hochberg procedure at 5 % typically accepts p-values between 0.01 and 0.001.
#' @return a one-row data frame: `effective_correlation`, `effective_correlation_lower` and
#'   `effective_correlation_upper` (95 % interval of this median), `pairing_threshold`,
#'   `pairing_threshold_corrected_df`, `p_value_cutoff` (the value of
#'   `alpha` at which the threshold is computed), `unpaired_variance_ratio`
#'   (\eqn{1/(1 - r)}, the factor by which a model without pairing misstates the variance),
#'   `variance_ratio` (median ratio of the site to the protein residual variance), `unpaired_df_overstatement`
#'   (\eqn{2 (1 + k^2)/(1 + k)^2}, 1 when site and protein vary alike and up to 2),
#'   `replicates_per_group`, `residual_df`, `prior_df_per_site`, `pairing` (`"gains power"` above the threshold,
#'   `"neutral"` when \eqn{r} is within 0.05 of it or between the two thresholds, `"costs power"` below both, or
#'   `"needed"` when \eqn{r < 0}) and `advice`, a short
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
  thr <- NA_real_; thr_k <- NA_real_
  if (is.finite(nu) && nu >= 1) {
    d0u <- if (is.finite(d0)) d0 else 0
    tq <- function(m) if (is.finite(m)) stats::qt(1 - alpha / 2, m) else stats::qnorm(1 - alpha / 2)
    thr <- if (is.infinite(d0)) 0 else 1 - (tq(d0u + 2 * nu) / tq(d0u + nu))^2
    # the same threshold when the unpaired model is given the degrees of freedom that its pooled variance has at this variance
    # ratio (Eq. 11 of the article) instead of 2 nu: the threshold against an unpaired test with corrected degrees of freedom
    thr_k <- if (is.infinite(d0)) 0 else if (is.finite(k) && k > 0) 1 - (tq(d0u + nu * (1 + k)^2 / (1 + k^2)) / tq(d0u + nu))^2 else NA_real_
  }
  # the corrected threshold, when it is distinct, is needed before the state can be set
  thr_c <- if (is.finite(thr_k) && is.finite(thr) && thr - thr_k >= 0.005) thr_k else NA_real_
  # gains power: above r* (more than 0.05); neutral: within 0.05 of r*, or between r*c and r*; costs power: below both
  state <- if (!is.finite(r) || !is.finite(thr)) NA_character_ else if (r < 0) "needed" else if (r >= thr + 0.05) "gains power" else
    if (r >= thr - 0.05 && (!is.finite(thr_c) || r >= thr_c)) "neutral" else if (is.finite(thr_c) && r >= thr_c) "neutral" else if (r > thr) "gains power" else "costs power"
  over <- if (is.finite(k)) 2 * (1 + k^2) / (1 + k)^2 else NA_real_          # claimed 2 nu over the Satterthwaite nu (1 + k)^2 / (1 + k^2)
  # 95 % interval of the median effective correlation (proteins resampled); needs the data
  ci <- if (is.null(x)) c(NA_real_, NA_real_) else tryCatch(median_r_interval(diagnostic_sites(x)), error = function(e) c(NA_real_, NA_real_))
  ci_txt <- if (all(is.finite(ci))) sprintf(" (95 %% interval of this median, by resampling proteins: %.2f to %.2f)", ci[1], ci[2]) else ""
  fmt <- function(v) format(round(v, 1), nsmall = 0, trim = TRUE)
  two <- is.finite(thr_c)                                                    # two distinct thresholds
  head <- sprintf("the median within-sample correlation is %.2f, the site variance %.1f times the protein's and the median effective correlation r = %.2f%s. With a median of %s complete pairs per condition (median of %s residual degrees of freedom for the per-site model, %s prior degrees of freedom) and a p-value cutoff of %s, pairing is expected to gain power over an unpaired model when r exceeds about %.2f%s",
                  rho, k, r, ci_txt, fmt(n), fmt(nu), if (is.finite(d0) && d0 <= 1000) fmt(d0) else "more than 1000", format(alpha, scientific = FALSE), thr,
                  if (two) sprintf(", and about %.2f against an unpaired test whose degrees of freedom are corrected for this variance ratio. These two thresholds are planning heuristics.", thr_k) else ". This threshold is a planning heuristic.")
  near <- is.finite(r) && abs(r - thr) < 0.05
  below <- if (two) "below both thresholds" else "below this threshold"; first <- if (two) "the first threshold" else "this threshold"
  dfs <- if (is.finite(over)) sprintf(" With one pooled variance, the unpaired model counts %.1f times the degrees of freedom that it has at this variance ratio.", over) else ""
  corrected <- "The unpaired model with degrees of freedom corrected for each site (blocking = \"none_corrected\")"
  tail <- if (is.na(state)) "" else switch(state,
    "gains power" = paste0(" Here r is above ", first, ": use the per-site model. In our simulations it kept its nominal error rate and pairing gained power over an unpaired model."),
    "neutral" = if (near) paste0(" Here r is within 0.05 of ", first, ": pairing is expected to change power little. Use the per-site model, which kept its nominal error rate in our simulations.") else
      " Here r is below the first threshold and above the second: once the degrees of freedom of the unpaired model are corrected, pairing is no longer expected to cost power. Use the per-site model. The additional significant sites of an unpaired model are then expected to come mainly from the degrees of freedom that it overstates.",
    "costs power" = if (n < 3)
      paste0(" Here r is ", below, ", with fewer than three complete pairs per condition: in our simulations no analysis combined useful power with an error rate near its nominal level. Use the per-site model and present its significant sites as candidates to validate.") else if (n >= 4)
      paste0(" Here r is ", below, ", with four or more complete pairs per condition: pairing costs power, and the choice is a trade-off between calibration and power. Calibration first: use the per-site model if the nominal FDR must describe the error rate. In our simulations it kept a mean false discovery proportion near its nominal level from four replicates on. Sensitivity first: the per-site model at a higher nominal FDR, reported as such, is the simplest option: in our simulations with the variances of real datasets, at the same observed error rate, it found about as many true changes as the unpaired analyses, and its observed error rate followed its nominal level. ", corrected, " is another: it found a few more true changes, with a mean false discovery proportion that exceeded the nominal level in some simulations.", dfs, " Fix the analysis and its level before looking at the results.") else
      paste0(" Here r is ", below, ", with three complete pairs per condition: pairing costs power, and the choice is a trade-off. Calibration first: use the per-site model. In our simulations with the variances of real datasets it kept a mean false discovery proportion near its nominal level with three replicates, but it detected few sites when the sites were much noisier than their proteins. Sensitivity first: the per-site model at a higher nominal FDR, reported as such, is the simplest option: in our simulations with the variances of real datasets, at the same observed error rate, it found about as many true changes as the unpaired analyses, and its observed error rate followed its nominal level. ", corrected, " is another: it found a few more true changes, with a mean false discovery proportion of up to 0.06 to 0.08 for a nominal level of 0.05, so present its significant sites as candidates to validate. For a planned experiment, a fourth replicate raises the power of every analysis.", dfs),
    "needed" = " Here r is negative: an analysis without pairing would understate the variance. Use the per-site model.")
  # notes that do not change the suggested analysis: a median close to the second threshold, and a median close to zero
  near_c <- two && is.finite(r) && !near && abs(r - thr_k) < 0.05 && !is.na(state) && state %in% c("neutral", "costs power")
  if (near_c) tail <- paste0(tail, " The median lies within 0.05 of the second threshold: its place relative to that threshold is uncertain, and the per-site model and the corrected unpaired test are expected to differ little in power.")
  if (is.finite(r) && abs(r) < 0.05 && !is.na(state)) tail <- paste0(tail, " A median near zero can also mean that sites follow only part of the variation of their protein from sample to sample. The usage test assumes that a site follows its protein one to one: usage_beta_check() shows which significant sites depend on this assumption.")
  data.frame(effective_correlation = r, effective_correlation_lower = ci[1], effective_correlation_upper = ci[2], pairing_threshold = thr, pairing_threshold_corrected_df = thr_k, p_value_cutoff = alpha, unpaired_variance_ratio = 1 / (1 - r),
             variance_ratio = k, unpaired_df_overstatement = over,
             replicates_per_group = n, residual_df = nu, prior_df_per_site = d0, pairing = state,
             advice = if (is.finite(r) && is.finite(thr)) paste0("Pairing: ", head, tail) else "Pairing: the diagnostics could not be computed for this design.",
             stringsAsFactors = FALSE)
}
