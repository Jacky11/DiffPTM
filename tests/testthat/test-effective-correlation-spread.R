test_that("effective_correlation_spread describes the spread of the per-site effective correlation", {
  sim <- simulate_ptm_features(n_rep = 4, n_proteins = 300, n_sites = 200, seed = 3, rho = 0.5)
  x <- match_ptm_to_protein(sim_to_experiment(sim), "id")
  set.seed(99); before <- stats::runif(1); set.seed(99)
  sp <- effective_correlation_spread(x)
  expect_equal(stats::runif(1), before)                       # the user's random stream is unchanged
  s <- sp$summary
  expect_equal(nrow(s), 1)
  expect_true(all(sp$sites$pairs_min_condition >= 2))
  expect_equal(s$sites, nrow(sp$sites))
  expect_equal(s$median, stats::median(sp$sites$effective_correlation))
  expect_equal(s$median, pairing_advice(x)$effective_correlation, tolerance = 1e-8)
  expect_true(s$q25 <= s$median && s$median <= s$q75)
  expect_true(s$median_lower <= s$median && s$median <= s$median_upper && s$median_upper - s$median_lower < 0.3)
  expect_true(s$threshold_corrected_df <= s$threshold + 1e-12)
  expect_true(s$sd_true <= s$sd_estimates)
  expect_true(s$share_above_threshold >= 0 && s$share_above_threshold <= 1)
  expect_true(s$share_below_zero >= 0 && s$share_below_zero <= 1)
  expect_gt(s$median, 0.2)                                    # rho = 0.5 with equal variances gives a positive r
})

test_that("plot_effective_correlation returns a ggplot", {
  sim <- simulate_ptm_features(n_rep = 3, n_proteins = 200, n_sites = 150, seed = 4)
  x <- match_ptm_to_protein(sim_to_experiment(sim), "id")
  expect_s3_class(plot_effective_correlation(x), "ggplot")
})
