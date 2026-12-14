test_that("ambiguous parent proteins are excluded from the usage test by default", {
  x <- simulate_experiment()
  x$ptm$meta$protein_ids[1] <- "P1;P2"      # matches two quantified protein groups
  y <- match_ptm_to_protein(x, "id")
  expect_equal(nrow(y$ptm$intensity), 30)                        # kept for DPA
  expect_equal(y$ptm$meta$n_matched_protein[1], 2L)
  expect_true(all(is.na(y$ptm$protein_intensity[1, ])))          # no parent protein, so no DPU test
  expect_equal(y$ptm$meta$matched_protein[1], "")
  expect_false(all(is.na(y$ptm$protein_intensity[3, ])))         # unambiguous sites unchanged
  expect_match(tail(y$log, 1), "1 of them to several quantified proteins \\(excluded from the usage test\\)")
  expect_silent(match_ptm_to_protein(x, "id", shared = "first"))
})

test_that("the protein-coefficient check reports which calls depend on the unit coefficient", {
  sim <- simulate_ptm_features(n_rep = 3, n_proteins = 300, n_sites = 200, seed = 3)
  x <- match_ptm_to_protein(filter_min_observed(sim_to_experiment(sim), min_n = 2), "id")
  b <- usage_beta_check(x, make_contrasts(x), pi0_method = "bh")
  expect_true(all(c("called", "called_beta_0.8", "called_beta_1.2", "robust_to_beta", "protein_log2FC") %in% names(b)))
  expect_true(all(b$robust_to_beta <= b$called))
})
