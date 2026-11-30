test_that("usage_summary flags protein change, pairs and single-mixture sites", {
  sim <- simulate_ptm_features(n_rep = 3, n_proteins = 300, n_sites = 200, seed = 1)
  x <- match_ptm_to_protein(filter_min_observed(sim_to_experiment(sim), min_n = 2), "id")
  ctr <- make_contrasts(x)
  res <- method_limma(x, ctr, analyses = c("ptm_DPA", "ptm_DPU"), pi0_method = "bh")
  s <- usage_summary(x, res, ctr)
  expect_named(s, c("sites", "proteins", "counts"))
  dpu <- res[res$analysis == "ptm_DPU" & !is.na(res$adj_pvalue), ]
  expect_equal(nrow(s$sites), nrow(dpu))
  expect_equal(s$counts$sites_significant, sum(dpu$adj_pvalue < 0.05))
  expect_equal(sum(s$proteins$n_sites_tested), nrow(dpu))
  expect_true(all(is.na(s$sites$single_mixture)))
  expect_true(all(s$sites$n_pairs_group1 >= 2 & s$sites$n_pairs_group2 >= 2))
  # the protein change agrees with the one recovered by usage_beta_check()
  b <- usage_beta_check(x, ctr, pi0_method = "bh")
  m <- merge(s$sites, b, by = c("feature_id", "contrast"))
  expect_equal(m$protein_log2FC.x, m$protein_log2FC.y, tolerance = 1e-8)
  # two mixtures: sites missing in one mixture are flagged
  x2 <- x; mix <- rep(c("m1", "m2", "m1"), length.out = ncol(x2$ptm$intensity))
  x2$annotation$ptm$mixture <- x2$annotation$protein$mixture <- mix
  x2$ptm$intensity[1:20, mix == "m2"] <- NA
  r2 <- suppressWarnings(method_limma(x2, ctr, analyses = "ptm_DPU", pi0_method = "bh"))
  s2 <- usage_summary(x2, r2, ctr)
  expect_true(all(s2$sites$single_mixture[s2$sites$feature_id %in% rownames(x2$ptm$intensity)[1:20]]))
  expect_equal(s2$counts$tested_single_mixture, sum(s2$sites$single_mixture))
  expect_equal(s2$counts$significant_replicated_mixtures + s2$counts$significant_single_mixture, s2$counts$sites_significant)
  rep_sites <- !s2$sites$single_mixture
  expect_equal(s2$counts$significant_replicated_readjusted,
               sum(p.adjust(r2$pvalue[!is.na(r2$adj_pvalue)][rep_sites], "BH") < 0.05))
  expect_false(".p" %in% names(s2$sites))
  expect_equal(nrow(usage_summary(x, res[res$analysis == "ptm_DPA", ], ctr)$sites), 0)
})
