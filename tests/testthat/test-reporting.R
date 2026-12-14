test_that("centring_sensitivity() equals a direct analysis with the other centering", {
  sim <- simulate_ptm_features(n_rep = 3, n_proteins = 300, n_sites = 250, seed = 1, loading_sd = 0.3)
  x0 <- filter_min_observed(sim_to_experiment(sim), min_n = 2)
  x <- match_ptm_to_protein(normalise(x0), "id"); ctr <- make_contrasts(x)
  expect_equal(x$centring$ptm$method, "global_median"); expect_equal(x$centring$ptm$other, "median")
  cs <- centring_sensitivity(x, ctr, pi0_method = "bh")
  y <- match_ptm_to_protein(normalise(x0, method = "median"), "id")
  r <- method_limma(y, ctr, analyses = "ptm_DPU", pi0_method = "bh"); r <- r[r$analysis == "ptm_DPU" & !is.na(r$adj_pvalue), ]
  m <- match(cs$sites$feature_id, r$feature_id)
  expect_equal(cs$sites$usage_log2FC_other, r$log2FC[m], tolerance = 1e-10)
  expect_equal(cs$sites$adj_pvalue_other, r$adj_pvalue[m], tolerance = 1e-10)
  expect_equal(cs$summary$significant_both, sum(cs$sites$robust_to_centring))
  expect_true(cs$summary$significant_both <= min(cs$summary$significant, cs$summary$significant_other))
  # and back: from per-condition to global centering
  back <- centring_sensitivity(y, ctr, pi0_method = "bh")
  expect_equal(back$sites$usage_log2FC_other, cs$sites$usage_log2FC, tolerance = 1e-10)
  expect_error(centring_sensitivity(match_ptm_to_protein(x0, "id"), ctr), "normalise")
})

test_that("normalisation_diagnostics() returns a suggestion", {
  sim <- simulate_ptm_features(n_rep = 3, n_proteins = 300, n_sites = 250, seed = 1)
  d <- normalisation_diagnostics(sim_to_experiment(sim))
  expect_named(d, c("table", "suggestion", "case", "message"))
  expect_true(d$suggestion %in% c("global_median", "median"))
})

test_that("usage_summary() flags tests with few pairs and gives a protein-level screening test", {
  sim <- simulate_ptm_features(n_rep = 3, n_proteins = 300, n_sites = 400, seed = 2, site_clustering = 0.06)
  x <- match_ptm_to_protein(filter_min_observed(sim_to_experiment(sim), min_n = 2), "id"); ctr <- make_contrasts(x)
  res <- method_limma(x, ctr, analyses = "ptm_DPU", pi0_method = "bh")
  s <- usage_summary(x, res, ctr)
  expect_true(all(c("few_pairs") %in% names(s$sites)))
  expect_identical(s$sites$few_pairs, pmin(s$sites$n_pairs_group1, s$sites$n_pairs_group2) < 3)
  expect_true(all(c("simes_pvalue", "protein_adj_pvalue") %in% names(s$proteins)))
  # Simes p-value of one protein, by hand
  k <- which.max(s$proteins$n_sites_tested); pr <- s$proteins$matched_protein[k]
  r <- res[res$analysis == "ptm_DPU" & !is.na(res$adj_pvalue), ]
  p <- sort(r$pvalue[x$ptm$meta$matched_protein[match(r$feature_id, x$ptm$meta$feature_id)] == pr])
  expect_gt(length(p), 1)
  expect_equal(s$proteins$simes_pvalue[k], min(length(p) * p / seq_along(p)))
  expect_equal(s$proteins$protein_adj_pvalue, stats::p.adjust(s$proteins$simes_pvalue, "BH"))
  # a protein with one site: its Simes p-value is the p-value of the site
  one <- which(s$proteins$n_sites_tested == 1)[1]
  expect_equal(s$proteins$simes_pvalue[one], r$pvalue[x$ptm$meta$matched_protein[match(r$feature_id, x$ptm$meta$feature_id)] == s$proteins$matched_protein[one]])
  expect_equal(s$counts$proteins_tested, nrow(s$proteins))
  expect_equal(s$counts$proteins_significant, sum(s$proteins$protein_adj_pvalue < 0.05))
  expect_equal(s$counts$significant_few_pairs, sum(s$sites$significant & s$sites$few_pairs))
})

test_that("site_clustering accepts protein weights and leaves the default simulation unchanged", {
  w <- c(rep(0, 250), rep(1, 40), rep(20, 10))
  sim <- simulate_ptm_features(n_rep = 3, n_proteins = 300, n_sites = 200, seed = 1, site_clustering = w)
  tab <- table(sim$truth$protein)
  expect_true(all(names(tab) %in% sprintf("PROT%04d", 251:300)))
  expect_gt(max(tab), 5)
  a <- simulate_ptm_features(n_rep = 3, n_proteins = 300, n_sites = 200, seed = 1)
  b <- simulate_ptm_features(n_rep = 3, n_proteins = 300, n_sites = 200, seed = 1, site_clustering = 0)
  expect_identical(a$ptm_features, b$ptm_features)
})

test_that("the Methods draft states the adjustment that was used and the unit of inference", {
  sim <- simulate_ptm_features(n_rep = 3, n_proteins = 200, n_sites = 150, seed = 1)
  x <- match_ptm_to_protein(normalise(filter_min_observed(sim_to_experiment(sim), min_n = 2)), "id")
  mp <- methods_paragraph(x, pi0_method = "bh")
  expect_match(mp, "adjusted with the Benjamini-Hochberg procedure", fixed = TRUE)
  expect_match(mp, "applies to the sites of each contrast", fixed = TRUE)
  expect_false(grepl("adaptive", mp))
})

test_that("the workbook carries the pairing diagnostic and what each analysis does with the data", {
  mu <- method_data_usage(c("limma", "msstatsptm", "msqrob2ptm"))
  expect_equal(mu$method, c("limma", "msstatsptm", "msqrob2ptm"))
  expect_match(mu$values_used[1], "complete pairs"); expect_match(mu$estimate[3], "robust regression")
  expect_match(method_data_usage("limma", "none", complete_pairs = FALSE)$values_used, "every observed")
  expect_match(method_data_usage("limma", imputed = TRUE)$values_used, "imputed")
  expect_null(method_data_usage("other"))
  sim <- simulate_ptm_features(n_rep = 3, n_proteins = 300, n_sites = 250, seed = 1)
  x <- match_ptm_to_protein(normalise(filter_min_observed(sim_to_experiment(sim), min_n = 2)), "id")
  pa <- pairing_advice(x); expect_equal(pa$p_value_cutoff, 0.001); expect_equal(pairing_advice(x, alpha = 0.01)$p_value_cutoff, 0.01)
  res <- suppressMessages(method_limma(x, make_contrasts(x), pi0_method = "bh"))
  f <- tempfile(fileext = ".xlsx"); write_results_xlsx(x, res, f)
  sh <- openxlsx::getSheetNames(f); expect_true(all(c("pairing_advice", "method_data_usage") %in% sh))
  p <- openxlsx::read.xlsx(f, "pairing_advice"); expect_equal(p$p_value_cutoff, 0.001); expect_equal(p$pairing_threshold, pa$pairing_threshold)
  cd <- openxlsx::read.xlsx(f, "column_descriptions")
  expect_true(all(nzchar(cd$description[cd$sheet %in% c("pairing_advice", "method_data_usage")])))
  rd <- openxlsx::read.xlsx(f, "README"); expect_match(rd$description[rd$sheet == "How to read the usage (DPU) results"], "Definitions: usage log2FC")
})
