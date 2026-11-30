# The quick-start listing printed in the article (Results, "DiffPTM: from quantification tables to annotated
# usage results") and in the README, run as it is on the example dataset shipped with the package.
test_that("the quick-start listing of the article runs on the example dataset", {
  ex  <- system.file("extdata", "example", package = "DiffPTM")
  ann <- read_annotation(file.path(ex, "annotation.tsv"))
  x <- new_ptm_experiment(import_protein(file.path(ex, "protein.tsv"), "Generic"),
                          import_ptm(file.path(ex, "ptm.tsv"), "Generic"),
                          annotation = list(protein = ann, ptm = ann)) |>
    filter_min_observed(min_n = 2) |> normalise() |> match_ptm_to_protein("id")
  ctr <- make_contrasts(x)
  res <- suppressMessages(run_methods(x, ctr))             # per-site model by default
  counts <- usage_summary(x, res, ctr)$counts      # calls, flags and protein-level test
  expect_true(all(c("protein_DPA", "ptm_DPA", "ptm_DPU") %in% res$analysis))
  expect_s3_class(counts, "data.frame")
  expect_equal(nrow(counts), nrow(ctr))
  expect_gt(counts$sites_tested[1], 0)
  expect_true(counts$sites_significant[1] <= counts$sites_tested[1])
})

test_that("pairing_advice reproduces the thresholds of the article and words the three cases", {
  d <- data.frame(rho_obs_median = 0.27, log_var_ratio_median = log(2.9), replicates_per_group = 3, prior_df_per_site = 4)
  a <- pairing_advice(NULL, diagnostics = d)
  expect_equal(round(a$effective_correlation, 2), 0.24)        # Atg16l1 medians (Eq. 8 of the article)
  expect_equal(round(a$pairing_threshold, 2), 0.27)            # three samples, d0 = 4
  expect_equal(round(a$unpaired_variance_ratio, 2), 1.31)
  expect_identical(a$pairing, "neutral")
  d$prior_df_per_site <- 0; b <- pairing_advice(NULL, d)
  expect_equal(round(b$pairing_threshold, 2), 0.66); expect_identical(b$pairing, "costs power")   # without moderation
  d$prior_df_per_site <- Inf; expect_equal(pairing_advice(NULL, d)$pairing_threshold, 0)
  expect_identical(pairing_advice(NULL, d)$pairing, "gains power")
  d$rho_obs_median <- -0.2; expect_identical(pairing_advice(NULL, d)$pairing, "needed")
  two <- data.frame(rho_obs_median = 0.03, log_var_ratio_median = log(9.2), replicates_per_group = 2, prior_df_per_site = 2)
  expect_match(pairing_advice(NULL, two)$advice, "exploratory")
  sim <- simulate_ptm_features(n_rep = 3, n_proteins = 300, n_sites = 200, seed = 1)
  x <- match_ptm_to_protein(filter_min_observed(sim_to_experiment(sim), min_n = 2), "id")
  expect_s3_class(pairing_advice(x), "data.frame")
})
