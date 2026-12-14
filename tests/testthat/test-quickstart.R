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
  expect_equal(a$variance_ratio, 2.9); expect_equal(a$unpaired_df_overstatement, 2 * (1 + 2.9^2) / (1 + 2.9)^2)   # 1.24: the pooled variance has 6.5 degrees of freedom, not 8
  expect_identical(a$pairing, "neutral")
  d$prior_df_per_site <- 0; b <- pairing_advice(NULL, d)
  expect_match(b$advice, "fourth replicate"); expect_match(b$advice, "none_corrected"); expect_match(b$advice, "candidates to validate")
  expect_true(is.na(b$effective_correlation_lower))                     # no interval without the data
  d5 <- d; d5$replicates_per_group <- 5; expect_match(pairing_advice(NULL, d5)$advice, "trade-off between calibration and power")
  expect_equal(round(b$pairing_threshold, 2), 0.66); expect_identical(b$pairing, "costs power")   # without moderation
  d$prior_df_per_site <- Inf; expect_equal(pairing_advice(NULL, d)$pairing_threshold, 0)
  expect_identical(pairing_advice(NULL, d)$pairing, "gains power")
  d$rho_obs_median <- -0.2; expect_identical(pairing_advice(NULL, d)$pairing, "needed")
  # notes that do not change the suggestion: a median near the corrected threshold, a median near zero
  nc <- data.frame(rho_obs_median = 0.12, log_var_ratio_median = log(6), replicates_per_group = 5, prior_df_per_site = 4)
  an <- pairing_advice(NULL, nc); expect_identical(an$pairing, "costs power")
  expect_lt(abs(an$effective_correlation - an$pairing_threshold_corrected_df), 0.05); expect_match(an$advice, "within 0.05 of the second threshold")
  expect_match(pairing_advice(NULL, data.frame(rho_obs_median = 0.02, log_var_ratio_median = log(9), replicates_per_group = 4, prior_df_per_site = 4))$advice,
               "A median near zero.*usage_beta_check")
  expect_false(grepl("median near zero", pairing_advice(NULL, nc)$advice))
  two <- data.frame(rho_obs_median = 0.03, log_var_ratio_median = log(9.2), replicates_per_group = 2, prior_df_per_site = 2)
  expect_match(pairing_advice(NULL, two)$advice, "fewer than three complete pairs.*candidates to validate")
  sim <- simulate_ptm_features(n_rep = 3, n_proteins = 300, n_sites = 200, seed = 1)
  x <- match_ptm_to_protein(filter_min_observed(sim_to_experiment(sim), min_n = 2), "id")
  pa <- pairing_advice(x); expect_s3_class(pa, "data.frame")
  expect_true(pa$effective_correlation_lower <= pa$effective_correlation && pa$effective_correlation <= pa$effective_correlation_upper)
  expect_match(pa$advice, "95 % interval of this median")
  set.seed(5); before <- stats::runif(1); set.seed(5); invisible(pairing_advice(x)); expect_equal(stats::runif(1), before)   # random stream unchanged
  expect_identical(pairing_advice(x)[, c("effective_correlation_lower", "effective_correlation_upper")], pa[, c("effective_correlation_lower", "effective_correlation_upper")])
  expect_true(all(nzchar(describe_columns(c("effective_correlation_lower", "effective_correlation_upper")))))
})

test_that("site_protein_correlation() returns the per-site quantities of the article", {
  ex  <- system.file("extdata", "example", package = "DiffPTM")
  ann <- read_annotation(file.path(ex, "annotation.tsv"))
  x <- new_ptm_experiment(import_protein(file.path(ex, "protein.tsv"), "Generic"), import_ptm(file.path(ex, "ptm.tsv"), "Generic"),
                          annotation = list(protein = ann, ptm = ann)) |> filter_min_observed(min_n = 2) |> normalise() |> match_ptm_to_protein("id")
  r <- site_protein_correlation(x)
  expect_true(nrow(r) > 10)
  expect_true(all(abs(r$effective_correlation) <= abs(r$correlation) + 1e-12))
  expect_equal(r$effective_correlation, r$correlation * 2 * sqrt(r$var_ratio) / (1 + r$var_ratio))
  # r = 1 - s_d^2 / (s_S^2 + s_P^2): the share of the unpaired variance removed by pairing
  S <- x$ptm$intensity[r$feature_id, ]; P <- x$ptm$protein_intensity[r$feature_id, colnames(S)]; g <- as.character(groups_of(x, "ptm"))
  d <- S - P; for (k in unique(g)) d[, g == k] <- d[, g == k] - rowMeans(d[, g == k, drop = FALSE], na.rm = TRUE)
  expect_equal(r$effective_correlation, unname(1 - (rowSums(d^2, na.rm = TRUE) / r$residual_df) / (r$var_site + r$var_protein)))
  # consistent with the dataset-level diagnostics
  expect_equal(median(r$correlation[r$pairs >= 6]), dpu_diagnostics(x)$rho_obs_median, tolerance = 0.05)
})

test_that("dpu_diagnostics() and pairing_advice() run on a design with fewer than six samples", {
  ex  <- system.file("extdata", "example", package = "DiffPTM")
  ann <- read_annotation(file.path(ex, "annotation.tsv"))
  x <- new_ptm_experiment(import_protein(file.path(ex, "protein.tsv"), "Generic"), import_ptm(file.path(ex, "ptm.tsv"), "Generic"),
                          annotation = list(protein = ann, ptm = ann))
  g <- as.character(groups_of(x, "ptm")); keep <- unlist(lapply(unique(g)[1:2], function(k) utils::head(which(g == k), 2)))
  skip_if(length(keep) < 4)
  smp <- colnames(x$ptm$intensity)[keep]
  x$ptm$intensity <- x$ptm$intensity[, smp, drop = FALSE]; x$protein$intensity <- x$protein$intensity[, smp, drop = FALSE]
  a <- ann[match(smp, ann$sample), ]; x$annotation <- list(protein = a, ptm = a)
  x <- match_ptm_to_protein(filter_min_observed(x, min_n = 2), "id")
  d <- dpu_diagnostics(x)
  expect_equal(nrow(d), 1L); expect_true(is.na(d$rho_obs_q25)); expect_equal(d$rho_obs_median, d$rho_obs_pooled)
  expect_equal(nrow(pairing_advice(x, d)), 1L)
})
