test_that("the unpaired model with corrected degrees of freedom keeps the estimate and the tested sites of the unpaired model", {
  sim <- simulate_ptm_features(n_rep = 4, rho = 0.2, rate = c(0.1, 0.2), pi_mcar = 0.5, seed = 2, n_proteins = 400, n_sites = 300,
                               site_sd_factor = 2, sd_heterogeneity = 0.5)
  x <- match_ptm_to_protein(filter_min_observed(sim_to_experiment(sim), min_n = 2), "id")
  ctr <- make_contrasts(x)
  u <- suppressWarnings(method_limma(x, ctr, analyses = "ptm_DPU", pi0_method = "bh", blocking = "none"))
  a <- suppressWarnings(method_limma(x, ctr, analyses = "ptm_DPU", pi0_method = "bh", blocking = "none_corrected"))
  expect_identical(a$feature_id, u$feature_id)
  expect_equal(a$log2FC, u$log2FC)
  expect_identical(is.na(a$pvalue), is.na(u$pvalue))
  ok <- !is.na(a$pvalue)
  # the total degrees of freedom add the prior ones, which are estimated again: they are lower on the whole
  expect_lt(stats::median(a$df[ok]), stats::median(u$df[ok]))
  a0 <- suppressWarnings(method_limma(x, ctr, analyses = "ptm_DPU", pi0_method = "bh", blocking = "none_corrected", moderate = FALSE))
  u0 <- suppressWarnings(method_limma(x, ctr, analyses = "ptm_DPU", pi0_method = "bh", blocking = "none", moderate = FALSE))
  expect_true(all(a0$df[ok] <= u0$df[ok] + 1e-8))         # without moderation, never more than the unpaired model
  expect_equal(a0$se, u0$se)
  expect_false(isTRUE(all.equal(a$pvalue, u$pvalue)))
})

test_that("without moderation the corrected degrees of freedom are the Satterthwaite approximation", {
  sim <- simulate_ptm_features(n_rep = 4, rho = 0, rate = c(0, 0), pi_mcar = 1, seed = 5, n_proteins = 200, n_sites = 150, site_sd_factor = 3)
  x <- match_ptm_to_protein(filter_min_observed(sim_to_experiment(sim), min_n = 2), "id")
  ctr <- make_contrasts(x); g <- groups_of(x, "ptm")
  r <- method_limma(x, ctr, analyses = "ptm_DPU", pi0_method = "bh", blocking = "none_corrected", moderate = FALSE)
  S <- x$ptm$intensity; P <- x$ptm$protein_intensity[, colnames(S)]
  pooled_var <- function(v) { a <- v[g == levels(g)[1]]; b <- v[g == levels(g)[2]]
    (sum((a - mean(a))^2) + sum((b - mean(b))^2)) / (length(v) - 2) }
  for (k in which(rowSums(is.na(S) | is.na(P)) == 0)[1:5]) {
    vs <- pooled_var(S[k, ]); vp <- pooled_var(P[k, ]); nu <- ncol(S) - 2; kk <- vs / vp
    df <- nu * (1 + kk)^2 / (1 + kk^2)
    d <- function(v) mean(v[g == levels(g)[1]]) - mean(v[g == levels(g)[2]])
    est <- d(S[k, ]) - d(P[k, ]); se <- sqrt((vs + vp) / 2 * 4 / sum(g == levels(g)[1]))
    i <- r$feature_id == rownames(S)[k]
    expect_equal(r$df[i], df, tolerance = 1e-6)
    expect_gte(r$df[i], nu); expect_lte(r$df[i], 2 * nu)
    expect_equal(r$log2FC[i], est, tolerance = 1e-6)
    expect_equal(r$se[i], se, tolerance = 1e-6)
    expect_equal(r$pvalue[i], 2 * stats::pt(-abs(est / se), df), tolerance = 1e-6)
  }
})

test_that("pooled_df_satterthwaite lies between the smaller and the sum of the two degrees of freedom", {
  set.seed(1); n <- 300; g <- rep(c("A", "B"), each = 4)
  S <- matrix(rnorm(n * 8, sd = 2), n, dimnames = list(paste0("s", seq_len(n)), paste0("x", 1:8))); P <- matrix(rnorm(n * 8, sd = 0.5), n, dimnames = dimnames(S))
  for (mod in c(TRUE, FALSE)) {
    df <- pooled_df_satterthwaite(S, P, g, g, moderate = mod)
    expect_length(df, n); expect_true(all(df >= 6 - 1e-8 & df <= 12 + 1e-8))
  }
  # equal variances: close to the sum; very unequal variances: close to those of the larger one
  expect_gt(stats::median(pooled_df_satterthwaite(S, S[sample(n), ], g, g)), 11)
  expect_lt(stats::median(pooled_df_satterthwaite(S * 10, P, g, g)), 6.1)
  S[1, 1:7] <- NA
  expect_true(is.na(pooled_df_satterthwaite(S, P, g, g)[1]))
})

test_that("the corrected test gives fewer small p-values than the unpaired model when site and protein variances differ", {
  sim <- simulate_ptm_features(n_rep = 3, rho = 0, rate = c(0, 0), pi_mcar = 1, seed = 11, n_proteins = 2000, n_sites = 1500, site_sd_factor = 4)
  x <- match_ptm_to_protein(filter_min_observed(sim_to_experiment(sim), min_n = 2), "id")
  ctr <- make_contrasts(x); tr <- truth_table(x); null <- tr$feature_id[tr$analysis == "ptm_DPU" & tr$positive == 0]
  u <- method_limma(x, ctr, analyses = "ptm_DPU", pi0_method = "bh", blocking = "none", moderate = FALSE)
  a <- method_limma(x, ctr, analyses = "ptm_DPU", pi0_method = "bh", blocking = "none_corrected", moderate = FALSE)
  pu <- u$pvalue[u$feature_id %in% null]; pa <- a$pvalue[a$feature_id %in% null]
  expect_true(all(pa >= pu - 1e-12))                       # same statistic, fewer degrees of freedom
  expect_lt(mean(pa < 0.01), mean(pu < 0.01))
})

test_that("the corrected test handles TMT mixtures, leaves the abundance analyses unchanged and refuses unsupported designs", {
  sim <- simulate_ptm_features(n_rep = 4, rho = 0.2, rate = c(0.1, 0.2), pi_mcar = 0.5, seed = 4, n_proteins = 300, n_sites = 200, sd_heterogeneity = 1)
  x <- match_ptm_to_protein(filter_min_observed(sim_to_experiment(sim), min_n = 2), "id")
  ctr <- make_contrasts(x)
  a <- suppressWarnings(method_limma(x, ctr, pi0_method = "bh", blocking = "none_corrected"))
  u <- suppressWarnings(method_limma(x, ctr, pi0_method = "bh", blocking = "none"))
  expect_equal(a[a$analysis != "ptm_DPU", ], u[u$analysis != "ptm_DPU", ])
  expect_error(method_limma(x, ctr, analyses = "ptm_DPU", blocking = "none_corrected", complete_pairs = FALSE), "complete_pairs")
  xs <- x; xs$annotation$ptm$subject <- xs$annotation$protein$subject <- rep(paste0("s", 1:4), 2)
  expect_error(method_limma(xs, ctr, analyses = "ptm_DPU", blocking = "none_corrected"), "same samples")
  xm <- x; xm$annotation$ptm$mixture <- xm$annotation$protein$mixture <- rep(c("1", "2"), length.out = nrow(xm$annotation$ptm))
  am <- suppressWarnings(method_limma(xm, ctr, analyses = "ptm_DPU", pi0_method = "bh", blocking = "none_corrected"))
  um <- suppressWarnings(method_limma(xm, ctr, analyses = "ptm_DPU", pi0_method = "bh", blocking = "none"))
  expect_equal(am$log2FC, um$log2FC)
  ok <- !is.na(am$pvalue); expect_gt(sum(ok), 100); expect_lt(stats::median(am$df[ok]), stats::median(um$df[ok]))
})

test_that("the corrected test is reported and passes through the wrappers", {
  sim <- simulate_ptm_features(n_rep = 3, n_proteins = 200, n_sites = 150, seed = 1)
  x <- match_ptm_to_protein(normalise(filter_min_observed(sim_to_experiment(sim), min_n = 2)), "id")
  ctr <- make_contrasts(x)
  res <- suppressWarnings(run_methods(x, ctr, methods = "limma", pi0_method = "bh", blocking = "none_corrected"))
  expect_true(any(!is.na(res$pvalue[res$analysis == "ptm_DPU"])))
  mu <- method_data_usage("limma", "none_corrected")
  expect_match(mu$analysis, "corrected degrees of freedom"); expect_match(mu$variance_of_usage, "Satterthwaite")
  expect_match(methods_paragraph(x, blocking = "none_corrected", pi0_method = "bh"), "Satterthwaite")
  f <- tempfile(fileext = ".xlsx"); write_results_xlsx(x, res, f, blocking = "none_corrected", pi0_method = "bh")
  mdu <- openxlsx::read.xlsx(f, sheet = "method_data_usage"); expect_match(mdu$analysis[1], "corrected degrees of freedom")
  b <- suppressWarnings(usage_beta_check(x, ctr, pi0_method = "bh", blocking = "none_corrected")); expect_true(is.data.frame(b))
  cs <- suppressWarnings(centring_sensitivity(x, ctr, pi0_method = "bh", blocking = "none_corrected")); expect_true(is.list(cs))
})
