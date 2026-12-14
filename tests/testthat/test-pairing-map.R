test_that("pairing_map lists the pairs and flags suspicious patterns", {
  x <- simulate_experiment()
  m <- pairing_map(x)
  expect_equal(nrow(m), 6); expect_true(all(m$status == "paired")); expect_length(attr(m, "warnings"), 0)
  expect_equal(m$ptm_values, rep(30L, 6)); expect_equal(m$proteome_values, rep(40L, 6))
  expect_true(all(c("sample", "ptm_run", "proteome_run", "ptm_group", "proteome_group", "status") %in% names(m)))
  expect_true(all(nzchar(vapply(names(m), describe_columns, ""))))
  # a proteome sample without PTM counterpart, and a paired sample whose condition differs
  y <- x; y$annotation$protein$sample[6] <- "other"; colnames(y$protein$intensity)[6] <- "other"
  y$annotation$protein$condition[1] <- "B"
  m2 <- pairing_map(y); w <- attr(m2, "warnings")
  expect_equal(sum(m2$status == "PTM only"), 1); expect_equal(sum(m2$status == "proteome only"), 1)
  expect_equal(sum(m2$status == "paired, groups differ"), 1)
  expect_true(any(grepl("no proteome sample of the same name", w))); expect_true(any(grepl("different condition", w)))
  # no common name at all
  z <- x; z$annotation$protein$sample <- paste0("p", 1:6); colnames(z$protein$intensity) <- paste0("p", 1:6)
  expect_true(any(grepl("No PTM sample has a proteome sample", attr(pairing_map(z), "warnings"))))
})

test_that("pairing_table flags duplicated sample names and small groups", {
  q <- data.frame(run = paste0("r", 1:4), sample = c("a1", "a1", "b1", "b2"), condition = c("A", "A", "B", "B"), factor = NA, stringsAsFactors = FALSE)
  p <- data.frame(run = paste0("t", 1:4), sample = c("a1", "a2", "b1", "b2"), condition = c("A", "A", "B", "B"), factor = NA, stringsAsFactors = FALSE)
  m <- DiffPTM:::pairing_table(q, p); w <- attr(m, "warnings")
  expect_equal(m$status[m$sample == "a1"], "duplicated sample name"); expect_equal(m$ptm_run[m$sample == "a1"], "r1 | r2")
  expect_true(any(grepl("several runs", w))); expect_true(any(grepl("Fewer than two paired samples", w)))
  expect_equal(nrow(DiffPTM:::pairing_table(NULL, p)), 0)
})

test_that("the settings record states the model and the advice states its cutoff", {
  x <- match_ptm_to_protein(simulate_experiment(), "id")
  s <- analysis_settings(x, blocking = "fixed")
  expect_match(s$value[s$setting == "usage_design"], "group:component \\+ sample")
  expect_match(analysis_settings(x, blocking = "none")$value[s$setting == "usage_design"], "group:component \\(")
  expect_true(all(c("usage_contrast", "values_used", "minimum_complete_pairs_per_group", "within_sample_correlation") %in% s$setting))
  d <- dpu_diagnostics(x); a <- pairing_advice(x, d, alpha = 0.01)
  expect_match(a$advice, "p-value cutoff of 0.01"); expect_match(a$advice, "planning heuristic")
  d$effective_correlation_median <- 0.01; d$prior_df_per_site <- 3; d$replicates_per_group <- 3; d$residual_df <- 4
  expect_match(pairing_advice(NULL, d)$advice, "three complete pairs.*Calibration first.*per-site model.*none_corrected.*candidates to validate.*fourth replicate")
  d$replicates_per_group <- 5; d$residual_df <- 8; d$effective_correlation_median <- 0.01
  expect_match(pairing_advice(NULL, d)$advice, "four or more complete pairs.*Calibration first.*Sensitivity first")
  f <- tempfile(fileext = ".xlsx"); res <- run_methods(x, make_contrasts(x), methods = "limma"); write_results_xlsx(x, res, f)
  expect_true("pairing_map" %in% openxlsx::getSheetNames(f))
})

test_that("the advice reports the threshold with corrected degrees of freedom", {
  d <- list(rho_obs_median = 0.2, log_var_ratio_median = log(6), replicates_per_group = 3, residual_df = 4, prior_df_per_site = 4,
            effective_correlation_median = 0.2)
  a <- pairing_advice(NULL, d)
  nup <- 4 * 49 / 37
  expect_equal(a$pairing_threshold, 1 - (qt(1 - 0.0005, 12) / qt(1 - 0.0005, 8))^2)
  expect_equal(a$pairing_threshold_corrected_df, 1 - (qt(1 - 0.0005, 4 + nup) / qt(1 - 0.0005, 8))^2)
  expect_lt(a$pairing_threshold_corrected_df, a$pairing_threshold)
  expect_equal(a$pairing, "neutral"); expect_match(a$advice, "above the second.*Use the per-site model")
  d0 <- d; d0$effective_correlation_median <- 0.01                          # below both thresholds with three pairs
  expect_match(pairing_advice(NULL, d0)$advice, "below both thresholds, with three complete pairs")
  expect_equal(pairing_advice(NULL, d0)$pairing, "costs power")
  expect_match(pairing_advice(NULL, d0)$advice, "per-site model at a higher nominal FDR")
  expect_match(a$advice, "corrected for this variance ratio")
  d$log_var_ratio_median <- 0                       # equal variances: the two thresholds coincide and only one is stated
  b <- pairing_advice(NULL, d)
  expect_equal(b$pairing_threshold_corrected_df, b$pairing_threshold); expect_false(grepl("corrected for this variance ratio", b$advice))
  expect_true(nzchar(describe_columns("pairing_threshold_corrected_df")))
})
