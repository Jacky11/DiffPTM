# Sensitivity and false discovery proportion at several nominal FDR levels, in the simulations whose variances
# differ from site to site (the structure closest to the real datasets; run_low_correlation.R, scenario "hetero", same
# seeds and settings: 20 % missing PTM values, half of them at random). For each dataset and analysis the adjusted p-value
# and the truth of every site are stored, so that the analyses can be compared at the same observed error rate.
# Analyses: per-site, consensus and unpaired models (complete pairs), msqrob2PTM and prophosqua model-first by default.
# MSstatsPTM and prophosqua correct-first can be added with the argument [analyses] (about 100 s and 15 s per dataset).
# Usage, from the package folder:
#   Rscript inst/benchmark/run_fdr_levels.R <DiffPTM package> <library> [cores] [forward|reverse] [analyses] [tag] [highest rho] [seeds]
#   analyses: comma-separated names among per_site, consensus, unpaired, msqrob2PTM, prophosqua_model_first, MSstatsPTM,
#             prophosqua_correct_first (default: the first five); tag: suffix of the results folder (default: none);
#   highest rho: only the datasets up to this correlation (default 0.9, all); seeds: number of seeds (default 20).
# Results: benchmark/results/fdr_levels[_tag] (one file per dataset; an interrupted run resumes).
args <- commandArgs(TRUE); pkg <- args[1]; lib <- args[2]; cores <- if (length(args) > 2) as.integer(args[3]) else 2
default_arms <- c("per_site", "consensus", "unpaired", "msqrob2PTM", "prophosqua_model_first")
which_arms <- if (length(args) > 4 && nzchar(args[5])) strsplit(args[5], ",")[[1]] else default_arms
tag <- if (length(args) > 5 && nzchar(args[6])) paste0("_", args[6]) else ""; max_rho <- if (length(args) > 6) as.numeric(args[7]) else 0.9
n_seeds <- if (length(args) > 7) as.integer(args[8]) else 20L
out <- file.path("benchmark", "results", paste0("fdr_levels", tag)); dir.create(out, recursive = TRUE, showWarnings = FALSE)
grid <- expand.grid(seed = 1:20, rho = c(0, 0.1, 0.2, 0.3, 0.5, 0.9), pi_mcar = 0.5, rate = 0.2, n_rep = c(3, 5), scenario = "hetero", KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
grid <- grid[grid$rho <= max_rho + 1e-9 & grid$seed <= n_seeds, ]
grid$id <- sprintf("%s_rep%d_rate%02d_mcar%03d_rho%02d_seed%02d", grid$scenario, grid$n_rep, round(100 * grid$rate), round(100 * grid$pi_mcar), round(10 * grid$rho), grid$seed)
one <- function(g) {
  f <- file.path(out, paste0(g$id, ".rds")); if (file.exists(f)) return(NULL)
  q <- function(e) suppressWarnings(suppressMessages(e))
  set.seed(g$seed)
  sim <- simulate_ptm_features(n_rep = g$n_rep, rho = g$rho, rate = c(g$rate / 2, g$rate), pi_mcar = g$pi_mcar, seed = g$seed, sd_heterogeneity = 1)
  x0 <- filter_min_observed(sim_to_experiment(sim), min_n = 2); truth <- truth_table(x0); truth <- truth[truth$analysis == "ptm_DPU", c("feature_id", "positive", "class")]
  ctr <- make_contrasts(x0); x <- q(match_ptm_to_protein(x0, "id"))
  L <- function(...) q(method_limma(x, ctr, analyses = "ptm_DPU", pi0_method = "bh", ...))
  arms <- list(per_site = function() L(blocking = "fixed"), consensus = function() L(blocking = "random"), unpaired = function() L(pair_by_sample = FALSE),
               msqrob2PTM = function() q(method_msqrob2ptm(x, ctr, analyses = "ptm_DPU")),
               prophosqua_model_first = function() q(prophosqua_test_diff(q(prolfqua_dea(x$ptm$intensity, groups_of(x, "ptm"), ctr)), q(prolfqua_dea(x$protein$intensity, groups_of(x, "protein"), ctr)),
                                                                          stats::setNames(x$ptm$meta$matched_protein, x$ptm$meta$feature_id), "moderated")),
               MSstatsPTM = function() q(method_msstatsptm(x, ctr, analyses = "ptm_DPU")),
               prophosqua_correct_first = function() q(prophosqua_cf(x, ctr, "imputed")))
  arms <- arms[intersect(which_arms, names(arms))]
  m <- data.table::rbindlist(lapply(names(arms), function(a) { r <- tryCatch(arms[[a]](), error = function(e) { message(g$id, " ", a, ": ", conditionMessage(e)); NULL }); while (sink.number() > 0) sink()
    if (is.null(r) || !nrow(r)) return(NULL); r <- as.data.frame(r); r <- r[r$analysis == "ptm_DPU", ]
    data.table::data.table(method = a, feature_id = truth$feature_id, positive = truth$positive, class = truth$class,
                           pvalue = r$pvalue[match(truth$feature_id, r$feature_id)], adj_pvalue = r$adj_pvalue[match(truth$feature_id, r$feature_id)]) }), fill = TRUE)
  dg <- tryCatch(q(dpu_diagnostics(x)), error = function(e) NULL); pa <- if (!is.null(dg)) pairing_advice(x, dg) else NULL
  d <- if (is.null(pa)) NULL else data.table::data.table(r_median = pa$effective_correlation, residual_df = pa$residual_df, d0 = pa$prior_df_per_site, threshold = pa$pairing_threshold, var_ratio_median = exp(dg$log_var_ratio_median))
  saveRDS(list(setting = cbind(data.table::as.data.table(g), d), sites = m), f); NULL
}
cl <- parallel::makeCluster(cores)
parallel::clusterCall(cl, function(d, lib) { .libPaths(c(lib, .libPaths())); suppressMessages(devtools::load_all(d, quiet = TRUE)); data.table::setDTthreads(1)
  source(file.path(d, "inst", "benchmark", "prophosqua_functions.R")); NULL }, pkg, lib)
parallel::clusterExport(cl, c("out", "which_arms"), envir = environment())
parallel::clusterEvalQ(cl, { for (f in c("prolfqua_dea", "prophosqua_test_diff", "prolfqua_long", "prolfqua_lfqdata", "prolfqua_contrasts", "prophosqua_cf_fit", "prolfqua_impute_proteins", "prophosqua_cf")) assign(f, get(f), globalenv()); NULL })
ord <- order(grid$seed, grid$n_rep, grid$rho); if (length(args) > 3 && args[4] == "reverse") ord <- rev(ord)   # a second process can start from the end
invisible(parallel::parLapplyLB(cl, split(grid[ord, ], seq_len(nrow(grid))), one, chunk.size = 1)); parallel::stopCluster(cl); cat("done\n")
