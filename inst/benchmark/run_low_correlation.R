# Simulations at the correlations of the real datasets.
#  part "rho"      : the main benchmark at three further correlations of the biological sample effects, rho_bio = 0.1, 0.2
#                    and 0.3, the range in which the real datasets lie (3 and 5 samples; 20 % missing PTM values; MCAR
#                    shares 1, 0.5, 0.2; 10 seeds: 180 datasets). Analyses: per-site, consensus and unpaired models (the
#                    latter on complete pairs, the default of DiffPTM, and on every observed value), msqrob2PTM, and the two
#                    analyses of prophosqua.
#  part "msstats"  : MSstatsPTM on two seeds per setting of part "rho" (36 datasets; about 90 s per dataset).
#  parts "rho_hetero", "msstats_hetero" : the same three correlations with variances heterogeneous over sites (the variance
#                    structure whose prior degrees of freedom, 2-3, are those of the real datasets; MCAR share 0.5; 10 seeds
#                    and 3 seeds: 60 and 18 datasets)
#  part "unpaired" : the unpaired model on complete pairs on the datasets analysed before (the 180 datasets of the main
#                    benchmark with 20 % missing values and the 360 datasets of the three variance structures), regenerated
#                    with the same seeds; part "unpaired_rest": the 360 datasets of the main benchmark with 10 and 40 %
#                    missing values (benchmark/results/low_correlation/unpaired, same folder).
# For every dataset the diagnostics of pairing_advice() are stored (median per-site effective correlation, residual and
# prior degrees of freedom, threshold), so that the simulations can be placed on the scale of the real datasets.
# Usage, from the package folder: Rscript inst/benchmark/run_low_correlation.R <DiffPTM package> <library> <part> [cores]
# Results: benchmark/results/low_correlation/<part> (one file per dataset; an interrupted run resumes).
args <- commandArgs(TRUE); pkg <- args[1]; lib <- args[2]; part <- args[3]; cores <- if (length(args) > 3) as.integer(args[4]) else 2
root <- file.path("benchmark", "results", "low_correlation"); out <- file.path(root, sub("_rest$", "", part)); dir.create(out, recursive = TRUE, showWarnings = FALSE)
main <- function(rho, seeds, rate = 0.2) expand.grid(seed = seeds, rho = rho, pi_mcar = c(1, 0.5, 0.2), rate = rate, n_rep = c(3, 5), scenario = "grid", KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
grid <- switch(part,
  rho = main(c(0.1, 0.2, 0.3), 1:10),
  msstats = main(c(0.1, 0.2, 0.3), 1:2),
  rho_hetero = expand.grid(seed = 1:10, rho = c(0.1, 0.2, 0.3), pi_mcar = 0.5, rate = 0.2, n_rep = c(3, 5), scenario = "hetero", KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE),
  msstats_hetero = expand.grid(seed = 1:3, rho = c(0.1, 0.2, 0.3), pi_mcar = 0.5, rate = 0.2, n_rep = c(3, 5), scenario = "hetero", KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE),
  unpaired = rbind(main(c(0, 0.5, 0.9), 1:10, 0.2),
                   expand.grid(seed = 1:20, rho = c(0, 0.5, 0.9), pi_mcar = 0.5, rate = 0.2, n_rep = c(3, 5), scenario = c("hetero", "site_var", "site_var_hetero"), KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)),
  unpaired_rest = main(c(0, 0.5, 0.9), 1:10, c(0.1, 0.4)))
grid$id <- sprintf("%s_rep%d_rate%02d_mcar%03d_rho%02d_seed%02d", grid$scenario, grid$n_rep, round(100 * grid$rate), round(100 * grid$pi_mcar), round(10 * grid$rho), grid$seed)
one <- function(g) {
  f <- file.path(out, paste0(g$id, ".rds")); if (file.exists(f)) return(readRDS(f))
  q <- function(e) suppressWarnings(suppressMessages(e))
  opt <- switch(g$scenario, hetero = list(sd_heterogeneity = 1), site_var = list(site_sd_factor = 2.5), site_var_hetero = list(site_sd_factor = 2.5, sd_heterogeneity = 0.5), list())
  set.seed(g$seed)
  sim <- do.call(simulate_ptm_features, c(list(n_rep = g$n_rep, rho = g$rho, rate = c(g$rate / 2, g$rate), pi_mcar = g$pi_mcar, seed = g$seed), opt))
  x0 <- filter_min_observed(sim_to_experiment(sim), min_n = 2); truth <- truth_table(x0); ctr <- make_contrasts(x0); x <- q(match_ptm_to_protein(x0, "id"))
  L <- function(...) q(method_limma(x, ctr, analyses = "ptm_DPU", pi0_method = "bh", ...))
  arms <- switch(sub("_hetero$|_rest$", "", part),
    rho = list(per_site = function() L(blocking = "fixed"), consensus = function() L(blocking = "random"), unpaired = function() L(pair_by_sample = FALSE),
               unpaired_all_values = function() L(pair_by_sample = FALSE, complete_pairs = FALSE), msqrob2PTM = function() q(method_msqrob2ptm(x, ctr, analyses = "ptm_DPU")),
               prophosqua_model_first = function() q(prophosqua_test_diff(q(prolfqua_dea(x$ptm$intensity, groups_of(x, "ptm"), ctr)), q(prolfqua_dea(x$protein$intensity, groups_of(x, "protein"), ctr)),
                                                                          stats::setNames(x$ptm$meta$matched_protein, x$ptm$meta$feature_id), "moderated")),
               prophosqua_correct_first = function() q(prophosqua_cf(x, ctr, "imputed"))),
    msstats = list(MSstatsPTM = function() q(method_msstatsptm(x, ctr, analyses = "ptm_DPU"))),
    unpaired = list(unpaired = function() L(pair_by_sample = FALSE)))
  m <- data.table::rbindlist(lapply(names(arms), function(a) { t0 <- Sys.time(); r <- tryCatch(arms[[a]](), error = function(e) { message(g$id, " ", a, ": ", conditionMessage(e)); NULL }); while (sink.number() > 0) sink()
    if (is.null(r) || !nrow(r)) return(NULL); r <- as.data.frame(r); r$method <- a; r <- r[r$analysis == "ptm_DPU", ]
    e <- data.table::as.data.table(evaluate_against_truth(r, truth, 0.05)); bc <- data.table::as.data.table(evaluate_by_class(r, truth, 0.05)); bc <- bc[bc$analysis == "ptm_DPU" & bc$class == "compensated", ]
    cbind(e, compensated_called = if (nrow(bc)) bc$call_rate[1] else NA_real_, seconds = as.numeric(difftime(Sys.time(), t0, units = "secs"))) }), fill = TRUE)
  dg <- tryCatch(q(dpu_diagnostics(x)), error = function(e) NULL); pa <- if (!is.null(dg)) pairing_advice(x, dg) else NULL
  d <- if (is.null(pa)) NULL else data.table::data.table(r_median = pa$effective_correlation, residual_df = pa$residual_df, d0 = pa$prior_df_per_site, threshold = pa$pairing_threshold,
                                                       rho_obs_median = dg$rho_obs_median, var_ratio_median = exp(dg$log_var_ratio_median))
  res <- cbind(data.table::as.data.table(g), if (is.null(d)) data.table::data.table() else d, m); saveRDS(res, f); res
}
cl <- parallel::makeCluster(cores)
parallel::clusterCall(cl, function(d, lib) { .libPaths(c(lib, .libPaths())); suppressMessages(devtools::load_all(d, quiet = TRUE)); data.table::setDTthreads(1)
  source(file.path(d, "inst", "benchmark", "prophosqua_functions.R")); NULL }, pkg, lib)
parallel::clusterExport(cl, c("out", "part"), envir = environment())
parallel::clusterEvalQ(cl, { for (f in c("prolfqua_dea", "prophosqua_test_diff", "prolfqua_long", "prolfqua_lfqdata", "prolfqua_contrasts", "prophosqua_cf_fit", "prolfqua_impute_proteins", "prophosqua_cf")) assign(f, get(f), globalenv()); NULL })
ord <- order(grid$scenario != "grid", grid$scenario != "hetero", grid$rate != 0.2, grid$seed)
R <- data.table::rbindlist(parallel::parLapplyLB(cl, split(grid[ord, ], seq_len(nrow(grid))), one, chunk.size = 1), fill = TRUE); parallel::stopCluster(cl)
data.table::fwrite(R, file.path(root, paste0(part, "_per_dataset.tsv")), sep = "\t"); cat("done\n")
