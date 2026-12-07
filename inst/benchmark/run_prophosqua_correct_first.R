# The correct-first (correct-then-model) analysis of prophosqua 0.3.0, evaluated on the datasets on which its
# model-first test was evaluated (run_current_releases.R): the 180 datasets of the main benchmark with 20 %
# missing PTM values (MCAR shares 1, 0.5, 0.2; rho_bio 0, 0.5, 0.9; 3 and 5 samples; 10 seeds) and the 60 datasets with a
# site variance 6.25 times the protein's and heterogeneous over sites. The datasets are regenerated with the same seeds,
# so that the results can be compared dataset by dataset with those of the other analyses.
# Two variants (prophosqua_functions.R): correction with the observed protein values, and with the
# protein values imputed by prolfqua (the variant that prophosqua reports). The per-site model is rerun on the same
# datasets; calls are also counted separately for the sites fitted on observed values and for those refitted at the
# limit of detection.
# Usage, from the package folder: Rscript inst/benchmark/run_prophosqua_correct_first.R <DiffPTM package> <library with prolfqua> [cores] [official]
# ("official": call prophosqua:::.cf_fit() of the installed prophosqua instead of its copy)
# Results: benchmark/results/prophosqua_correct_first (one file per dataset; an interrupted run resumes).
args <- commandArgs(TRUE); pkg <- args[1]; lib <- args[2]; cores <- if (length(args) > 2) as.integer(args[3]) else 2
official <- length(args) > 3 && args[4] == "official"
out <- file.path("benchmark", "results", "prophosqua_correct_first"); dir.create(file.path(out, "rds"), recursive = TRUE, showWarnings = FALSE)
grid <- rbind(expand.grid(seed = 1:10, rho = c(0, 0.5, 0.9), pi_mcar = c(1, 0.5, 0.2), rate = 0.2, n_rep = c(3, 5), scenario = "grid", KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE),
              expand.grid(seed = 1:10, rho = c(0, 0.5, 0.9), pi_mcar = 0.5, rate = 0.2, n_rep = c(3, 5), scenario = "site_var_hetero", KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE))
grid$id <- sprintf("%srep%d_rate%02d_mcar%03d_rho%02d_seed%02d", ifelse(grid$scenario == "grid", "", "site_var_hetero_"), grid$n_rep, round(100 * grid$rate), round(100 * grid$pi_mcar), round(10 * grid$rho), grid$seed)
one <- function(g) {
  f <- file.path(out, "rds", paste0(g$id, ".rds")); if (file.exists(f)) return(readRDS(f))
  q <- function(e) suppressWarnings(suppressMessages(e))
  opt <- if (g$scenario == "site_var_hetero") list(site_sd_factor = 2.5, sd_heterogeneity = 0.5) else list()
  set.seed(g$seed)
  sim <- do.call(simulate_ptm_features, c(list(n_rep = g$n_rep, rho = g$rho, rate = c(g$rate / 2, g$rate), pi_mcar = g$pi_mcar, seed = g$seed), opt))
  x0 <- filter_min_observed(sim_to_experiment(sim), min_n = 2); truth <- truth_table(x0); ctr <- make_contrasts(x0); x <- q(match_ptm_to_protein(x0, "id"))
  tr <- truth[truth$analysis == "ptm_DPU", c("feature_id", "positive")]
  arms <- list(per_site = function() q(method_limma(x, ctr, analyses = "ptm_DPU", pi0_method = "bh", blocking = "fixed")),
               prophosqua_cf_observed_protein = function() q(prophosqua_cf(x, ctr, "observed", official)),
               prophosqua_cf_imputed_protein = function() q(prophosqua_cf(x, ctr, "imputed", official)))
  m <- data.table::rbindlist(lapply(names(arms), function(a) { t0 <- Sys.time(); r <- tryCatch(arms[[a]](), error = function(e) { message(a, ": ", conditionMessage(e)); NULL }); while (sink.number() > 0) sink()
    if (is.null(r) || !nrow(r)) return(NULL); r <- as.data.frame(r); r$method <- a; r <- r[r$analysis == "ptm_DPU", ]
    e <- data.table::as.data.table(evaluate_against_truth(r, truth, 0.05))
    if (!"estimate_type" %in% names(r)) r$estimate_type <- "observed"
    d <- merge(r[!is.na(r$adj_pvalue), ], tr, by = "feature_id"); cl <- d$adj_pvalue < 0.05; lodfit <- d$estimate_type != "observed"
    cbind(e, n_tested_observed_fit = sum(!lodfit), n_called_observed_fit = sum(cl & !lodfit), FP_observed_fit = sum(cl & !lodfit & d$positive == 0),
          n_tested_lod_refit = sum(lodfit), n_called_lod_refit = sum(cl & lodfit), FP_lod_refit = sum(cl & lodfit & d$positive == 0),
          seconds = as.numeric(difftime(Sys.time(), t0, units = "secs"))) }), fill = TRUE)
  res <- cbind(data.table::as.data.table(g), m); saveRDS(res, f); res
}
cl <- parallel::makeCluster(cores)
parallel::clusterCall(cl, function(d, lib) { .libPaths(c(lib, .libPaths())); suppressMessages(devtools::load_all(d, quiet = TRUE)); data.table::setDTthreads(1)
  source(file.path(d, "inst", "benchmark", "prophosqua_functions.R")); NULL }, pkg, lib)
parallel::clusterExport(cl, c("out", "official"), envir = environment())
parallel::clusterEvalQ(cl, { for (f in c("prolfqua_long", "prolfqua_lfqdata", "prolfqua_contrasts", "prophosqua_cf_fit", "prolfqua_impute_proteins", "prophosqua_cf")) assign(f, get(f), globalenv()); NULL })
v <- parallel::clusterEvalQ(cl, sapply(c("limma", "prolfqua"), function(p) as.character(packageVersion(p))))[[1]]
writeLines(c(paste(names(v), v), paste("fit:", if (official) "prophosqua:::.cf_fit" else "copy of prophosqua's .cf_fit")), file.path(out, "versions.txt"))
R <- data.table::rbindlist(parallel::parLapplyLB(cl, split(grid, seq_len(nrow(grid))), one), fill = TRUE); parallel::stopCluster(cl)
data.table::fwrite(R, file.path(out, "prophosqua_cf_per_dataset.tsv"), sep = "\t"); cat("done\n")
