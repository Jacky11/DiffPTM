# The main benchmark repeated with the current releases of the packages (Bioconductor 3.24, release branches
# of github.com/bioc, 25 November 2026): limma 4.0.0, MSstats 4.22.0, MSstatsConvert 1.24.0, MSstatsTMT 2.22.0,
# MSstatsPTM 2.16.0, msqrob2 1.22.0, and prolfqua 1.9.5 with the usage test of prophosqua 0.3.0
# (inst/benchmark/prophosqua_functions.R). The article's benchmark used Bioconductor 3.18 (limma 3.58.1, MSstatsPTM 2.4.4,
# msqrob2 1.10.0). The datasets are regenerated exactly as in the main benchmark (run_review4_sims.R), so that the results
# can be compared dataset by dataset with those of the article.
#   grid            : the 540 datasets (10, 20, 40 % missing PTM values; MCAR shares 1, 0.5, 0.2; rho_bio 0, 0.5, 0.9;
#                     3 and 5 samples; 10 seeds); prophosqua's test on the 180 datasets with 20 % missing values
#   site_var_hetero : site variance 6.25 times the protein's, heterogeneous over sites; MCAR share 0.5 (60 datasets)
# MSstatsPTM (several minutes per dataset) was run separately and is not part of this script.
# Usage, from the package folder: Rscript inst/benchmark/run_current_releases.R <DiffPTM package> <library with the current releases> [cores]
# Results: benchmark/results/current_releases (one file per dataset; an interrupted run resumes).
args <- commandArgs(TRUE); pkg <- args[1]; lib <- args[2]; cores <- if (length(args) > 2) as.integer(args[3]) else 2
out <- file.path("benchmark", "results", "current_releases"); dir.create(file.path(out, "rds"), recursive = TRUE, showWarnings = FALSE)
grid <- rbind(expand.grid(seed = 1:10, rho = c(0, 0.5, 0.9), pi_mcar = c(1, 0.5, 0.2), rate = c(0.1, 0.2, 0.4), n_rep = c(3, 5), scenario = "grid", KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE),
              expand.grid(seed = 1:10, rho = c(0, 0.5, 0.9), pi_mcar = 0.5, rate = 0.2, n_rep = c(3, 5), scenario = "site_var_hetero", KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE))
grid$id <- sprintf("%srep%d_rate%02d_mcar%03d_rho%02d_seed%02d", ifelse(grid$scenario == "grid", "", "site_var_hetero_"), grid$n_rep, round(100 * grid$rate), round(100 * grid$pi_mcar), round(10 * grid$rho), grid$seed)
one <- function(g) {
  f <- file.path(out, "rds", paste0(g$id, ".rds")); if (file.exists(f)) return(readRDS(f))
  q <- function(e) suppressWarnings(suppressMessages(e))
  opt <- if (g$scenario == "site_var_hetero") list(site_sd_factor = 2.5, sd_heterogeneity = 0.5) else list()
  set.seed(g$seed)
  sim <- do.call(simulate_ptm_features, c(list(n_rep = g$n_rep, rho = g$rho, rate = c(g$rate / 2, g$rate), pi_mcar = g$pi_mcar, seed = g$seed), opt))
  x0 <- filter_min_observed(sim_to_experiment(sim), min_n = 2); truth <- truth_table(x0); ctr <- make_contrasts(x0); x <- q(match_ptm_to_protein(x0, "id"))
  xc <- x; na <- is.na(x$ptm$intensity) | is.na(x$ptm$protein_intensity); xc$ptm$intensity[na] <- NA; xc$ptm$protein_intensity[na] <- NA
  L <- function(xx, ...) q(method_limma(xx, ctr, analyses = "ptm_DPU", pi0_method = "bh", ...))
  pq <- NULL
  pro <- function(v) { if (is.null(pq)) pq <<- list(S = q(prolfqua_dea(x$ptm$intensity, groups_of(x, "ptm"), ctr)), P = q(prolfqua_dea(x$protein$intensity, groups_of(x, "protein"), ctr)))
    as.data.frame(prophosqua_test_diff(pq$S, pq$P, stats::setNames(x$ptm$meta$matched_protein, x$ptm$meta$feature_id), v)) }
  arms <- list(per_site = function() L(x, blocking = "fixed"), consensus = function() L(xc, blocking = "random"), unpaired = function() L(x, pair_by_sample = FALSE),
               msqrob2PTM = function() q(method_msqrob2ptm(x, ctr, analyses = "ptm_DPU")),
               msqrob2PTM_least_squares = function() q(method_msqrob2ptm(x, ctr, analyses = "ptm_DPU", robust = FALSE)),
               prophosqua_moderated = function() pro("moderated"), prophosqua_unmoderated = function() pro("unmoderated"))
  if (g$rate != 0.2) arms <- arms[!grepl("prophosqua", names(arms))]
  m <- data.table::rbindlist(lapply(names(arms), function(a) { t0 <- Sys.time(); r <- tryCatch(arms[[a]](), error = function(e) NULL); while (sink.number() > 0) sink()
    if (is.null(r) || !nrow(r)) return(NULL); r <- as.data.frame(r); r$method <- a
    cbind(data.table::as.data.table(evaluate_against_truth(r[r$analysis == "ptm_DPU", ], truth, 0.05)), seconds = as.numeric(difftime(Sys.time(), t0, units = "secs"))) }), fill = TRUE)
  res <- cbind(data.table::as.data.table(g), m); saveRDS(res, f); res
}
cl <- parallel::makeCluster(cores)
parallel::clusterCall(cl, function(d, lib) { .libPaths(c(lib, .libPaths())); suppressMessages(devtools::load_all(d, quiet = TRUE)); data.table::setDTthreads(1)
  source(file.path(d, "inst", "benchmark", "prophosqua_functions.R")); NULL }, pkg, lib)
parallel::clusterExport(cl, "out", envir = environment())
parallel::clusterEvalQ(cl, { assign("prolfqua_dea", prolfqua_dea, globalenv()); assign("prophosqua_test_diff", prophosqua_test_diff, globalenv()); NULL })
v <- parallel::clusterEvalQ(cl, sapply(c("limma", "MSstats", "MSstatsConvert", "MSstatsTMT", "MSstatsPTM", "msqrob2", "QFeatures", "prolfqua"), function(p) as.character(packageVersion(p))))[[1]]
writeLines(paste(names(v), v), file.path(out, "versions_current_releases.txt"))
ord <- order(grid$rate != 0.2)                                                         # the setting of Table 3 first
R <- data.table::rbindlist(parallel::parLapplyLB(cl, split(grid[ord, ], seq_len(nrow(grid))), one), fill = TRUE); parallel::stopCluster(cl)
data.table::fwrite(R, file.path(out, "latest_versions_per_dataset.tsv"), sep = "\t"); cat("done\n")
