# MSstatsPTM on the main simulation benchmark with the current release (MSstatsPTM 2.16.0, MSstats 4.22.0).
# The datasets are regenerated exactly as in run_simulation_v2.R, and the three MSstatsPTM arms of that script are run:
#   harmonised : MSstatsPTM on the site and protein summaries of DiffPTM (the MSstatsPTM analysis of the article), on the 288
#                datasets of the article (seeds 1 to 3 for every setting, seeds 4 to 10 for 20 % missing values)
#   native_aft, native_none : MSstatsPTM on the feature-level data, with and without its imputation (seeds 1 to 3, 162 datasets)
# One file per dataset and arm, so that an interrupted run resumes. No new dataset is started after the time budget.
# Usage: Rscript run_msstatsptm_main_grid.R <DiffPTM source folder> <library> <cores> <minutes> <arms, comma separated> [output folder] [rev]
a <- commandArgs(TRUE); pkg <- a[1]; lib <- a[2]; cores <- as.integer(a[3]); minutes <- as.numeric(a[4]); arms <- strsplit(a[5], ",")[[1]]
out <- if (length(a) >= 6) a[6] else file.path("benchmark", "results", "main_grid_msstatsptm"); dir.create(file.path(out, "rds"), recursive = TRUE, showWarnings = FALSE)
grid <- expand.grid(seed = 1:10, rho = c(0, 0.5, 0.9), pi_mcar = c(1, 0.5, 0.2), rate = c(0.1, 0.2, 0.4), n_rep = c(3, 5), KEEP.OUT.ATTRS = FALSE)
grid$id <- sprintf("rep%d_rate%02d_mcar%03d_rho%02d_seed%02d", grid$n_rep, round(100 * grid$rate), round(100 * grid$pi_mcar), round(10 * grid$rho), grid$seed)
jobs <- do.call(rbind, lapply(arms, function(arm) { g <- if (arm == "harmonised") grid[grid$seed <= 3 | grid$rate == 0.2, ] else grid[grid$seed <= 3, ]; g$arm <- arm; g }))
jobs <- jobs[order(match(jobs$arm, arms), jobs$rate != 0.2, jobs$seed), ]
jobs <- jobs[!file.exists(file.path(out, "rds", paste0(jobs$id, "__", jobs$arm, ".rds"))), ]
if (length(a) >= 7 && a[7] == "rev") jobs <- jobs[rev(seq_len(nrow(jobs))), ]      # a second process can take the runs from the end
cat(nrow(jobs), "dataset-arm runs to do\n"); if (!nrow(jobs)) quit("no")
deadline <- Sys.time() + 60 * minutes
one <- function(g, out, deadline) {
  f <- file.path(out, "rds", paste0(g$id, "__", g$arm, ".rds")); if (file.exists(f) || Sys.time() > deadline) return(NULL)
  q <- function(e) suppressWarnings(suppressMessages(e)); t0 <- Sys.time()
  set.seed(g$seed)
  sim <- simulate_ptm_features(n_rep = g$n_rep, rho = g$rho, rate = c(g$rate / 2, g$rate), pi_mcar = g$pi_mcar, seed = g$seed)
  x0 <- filter_min_observed(sim_to_experiment(sim), min_n = 2); truth <- truth_table(x0); ctr <- make_contrasts(x0)
  r <- tryCatch(q(switch(g$arm,
    harmonised = method_msstatsptm(match_ptm_to_protein(impute(x0, method = "none"), "id"), ctr),
    native_aft = method_msstatsptm_native(sim_to_msstats_input(sim), ctr, MBimpute = TRUE),
    native_none = method_msstatsptm_native(sim_to_msstats_input(sim), ctr, MBimpute = FALSE))), error = function(e) { message(g$id, " ", g$arm, ": ", conditionMessage(e)); NULL })
  while (sink.number() > 0) sink()
  if (is.null(r) || !nrow(r)) return(NULL)
  r <- as.data.frame(r); r$method <- if (g$arm == "harmonised") "msstatsptm" else "msstatsptm_native"; r$imputation <- c(harmonised = "none", native_aft = "aft", native_none = "none")[[g$arm]]
  m <- cbind(data.frame(id = g$id, seed = g$seed, n_rep = g$n_rep, rate = g$rate, pi_mcar = g$pi_mcar, rho = g$rho, arm = g$arm, imputation = r$imputation[1]),
             evaluate_against_truth(r, truth, c(0.01, 0.05, 0.1)), seconds = as.numeric(difftime(Sys.time(), t0, units = "secs")))
  tmp <- paste0(f, ".part"); saveRDS(m, tmp); file.rename(tmp, f); invisible(gc()); NULL
}
cl <- parallel::makeCluster(cores)
parallel::clusterCall(cl, function(d, lib) { .libPaths(c(lib, .libPaths())); suppressPackageStartupMessages({ library(data.table); library(limma) })
  for (f in list.files(file.path(d, "R"), full.names = TRUE)) source(f); data.table::setDTthreads(1); NULL }, pkg, lib)
v <- parallel::clusterEvalQ(cl, sapply(c("MSstats", "MSstatsConvert", "MSstatsPTM", "limma"), function(p) as.character(packageVersion(p))))[[1]]
writeLines(paste(names(v), v), file.path(out, "versions.txt"))
invisible(parallel::parLapplyLB(cl, split(jobs, seq_len(nrow(jobs))), one, out = out, deadline = deadline, chunk.size = 1)); parallel::stopCluster(cl)
files <- list.files(file.path(out, "rds"), pattern = "\\.rds$", full.names = TRUE)
data.table::fwrite(data.table::rbindlist(lapply(files, readRDS), fill = TRUE), file.path(out, "main_grid_msstatsptm_metrics.tsv"), sep = "\t")
cat(length(files), "dataset-arm runs done in total\n")
