# Example dataset of the package (inst/extdata/example), read by the "Load example dataset" button of the app.
# A simulated label-free experiment whose variances are close to those of real datasets: the protein residual
# standard deviation is about 0.1 log2 unit, the site variance about five times the protein variance, the variances
# differ from site to site, and the median effective site-protein correlation is below 0.1.
# Usage, from the root of the package sources: Rscript inst/scripts/make_example_dataset.R
suppressMessages(devtools::load_all(".", quiet = TRUE))
sim <- simulate_ptm_features(n_rep = 4, n_proteins = 1500, n_sites = 800, rho = 0.1, rate = c(0.1, 0.2), pi_mcar = 0.5, seed = 1,
                             sd_rb = 0.10, sd_r = 0.08, sd_heterogeneity = 0.5, site_sd_factor = 2.44)
x <- sim_to_experiment(sim)
samples <- colnames(x$ptm$intensity)
new <- paste0(ifelse(sub("_.*", "", samples) == "A", "control", "treated"), "_", sub(".*_", "", samples))
raw <- function(M) { M <- 2^M; colnames(M) <- paste0("intensity_", new); M }
prot <- data.frame(protein_id = x$protein$meta$feature_id, gene = sub("^PROT0*", "GENE", x$protein$meta$feature_id),
                   raw(x$protein$intensity[, samples]), check.names = FALSE)
m <- x$ptm$meta
ptm <- data.frame(feature_id = m$feature_id, protein_ids = m$protein_ids, gene = sub("^PROT0*", "GENE", m$protein_ids), stripped_sequence = "",
                  modified_sequence = "", residue = m$residue, position = m$position, localization_prob = 0.99, ptm_type = m$ptm_type,
                  raw(x$ptm$intensity[, samples]), check.names = FALSE)
out <- "inst/extdata/example"
w <- function(d, f) utils::write.table(d, file.path(out, f), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
w(prot, "protein.tsv"); w(ptm, "ptm.tsv"); w(data.frame(sample = new, condition = sub("_.*", "", new)), "annotation.tsv")
