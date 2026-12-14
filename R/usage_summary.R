#' Flags on significant usage (DPU) sites and summary per protein
#'
#' A significant usage site is conditional on things that the p-value does not show. This function adds them
#' to the usage results, so that they can be reported with every significant site:
#' * the **protein change** of the site (`protein_log2FC`, on the samples with both values). The
#'   usage test assumes that a site follows its protein one to one; a significant site on a site whose protein
#'   changes a lot (`large_protein_change`) depends most on this assumption (see
#'   [usage_beta_check()]);
#' * the **replication** behind the test: complete site-protein pairs per group and, for
#'   experiments with several TMT mixtures, the number of mixtures in which the site has complete
#'   pairs. A site quantified in a single mixture (`single_mixture`) is tested without replication
#'   of the mixture: its significant sites are exploratory and are best reported separately from the sites
#'   replicated across mixtures. `counts` gives, per contrast, the significant sites of the two classes and
#'   the significant sites on the replicated sites when the Benjamini-Hochberg adjustment is recomputed over
#'   these sites only (`significant_replicated_readjusted`);
#'   A test with fewer than three complete pairs in a group (`few_pairs`) estimates the site's
#'   variance from very few values; with two samples per condition, every test is in this case;
#' * the **protein** of each significant site. The unit of inference of the usage test is the site: the FDR
#'   applies to the list of sites of a contrast, not to the proteins that carry them, nor to
#'   pathways or kinases. Sites of the same protein are not independent findings: the `proteins`
#'   table gives, per protein and contrast, the sites tested and significant, and a protein-level
#'   screening test of "at least one site of this protein changes in usage": the Simes
#'   combination of the p-values of its sites (`simes_pvalue`), adjusted over the proteins of the
#'   contrast by Benjamini-Hochberg (`protein_adj_pvalue`). Use it for statements about proteins;
#'   counting the proteins with at least one significant site does not control an error rate.
#'
#' The flags do not change the site-level tests. The protein-level screening test relies on the
#' same assumption as the site-level adjustment (positive dependence between the sites of a
#' protein); it was checked in simulations with sites clustered on proteins (DiffPTM article,
#' Supplementary Note 4), not on real data with known truth.
#'
#' `protein_log2FC` is the difference between the two groups of the mean protein log2 intensity,
#' computed on the complete pairs of the site, i.e. on the samples that enter the paired usage
#' test. It is not the protein-level test (`protein_DPA`), which uses every sample of the protein.
#' Without missing values and without a mixture term, `usage_log2FC` equals the site change on
#' the same samples minus `protein_log2FC`.
#'
#' @param x a `ptm_experiment` after [match_ptm_to_protein()].
#' @param res tidy results from [run_methods()] or a method function, including `ptm_DPU` rows.
#' @param contrasts contrasts used for `res`, see [make_contrasts()].
#' @param fdr adjusted p-value threshold of significance.
#' @param protein_change absolute protein log2 fold change above which a significant site is flagged as
#'   depending on the unit protein coefficient (default 1, a two-fold change).
#' @return a list with three data frames: `sites` (one row per tested site, contrast and method),
#'   `proteins` (one row per protein with at least one tested site, contrast and method, with
#'   `simes_pvalue` and `protein_adj_pvalue`) and `counts` (one row per contrast and method).
#' @examples
#' sim <- simulate_ptm_features(n_rep = 3, n_proteins = 300, n_sites = 200, seed = 1)
#' x <- match_ptm_to_protein(filter_min_observed(sim_to_experiment(sim), min_n = 2), "id")
#' ctr <- make_contrasts(x)
#' res <- method_limma(x, ctr, analyses = "ptm_DPU", pi0_method = "bh")
#' s <- usage_summary(x, res, ctr)
#' s$counts
#' head(s$proteins)
#' @export
usage_summary <- function(x, res, contrasts, fdr = 0.05, protein_change = 1) {
  if (is.null(x$ptm$protein_intensity)) stop("Run match_ptm_to_protein() first")
  res <- res[res$analysis == "ptm_DPU" & !is.na(res$adj_pvalue), , drop = FALSE]
  empty <- list(sites = data.frame(), proteins = data.frame(), counts = data.frame())
  if (!nrow(res)) return(empty)
  S <- x$ptm$intensity; P <- x$ptm$protein_intensity
  paired <- setequal(colnames(S), colnames(P))
  if (paired) P <- P[, colnames(S), drop = FALSE]
  g <- as.character(groups_of(x, "ptm"))
  mix <- x$annotation$ptm$mixture
  has_mix <- paired && !is.null(mix) && !all(is.na(mix)) && length(unique(stats::na.omit(mix))) > 1
  ok <- if (paired) !is.na(S) & !is.na(P) else !is.na(S)
  Pc <- P; if (paired) Pc[!ok] <- NA
  gp <- if (paired) g else as.character(groups_of(x, "protein"))[match(colnames(P), x$annotation$protein$sample)]
  mean_of <- function(M, grp, lv) rowMeans(vapply(lv, function(l) rowMeans(M[, grp == l, drop = FALSE], na.rm = TRUE), numeric(nrow(M))))
  per_contrast <- lapply(seq_len(nrow(contrasts)), function(k) {
    g1 <- trimws(strsplit(contrasts$group1[k], "+", fixed = TRUE)[[1]]); g2 <- trimws(strsplit(contrasts$group2[k], "+", fixed = TRUE)[[1]])
    j <- g %in% c(g1, g2)
    d <- data.frame(feature_id = rownames(S), contrast = contrasts$name[k],
                    protein_log2FC = mean_of(Pc, gp, g1) - mean_of(Pc, gp, g2),
                    n_pairs_group1 = rowSums(ok[, g %in% g1, drop = FALSE]), n_pairs_group2 = rowSums(ok[, g %in% g2, drop = FALSE]),
                    stringsAsFactors = FALSE)
    d$n_mixtures <- if (has_mix) rowSums(vapply(unique(stats::na.omit(mix)), function(m) rowSums(ok[, j & !is.na(mix) & mix == m, drop = FALSE]) > 0,
                                                logical(nrow(S)))) else NA_integer_
    d
  })
  flags <- do.call(rbind, per_contrast)
  m <- match(paste(res$feature_id, res$contrast), paste(flags$feature_id, flags$contrast))
  meta <- x$ptm$meta; im <- match(res$feature_id, meta$feature_id)
  sites <- data.frame(feature_id = res$feature_id,
                      label = if (!is.null(meta$label)) meta$label[im] else res$feature_id,
                      matched_protein = if (!is.null(meta$matched_protein)) meta$matched_protein[im] else NA_character_,
                      method = res$method, contrast = res$contrast, usage_log2FC = res$log2FC, adj_pvalue = res$adj_pvalue,
                      significant = res$adj_pvalue < fdr, stringsAsFactors = FALSE)
  pv <- if ("pvalue" %in% names(res)) res$pvalue else rep(NA_real_, nrow(res))
  sites <- cbind(sites, flags[m, c("protein_log2FC", "n_pairs_group1", "n_pairs_group2", "n_mixtures")])
  sites$large_protein_change <- !is.na(sites$protein_log2FC) & abs(sites$protein_log2FC) > protein_change
  sites$single_mixture <- if (has_mix) sites$n_mixtures <= 1 else NA
  sites$few_pairs <- pmin(sites$n_pairs_group1, sites$n_pairs_group2) < 3
  sites$.p <- pv
  rownames(sites) <- NULL
  key <- paste(sites$matched_protein, sites$contrast, sites$method, sep = "\r")
  simes <- function(p) { p <- sort(p[!is.na(p)]); if (!length(p)) NA_real_ else min(length(p) * p / seq_along(p)) }
  proteins <- do.call(rbind, lapply(split(sites, factor(key, levels = unique(key))), function(d) {
    s <- d[d$significant, , drop = FALSE]
    data.frame(matched_protein = d$matched_protein[1], method = d$method[1], contrast = d$contrast[1],
               protein_log2FC = stats::median(d$protein_log2FC, na.rm = TRUE),
               n_sites_tested = nrow(d), n_sites_significant = nrow(s),
               n_usage_up = sum(s$usage_log2FC > 0), n_usage_down = sum(s$usage_log2FC < 0),
               min_adj_pvalue = min(d$adj_pvalue), simes_pvalue = simes(d$.p),
               significant_sites = paste(s$label, collapse = "; "), stringsAsFactors = FALSE)
  }))
  # protein-level screening: Simes p-value per protein, Benjamini-Hochberg over the proteins of a contrast and method
  proteins$protein_adj_pvalue <- stats::ave(proteins$simes_pvalue, proteins$method, proteins$contrast, FUN = function(p) stats::p.adjust(p, "BH"))
  proteins <- proteins[, c(setdiff(names(proteins), "significant_sites"), "significant_sites")]
  proteins <- proteins[order(proteins$method, proteins$contrast, -proteins$n_sites_significant, proteins$min_adj_pvalue), , drop = FALSE]
  rownames(proteins) <- NULL
  ck <- paste(sites$contrast, sites$method, sep = "\r")
  counts <- do.call(rbind, lapply(split(sites, factor(ck, levels = unique(ck))), function(d) {
    s <- d[d$significant, , drop = FALSE]
    pk <- proteins[proteins$method == d$method[1] & proteins$contrast == d$contrast[1], , drop = FALSE]
    data.frame(method = d$method[1], contrast = d$contrast[1], sites_tested = nrow(d), sites_significant = nrow(s),
               significant_few_pairs = sum(s$few_pairs),
               proteins_tested = nrow(pk), proteins_with_significant_site = length(unique(s$matched_protein)),
               proteins_significant = sum(pk$protein_adj_pvalue < fdr, na.rm = TRUE),
               significant_large_protein_change = sum(s$large_protein_change),
               tested_replicated_mixtures = if (has_mix) sum(!d$single_mixture) else NA_integer_,
               significant_replicated_mixtures = if (has_mix) sum(!s$single_mixture) else NA_integer_,
               significant_replicated_readjusted = if (has_mix && !all(is.na(d$.p)))
                 sum(stats::p.adjust(d$.p[!d$single_mixture], "BH") < fdr, na.rm = TRUE) else NA_integer_,
               tested_single_mixture = if (has_mix) sum(d$single_mixture) else NA_integer_,
               significant_single_mixture = if (has_mix) sum(s$single_mixture) else NA_integer_, stringsAsFactors = FALSE)
  }))
  rownames(counts) <- NULL; sites$.p <- NULL
  list(sites = sites, proteins = proteins, counts = counts)
}
