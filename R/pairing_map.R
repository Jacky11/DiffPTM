#' Map of the PTM samples and of the proteome samples that are paired
#'
#' The per-site and consensus models pair the site and the protein of one sample. Samples are paired by
#' name: a PTM sample and a proteome sample with the same `sample` name are taken to be the enriched
#' and the total fraction of the same biological sample. `pairing_map()` lists this pairing so that it
#' can be read before any test is run, and warns about the patterns that most often reveal a wrong
#' pairing: samples present in one fraction only, paired samples whose condition differs between the
#' two tables, several runs given the same sample name, and conditions with fewer than two paired
#' samples.
#'
#' @param x a `ptm_experiment`.
#' @return a data frame with one row per sample name: `sample`, `ptm_run` and `proteome_run` (the run
#'   names when they are known, otherwise the sample name), `ptm_group` and `proteome_group` (condition,
#'   with the second factor if any), `ptm_values` and `proteome_values` (number of quantified features
#'   in the sample) and `status` (`"paired"`, `"paired, groups differ"`, `"PTM only"`,
#'   `"proteome only"` or `"duplicated sample name"`). The messages are in the attribute `"warnings"`
#'   (a character vector, empty when nothing is suspicious).
#' @examples
#' sim <- simulate_ptm_features(n_rep = 3, n_proteins = 300, n_sites = 200, seed = 1)
#' x <- sim_to_experiment(sim)
#' pairing_map(x)
#' @seealso [method_limma()], [pairing_advice()]
#' @export
pairing_map <- function(x) {
  tab <- function(k) {
    a <- x$annotation[[k]]; if (is.null(a)) return(NULL)
    M <- x[[k]]$intensity
    data.frame(run = a$sample, sample = a$sample, condition = as.character(a$condition),
               factor = if (is.null(a$factor)) NA_character_ else as.character(a$factor),
               values = if (is.null(M)) NA_integer_ else as.integer(colSums(!is.na(M[, a$sample, drop = FALSE]))), stringsAsFactors = FALSE)
  }
  pairing_table(tab("ptm"), tab("protein"))
}

# Pairing table from two annotation tables (columns run, sample, condition, factor and, optionally, values).
# Used by pairing_map() and by the Design step of the interface, where the run names are still known.
pairing_table <- function(ptm, protein) {
  empty <- data.frame(sample = character(0), ptm_run = character(0), proteome_run = character(0), ptm_group = character(0),
                      proteome_group = character(0), ptm_values = integer(0), proteome_values = integer(0), status = character(0), stringsAsFactors = FALSE)
  if (is.null(ptm) || is.null(protein) || !nrow(ptm) || !nrow(protein)) return(structure(empty, warnings = "No PTM sample or no proteome sample: nothing can be paired."))
  grp <- function(d) { f <- if (is.null(d$factor)) rep(NA_character_, nrow(d)) else as.character(d$factor)
    ifelse(!is.na(f) & nzchar(f), paste(d$condition, f, sep = " / "), as.character(d$condition)) }
  val <- function(d) if (is.null(d$values)) rep(NA_integer_, nrow(d)) else d$values
  one <- function(d, s, col) { i <- which(d$sample == s); if (!length(i)) NA_character_ else paste(unique(as.character(col[i])), collapse = " | ") }
  s <- unique(c(ptm$sample, protein$sample)); gq <- grp(ptm); gp <- grp(protein)
  out <- data.frame(sample = s,
    ptm_run = vapply(s, function(z) one(ptm, z, ptm$run), ""), proteome_run = vapply(s, function(z) one(protein, z, protein$run), ""),
    ptm_group = vapply(s, function(z) one(ptm, z, gq), ""), proteome_group = vapply(s, function(z) one(protein, z, gp), ""),
    ptm_values = vapply(s, function(z) { i <- which(ptm$sample == z); if (length(i) == 1) as.integer(val(ptm)[i]) else NA_integer_ }, 1L),
    proteome_values = vapply(s, function(z) { i <- which(protein$sample == z); if (length(i) == 1) as.integer(val(protein)[i]) else NA_integer_ }, 1L),
    stringsAsFactors = FALSE, row.names = NULL)
  dup <- s %in% c(ptm$sample[duplicated(ptm$sample)], protein$sample[duplicated(protein$sample)])
  out$status <- ifelse(dup, "duplicated sample name", ifelse(is.na(out$ptm_run), "proteome only", ifelse(is.na(out$proteome_run), "PTM only",
                ifelse(out$ptm_group == out$proteome_group, "paired", "paired, groups differ"))))
  w <- character(0); n <- function(st) sum(out$status == st); lst <- function(st) paste(utils::head(out$sample[out$status == st], 6), collapse = ", ")
  paired <- out$status %in% c("paired", "paired, groups differ")
  if (n("duplicated sample name")) w <- c(w, sprintf("%d sample name(s) are given to several runs of one table (%s): one PTM run must correspond to one proteome run.", n("duplicated sample name"), lst("duplicated sample name")))
  if (n("paired, groups differ")) w <- c(w, sprintf("%d paired sample(s) have a different condition in the PTM and in the proteome table (%s): check the sample names.", n("paired, groups differ"), lst("paired, groups differ")))
  if (!any(paired)) w <- c(w, "No PTM sample has a proteome sample of the same name: the two fractions are treated as different samples, and no site can be paired with its protein.")
  else {
    if (n("PTM only")) w <- c(w, sprintf("%d PTM sample(s) have no proteome sample of the same name (%s): they do not enter the paired models.", n("PTM only"), lst("PTM only")))
    if (n("proteome only")) w <- c(w, sprintf("%d proteome sample(s) have no PTM sample of the same name (%s): they do not enter the paired models.", n("proteome only"), lst("proteome only")))
    g <- table(factor(out$ptm_group[paired], levels = unique(stats::na.omit(out$ptm_group))))
    if (any(g < 2)) w <- c(w, sprintf("Fewer than two paired samples in: %s. A usage test needs at least two complete pairs per condition.", paste(names(g)[g < 2], collapse = ", ")))
  }
  structure(out, warnings = w)
}
