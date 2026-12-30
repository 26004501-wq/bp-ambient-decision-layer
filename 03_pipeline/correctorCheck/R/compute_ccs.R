# compute_ccs.R

#' Corrector Concordance Score (CCS)
#'
#' For each raw-significant gene, CCS is the fraction of correction arms in which the
#' gene remains FDR-significant. A gene absent from a corrector's own gene universe
#' counts as NOT retained (conservative), so all arms share one denominator.
#'
#' @param raw_padj   named numeric vector: raw-analysis BH-adjusted p-values (names = genes).
#' @param padj_list  named list of named numeric vectors: one element per corrector arm,
#'                   each mapping gene -> BH-adjusted p-value (NA/missing = not retained).
#' @param alpha      FDR threshold (default 0.05).
#' @return data.table with columns gene, n_arms, n_retained, CCS, verdict.
#' @export
compute_ccs <- function(raw_padj, padj_list, alpha = 0.05) {
  stopifnot(is.list(padj_list), length(padj_list) >= 1)
  sig <- names(raw_padj)[!is.na(raw_padj) & raw_padj < alpha]
  if (!length(sig)) {
    return(data.table::data.table(gene = character(), n_arms = integer(),
                                  n_retained = integer(), CCS = numeric(),
                                  verdict = character()))
  }
  arms <- names(padj_list)
  keep_mat <- vapply(padj_list, function(pv) {
    p <- pv[match(sig, names(pv))]
    !is.na(p) & p < alpha
  }, logical(length(sig)))
  storage.mode(keep_mat) <- "numeric"
  rownames(keep_mat) <- sig
  n_retained <- rowSums(keep_mat)
  ccs <- n_retained / length(arms)
  verdict <- ifelse(ccs == 1, "robust", ifelse(ccs == 0, "erased", "tool-specific"))
  out <- data.table::data.table(gene = sig, n_arms = length(arms),
                                n_retained = as.integer(n_retained),
                                CCS = round(ccs, 4), verdict = verdict)
  out
}

#' Cohort-level CCS summary
#'
#' @param ccs_table data.table produced by compute_ccs.
#' @return data.table with verdict counts and mean CCS.
#' @export
summarise_ccs <- function(ccs_table) {
  data.table::data.table(
    n_genes = nrow(ccs_table),
    n_robust = sum(ccs_table$verdict == "robust"),
    n_tool_specific = sum(ccs_table$verdict == "tool-specific"),
    n_erased = sum(ccs_table$verdict == "erased"),
    mean_CCS = round(mean(ccs_table$CCS), 4))
}
