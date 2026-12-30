# test_ccs_diff.R

#' Permutation test for a cell-type difference in mean CCS
#'
#' Pools the raw-significant genes of two cell types within a cohort and
#' randomly reassigns cell-type labels (preserving group sizes), B times.
#' @param ccs_a, ccs_b numeric vectors of CCS values for the two cell types.
#' @param B number of permutations (default 10000).
#' @param seed RNG seed used only for this call (default 42); set to NULL to keep the global RNG state.
#' @return list(obs_diff, perm_p, B).
#' @export
test_ccs_diff <- function(ccs_a, ccs_b, B = 10000, seed = 42) {
  if (!is.null(seed)) set.seed(seed)
  obs <- mean(ccs_a) - mean(ccs_b)
  n_a <- length(ccs_a); pool <- c(ccs_a, ccs_b)
  diffs <- numeric(B)
  for (b in seq_len(B)) {
    idx <- sample.int(length(pool))
    diffs[b] <- mean(pool[idx[seq_len(n_a)]]) - mean(pool[idx[(n_a + 1):length(pool)]])
  }
  list(obs_diff = obs,
       perm_p = (1 + sum(abs(diffs) >= abs(obs))) / (B + 1),
       B = B, seed = seed)
}

