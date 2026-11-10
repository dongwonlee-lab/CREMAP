#' @title WLS Dispatcher and Sparse Loop
#'
#' @description WLS with optional cross-modal residual adjustment (step 2 of CREMAP).


#' WLS with optional cross-modal residual adjustment
#'
#' Implements the 2nd step of CREMAP: estimate and infer peak-gene association
#' with WLS, optionally regressing out cross-modal PLS-SVD components from
#' residuals before computing the cross-product.
#'
#' @param count_list A list of two sparse count matrices (n x p_gene, n x p_peak).
#' @param seq_depth_list A list of two length-n sequencing depth vectors.
#' @param pairs_df A data frame with columns gene and peak.
#' @param irls_list A list of two IRLS result lists (gene, peak).
#' @param adjust_pcs Number of cross-modal PLS-SVD components to regress out
#'   (0 = no adjustment).
#' @param pc_seed Random seed for the PLS-SVD step.
#' @param nb_phi_list List of two per-feature phi vectors (NB MLE), or NULL.
#' @param verbose Print progress messages.
#'
#' @return A data.frame with columns gene, peak, pval, test_stat, covar.
#' @export
CREMAP_WLS <- function(count_list,
                       seq_depth_list,
                       pairs_df,
                       irls_list,
                       adjust_pcs = 2,
                       pc_seed = 42,
                       nb_phi_list = NULL,
                       verbose = FALSE) {

  # --- Compute cross-modal PLS-SVD components if adjustment requested ---
  Z_gene <- NULL
  Z_peak <- NULL
  pc_res <- NULL
  if (adjust_pcs > 0) {
    if (verbose) message("Computing cross-modal PLS-SVD for residual adjustment (k=",
                         adjust_pcs, ")...")
    pc_res <- compute_cross_modal_pcs(count_list, seq_depth_list, irls_list,
                                      k = adjust_pcs, seed = pc_seed,
                                      verbose = verbose)
    Z_gene <- pc_res$Z_gene
    Z_peak <- pc_res$Z_peak
  }

  # --- WLS per gene (fused C++ loop) ---
  if (verbose) message(sprintf("Running WLS for %i unique genes...", length(unique(pairs_df$gene))))
  wls_main <- cremap_wls_sparse_loop(count_list, seq_depth_list, pairs_df,
                                     irls_list, Z_gene, Z_peak,
                                     nb_phi_list, verbose)
  attr(wls_main, "pc_res") <- pc_res
  wls_main
}


#' Fused sparse WLS loop
#'
#' Runs the entire WLS gene loop in C++, extracting sparse columns
#' directly without densifying the full count matrices.
#'
#' @param count_list List of two count matrices (can be sparse).
#' @param seq_depth_list List of two sequencing depth vectors.
#' @param pairs_df Data frame with gene and peak columns.
#' @param irls_list List of two IRLS result lists.
#' @param Z_gene n x k matrix for gene residual adjustment (NULL = no adjustment).
#' @param Z_peak n x k matrix for peak residual adjustment (NULL = no adjustment).
#' @param nb_phi_list List of two per-feature phi vectors (NB MLE), or NULL.
#' @param verbose Print progress.
#' @return data.frame with gene, peak, pval, test_stat, covar.
cremap_wls_sparse_loop <- function(count_list, seq_depth_list, pairs_df,
                                   irls_list, Z_gene, Z_peak,
                                   nb_phi_list = NULL,
                                   verbose = FALSE) {
  # Ensure sparse dgCMatrix
  X_gene <- count_list[[1]]
  X_peak <- count_list[[2]]
  if (!inherits(X_gene, "dgCMatrix")) X_gene <- methods::as(X_gene, "dgCMatrix")
  if (!inherits(X_peak, "dgCMatrix")) X_peak <- methods::as(X_peak, "dgCMatrix")

  # Build gene-to-peak index mapping:
  # For each unique gene, which columns of X_peak correspond to its candidate peaks?
  unique_genes <- unique(pairs_df$gene)
  gene_col_names <- colnames(X_gene)
  peak_col_names <- colnames(X_peak)

  # Gene column index (0-based for C++)
  gene_col_idx <- match(unique_genes, gene_col_names) - 1L

  # For each gene, peak column indices (0-based)
  peak_col_idx_list <- lapply(unique_genes, function(g) {
    peaks <- pairs_df$peak[pairs_df$gene == g]
    match(peaks, peak_col_names) - 1L
  })

  # Prepare mu and sigma_sq vectors
  gene_mu <- irls_list[[1]]$mu[gene_col_names]
  peak_mu <- irls_list[[2]]$mu[peak_col_names]
  gene_sigma_sq <- irls_list[[1]]$sigma_sq[gene_col_names]
  peak_sigma_sq <- irls_list[[2]]$sigma_sq[peak_col_names]
  theta_gene <- irls_list[[1]]$theta  # scalar
  theta_peak <- irls_list[[2]]$theta  # scalar

  # Prepare NB per-feature phi if available
  gene_phi <- if (!is.null(nb_phi_list)) as.numeric(nb_phi_list[[1]][gene_col_names]) else NULL
  peak_phi <- if (!is.null(nb_phi_list)) as.numeric(nb_phi_list[[2]][peak_col_names]) else NULL

  # When using NegBin phi, update sigma_sq to NB-derived: mu^2/phi
  if (!is.null(nb_phi_list)) {
    gene_sigma_sq <- as.numeric(gene_mu)^2 / gene_phi
    peak_sigma_sq <- as.numeric(peak_mu)^2 / peak_phi
  }

  result <- CREMAP_WLS_sparse_loop_cpp(
    X_gene, X_peak,
    seq_depth_list[[1]], seq_depth_list[[2]],
    as.numeric(gene_mu), as.numeric(peak_mu),
    as.numeric(gene_sigma_sq), as.numeric(peak_sigma_sq),
    theta_gene, theta_peak,
    gene_col_idx, peak_col_idx_list,
    Z_gene, Z_peak, verbose,
    gene_phi, peak_phi
  )

  # Build output data.frame
  gene_names <- character(0)
  peak_names <- character(0)
  for (ig in seq_along(unique_genes)) {
    g <- unique_genes[ig]
    g_peaks <- pairs_df$peak[pairs_df$gene == g]
    gene_names <- c(gene_names, rep(g, length(g_peaks)))
    peak_names <- c(peak_names, g_peaks)
  }

  data.frame(
    gene = gene_names,
    peak = peak_names,
    pval = result$pval,
    test_stat = result$test_stat,
    covar = result$covar,
    stringsAsFactors = FALSE
  )
}
