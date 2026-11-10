#' @title Cross-Modal PLS-SVD
#'
#' @description PLS-SVD computation on IRLS residuals for cross-modal adjustment.


#' Compute cross-modal PLS-SVD components from gene and peak residuals
#'
#' Finds shared latent directions across RNA and ATAC residuals via the SVD of
#' the cross-covariance t(A_gene) %*% A_peak of the standardized residual
#' matrices (PLS-SVD / Tucker's inter-battery factor analysis). The residual
#' matrices are never densified: all products use implicit sparse matvecs and
#' the leading singular values are computed with ARPACK (RSpectra).
#'
#' @param count_list List of two sparse count matrices (n x p_gene, n x p_peak).
#' @param seq_depth_list List of two sequencing depth vectors.
#' @param irls_list List of two IRLS result lists.
#' @param k Number of components used for adjustment.
#' @param seed Random seed.
#' @param k_scree Number of singular values (and cell scores) stored for
#'   diagnostics (default 20).
#' @param verbose Print progress.
#' @return List with Z_gene, Z_peak (n x k, unit variance), Z_gene_all,
#'   Z_peak_all (n x k_scree), sigma, k_adj, total_var, loadings_gene,
#'   loadings_peak.
compute_cross_modal_pcs <- function(count_list, seq_depth_list, irls_list,
                                     k = 2, seed = 42, k_scree = 20L,
                                     verbose = FALSE) {
  n <- length(seq_depth_list[[1]])

  X_gene <- count_list[[1]]
  X_peak <- count_list[[2]]
  p_gene <- ncol(X_gene)
  p_peak <- ncol(X_peak)
  p_total <- p_gene + p_peak
  s_gene <- seq_depth_list[[1]]
  s_peak <- seq_depth_list[[2]]
  mu_gene <- irls_list[[1]]$mu  # named vector
  mu_peak <- irls_list[[2]]$mu

  if (verbose) message("  Precomputing column statistics for residual matrix...")

  # === Precompute column means and SDs of residual R = X - diag(s) * mu' ===
  cm_gene <- as.numeric(Matrix::colMeans(X_gene)) - mu_gene * mean(s_gene)
  cm_peak <- as.numeric(Matrix::colMeans(X_peak)) - mu_peak * mean(s_peak)

  col_x2_gene <- as.numeric(Matrix::colSums(X_gene^2)) / n
  col_xs_gene <- as.numeric(Matrix::crossprod(X_gene, s_gene)) / n
  var_gene <- col_x2_gene - 2 * mu_gene * col_xs_gene +
              mu_gene^2 * mean(s_gene^2) - cm_gene^2

  col_x2_peak <- as.numeric(Matrix::colSums(X_peak^2)) / n
  col_xs_peak <- as.numeric(Matrix::crossprod(X_peak, s_peak)) / n
  var_peak <- col_x2_peak - 2 * mu_peak * col_xs_peak +
              mu_peak^2 * mean(s_peak^2) - cm_peak^2

  sd_gene <- sqrt(pmax(var_gene, 0))
  sd_peak <- sqrt(pmax(var_peak, 0))
  sd_gene[!is.finite(sd_gene) | sd_gene < 1e-10] <- Inf
  sd_peak[!is.finite(sd_peak) | sd_peak < 1e-10] <- Inf

  # === Per-modality implicit matvec building blocks ===
  # A_gene @ v (p_gene -> n): scaled gene residual forward multiply
  gene_forward <- function(v) {
    w <- v / sd_gene
    as.numeric(X_gene %*% w) - s_gene * sum(mu_gene * w) - sum(cm_gene * w)
  }

  # A_gene' @ u (n -> p_gene): scaled gene residual transpose multiply
  gene_transpose <- function(u) {
    raw <- as.numeric(Matrix::crossprod(X_gene, u)) -
           mu_gene * sum(s_gene * u) - cm_gene * sum(u)
    raw / sd_gene
  }

  # A_peak @ v (p_peak -> n): scaled peak residual forward multiply
  peak_forward <- function(v) {
    w <- v / sd_peak
    as.numeric(X_peak %*% w) - s_peak * sum(mu_peak * w) - sum(cm_peak * w)
  }

  # A_peak' @ u (n -> p_peak): scaled peak residual transpose multiply
  peak_transpose <- function(u) {
    raw <- as.numeric(Matrix::crossprod(X_peak, u)) -
           mu_peak * sum(s_peak * u) - cm_peak * sum(u)
    raw / sd_peak
  }

  set.seed(seed)
  k_scree <- min(k_scree, n - 1L, p_total)

  # === PLS-SVD: ARPACK SVD of C = t(A_gene) @ A_peak (p_gene x p_peak) ===
  # C @ v = gene_transpose(peak_forward(v))  (p_peak -> p_gene)
  # C' @ u = peak_transpose(gene_forward(u)) (p_gene -> p_peak)
  cc_forward <- function(v) gene_transpose(peak_forward(v))
  cc_transpose <- function(u) peak_transpose(gene_forward(u))

  use_left <- (p_gene <= p_peak)
  eig_dim <- if (use_left) p_gene else p_peak
  k_svd <- min(k_scree, eig_dim - 1L)
  if (k_svd < k) stop("PLS-SVD requires min(p_gene, p_peak) > adjust_pcs (have ",
                       eig_dim, " features, need > ", k, ")")

  if (use_left) {
    eig_op <- function(x, args) cc_forward(cc_transpose(x))
  } else {
    eig_op <- function(x, args) cc_transpose(cc_forward(x))
  }

  if (verbose) message("  PLS-SVD (ARPACK, p_gene=", p_gene,
                       ", p_peak=", p_peak, ", k=", k, ")...")
  if (verbose) message("  Computing top-", k_svd, " singular values via ARPACK ",
                       "(dim=", eig_dim, ")...")

  eig_res <- RSpectra::eigs_sym(eig_op, k = k_svd, which = "LM", n = eig_dim,
                                 opts = list(tol = 1e-8, maxitr = 500))

  d_raw <- sqrt(pmax(eig_res$values, 0))

  if (use_left) {
    U_all <- eig_res$vectors
    V_all <- matrix(0, p_peak, k_svd)
    for (j in seq_len(k_svd)) {
      if (d_raw[j] > 1e-10) V_all[, j] <- cc_transpose(U_all[, j]) / d_raw[j]
    }
  } else {
    V_all <- eig_res$vectors
    U_all <- matrix(0, p_gene, k_svd)
    for (j in seq_len(k_svd)) {
      if (d_raw[j] > 1e-10) U_all[, j] <- cc_forward(V_all[, j]) / d_raw[j]
    }
  }

  # Hutchinson estimate for total variance (||C||_F^2)
  n_hutch <- 10L
  hutch_vecs <- matrix(stats::rnorm(p_peak * n_hutch), nrow = p_peak, ncol = n_hutch)
  total_var_est <- 0
  for (j in seq_len(n_hutch)) {
    y <- cc_forward(hutch_vecs[, j])
    total_var_est <- total_var_est + sum(y^2)
  }
  total_var_est <- total_var_est / n_hutch

  Z_gene_all <- matrix(0, nrow = n, ncol = k_svd)
  Z_peak_all <- matrix(0, nrow = n, ncol = k_svd)
  for (j in seq_len(k_svd)) {
    Z_gene_all[, j] <- gene_forward(U_all[, j])
    Z_peak_all[, j] <- peak_forward(V_all[, j])
  }
  Z_gene_all <- scale(Z_gene_all)
  Z_peak_all <- scale(Z_peak_all)

  Z_gene <- Z_gene_all[, seq_len(k), drop = FALSE]
  Z_peak <- Z_peak_all[, seq_len(k), drop = FALSE]

  rownames(U_all) <- colnames(X_gene)
  rownames(V_all) <- colnames(X_peak)

  n_sigma <- min(length(d_raw), k_scree)

  list(Z_gene = Z_gene, Z_peak = Z_peak,
       Z_gene_all = Z_gene_all, Z_peak_all = Z_peak_all,
       sigma = d_raw[seq_len(n_sigma)],
       k_adj = k,
       total_var = total_var_est,
       loadings_gene = U_all[, seq_len(k), drop = FALSE],
       loadings_peak = V_all[, seq_len(k), drop = FALSE])
}
