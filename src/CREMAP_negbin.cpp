// CREMAP_negbin.cpp
// Per-feature Negative Binomial dispersion MLE via Newton-Raphson.
// Column-by-column, same memory model as CREMAP_IRLS: O(n) per feature.
// OpenMP parallelized over features.
//
// Optimization: for x_i=0 cells, digamma(phi)-digamma(phi)=0 and
// trigamma(phi)-trigamma(phi)=0, so we skip the expensive special
// function calls entirely. Only non-zero counts need digamma/trigamma.
// For sparse peaks (~95% zeros), this gives ~10-20x speedup.

#include <RcppArmadillo.h>
#include <stdint.h>
extern "C" { extern uintptr_t R_CStackLimit; }
#ifdef _OPENMP
#include <omp.h>
#endif
// [[Rcpp::depends(RcppArmadillo)]]

using namespace Rcpp;
using namespace arma;

// Helper: reconstruct fitted mean for column j
static inline void reconstruct_mj_nb(vec& mj, const vec& seq_depth,
                                      const mat& mu_mat, int j,
                                      const imat& bsm, int K, int n) {
  if (K == 1) {
    double mu_j = mu_mat(j, 0);
    for (int i = 0; i < n; i++) mj(i) = seq_depth(i) * mu_j;
  } else {
    for (int i = 0; i < n; i++) {
      for (int k = 0; k < K; k++) {
        if (bsm(i, k)) { mj(i) = seq_depth(i) * mu_mat(j, k); break; }
      }
    }
  }
}

//' Per-feature NB dispersion MLE via Newton-Raphson
//'
//' For each feature j, estimates phi_j (NB size parameter) by maximizing
//' the NB log-likelihood on the log(phi) scale.
//' Model: X_ij ~ NB(mu_ij, phi_j) where mu_ij = s_i * mu_j
//' and Var(X_ij) = mu_ij + mu_ij^2 / phi_j.
//'
//' Optimized for sparse data: cells with x_i=0 use simplified formulas
//' that avoid expensive digamma/trigamma calls.
//' OpenMP parallelized over features.
//'
//' @param X Sparse n x p count matrix (dgCMatrix)
//' @param seq_depth Length-n sequencing depth vector
//' @param mu_mat p x K matrix of mu estimates (from IRLS)
//' @param bsample_mtx n x K integer indicator matrix
//' @param sigma_sq_init Length-p MoM sigma_sq for initialization (phi_init = mu^2/sigma_sq)
//' @param max_iter Max Newton-Raphson iterations per feature (default 100)
//' @param tol Convergence tolerance on log-scale score (default 1e-8)
//' @param verbose Print progress
//' @return List with phi_mle (length p) and log_phi_info (length p, Fisher info on log scale)
// [[Rcpp::export]]
Rcpp::List nb_dispersion_mle_cpp(
    const arma::sp_mat& X,
    const arma::vec& seq_depth,
    const arma::mat& mu_mat,
    const arma::imat& bsample_mtx,
    const arma::vec& sigma_sq_init,
    int max_iter = 100,
    double tol = 1e-8,
    bool verbose = false) {

  int n = X.n_rows;
  int p = X.n_cols;
  int K = bsample_mtx.n_cols;

  vec phi_mle(p);
  vec log_phi_info(p);

  uintptr_t old_stack_limit = R_CStackLimit;
  R_CStackLimit = (uintptr_t)-1;

  #pragma omp parallel for schedule(dynamic, 64)
  for (int j = 0; j < p; j++) {
    // Thread-local working vector
    vec mj(n);

    // Extract non-zero entries from sparse column
    vec xj_full(vec(X.col(j)));

    reconstruct_mj_nb(mj, seq_depth, mu_mat, j, bsample_mtx, K, n);

    // Collect indices of non-zero count cells (for digamma path)
    std::vector<int> nz_idx;
    nz_idx.reserve(256);
    for (int i = 0; i < n; i++) {
      if (xj_full(i) > 0 && mj(i) > 1e-10) nz_idx.push_back(i);
    }
    int n_nz = nz_idx.size();

    // Initialize phi from MoM: phi = mu_avg^2 / sigma_sq
    // Use mean mu across samples for K>1 (sigma_sq is already pooled)
    double mu_j = 0.0;
    for (int k = 0; k < K; k++) mu_j += mu_mat(j, k);
    mu_j /= K;
    double phi;
    if (sigma_sq_init(j) > 1e-20 && std::isfinite(sigma_sq_init(j)) &&
        mu_j > 1e-20) {
      phi = mu_j * mu_j / sigma_sq_init(j);
    } else {
      phi = 1.0;
    }
    if (phi <= 0 || !std::isfinite(phi)) phi = 1.0;
    phi = std::max(phi, 1e-8);
    phi = std::min(phi, 1e10);

    double log_phi = std::log(phi);

    for (int iter = 0; iter < max_iter; iter++) {
      phi = std::exp(log_phi);

      // Precompute digamma(phi) and trigamma(phi) once per iteration
      double dg_phi = R::digamma(phi);
      double tg_phi = R::trigamma(phi);
      double inv_phi = 1.0 / phi;

      double score = 0.0;
      double hessian = 0.0;

      // --- Zero-count cells: x_i = 0 ---
      // Score contribution: log(phi/(phi+mu_i)) + mu_i/(phi+mu_i)
      //   (digamma(0+phi) - digamma(phi) = 0)
      // Hessian contribution: 1/phi - 1/(phi+mu_i) - mu_i/(phi+mu_i)^2
      //   (trigamma(0+phi) - trigamma(phi) = 0)
      for (int i = 0; i < n; i++) {
        double mi = mj(i);
        if (mi <= 1e-10) continue;
        double phi_mu = phi + mi;
        double inv_phi_mu = 1.0 / phi_mu;

        score += std::log(phi * inv_phi_mu) + mi * inv_phi_mu;
        hessian += inv_phi - inv_phi_mu - mi * inv_phi_mu * inv_phi_mu;
      }

      // --- Non-zero count cells: add the digamma/trigamma corrections ---
      for (int ii = 0; ii < n_nz; ii++) {
        int i = nz_idx[ii];
        double xi = xj_full(i);
        double mi = mj(i);
        double phi_mu = phi + mi;
        double inv_phi_mu = 1.0 / phi_mu;

        // Add digamma correction to score
        score += R::digamma(xi + phi) - dg_phi;
        // Fix the (mu-x)/(phi+mu) term
        score -= xi * inv_phi_mu;

        // Add trigamma correction to hessian
        hessian += R::trigamma(xi + phi) - tg_phi;
        // Fix the -(mu-x)/(phi+mu)^2 term
        hessian += xi * inv_phi_mu * inv_phi_mu;
      }

      // Transform to log(phi) scale
      double log_score = phi * score;
      double log_hessian = phi * phi * hessian + phi * score;

      // Check convergence
      if (std::abs(log_score) < tol * std::max(1.0, (double)n)) break;

      double step;
      if (log_hessian >= -1e-10) {
        step = 0.5 * (log_score > 0 ? 1.0 : -1.0);
      } else {
        step = -log_score / log_hessian;
        if (std::abs(step) > 2.0) step = 2.0 * (step > 0 ? 1.0 : -1.0);
      }

      log_phi += step;
      log_phi = std::max(log_phi, std::log(1e-8));
      log_phi = std::min(log_phi, std::log(1e10));
    }

    phi = std::exp(log_phi);

    // Final Fisher information on log(phi) scale: -d²l/d(log_phi)²
    double dg_phi_f = R::digamma(phi);
    double tg_phi_f = R::trigamma(phi);
    double inv_phi_f = 1.0 / phi;

    double final_score = 0.0;
    double final_hessian = 0.0;

    // All cells (zero path)
    for (int i = 0; i < n; i++) {
      double mi = mj(i);
      if (mi <= 1e-10) continue;
      double phi_mu = phi + mi;
      double inv_phi_mu = 1.0 / phi_mu;
      final_score += std::log(phi * inv_phi_mu) + mi * inv_phi_mu;
      final_hessian += inv_phi_f - inv_phi_mu - mi * inv_phi_mu * inv_phi_mu;
    }
    // Non-zero correction
    for (int ii = 0; ii < n_nz; ii++) {
      int i = nz_idx[ii];
      double xi = xj_full(i);
      double mi = mj(i);
      double phi_mu = phi + mi;
      double inv_phi_mu = 1.0 / phi_mu;
      final_score += R::digamma(xi + phi) - dg_phi_f - xi * inv_phi_mu;
      final_hessian += R::trigamma(xi + phi) - tg_phi_f + xi * inv_phi_mu * inv_phi_mu;
    }

    double info = -(phi * phi * final_hessian + phi * final_score);

    phi_mle(j) = phi;
    log_phi_info(j) = std::max(info, 0.0);

    if (verbose && (j + 1) % 2000 == 0) {
      #pragma omp critical
      Rcpp::Rcout << "  NB MLE feature " << (j + 1) << "/" << p << std::endl;
    }
  }

  R_CStackLimit = old_stack_limit;

  return Rcpp::List::create(
    Rcpp::Named("phi_mle") = phi_mle,
    Rcpp::Named("log_phi_info") = log_phi_info
  );
}
