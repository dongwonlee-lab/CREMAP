// CREMAP_IRLS_cpp.cpp
// Memory-efficient IRLS: processes sparse count matrix column-by-column
// instead of densifying the full n x p matrix.
//
// Matches scMultiMap_IRLS.R exactly in algorithm and guard conditions.
// OpenMP parallelized over features (columns).

#include <RcppArmadillo.h>
#include <stdint.h>
extern "C" { extern uintptr_t R_CStackLimit; }
#ifdef _OPENMP
#include <omp.h>
#endif
// [[Rcpp::depends(RcppArmadillo)]]

using namespace Rcpp;
using namespace arma;

// Helper: reconstruct fitted mean vector m_j (length n) from mu_mat row j
// m_j[i] = seq_depth[i] * sum_k(bsample_mtx[i,k] * mu_mat(j,k))
static inline vec reconstruct_mj(const vec& seq_depth, const imat& bsample_mtx,
                                  const mat& mu_mat, int j) {
  int n = seq_depth.n_elem;
  int K = bsample_mtx.n_cols;
  vec mj(n);
  if (K == 1) {
    double mu_j = mu_mat(j, 0);
    for (int i = 0; i < n; i++) {
      mj(i) = seq_depth(i) * mu_j;
    }
  } else {
    for (int i = 0; i < n; i++) {
      double val = 0.0;
      for (int k = 0; k < K; k++) {
        if (bsample_mtx(i, k)) {
          val = mu_mat(j, k);
          break;  // each cell belongs to exactly one sample
        }
      }
      mj(i) = seq_depth(i) * val;
    }
  }
  return mj;
}

// Helper: compute median of positive elements
static double median_positive(const vec& v) {
  std::vector<double> pos;
  pos.reserve(v.n_elem);
  for (uword i = 0; i < v.n_elem; i++) {
    if (v(i) > 0 && std::isfinite(v(i))) {
      pos.push_back(v(i));
    }
  }
  if (pos.empty()) return 1.0;
  std::sort(pos.begin(), pos.end());
  size_t n = pos.size();
  if (n % 2 == 0) {
    return (pos[n / 2 - 1] + pos[n / 2]) / 2.0;
  } else {
    return pos[n / 2];
  }
}

//' Sparse column-by-column IRLS
//'
//' Memory-efficient reimplementation of scMultiMap_IRLS that processes
//' the sparse count matrix one column at a time, never materializing
//' the full n x p fitted mean matrix M.
//'
//' @param X Sparse n x p count matrix (dgCMatrix)
//' @param seq_depth Length-n sequencing depth vector
//' @param bsample_mtx n x K integer indicator matrix (1 = cell belongs to sample k)
//' @param irls Whether to run IRLS iterations (TRUE) or OLS only (FALSE)
//' @param verbose Print convergence messages
//' @return List with mu (p x K matrix), sigma_sq (length p), theta_median (length K or scalar)
// [[Rcpp::export]]
List CREMAP_IRLS_cpp(const arma::sp_mat& X,
                     const arma::vec& seq_depth,
                     const arma::imat& bsample_mtx,
                     bool irls = true,
                     bool verbose = false) {
  int n = X.n_rows;
  int p = X.n_cols;
  int K = bsample_mtx.n_cols;

  // Pre-compute per-sample cell indices
  std::vector<uvec> sample_idx(K);
  for (int k = 0; k < K; k++) {
    std::vector<uword> idx;
    for (int i = 0; i < n; i++) {
      if (bsample_mtx(i, k)) idx.push_back(i);
    }
    sample_idx[k] = conv_to<uvec>::from(idx);
  }

  vec seq_depth_sq = square(seq_depth);
  double seq_4 = accu(square(seq_depth_sq));  // sum(s^4)

  // Pre-compute per-sample sum of seq_depth_sq
  vec sample_seq_sq_sum(K);
  for (int k = 0; k < K; k++) {
    sample_seq_sq_sum(k) = accu(seq_depth_sq(sample_idx[k]));
  }

  // --- OLS initialization (column by column, parallelized) ---
  mat mu_mat(p, K);
  vec sigma2(p);

  // Disable R's stack checking during OpenMP parallel regions
  uintptr_t old_stack_limit = R_CStackLimit;
  R_CStackLimit = (uintptr_t)-1;

  #pragma omp parallel for schedule(dynamic, 64)
  for (int j = 0; j < p; j++) {
    // Densify column j
    vec xj(vec(X.col(j)));

    // Compute mu for each sample
    for (int k = 0; k < K; k++) {
      const uvec& idx = sample_idx[k];
      double num = dot(xj(idx), seq_depth(idx));
      mu_mat(j, k) = num / sample_seq_sq_sum(k);
    }

    // Reconstruct m_j and compute sigma2
    vec mj = reconstruct_mj(seq_depth, bsample_mtx, mu_mat, j);
    vec xc = xj - mj;
    sigma2(j) = dot(square(xc) - mj, seq_depth_sq) / seq_4;
  }

  // If not doing IRLS, return OLS results
  if (!irls) {
    R_CStackLimit = old_stack_limit;
    return List::create(
      Named("mu") = mu_mat,
      Named("sigma_sq") = sigma2,
      Named("theta_median") = R_NaReal
    );
  }

  // --- IRLS iterations ---
  mat theta = mu_mat;  // will be overwritten
  vec theta_med_cell(n);
  int iter = 0;
  double delta = R_PosInf;

  while (delta > 0.05 && iter <= 10) {
    mat theta_previous = theta;

    // Compute theta = mu_mat^2 / sigma2 (p x K)
    for (int k = 0; k < K; k++) {
      for (int j = 0; j < p; j++) {
        theta(j, k) = mu_mat(j, k) * mu_mat(j, k) / sigma2(j);
      }
    }

    // Compute per-sample theta median and broadcast to cells
    vec theta_med_sample(K);
    for (int k = 0; k < K; k++) {
      theta_med_sample(k) = median_positive(theta.col(k));
      const uvec& idx = sample_idx[k];
      for (uword ii = 0; ii < idx.n_elem; ii++) {
        theta_med_cell(idx(ii)) = theta_med_sample(k);
      }
    }

    // Guard: theta < 0 -> Inf
    for (uword i = 0; i < theta.n_elem; i++) {
      if (theta(i) < 0) theta(i) = datum::inf;
    }

    // IRLS update: column by column (parallelized)
    #pragma omp parallel for schedule(dynamic, 64)
    for (int j = 0; j < p; j++) {
      vec xj(vec(X.col(j)));
      vec mj = reconstruct_mj(seq_depth, bsample_mtx, mu_mat, j);

      // Weights: w = m + m^2 / theta_median
      vec wj = mj + square(mj) / theta_med_cell;
      // Guard: w[NA|<=0] = 1
      for (int i = 0; i < n; i++) {
        if (!std::isfinite(wj(i)) || wj(i) <= 0) wj(i) = 1.0;
      }

      // Update mu: mu(j,k) = sum(x/w * s, idx_k) / sum(s^2/w, idx_k)
      for (int k = 0; k < K; k++) {
        const uvec& idx = sample_idx[k];
        double num = 0.0, den = 0.0;
        for (uword ii = 0; ii < idx.n_elem; ii++) {
          uword i = idx(ii);
          num += xj(i) / wj(i) * seq_depth(i);
          den += seq_depth_sq(i) / wj(i);
        }
        mu_mat(j, k) = num / den;
      }

      // Reconstruct new m_j for sigma2 update
      mj = reconstruct_mj(seq_depth, bsample_mtx, mu_mat, j);
      vec xc = xj - mj;

      // h = (m^2/theta_median + m)^2
      vec hj = square(square(mj) / theta_med_cell + mj);
      // Guard: h[<=0] = 1
      for (int i = 0; i < n; i++) {
        if (hj(i) <= 0) hj(i) = 1.0;
      }

      // sigma2(j) = sum((xc^2 - m)/h * s^2) / sum(s^4/h)
      double num_s = 0.0, den_s = 0.0;
      for (int i = 0; i < n; i++) {
        double s2 = seq_depth_sq(i);
        num_s += (xc(i) * xc(i) - mj(i)) / hj(i) * s2;
        den_s += s2 * s2 / hj(i);
      }
      sigma2(j) = num_s / den_s;
    }

    // Recompute theta for convergence check
    theta = mu_mat;
    for (int k = 0; k < K; k++) {
      for (int j = 0; j < p; j++) {
        theta(j, k) = mu_mat(j, k) * mu_mat(j, k) / sigma2(j);
      }
    }

    // Convergence: max |log(theta_new / theta_old)| for positive entries
    delta = 0.0;
    for (uword i = 0; i < theta.n_elem; i++) {
      if (theta(i) > 0 && theta_previous(i) > 0 &&
          std::isfinite(theta(i)) && std::isfinite(theta_previous(i))) {
        double d = std::abs(std::log(theta(i) / theta_previous(i)));
        if (std::isfinite(d) && d > delta) delta = d;
      }
    }

    iter++;
  }

  if (iter == 10 && delta > 0.05 && verbose) {
    Rcpp::Rcout << "IRLS failed to converge after 10 iterations." << std::endl;
  } else if (verbose) {
    Rcpp::Rcout << "IRLS converged after " << iter << " iterations." << std::endl;
  }

  // Final theta median computation
  for (int k = 0; k < K; k++) {
    for (int j = 0; j < p; j++) {
      theta(j, k) = mu_mat(j, k) * mu_mat(j, k) / sigma2(j);
    }
  }
  // Guard: theta < 0 -> Inf
  for (uword i = 0; i < theta.n_elem; i++) {
    if (theta(i) < 0) theta(i) = datum::inf;
  }

  vec theta_med_final(K);
  for (int k = 0; k < K; k++) {
    theta_med_final(k) = median_positive(theta.col(k));
    const uvec& idx = sample_idx[k];
    for (uword ii = 0; ii < idx.n_elem; ii++) {
      theta_med_cell(idx(ii)) = theta_med_final(k);
    }
  }

  R_CStackLimit = old_stack_limit;

  return List::create(
    Named("mu") = mu_mat,
    Named("sigma_sq") = sigma2,
    Named("theta_median") = theta_med_cell
  );
}
