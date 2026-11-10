// CREMAP_WLS_cpp.cpp
// Fused sparse WLS loop: processes all genes without densifying
// the full n x p count matrices. Memory: O(n) per gene-peak pair.
// OpenMP parallelized over genes.

#include <RcppArmadillo.h>
#include <stdint.h>
extern "C" { extern uintptr_t R_CStackLimit; }
#ifdef _OPENMP
#include <omp.h>
#endif
// [[Rcpp::depends(RcppArmadillo)]]

using namespace Rcpp;
using namespace arma;

// Helper: regress out Z from a vector
// coef = (Z'Z)^{-1} Z' resid, resid -= Z * coef
// ZtZ_inv is precomputed once (k x k, tiny).
static inline void regress_out_pcs_wls(arma::vec& resid, const arma::mat& Z,
                                        const arma::mat& ZtZ_inv) {
  arma::vec coef = ZtZ_inv * (Z.t() * resid);
  resid -= Z * coef;
}

//' Fused sparse WLS loop
//'
//' Processes all genes in one Rcpp call, extracting sparse columns
//' on-the-fly without densifying the full count matrices.
//' Memory: O(n) per gene-peak pair, never materializes n x p.
//' OpenMP parallelized over genes.
//'
//' @param X_gene Sparse n x p_gene count matrix (dgCMatrix)
//' @param X_peak Sparse n x p_peak count matrix (dgCMatrix)
//' @param gene_seq_depth Length-n RNA sequencing depths
//' @param peak_seq_depth Length-n ATAC sequencing depths
//' @param gene_mu Length p_gene vector of gene mu values
//' @param peak_mu Length p_peak vector of peak mu values
//' @param gene_sigma_sq Length p_gene variance vector
//' @param peak_sigma_sq Length p_peak variance vector
//' @param theta_gene Shared theta for genes
//' @param theta_peak Shared theta for peaks
//' @param gene_col_idx Integer vector of gene column indices (0-based)
//' @param peak_col_idx_list List of integer vectors per gene (0-based)
//' @param Z_gene_or_null PLS-SVD matrix for genes (n x k) or R_NilValue
//' @param Z_peak_or_null PLS-SVD matrix for peaks (n x k) or R_NilValue
//' @param verbose Print progress
//' @param gene_phi_or_null Per-feature phi for genes (NB MLE), or R_NilValue
//' @param peak_phi_or_null Per-feature phi for peaks (NB MLE), or R_NilValue
//' @return List with pval, test_stat, covar vectors
// [[Rcpp::export]]
Rcpp::List CREMAP_WLS_sparse_loop_cpp(
    const arma::sp_mat& X_gene,
    const arma::sp_mat& X_peak,
    const arma::vec& gene_seq_depth,
    const arma::vec& peak_seq_depth,
    const arma::vec& gene_mu,
    const arma::vec& peak_mu,
    const arma::vec& gene_sigma_sq,
    const arma::vec& peak_sigma_sq,
    double theta_gene,
    double theta_peak,
    const Rcpp::IntegerVector& gene_col_idx,
    const Rcpp::List& peak_col_idx_list,
    SEXP Z_gene_or_null,
    SEXP Z_peak_or_null,
    bool verbose,
    SEXP gene_phi_or_null = R_NilValue,
    SEXP peak_phi_or_null = R_NilValue) {

  int n = X_gene.n_rows;
  int n_genes = gene_col_idx.size();

  bool do_adjust_gene = !Rf_isNull(Z_gene_or_null);
  bool do_adjust_peak = !Rf_isNull(Z_peak_or_null);
  arma::mat Z_gene, Z_peak;
  arma::mat ZtZ_inv_gene, ZtZ_inv_peak;
  if (do_adjust_gene) {
    Z_gene = Rcpp::as<arma::mat>(Z_gene_or_null);
    ZtZ_inv_gene = arma::inv_sympd(Z_gene.t() * Z_gene);
  }
  if (do_adjust_peak) {
    Z_peak = Rcpp::as<arma::mat>(Z_peak_or_null);
    ZtZ_inv_peak = arma::inv_sympd(Z_peak.t() * Z_peak);
  }

  // Per-feature phi for NB MLE (overrides shared theta when present)
  bool use_feature_phi = !Rf_isNull(gene_phi_or_null);
  arma::vec gene_phi_vec, peak_phi_vec;
  if (use_feature_phi) {
    gene_phi_vec = Rcpp::as<arma::vec>(gene_phi_or_null);
    peak_phi_vec = Rcpp::as<arma::vec>(peak_phi_or_null);
  }

  vec s_gp = gene_seq_depth % peak_seq_depth;

  // Pre-extract all R objects into thread-safe C++ vectors before OpenMP.
  // Rcpp::List/IntegerVector access calls VECTOR_ELT/INTEGER which can
  // manipulate R's SEXP refcounts, which is not thread-safe under concurrent access.
  std::vector<int> gene_col_vec(n_genes);
  for (int ig = 0; ig < n_genes; ig++) gene_col_vec[ig] = gene_col_idx[ig];

  std::vector<std::vector<int>> peak_cols_vec(n_genes);
  std::vector<int> gene_offset(n_genes);
  int total_pairs = 0;
  for (int ig = 0; ig < n_genes; ig++) {
    Rcpp::IntegerVector pidx = peak_col_idx_list[ig];
    int np = pidx.size();
    peak_cols_vec[ig].resize(np);
    for (int j = 0; j < np; j++) peak_cols_vec[ig][j] = pidx[j];
    gene_offset[ig] = total_pairs;
    total_pairs += np;
  }

  Rcpp::NumericVector out_pval(total_pairs);
  Rcpp::NumericVector out_ts(total_pairs);
  Rcpp::NumericVector out_covar(total_pairs);

  // Disable R's stack checking during OpenMP parallel region.
  // R's stack checker compares the current stack pointer against the main
  // thread's stack base. In OpenMP worker threads, the stack lives at a
  // completely different address, causing R to report absurdly large "stack
  // usage" (e.g., 200GB) and abort. Setting R_CStackLimit = -1 disables
  // the check. Safe here because we make no recursive R calls.
  uintptr_t old_stack_limit = R_CStackLimit;
  R_CStackLimit = (uintptr_t)-1;

  #pragma omp parallel for schedule(dynamic, 1)
  for (int ig = 0; ig < n_genes; ig++) {
    if (verbose && (ig + 1) % 500 == 0) {
      #pragma omp critical
      Rcpp::Rcout << "  Gene " << (ig + 1) << "/" << n_genes << std::endl;
    }

    int g_col = gene_col_vec[ig];
    const std::vector<int>& peak_cols = peak_cols_vec[ig];
    int n_peaks = peak_cols.size();
    int my_offset = gene_offset[ig];

    // Thread-local working vectors
    vec m_gene_vec(n);
    vec m_peak_vec(n);
    vec w_gene_vec(n);
    vec var_gene_vec(n);

    // Densify gene column
    vec x_gene(vec(X_gene.col(g_col)));

    // Reconstruct gene fitted mean
    double mu_g = gene_mu(g_col);
    for (int i = 0; i < n; i++) m_gene_vec(i) = gene_seq_depth(i) * mu_g;

    // Gene weights: w = m + m^2/theta (or m^2/phi for NegBin)
    double disp_g = use_feature_phi ? gene_phi_vec(g_col) : theta_gene;
    for (int i = 0; i < n; i++) {
      double m = m_gene_vec(i);
      double w = m + m * m / disp_g;
      w_gene_vec(i) = (std::isfinite(w) && w > 0) ? w : 1.0;
    }

    // Gene variance: var = m + s^2 * sigma_sq
    double g_sigma_sq = gene_sigma_sq(g_col);
    for (int i = 0; i < n; i++) {
      var_gene_vec(i) = m_gene_vec(i) + gene_seq_depth(i) * gene_seq_depth(i) * g_sigma_sq;
    }

    // Gene residual (possibly adjusted)
    vec resid_gene = x_gene - m_gene_vec;
    if (do_adjust_gene) {
      regress_out_pcs_wls(resid_gene, Z_gene, ZtZ_inv_gene);
    }

    // Loop over candidate peaks for this gene
    for (int jp = 0; jp < n_peaks; jp++) {
      int p_col = peak_cols[jp];

      // Densify peak column
      vec x_peak(vec(X_peak.col(p_col)));

      // Reconstruct peak fitted mean
      double mu_p = peak_mu(p_col);
      for (int i = 0; i < n; i++) m_peak_vec(i) = peak_seq_depth(i) * mu_p;

      // Peak residual (possibly adjusted)
      vec resid_peak = x_peak - m_peak_vec;
      if (do_adjust_peak) {
        regress_out_pcs_wls(resid_peak, Z_peak, ZtZ_inv_peak);
      }

      // Fused WLS: numerator, denominator, variance in one pass
      double p_sigma_sq = peak_sigma_sq(p_col);
      double disp_p = use_feature_phi ? peak_phi_vec(p_col) : theta_peak;
      double numer = 0.0, deno_wsum = 0.0, deno_var = 0.0;
      for (int i = 0; i < n; i++) {
        double m_p = m_peak_vec(i);
        double w_p = m_p + m_p * m_p / disp_p;
        if (!std::isfinite(w_p) || w_p <= 0) w_p = 1.0;

        double var_p = m_p + peak_seq_depth(i) * peak_seq_depth(i) * p_sigma_sq;
        double gw = w_gene_vec(i) * w_p;
        double sg = s_gp(i);
        double g_inv = 1.0 / gw;

        numer += resid_gene(i) * resid_peak(i) * g_inv * sg;
        deno_wsum += sg * sg * g_inv;
        deno_var += var_gene_vec(i) * var_p * g_inv * g_inv * sg * sg;
      }

      int idx = my_offset + jp;
      out_covar[idx] = numer / deno_wsum;
      out_ts[idx] = numer / std::sqrt(deno_var);
      out_pval[idx] = 2.0 * R::pnorm(-std::abs(out_ts[idx]), 0.0, 1.0, 1, 0);
    }
  }

  R_CStackLimit = old_stack_limit;

  return Rcpp::List::create(
    Rcpp::Named("pval") = out_pval,
    Rcpp::Named("test_stat") = out_ts,
    Rcpp::Named("covar") = out_covar
  );
}
