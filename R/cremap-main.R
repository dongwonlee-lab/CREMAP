#' CREMAP
#'
#' Run CREMAP to infer cell-type-specific peak-gene associations.
#' This is a memory-efficient reimplementation of scMultiMap with
#' cross-modal residual adjustment (PLS-SVD) to correct for unmodeled
#' cell-state confounding.
#'
#' @param obj A Seurat object of single-cell multimodal data.
#' @param pairs_df A data frame with columns gene and peak.
#' @param gene_assay Name of the gene assay. Default 'RNA'.
#' @param peak_assay Name of the peak assay. Default 'ATAC'.
#' @param seq_depth_list Optional list of two sequencing depth vectors.
#' @param p.adjust.method Method for p.adjust. Default 'BH'.
#' @param model Variance model: "moment" (moment-based shared dispersion, default)
#'   or "mle" (per-feature NB MLE dispersion). Both use quasi-NB in IRLS; this
#'   controls the variance used in WLS (step 2).
#' @param irls Whether to run IRLS (TRUE) or OLS only (FALSE).
#' @param adjust_pcs Number of cross-modal PLS-SVD components to regress out
#'   (default 2, 0 = none).
#' @param pc_seed Random seed for the PLS-SVD step.
#' @param verbose Print progress messages.
#'
#' @return A cremap S3 object. Use results() to extract the pairs data.frame.
#'   Enrich with add_metadata(), decompose_components() before plotting.
#' @export
CREMAP <- function(obj, pairs_df,
                   gene_assay = "RNA", peak_assay = "ATAC",
                   seq_depth_list = NULL,
                   p.adjust.method = "BH",
                   model = "moment",
                   irls = TRUE,
                   adjust_pcs = 2,
                   pc_seed = 42,
                   verbose = FALSE) {
  start_time <- Sys.time()

  model <- match.arg(model, c("moment", "mle"))

  # --- Prepare input data ---
  count_list <- list()
  assay_names <- c(gene_assay, peak_assay)
  if (is.null(seq_depth_list)) {
    seq_depth_list <- list()
  } else {
    names(seq_depth_list) <- assay_names
  }

  for (i in 1:2) {
    mod <- assay_names[i]
    fcounts <- obj[[mod]]$counts
    if (is.null(seq_depth_list[[mod]])) {
      seq_depth_list[[mod]] <- Matrix::colSums(fcounts)
    } else {
      if (length(seq_depth_list[[mod]]) != ncol(fcounts)) {
        stop(sprintf("Sequencing depth length mismatch for %s.", mod))
      }
    }
    unique_features <- unique(pairs_df[[i]])
    int_features <- rownames(fcounts)[rownames(fcounts) %in% unique_features]
    if (length(int_features) < length(unique_features)) {
      warning(sprintf("%i %s features not found in Seurat object.",
                      length(unique_features) - length(int_features), colnames(pairs_df)[i]))
      pairs_df <- pairs_df[pairs_df[[i]] %in% int_features, ]
    }
    # Keep sparse: transpose to n x p dgCMatrix
    count_list[[mod]] <- Matrix::t(fcounts[int_features, , drop = FALSE])
  }

  # --- Step 1: IRLS ---
  message("Start step 1: IRLS")
  irls_res <- list()
  for (i in 1:2) {
    mod <- assay_names[i]
    message(sprintf("  IRLS for %s...", mod))
    X_sp <- count_list[[mod]]
    if (!inherits(X_sp, "dgCMatrix")) {
      X_sp <- methods::as(X_sp, "dgCMatrix")
    }
    bsm <- matrix(1L, nrow = nrow(X_sp), ncol = 1L)
    irls_raw <- CREMAP_IRLS_cpp(X_sp, seq_depth_list[[mod]], bsm,
                                irls = irls, verbose = verbose)
    feat_names <- colnames(count_list[[mod]])
    sigma_sq <- as.numeric(irls_raw$sigma_sq)
    names(sigma_sq) <- feat_names
    n_neg <- sum(sigma_sq < 0)
    if (n_neg > 0 && verbose)
      message(sprintf("  %s: %d/%d features with sigma_sq < 0",
                      mod, n_neg, length(sigma_sq)))
    mu_vec <- as.numeric(irls_raw$mu[, 1])
    names(mu_vec) <- feat_names
    theta_val <- if (irls) irls_raw$theta_median[1] else NA_real_
    irls_res[[mod]] <- list(mu = mu_vec, sigma_sq = sigma_sq, theta = theta_val)
  }

  # --- Step 1b: NB dispersion estimation (mle model only) ---
  nb_phi_list <- NULL
  nb_disp_list <- NULL  # full results for diagnostics
  if (model == "mle") {
    message("Start step 1b: NB dispersion estimation (MLE)")
    nb_phi_list <- list()
    nb_disp_list <- list()
    for (i in 1:2) {
      mod <- assay_names[i]
      message(sprintf("  NB dispersion for %s...", mod))
      X_sp <- count_list[[mod]]
      if (!inherits(X_sp, "dgCMatrix")) X_sp <- methods::as(X_sp, "dgCMatrix")
      feat_names <- colnames(count_list[[mod]])
      nb_res <- estimate_nb_dispersions(X_sp, seq_depth_list[[mod]], irls_res[[mod]],
                                        feat_names, verbose = verbose)
      nb_phi_list[[mod]] <- nb_res$phi_mle
      nb_disp_list[[mod]] <- nb_res
    }
  }

  # --- Step 2: WLS ---
  message("Start step 2: WLS")
  wls_res <- CREMAP_WLS(count_list, seq_depth_list, pairs_df, irls_res,
                        adjust_pcs = adjust_pcs, pc_seed = pc_seed,
                        nb_phi_list = nb_phi_list,
                        verbose = verbose)

  # --- Post-processing ---
  # Extract pc_res before subsetting (which drops attributes)
  pc_res <- attr(wls_res, "pc_res")

  # Match ordering to pairs_df
  pairs <- paste(pairs_df$gene, pairs_df$peak, sep = ".")
  wls_pairs <- paste(wls_res$gene, wls_res$peak, sep = ".")
  wls_res <- wls_res[match(pairs, wls_pairs), ]

  # Adjusted p-values
  wls_res$padj <- stats::p.adjust(wls_res$pval, method = p.adjust.method)

  # Correlation estimates (use NB-derived sigma_sq if available)
  if (!is.null(nb_phi_list)) {
    gene_mu_v <- irls_res[[1]]$mu[match(pairs_df$gene, names(irls_res[[1]]$mu))]
    peak_mu_v <- irls_res[[2]]$mu[match(pairs_df$peak, names(irls_res[[2]]$mu))]
    gene_phi_v <- nb_phi_list[[1]][match(pairs_df$gene, names(nb_phi_list[[1]]))]
    peak_phi_v <- nb_phi_list[[2]][match(pairs_df$peak, names(nb_phi_list[[2]]))]
    gene_var <- gene_mu_v^2 / gene_phi_v
    peak_var <- peak_mu_v^2 / peak_phi_v
  } else {
    gene_var <- irls_res[[1]]$sigma_sq[match(pairs_df$gene, names(irls_res[[1]]$sigma_sq))]
    peak_var <- irls_res[[2]]$sigma_sq[match(pairs_df$peak, names(irls_res[[2]]$sigma_sq))]
  }
  gene_var[gene_var <= 0] <- NA
  peak_var[peak_var <= 0] <- NA
  wls_res$cor <- wls_res$covar / sqrt(gene_var * peak_var)
  # cor is NA when either feature has sigma_sq = 0 (pure Poisson, no detectable overdispersion)
  wls_res$cor[wls_res$cor > 1] <- 1
  wls_res$cor[wls_res$cor < -1] <- -1
  rownames(wls_res) <- NULL

  # --- Extract genomic annotations from pairs_df if available ---
  pair_distances <- if ("distance" %in% names(pairs_df)) pairs_df$distance else NULL
  gene_chr <- if ("gene_chr" %in% names(pairs_df)) {
    gene_chr_map <- stats::setNames(pairs_df$gene_chr, pairs_df$gene)
    gene_chr_map <- gene_chr_map[!duplicated(names(gene_chr_map))]
    mu_gene <- irls_res[[gene_assay]]$mu
    gch <- unname(gene_chr_map[names(mu_gene)])
    gch[is.na(gch)] <- "chrUn"
    gch
  } else NULL

  # --- Reorder columns ---
  col_order <- c("peak", "gene", "pval", "padj", "test_stat", "covar", "cor")
  wls_res <- wls_res[, col_order]

  # --- Build S3 object ---
  cremap_obj <- structure(
    list(
      result = wls_res,
      irls_res = irls_res,
      nb_disp_list = nb_disp_list,
      assay_names = assay_names,
      pc_res = pc_res,
      seq_depth_list = seq_depth_list,
      config = list(
        model = model,
        irls = irls,
        adjust_pcs = adjust_pcs,
        pc_method = "pls_svd"
      ),
      metadata = NULL,
      gene_chr = gene_chr,
      pair_distances = pair_distances,
      attribution = NULL
    ),
    class = "cremap"
  )

  end_time <- Sys.time()
  elapsed <- difftime(end_time, start_time, units = "secs")
  message(sprintf("CREMAP elapsed time: %02d:%02d (mm:ss)",
                  (as.integer(elapsed) %% 3600) %/% 60,
                  as.integer(elapsed) %% 60))
  message(sprintf("Result: %d pairs, %d sig (p<0.05)", nrow(wls_res), sum(wls_res$pval < 0.05)))
  return(cremap_obj)
}
