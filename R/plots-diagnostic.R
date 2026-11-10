#' @title Pipeline Diagnostic Plots
#'
#' @description Summary diagnostics for the CREMAP pipeline: mean-variance,
#'   dispersion, MA plot, and test statistic distribution by expression quartile.


#' Plot CREMAP pipeline summary
#'
#' Produces figures covering the full CREMAP pipeline:
#'   Fig 1: Mean-variance relationship (IRLS) - both modalities
#'   Fig 2: Dispersion estimation (model = "mle" only) - MLE and fitted trend
#'   Fig 3: MA plot - estimated correlation vs mean expression
#'   Fig 4: Test statistic histograms by gene expression quartile
#'
#' @param cremap_res Result from CREMAP() (cremap S3 object or legacy data.frame).
#' @param obj Seurat object (needed for distance computation in Fig 4). Optional.
#' @return Invisible NULL. Side effect: generates plots to the active device.
#' @export
plot_summary <- function(cremap_res, obj = NULL) {

  inputs <- .extract_cremap_attrs(cremap_res)

  # Extract result table
  wls_res <- if (inherits(cremap_res, "cremap")) cremap_res$result else cremap_res

  mod_labels <- c("Gene Expression (RNA)", "Peak Accessibility (ATAC)")
  mod_mean_labels <- c("mean gene expression", "mean peak accessibility")

  .plot_mean_variance(inputs$irls_res, mod_labels, mod_mean_labels)

  if (!is.null(inputs$nb_disp_list)) {
    .plot_dispersion(inputs$irls_res, inputs$nb_disp_list, mod_labels, mod_mean_labels)
  }

  .plot_ma(wls_res, inputs$irls_res, inputs$nb_disp_list, mod_labels, mod_mean_labels)

  peak_assay <- inputs$assay_names[2]
  pairs_df <- data.frame(gene = wls_res$gene, peak = wls_res$peak,
                         stringsAsFactors = FALSE)
  .plot_tstat_by_quartile(wls_res, inputs$irls_res, pairs_df, obj, peak_assay,
                   inputs$config$model, inputs$config$adjust_pcs,
                   inputs$pair_distances)

  invisible(NULL)
}


#' @rdname plot_summary
#' @export
plot_diagnostics <- plot_summary


# ============================================================================
# Internal: pipeline diagnostic sub-plots
# ============================================================================

#' @keywords internal
.plot_mean_variance <- function(irls_res, mod_labels, mod_mean_labels) {
  par(mfrow = c(1, 2), mar = c(4.5, 4.5, 2.5, 1))

  for (i in 1:2) {
    mu <- irls_res[[i]]$mu
    sigma_sq <- irls_res[[i]]$sigma_sq
    if (is.matrix(mu)) mu <- rowMeans(mu)

    valid <- mu > 0 & sigma_sq > 0 & is.finite(mu) & is.finite(sigma_sq)

    if (sum(valid) < 10) {
      plot.new()
      plot.window(xlim = c(0, 1), ylim = c(0, 1))
      title(main = mod_labels[i])
      n_neg <- sum(sigma_sq < 0, na.rm = TRUE)
      text(0.5, 0.6, sprintf("%d / %d features have negative sigma_sq", n_neg, length(sigma_sq)),
           cex = 1.1)
      text(0.5, 0.4, "(observed variance < Poisson expectation for all features)",
           cex = 0.9, col = "grey40")
      next
    }

    lmu <- log10(mu[valid])
    lsig <- log10(sigma_sq[valid])

    theta_feat <- mu[valid]^2 / sigma_sq[valid]
    theta_med <- median(theta_feat[is.finite(theta_feat) & theta_feat > 0])

    smoothScatter(lmu, lsig,
                  xlab = paste0("log10(", mod_mean_labels[i], ")"),
                  ylab = "log10(overdispersion variance)",
                  main = mod_labels[i],
                  nrpoints = 0,
                  colramp = colorRampPalette(c("white", "cornflowerblue", "darkblue")))
    abline(-log10(theta_med), 2, col = "red", lwd = 2, lty = 2)
    legend("topleft",
           legend = sprintf("Overdispersion trend (median theta = %.1f)", theta_med),
           col = "red", lty = 2, lwd = 2,
           bg = "white", cex = 0.8)
  }
}


#' @keywords internal
.plot_dispersion <- function(irls_res, nb_disp_list, mod_labels, mod_mean_labels) {
  par(mfrow = c(1, 2), mar = c(4.5, 4.5, 2.5, 1))

  for (i in 1:2) {
    mu <- irls_res[[i]]$mu
    if (is.matrix(mu)) mu <- rowMeans(mu)

    alpha_mle <- 1 / nb_disp_list[[i]]$phi_mle
    alpha_trend <- 1 / nb_disp_list[[i]]$phi_trend

    valid <- mu > 0 & is.finite(alpha_mle) & alpha_mle > 0 & is.finite(alpha_trend)

    plot(log10(mu[valid]), log10(alpha_mle[valid]),
         pch = 16, cex = 0.6, col = grDevices::adjustcolor("black", alpha.f = 0.15),
         xlab = paste0("log10(", mod_mean_labels[i], ")"),
         ylab = "log10(dispersion)",
         main = paste0(mod_labels[i], " - Dispersion vs Mean"))

    ord <- order(mu[valid])
    lines(log10(mu[valid][ord]), log10(alpha_trend[valid][ord]),
          col = "red", lwd = 2.5)

    legend("topright",
           legend = c("MLE", "fitted trend"),
           col = c("black", "red"),
           pch = c(16, NA), lty = c(NA, 1), lwd = c(NA, 2.5),
           pt.cex = c(0.8, NA),
           bg = "white", cex = 0.8)
  }
}


#' @keywords internal
.plot_ma <- function(wls_res, irls_res, nb_disp_list, mod_labels, mod_mean_labels) {
  par(mfrow = c(1, 1), mar = c(4.5, 4.5, 2.5, 1))

  mu_gene <- irls_res[[1]]$mu
  if (is.matrix(mu_gene)) mu_gene <- rowMeans(mu_gene)

  gene_mu <- mu_gene[match(wls_res$gene, names(mu_gene))]
  valid <- gene_mu > 0 & is.finite(gene_mu) & is.finite(wls_res$cor)
  na_cor <- gene_mu > 0 & is.finite(gene_mu) & is.na(wls_res$cor)
  lmu <- log10(gene_mu[valid])
  cor_val <- wls_res$cor[valid]
  sig <- wls_res$pval[valid] < 0.05

  lmu_na <- log10(gene_mu[na_cor])
  sig_na <- wls_res$pval[na_cor] < 0.05

  xlim <- range(c(lmu, lmu_na), na.rm = TRUE)
  ylim <- range(cor_val, na.rm = TRUE) * c(1.05, 1.05)

  plot(lmu[!sig], cor_val[!sig],
       pch = 20, cex = 0.35,
       col = grDevices::adjustcolor("grey40", alpha.f = 0.3),
       xlab = "log10(mean gene expression)",
       ylab = "estimated peak-gene correlation",
       main = "MA Plot: Correlation vs Mean Expression",
       xlim = xlim, ylim = ylim)
  points(lmu[sig], cor_val[sig],
         pch = 20, cex = 0.45,
         col = grDevices::adjustcolor("firebrick", alpha.f = 0.4))
  if (length(lmu_na) > 0) {
    points(lmu_na[!sig_na], rep(0, sum(!sig_na)),
           pch = 2, cex = 0.4,
           col = grDevices::adjustcolor("grey40", alpha.f = 0.4))
    if (any(sig_na))
      points(lmu_na[sig_na], rep(0, sum(sig_na)),
             pch = 2, cex = 0.55,
             col = grDevices::adjustcolor("firebrick", alpha.f = 0.6))
  }
  abline(h = 0, col = "grey40", lty = 1, lwd = 0.5)

  n_sig <- sum(sig) + sum(sig_na)
  n_total <- length(sig) + length(sig_na)
  n_pos <- sum(sig & cor_val > 0)
  n_neg <- sum(sig & cor_val < 0)
  n_na <- sum(na_cor)
  leg_labels <- c(sprintf("significant: %d/%d (%.1f%%)", n_sig, n_total,
                           100 * n_sig / n_total),
                  sprintf("  positive: %d, negative: %d", n_pos, n_neg))
  leg_col <- c("firebrick", NA)
  leg_pch <- c(20, NA)
  if (n_na > 0) {
    leg_labels <- c(leg_labels,
                    sprintf("pure Poisson (cor=NA): %d", n_na))
    leg_col <- c(leg_col, "grey40")
    leg_pch <- c(leg_pch, 2)
  }
  legend("topright",
         legend = leg_labels,
         col = leg_col,
         pch = leg_pch,
         bg = "white", cex = 0.7)

}


#' @keywords internal
.plot_tstat_by_quartile <- function(wls_res, irls_res, pairs_df, obj, peak_assay,
                             model, adjust_pcs, precomputed_distances = NULL) {
  mu_gene <- irls_res[[1]]$mu
  if (is.matrix(mu_gene)) mu_gene <- rowMeans(mu_gene)

  gene_mu_vec <- mu_gene[match(wls_res$gene, names(mu_gene))]
  quartile <- cut(gene_mu_vec,
                  breaks = quantile(gene_mu_vec, probs = 0:4 / 4, na.rm = TRUE),
                  labels = c("Q1 (low expr.)", "Q2", "Q3", "Q4 (high expr.)"),
                  include.lowest = TRUE)

  distances <- precomputed_distances
  if (is.null(distances) && !is.null(obj) && !is.null(pairs_df)) {
    distances <- tryCatch({
      compute_pair_distances(pairs_df, obj, peak_assay)
    }, error = function(e) {
      message("  Could not compute pair distances: ", e$message)
      NULL
    })
  }

  has_distant <- !is.null(distances) && sum(distances > 250000) > 100
  n_rows <- if (has_distant) 2 else 1

  model_label <- if (model == "mle") "MLE" else "Moment"
  adj_label <- if (adjust_pcs > 0) sprintf("PLS-SVD adjustment k=%d", adjust_pcs) else "no adjustment"
  subtitle <- sprintf("Model: %s | %s | %d pairs", model_label, adj_label, nrow(wls_res))

  if (has_distant) {
    layout_mat <- matrix(c(
      rep(1, 5),
      2, 3, 4, 5, 6,
      7, 8, 9, 10, 11
    ), nrow = 3, ncol = 5, byrow = TRUE)
    layout(layout_mat,
           widths = c(1.8, 3, 3, 3, 3),
           heights = c(0.8, 5, 5))
  } else {
    layout_mat <- matrix(c(
      rep(1, 5),
      2, 3, 4, 5, 6
    ), nrow = 2, ncol = 5, byrow = TRUE)
    layout(layout_mat,
           widths = c(1.8, 3, 3, 3, 3),
           heights = c(0.8, 5))
  }

  par(mar = c(0, 0, 0, 0))
  plot.new()
  text(0.5, 0.65, "Test Statistic by Gene Expression Quartile",
       cex = 1.8, font = 2)
  text(0.5, 0.15, subtitle, cex = 1.3, col = "grey30")

  draw_row_label <- function(line1, line2 = NULL) {
    par(mar = c(0, 0, 0, 0))
    plot.new()
    if (is.null(line2)) {
      text(0.5, 0.5, line1, cex = 1.4, font = 2, srt = 90)
    } else {
      text(0.5, 0.4, line1, cex = 1.3, font = 2, srt = 90)
      text(0.5, 0.75, line2, cex = 1.1, col = "grey30", srt = 90)
    }
  }

  plot_quartile_panels <- function(tstat, quartile_vec, subset_idx = NULL) {
    q_labels <- levels(quartile_vec)
    for (qi in seq_along(q_labels)) {
      qlab <- q_labels[qi]
      idx <- which(quartile_vec == qlab)
      if (!is.null(subset_idx)) idx <- intersect(idx, subset_idx)

      par(mar = c(5, 5, 3, 1))

      if (length(idx) < 10) {
        plot.new()
        text(0.5, 0.5, paste0(qlab, ": too few pairs"), cex = 1.4)
        next
      }

      t_vals <- tstat[idx]
      xlim <- c(max(min(t_vals, na.rm = TRUE), -8),
                min(max(t_vals, na.rm = TRUE), 8))

      hist(t_vals, breaks = 60, freq = FALSE, xlim = xlim,
           col = grDevices::adjustcolor("steelblue", alpha.f = 0.4),
           border = NA,
           main = sprintf("%s (n=%d)", qlab, length(idx)),
           xlab = "test statistic (z-score)",
           cex.main = 1.3, cex.lab = 1.2, cex.axis = 1.1)
      curve(dnorm(x), from = xlim[1], to = xlim[2], add = TRUE,
            col = "black", lwd = 2, lty = 2)

      sd_val <- sd(t_vals, na.rm = TRUE)
      type1 <- mean(abs(t_vals) > 1.96, na.rm = TRUE)
      legend("topright",
             legend = c(sprintf("SD = %.2f", sd_val),
                        sprintf("type I = %.1f%%", 100 * type1),
                        "expected (standard normal)"),
             fill = c(grDevices::adjustcolor("steelblue", 0.4), NA, NA),
             border = c("steelblue", NA, NA),
             lty = c(NA, NA, 2), lwd = c(NA, NA, 2),
             bg = "white", cex = 0.9)
    }
  }

  draw_row_label("All peak-gene pairs")
  plot_quartile_panels(wls_res$test_stat, quartile)

  if (has_distant) {
    distant_idx <- which(distances > 250000)
    draw_row_label("Distant pairs only", "(>250kb, approx. null)")
    plot_quartile_panels(wls_res$test_stat, quartile, distant_idx)
  }
}
