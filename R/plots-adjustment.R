#' @title Adjustment Effect Plots
#'
#' @description Visualize the effect of cross-modal residual adjustment on
#'   cis and trans pair covariance: before/after scatter, density, and
#'   loading-colored scatter.


#' Compare cis-pair covariance before and after adjustment
#'
#' From a single adjusted CREMAP result, recomputes cis-pair residual covariance
#' with and without PC/PLS-SVD projection to show what adjustment does to signal.
#' (A) scatter of covariance before vs after, (B) density of |covariance|,
#' (C) significance change bar chart (using the stored test stats).
#'
#' @param cremap_res Result from CREMAP() with adjust_pcs > 0.
#' @param obj Seurat object.
#' @param label_genes Character vector of gene names to highlight. Default NULL.
#' @return A patchwork of ggplots. Data in "cremap_data" attribute.
#' @export
plot_cis_adjustment <- function(cremap_res, obj, label_genes = NULL) {
  if (!requireNamespace("patchwork", quietly = TRUE))
    stop("patchwork package required.")

  inputs <- .extract_cremap_attrs(cremap_res)
  pc_res <- inputs$pc_res
  if (is.null(pc_res)) stop("No pc_res found. Was adjust_pcs > 0?")

  irls_res <- inputs$irls_res
  assay_names <- inputs$assay_names
  seq_depth_list <- inputs$seq_depth_list

  wls_res <- if (inherits(cremap_res, "cremap")) cremap_res$result else cremap_res

  Z_gene <- if (is.list(pc_res) && !is.null(pc_res$Z_gene)) pc_res$Z_gene else pc_res
  Z_peak <- if (is.list(pc_res) && !is.null(pc_res$Z_peak)) pc_res$Z_peak else pc_res

  genes <- unique(wls_res$gene)
  peaks <- unique(wls_res$peak)
  n_cells <- nrow(Z_gene)

  R_gene <- .compute_residual_subset(obj, assay_names[1], irls_res[[assay_names[1]]],
                                      seq_depth_list[[assay_names[1]]], genes)
  R_peak <- .compute_residual_subset(obj, assay_names[2], irls_res[[assay_names[2]]],
                                      seq_depth_list[[assay_names[2]]], peaks)

  ZtZ_g_inv <- solve(crossprod(Z_gene))
  ZtZ_p_inv <- solve(crossprod(Z_peak))
  R_gene_adj <- R_gene - Z_gene %*% (ZtZ_g_inv %*% crossprod(Z_gene, R_gene))
  R_peak_adj <- R_peak - Z_peak %*% (ZtZ_p_inv %*% crossprod(Z_peak, R_peak))

  gene_idx <- match(wls_res$gene, genes)
  peak_idx <- match(wls_res$peak, peaks)

  cov_before <- .pairwise_residual_cov(R_gene, R_peak, gene_idx, peak_idx, n_cells)
  cov_after  <- .pairwise_residual_cov(R_gene_adj, R_peak_adj, gene_idx, peak_idx, n_cells)

  sig <- wls_res$pval < 0.05

  df <- data.frame(
    gene = wls_res$gene,
    peak = wls_res$peak,
    cov_before = cov_before,
    cov_after = cov_after,
    test_stat = wls_res$test_stat,
    pval = wls_res$pval,
    sig = sig,
    stringsAsFactors = FALSE
  )

  n_sig <- sum(sig, na.rm = TRUE)
  n_total <- nrow(df)

  slope <- sum(df$cov_before * df$cov_after, na.rm = TRUE) /
           sum(df$cov_before^2, na.rm = TRUE)
  lim <- max(abs(c(df$cov_before, df$cov_after)), na.rm = TRUE) * 1.05

  # (A) Scatter: color by whether pair is significant after adjustment
  p_a <- ggplot(df, aes(x = cov_before, y = cov_after, color = sig)) +
    geom_point(data = df[!df$sig, ], size = 0.3, alpha = 0.3) +
    geom_point(data = df[df$sig, ], size = 0.5, alpha = 0.5) +
    geom_abline(slope = 1, intercept = 0, lty = 2, color = "grey40") +
    geom_abline(slope = slope, intercept = 0, color = "red", linewidth = 0.6) +
    scale_color_manual(values = c("TRUE" = "firebrick", "FALSE" = "grey80"),
                       labels = c("TRUE" = sprintf("sig (n=%d)", n_sig),
                                  "FALSE" = "n.s."),
                       name = NULL) +
    coord_fixed(xlim = c(-lim, lim), ylim = c(-lim, lim)) +
    labs(x = "cov (no adj)", y = "cov (adjusted)",
         title = sprintf("Cis pairs (slope=%.3f)", slope)) +
    theme_classic(base_size = 11) +
    theme(legend.position = c(0.15, 0.85))

  if (!is.null(label_genes)) {
    label_df <- df[df$gene %in% label_genes & df$sig, ]
    label_df <- do.call(rbind, lapply(split(label_df, label_df$gene), function(x)
      x[which.max(abs(x$cov_before)), ]))
    if (nrow(label_df) > 0 && requireNamespace("ggrepel", quietly = TRUE)) {
      p_a <- p_a + ggrepel::geom_text_repel(
        data = label_df, aes(label = gene),
        size = 2.5, max.overlaps = 20, color = "black")
    }
  }

  # (B) Density: |cov| before vs after, split by sig status
  sig_df <- df[df$sig, ]
  ns_df  <- df[!df$sig, ]
  dens_df <- rbind(
    data.frame(abs_cov = abs(sig_df$cov_before), condition = "before (sig)", stringsAsFactors = FALSE),
    data.frame(abs_cov = abs(sig_df$cov_after),  condition = "after (sig)",  stringsAsFactors = FALSE),
    data.frame(abs_cov = abs(ns_df$cov_before),  condition = "before (n.s.)", stringsAsFactors = FALSE),
    data.frame(abs_cov = abs(ns_df$cov_after),   condition = "after (n.s.)",  stringsAsFactors = FALSE)
  )
  dens_df$condition <- factor(dens_df$condition,
    levels = c("before (sig)", "after (sig)", "before (n.s.)", "after (n.s.)"))

  p_b <- ggplot(dens_df, aes(x = abs_cov, color = condition, linetype = condition)) +
    geom_density(linewidth = 0.7) +
    scale_color_manual(values = c("before (sig)" = "firebrick", "after (sig)" = "steelblue",
                                  "before (n.s.)" = "salmon", "after (n.s.)" = "lightblue3"),
                       name = NULL) +
    scale_linetype_manual(values = c("before (sig)" = "solid", "after (sig)" = "solid",
                                     "before (n.s.)" = "dashed", "after (n.s.)" = "dashed"),
                          name = NULL) +
    labs(x = "|covariance|", y = "density",
         title = sprintf("%d sig / %d total (p<0.05)", n_sig, n_total)) +
    theme_classic(base_size = 11) +
    theme(legend.position = c(0.7, 0.8), legend.text = element_text(size = 8))

  # (C) Covariance retention by |cov_before| decile
  df$decile <- cut(abs(df$cov_before),
                   breaks = quantile(abs(df$cov_before), probs = seq(0, 1, 0.1)),
                   include.lowest = TRUE, labels = paste0("D", 1:10))
  retention <- do.call(rbind, lapply(split(df, df$decile), function(d) {
    data.frame(
      decile = d$decile[1],
      retention = sum(d$cov_before * d$cov_after) / sum(d$cov_before^2),
      pct_sig = 100 * mean(d$sig, na.rm = TRUE),
      stringsAsFactors = FALSE)
  }))

  p_c <- ggplot(retention, aes(x = decile)) +
    geom_col(aes(y = retention), fill = "grey60", width = 0.7) +
    geom_point(aes(y = pct_sig / 100), color = "firebrick", size = 2) +
    geom_line(aes(y = pct_sig / 100, group = 1), color = "firebrick", linewidth = 0.5) +
    scale_y_continuous(
      name = "cov retention (slope)",
      sec.axis = sec_axis(~ . * 100, name = "% sig (p<0.05)")) +
    labs(x = "|cov| decile (D1=weakest)", title = "Retention by signal strength") +
    theme_classic(base_size = 11) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
          axis.title.y.right = element_text(color = "firebrick"),
          axis.text.y.right = element_text(color = "firebrick"))

  p <- p_a + p_b + p_c + patchwork::plot_layout(widths = c(2, 2, 1.5))

  attr(p, "cremap_data") <- list(
    df = df, slope = slope, n_sig = n_sig, n_total = n_total,
    retention = retention)
  p
}


#' Plot adjustment effect on trans-pair covariance
#'
#' Computes residual covariance for trans pairs before and after PC/PLS-SVD
#' adjustment. Shows three overlaid density curves: permutation null,
#' before adjustment, and after adjustment.
#'
#' @param cremap_res Result from CREMAP().
#' @param obj Seurat object.
#' @param mode Which covariance to test: "cross" (gene-peak, default),
#'   "rna" (gene-gene), or "atac" (peak-peak).
#' @param n_trans Number of trans pairs to sample. Default 10000.
#' @param n_perm Number of permutation replicates for the null. Default 5.
#' @param seed Random seed.
#' @param max_genes Maximum number of genes (top by mean) used for the trans sample. Default 5000.
#' @param max_peaks Maximum number of peaks (top by mean) used for the trans sample. Default 50000.
#' @return Invisible list with before/after/null covariance distributions and summary.
#' @export
plot_adjustment_effect <- function(cremap_res, obj, mode = c("cross", "rna", "atac"),
                                    n_trans = 10000L, n_perm = 5L, seed = 42L,
                                    max_genes = 5000L, max_peaks = 50000L) {
  mode <- match.arg(mode)
  inputs <- .extract_cremap_attrs(cremap_res)
  pc_res <- inputs$pc_res
  if (is.null(pc_res)) stop("No pc_res found. Was adjust_pcs > 0?")

  irls_res <- inputs$irls_res
  assay_names <- inputs$assay_names
  seq_depth_list <- inputs$seq_depth_list

  mu_gene <- irls_res[[assay_names[1]]]$mu
  mu_peak <- irls_res[[assay_names[2]]]$mu
  if (is.matrix(mu_gene)) mu_gene <- rowMeans(mu_gene)
  if (is.matrix(mu_peak)) mu_peak <- rowMeans(mu_peak)

  gene_chr_raw <- inputs$gene_chr
  if (!is.null(gene_chr_raw)) names(gene_chr_raw) <- names(mu_gene)

  if (!is.null(max_genes) && length(mu_gene) > max_genes) {
    keep <- names(sort(mu_gene, decreasing = TRUE))[seq_len(max_genes)]
    mu_gene <- mu_gene[keep]
  }
  if (!is.null(max_peaks) && length(mu_peak) > max_peaks) {
    keep <- names(sort(mu_peak, decreasing = TRUE))[seq_len(max_peaks)]
    mu_peak <- mu_peak[keep]
  }

  gene_names <- names(mu_gene)
  peak_names <- names(mu_peak)
  n_cells <- length(seq_depth_list[[assay_names[1]]])

  Z_gene <- if (is.list(pc_res) && !is.null(pc_res$Z_gene)) pc_res$Z_gene else pc_res
  Z_peak <- if (is.list(pc_res) && !is.null(pc_res$Z_peak)) pc_res$Z_peak else pc_res

  peak_chr <- sub("^(chr[^-]+)-.*", "\\1", peak_names)
  if (!is.null(gene_chr_raw)) {
    gene_chr <- unname(gene_chr_raw[gene_names])
  } else {
    annot <- Signac::Annotation(obj[[assay_names[2]]])
    gene_coords <- CollapseToLongestTranscript(annot)
    gene_chr_map <- stats::setNames(
      as.character(GenomicRanges::seqnames(gene_coords)), gene_coords$gene_name)
    gene_chr <- unname(gene_chr_map[gene_names])
    gene_chr[is.na(gene_chr)] <- "chrUn"
  }

  set.seed(seed)

  if (mode == "cross") {
    trans <- .sample_trans_pairs(gene_chr, peak_chr, n_trans)
    all_a_idx <- unique(trans$gene_idx)
    all_b_idx <- unique(trans$peak_idx)

    R_a <- .compute_residual_subset(obj, assay_names[1], irls_res[[assay_names[1]]],
                                     seq_depth_list[[assay_names[1]]], gene_names[all_a_idx])
    R_b <- .compute_residual_subset(obj, assay_names[2], irls_res[[assay_names[2]]],
                                     seq_depth_list[[assay_names[2]]], peak_names[all_b_idx])
    Z_a <- Z_gene
    Z_b <- Z_peak
    title_trans <- "Sampled Trans Gene-Peak Pairs"

  } else if (mode == "rna") {
    trans <- .sample_trans_pairs(gene_chr, gene_chr, n_trans)
    all_a_idx <- unique(trans$gene_idx)
    all_b_idx <- unique(trans$peak_idx)

    R_a <- .compute_residual_subset(obj, assay_names[1], irls_res[[assay_names[1]]],
                                     seq_depth_list[[assay_names[1]]], gene_names[all_a_idx])
    R_b <- .compute_residual_subset(obj, assay_names[1], irls_res[[assay_names[1]]],
                                     seq_depth_list[[assay_names[1]]], gene_names[all_b_idx])
    Z_a <- Z_gene
    Z_b <- Z_gene
    title_trans <- "Sampled Trans Gene-Gene Pairs"

  } else {
    trans <- .sample_trans_pairs(peak_chr, peak_chr, n_trans)
    all_a_idx <- unique(trans$gene_idx)
    all_b_idx <- unique(trans$peak_idx)

    R_a <- .compute_residual_subset(obj, assay_names[2], irls_res[[assay_names[2]]],
                                     seq_depth_list[[assay_names[2]]], peak_names[all_a_idx])
    R_b <- .compute_residual_subset(obj, assay_names[2], irls_res[[assay_names[2]]],
                                     seq_depth_list[[assay_names[2]]], peak_names[all_b_idx])
    Z_a <- Z_peak
    Z_b <- Z_peak
    title_trans <- "Sampled Trans Peak-Peak Pairs"
  }

  # Remap indices
  trans_a <- match(trans$gene_idx, all_a_idx)
  trans_b <- match(trans$peak_idx, all_b_idx)

  trans_before <- .pairwise_residual_cov(R_a, R_b, trans_a, trans_b, n_cells)

  # Permutation null
  null_covs <- vector("list", n_perm)
  for (p in seq_len(n_perm)) {
    perm_idx <- sample.int(n_cells)
    null_covs[[p]] <- .pairwise_residual_cov(
      R_a[perm_idx, , drop = FALSE], R_b,
      trans_a, trans_b, n_cells)
  }
  trans_null <- unlist(null_covs)

  # Project out Z
  ZtZ_a_inv <- solve(crossprod(Z_a))
  ZtZ_b_inv <- solve(crossprod(Z_b))
  R_adj_a <- R_a - Z_a %*% (ZtZ_a_inv %*% crossprod(Z_a, R_a))
  R_adj_b <- R_b - Z_b %*% (ZtZ_b_inv %*% crossprod(Z_b, R_b))

  trans_after <- .pairwise_residual_cov(R_adj_a, R_adj_b, trans_a, trans_b, n_cells)

  summary_df <- data.frame(
    category = "trans",
    sd_null = sd(trans_null),
    sd_before = sd(trans_before),
    sd_after = sd(trans_after),
    reduction_pct = 100 * (1 - sd(trans_after) / sd(trans_before)),
    n_pairs = length(trans_before)
  )

  # Build density data for ggplot
  clip_sd <- sd(trans_null)
  xlim_range <- c(-5 * clip_sd, 5 * clip_sd)

  d_null <- density(trans_null)
  d_before <- density(trans_before)
  d_after <- density(trans_after)

  null_label <- sprintf("Perm. null (SD=%.4f)", sd(trans_null))
  before_label <- sprintf("Before adj (SD=%.4f)", sd(trans_before))
  after_label <- sprintf("After adj (SD=%.4f)", sd(trans_after))
  lvls <- c(null_label, before_label, after_label)

  reduction_label <- sprintf("Reduction: %.0f%%", summary_df$reduction_pct[1])

  density_df <- rbind(
    data.frame(x = d_null$x, y = d_null$y, group = null_label, stringsAsFactors = FALSE),
    data.frame(x = d_before$x, y = d_before$y, group = before_label, stringsAsFactors = FALSE),
    data.frame(x = d_after$x, y = d_after$y, group = after_label, stringsAsFactors = FALSE)
  )
  density_df$group <- factor(density_df$group, levels = lvls)

  y_max <- max(density_df$y, na.rm = TRUE)

  p <- ggplot(density_df, aes(x = x, y = y, fill = group,
                                                  color = group, linetype = group)) +
    geom_area(alpha = 0.12, position = "identity", show.legend = FALSE) +
    geom_line(linewidth = 0.8) +
    scale_color_manual(
      values = stats::setNames(c("grey40", "firebrick", "steelblue"), lvls),
      breaks = lvls, name = NULL) +
    scale_fill_manual(
      values = stats::setNames(c("grey50", "firebrick", "steelblue"), lvls),
      guide = "none") +
    scale_linetype_manual(
      values = stats::setNames(c("twodash", "solid", "solid"), lvls),
      breaks = lvls, name = NULL) +
    geom_vline(xintercept = 0, linetype = "dotted", color = "black") +
    annotate("text", x = xlim_range[2] * 0.65, y = y_max * 0.65,
             label = reduction_label, size = 3.5, fontface = "bold",
             color = "steelblue") +
    coord_cartesian(xlim = xlim_range) +
    labs(x = "Residual covariance", y = "Density",
                  title = sprintf("%s (n=%d)", title_trans, length(trans_before))) +
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5),
      legend.position = c(0.82, 0.82),
      legend.justification = c(0.5, 0.5),
      legend.background = element_rect(fill = "white", color = "black", linewidth = 0.3),
      legend.text = element_text(size = 8),
      legend.key.size = unit(0.5, "cm"),
      legend.margin = margin(3, 6, 3, 6))

  res_data <- list(
    trans = data.frame(before = trans_before, after = trans_after),
    null = trans_null, mode = mode, summary = summary_df
  )
  attr(p, "cremap_data") <- res_data
  p
}


#' Plot per-pair adjustment scatter
#'
#' Scatter plot of per-pair residual covariance before vs after adjustment,
#' colored by the gene's (or peak's) loading on the first adjustment component.
#' Bridges Panel A (confounding exists) to Panel D (adjustment removes it) by
#' showing that pairs in the tails --- the ones driven by biological confounders ---
#' are the ones most corrected.
#'
#' @param cremap_res Result from CREMAP().
#' @param obj Seurat object.
#' @param n_trans Number of trans pairs to sample. Default 10000.
#' @param seed Random seed.
#' @param max_genes Maximum number of genes (top by mean) used for the trans sample. Default 5000.
#' @param max_peaks Maximum number of peaks (top by mean) used for the trans sample. Default 50000.
#' @return Invisible data.frame with before, after, gene_loading, peak_loading per pair.
#' @export
plot_adjustment_scatter <- function(cremap_res, obj, n_trans = 10000L, seed = 42L,
                                     max_genes = 5000L, max_peaks = 50000L) {
  inputs <- .extract_cremap_attrs(cremap_res)
  pc_res <- inputs$pc_res
  if (is.null(pc_res)) stop("No pc_res found. Was adjust_pcs > 0?")

  irls_res <- inputs$irls_res
  assay_names <- inputs$assay_names
  seq_depth_list <- inputs$seq_depth_list

  mu_gene <- irls_res[[assay_names[1]]]$mu
  mu_peak <- irls_res[[assay_names[2]]]$mu
  if (is.matrix(mu_gene)) mu_gene <- rowMeans(mu_gene)
  if (is.matrix(mu_peak)) mu_peak <- rowMeans(mu_peak)

  gene_chr_raw <- inputs$gene_chr
  if (!is.null(gene_chr_raw)) names(gene_chr_raw) <- names(mu_gene)

  if (!is.null(max_genes) && length(mu_gene) > max_genes) {
    keep <- names(sort(mu_gene, decreasing = TRUE))[seq_len(max_genes)]
    mu_gene <- mu_gene[keep]
  }
  if (!is.null(max_peaks) && length(mu_peak) > max_peaks) {
    keep <- names(sort(mu_peak, decreasing = TRUE))[seq_len(max_peaks)]
    mu_peak <- mu_peak[keep]
  }

  gene_names <- names(mu_gene)
  peak_names <- names(mu_peak)
  n_cells <- length(seq_depth_list[[assay_names[1]]])

  Z_gene <- if (is.list(pc_res) && !is.null(pc_res$Z_gene)) pc_res$Z_gene else pc_res
  Z_peak <- if (is.list(pc_res) && !is.null(pc_res$Z_peak)) pc_res$Z_peak else pc_res

  # Feature loadings on component 1
  loadings_gene <- pc_res$loadings_gene
  loadings_peak <- pc_res$loadings_peak
  gene_load1 <- if (!is.null(loadings_gene)) loadings_gene[, 1] else NULL
  peak_load1 <- if (!is.null(loadings_peak)) loadings_peak[, 1] else NULL

  # Sample trans pairs
  peak_chr <- sub("^(chr[^-]+)-.*", "\\1", peak_names)
  if (!is.null(gene_chr_raw)) {
    gene_chr <- unname(gene_chr_raw[gene_names])
  } else {
    annot <- Signac::Annotation(obj[[assay_names[2]]])
    gene_coords <- CollapseToLongestTranscript(annot)
    gene_chr_map <- stats::setNames(
      as.character(GenomicRanges::seqnames(gene_coords)), gene_coords$gene_name)
    gene_chr <- unname(gene_chr_map[gene_names])
    gene_chr[is.na(gene_chr)] <- "chrUn"
  }

  set.seed(seed)
  trans <- .sample_trans_pairs(gene_chr, peak_chr, n_trans)
  all_a_idx <- unique(trans$gene_idx)
  all_b_idx <- unique(trans$peak_idx)

  R_a <- .compute_residual_subset(obj, assay_names[1], irls_res[[assay_names[1]]],
                                   seq_depth_list[[assay_names[1]]], gene_names[all_a_idx])
  R_b <- .compute_residual_subset(obj, assay_names[2], irls_res[[assay_names[2]]],
                                   seq_depth_list[[assay_names[2]]], peak_names[all_b_idx])

  trans_a <- match(trans$gene_idx, all_a_idx)
  trans_b <- match(trans$peak_idx, all_b_idx)

  cov_before <- .pairwise_residual_cov(R_a, R_b, trans_a, trans_b, n_cells)

  ZtZ_a_inv <- solve(crossprod(Z_gene))
  ZtZ_b_inv <- solve(crossprod(Z_peak))
  R_adj_a <- R_a - Z_gene %*% (ZtZ_a_inv %*% crossprod(Z_gene, R_a))
  R_adj_b <- R_b - Z_peak %*% (ZtZ_b_inv %*% crossprod(Z_peak, R_b))
  cov_after <- .pairwise_residual_cov(R_adj_a, R_adj_b, trans_a, trans_b, n_cells)

  # Per-pair loading product: gene_load1[g] * peak_load1[p]
  if (!is.null(gene_load1) && !is.null(peak_load1)) {
    gl <- gene_load1[gene_names[trans$gene_idx]]
    pl <- peak_load1[peak_names[trans$peak_idx]]
    load_product <- gl * pl
  } else {
    load_product <- rep(0, n_trans)
  }

  method_label <- "PLS-SVD1"
  slope <- sum(cov_before * cov_after) / sum(cov_before^2)

  lp_abs <- abs(load_product)
  lp_q <- quantile(lp_abs, 0.95, na.rm = TRUE)
  lp_scaled <- pmin(lp_abs / max(lp_q, 1e-10), 1)

  scatter_df <- data.frame(before = cov_before, after = cov_after, weight = lp_scaled)

  lim <- 0.5

  legend_df <- data.frame(
    x = rep(-lim * 0.93, 4),
    y = lim * c(0.95, 0.87, 0.79, 0.71),
    label = c(sprintf("y = x (no adjustment)"),
              sprintf("slope = %.2f", slope),
              sprintf("High %s weight (top 5%%)", method_label),
              sprintf("Low %s weight", method_label)),
    stringsAsFactors = FALSE
  )

  p <- ggplot(scatter_df, aes(x = before, y = after, color = weight)) +
    geom_point(size = 0.5, alpha = 0.3) +
    scale_color_gradient(low = "steelblue", high = "firebrick",
                                  guide = "none") +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey50") +
    geom_abline(intercept = 0, slope = slope, color = "firebrick", linewidth = 0.8) +
    geom_hline(yintercept = 0, color = "grey70") +
    geom_vline(xintercept = 0, color = "grey70") +
    coord_cartesian(xlim = c(-lim, lim), ylim = c(-lim, lim)) +
    annotate("rect",
                      xmin = -lim * 0.98, xmax = -lim * 0.18,
                      ymin = lim * 0.62, ymax = lim * 0.99,
                      fill = "white", color = "black", linewidth = 0.3) +
    annotate("segment",
                      x = -lim * 0.96, xend = -lim * 0.82,
                      y = legend_df$y[1], yend = legend_df$y[1],
                      linetype = "dashed", color = "grey50", linewidth = 0.5) +
    annotate("segment",
                      x = -lim * 0.96, xend = -lim * 0.82,
                      y = legend_df$y[2], yend = legend_df$y[2],
                      color = "firebrick", linewidth = 0.8) +
    annotate("point",
                      x = -lim * 0.89, y = legend_df$y[3],
                      color = grDevices::rgb(1, 0.1, 0, 0.7), size = 2) +
    annotate("point",
                      x = -lim * 0.89, y = legend_df$y[4],
                      color = grDevices::rgb(0, 0.1, 1, 0.7), size = 2) +
    annotate("text",
                      x = rep(-lim * 0.78, 4), y = legend_df$y,
                      label = legend_df$label,
                      hjust = 0, size = 2.8) +
    labs(x = "Residual covariance before adjustment",
                  y = "Residual covariance after adjustment",
                  title = sprintf("Trans-Pair Covariance: Before vs After Adjustment (n=%d)", n_trans)) +
    theme_classic(base_size = 12) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5))

  res_data <- data.frame(
    gene = gene_names[trans$gene_idx],
    peak = peak_names[trans$peak_idx],
    before = cov_before, after = cov_after,
    gene_loading_pc1 = if (!is.null(gene_load1)) gene_load1[gene_names[trans$gene_idx]] else NA,
    peak_loading_pc1 = if (!is.null(peak_load1)) peak_load1[peak_names[trans$peak_idx]] else NA,
    loading_product = load_product
  )
  attr(p, "cremap_data") <- res_data
  p
}


# ============================================================================
# Internal helpers (only used by adjustment plots)
# ============================================================================

#' @keywords internal
.feature_residual <- function(fcounts, feat_name, s, mu_val) {
  x <- as.numeric(fcounts[feat_name, ])
  x - s * mu_val
}

#' @keywords internal
.compute_residual_subset <- function(obj, assay_name, irls_res_mod, seq_depth, feat_names) {
  fcounts <- obj[[assay_name]]$counts
  mu <- irls_res_mod$mu
  if (is.matrix(mu)) mu <- rowMeans(mu)
  s <- seq_depth

  idx <- match(feat_names, rownames(fcounts))
  mat <- as.matrix(Matrix::t(fcounts[idx, , drop = FALSE]))
  mat <- mat - s %o% mu[feat_names]
  colnames(mat) <- feat_names
  mat
}


#' @keywords internal
.sample_trans_pairs <- function(gene_chr, peak_chr, n_pairs) {
  n_gene <- length(gene_chr)
  n_peak <- length(peak_chr)

  gene_idx <- integer(0)
  peak_idx <- integer(0)

  batch_size <- n_pairs * 3L
  while (length(gene_idx) < n_pairs) {
    gi <- sample.int(n_gene, batch_size, replace = TRUE)
    pi <- sample.int(n_peak, batch_size, replace = TRUE)
    is_trans <- gene_chr[gi] != peak_chr[pi]
    gene_idx <- c(gene_idx, gi[is_trans])
    peak_idx <- c(peak_idx, pi[is_trans])
  }
  gene_idx <- gene_idx[seq_len(n_pairs)]
  peak_idx <- peak_idx[seq_len(n_pairs)]
  list(gene_idx = gene_idx, peak_idx = peak_idx)
}


#' @keywords internal
.pairwise_residual_cov <- function(R_gene, R_peak, gene_idx, peak_idx, n) {
  colSums(R_gene[, gene_idx, drop = FALSE] * R_peak[, peak_idx, drop = FALSE]) / (n - 1)
}
