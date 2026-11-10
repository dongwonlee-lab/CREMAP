#' @title Cross-Modal Component Plots
#'
#' @description Scree/coherence plot for cross-modal SVD, stacked R-squared
#'   attribution bar chart, and GSEA on component gene loadings.


#' Plot cross-modal SVD scree and coherence
#'
#' Uses the singular values and cell scores already computed during the
#' CREMAP run (stored in pc_res attribute). Plots variance explained (scree)
#' and cross-modal coherence per component.
#'
#' @param cremap_res Result from CREMAP() (must have adjust_pcs > 0).
#' @return A ggplot object (PCA) or patchwork composite (PLS-SVD). Data stored
#'   in the "data" attribute.
#' @export
plot_cross_modal_svd <- function(cremap_res) {
  inputs <- .extract_cremap_attrs(cremap_res)
  config <- inputs$config
  pc_res <- inputs$pc_res
  if (is.null(pc_res)) stop("No pc_res found. Was adjust_pcs > 0?")

  svals <- pc_res$sigma
  k_all <- length(svals)
  k_adj <- pc_res$k_adj %||% k_all
  total_var <- pc_res$total_var %||% sum(svals^2)
  var_explained <- svals^2 / total_var
  cum_var <- cumsum(var_explained)

  p_total <- total_var / as.numeric(nrow(pc_res$Z_gene))
  expected_random <- 1 / p_total

  Z_gene_diag <- pc_res$Z_gene_all %||% pc_res$Z_gene
  Z_peak_diag <- pc_res$Z_peak_all %||% pc_res$Z_peak
  k_coherence <- min(k_all, ncol(Z_gene_diag), ncol(Z_peak_diag))
  coherence_all <- vapply(seq_len(k_coherence), function(j) {
    stats::cor(Z_gene_diag[, j], Z_peak_diag[, j])
  }, numeric(1))

  used_label <- sprintf("Used for adjustment (k=%d)", k_adj)
  used_levels <- c(used_label, "Not used")

  scree_df <- data.frame(
    component = factor(seq_len(k_all), levels = seq_len(k_all)),
    var_pct = var_explained * 100,
    used = ifelse(seq_len(k_all) <= k_adj, used_label, "Not used")
  )
  scree_df$used <- factor(scree_df$used, levels = used_levels)

  random_label <- sprintf("Random expected (1/p = %.4f%%)", expected_random * 100)

  p_scree <- ggplot(scree_df, aes(x = component, y = var_pct,
                                                      fill = used)) +
    geom_col(show.legend = TRUE) +
    scale_fill_manual(values = stats::setNames(
      c("steelblue", "grey70"), used_levels), name = NULL) +
    labs(x = "Component", y = "Variance explained (%)",
                  title = "Cross-Modal Residual Covariance") +
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5),
      legend.position = c(0.75, 0.85),
      legend.justification = c(0.5, 0.5),
      legend.background = element_rect(fill = "white", color = "black", linewidth = 0.3),
      legend.text = element_text(size = 8),
      legend.key.size = unit(0.4, "cm"),
      legend.margin = margin(3, 6, 3, 6))

  coh_df <- data.frame(
    component = factor(seq_len(k_coherence), levels = seq_len(k_coherence)),
    coherence = coherence_all,
    used = ifelse(seq_len(k_coherence) <= k_adj, used_label, "Not used")
  )
  coh_df$used <- factor(coh_df$used, levels = used_levels)

  p_coh <- ggplot(coh_df, aes(x = component, y = coherence, fill = used)) +
    geom_col(show.legend = FALSE) +
    scale_fill_manual(values = stats::setNames(
      c("steelblue", "grey70"), used_levels)) +
    geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey40") +
    scale_y_continuous(limits = c(0, 1)) +
    labs(x = "Component", y = "Cross-modal coherence",
                  title = "Cross-Modal Coherence") +
    theme_classic(base_size = 12) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5))

  p <- p_scree + p_coh + patchwork::plot_layout(ncol = 2)

  res_data <- list(
    sigma = svals, var_explained = var_explained, cum_var = cum_var,
    total_var = total_var, expected_random = expected_random,
    coherence_all = coherence_all,
    k_adj = k_adj, k_scree = k_all, k_coherence = k_coherence,
    method = "pls_svd"
  )
  attr(p, "cremap_data") <- res_data
  p
}


#' Plot component attribution to cell-level covariates
#'
#' For each removed PC/PLS-SVD component, regresses cell scores against
#' sequencing depth, cell cycle scores, and other metadata. Produces a
#' stacked bar chart of partial R-squared per covariate.
#'
#' @param cremap_res Result from CREMAP().
#' @return A ggplot object. Data stored in the "data" attribute.
#' @export
plot_component_attribution <- function(cremap_res) {
  inputs <- .extract_cremap_attrs(cremap_res)
  attrib <- inputs$attribution
  if (is.null(attrib)) stop("No attribution found. Call decompose_components() first.")

  attrib_gene <- attrib$attribution_gene
  attrib_peak <- attrib$attribution_peak
  comp_names <- attrib$comp_names
  k <- attrib$k
  has_dual_z <- attrib$has_dual_z

  explained_cols <- setdiff(names(attrib_gene), c("unexplained", "dominant"))
  covar_cols <- c("unexplained", rev(explained_cols))

  .make_plot_df <- function(attrib_df, modality) {
    df <- data.frame(
      component = rep(comp_names, each = length(covar_cols)),
      covariate = rep(covar_cols, times = k),
      r2 = as.vector(t(as.matrix(attrib_df[, covar_cols, drop = FALSE]))),
      modality = modality,
      stringsAsFactors = FALSE
    )
    df$component <- factor(df$component, levels = comp_names)
    df$covariate <- factor(df$covariate, levels = covar_cols)
    df
  }

  if (has_dual_z) {
    plot_df <- rbind(
      .make_plot_df(attrib_gene, "Gene-side"),
      .make_plot_df(attrib_peak, "Peak-side")
    )
    plot_df$modality <- factor(plot_df$modality, levels = c("Gene-side", "Peak-side"))
  } else {
    plot_df <- .make_plot_df(attrib_gene, "Combined")
  }

  n_explained <- length(explained_cols)
  pal <- c("grey85", rev(grDevices::hcl.colors(n_explained, palette = "Set2")))
  legend_order <- c("unexplained", rev(explained_cols))

  subtitle <- "Shapley-R2 (LMG)"

  p <- ggplot(plot_df, aes(x = component, y = r2, fill = covariate)) +
    geom_col(position = "stack", width = 0.7) +
    scale_fill_manual(values = stats::setNames(pal, covar_cols),
                                breaks = legend_order, name = NULL) +
    scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
    labs(x = NULL, y = expression(R^2),
         title = "Component Attribution",
         subtitle = subtitle) +
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5),
      legend.position = "right",
      legend.background = element_rect(fill = "white", color = NA),
      legend.text = element_text(size = 8),
      legend.key.size = unit(0.4, "cm"))

  if (has_dual_z) {
    p <- p + facet_wrap(~ modality)
  }

  attr(p, "cremap_data") <- attrib
  p
}


#' GSEA on component gene loadings
#'
#' Runs fgsea on the gene loadings of each PCA/PLS-SVD component against MSigDB
#' Hallmark gene sets. Produces a dot plot of top enriched pathways per component.
#'
#' @param cremap_res Result from CREMAP() with adjust_pcs > 0.
#' @param collection MSigDB collection. Default "H" (Hallmark).
#' @param species Species for msigdbr. Default "Homo sapiens".
#' @param n_top Number of top pathways to show per component. Default 10.
#' @param pval_cutoff Only show pathways with padj below this. Default 0.05.
#' @return A ggplot object. Data stored in "cremap_data" attribute.
#' @export
plot_component_gsea <- function(cremap_res,
                                collection = "H",
                                species = "Homo sapiens",
                                n_top = 10L,
                                pval_cutoff = 0.05) {
  if (!requireNamespace("fgsea", quietly = TRUE))
    stop("fgsea package required. Install with BiocManager::install('fgsea').")
  if (!requireNamespace("msigdbr", quietly = TRUE))
    stop("msigdbr package required. Install with install.packages('msigdbr').")

  inputs <- .extract_cremap_attrs(cremap_res)
  pc_res <- inputs$pc_res
  if (is.null(pc_res) || !is.list(pc_res) || is.null(pc_res$loadings_gene))
    stop("No gene loadings found in pc_res. Was adjust_pcs > 0?")

  loadings <- pc_res$loadings_gene
  k <- ncol(loadings)
  method_prefix <- "PLS-SVD"

  gene_sets_df <- msigdbr::msigdbr(species = species, collection = collection)
  pathways <- split(gene_sets_df$gene_symbol, gene_sets_df$gs_name)

  all_res <- list()
  for (j in seq_len(k)) {
    ranks <- loadings[, j]
    names(ranks) <- rownames(loadings)
    ranks <- sort(ranks, decreasing = TRUE)

    gsea <- fgsea::fgsea(pathways = pathways, stats = ranks,
                         minSize = 10, maxSize = 500)
    gsea$component <- paste0(method_prefix, j)
    all_res[[j]] <- gsea
  }

  gsea_all <- do.call(rbind, all_res)
  gsea_sig <- gsea_all[gsea_all$padj < pval_cutoff, ]

  if (nrow(gsea_sig) == 0) {
    message("No pathways with padj < ", pval_cutoff)
    gsea_sig <- gsea_all
  }

  gsea_sig$pathway_clean <- gsub("^HALLMARK_", "", gsea_sig$pathway)
  gsea_sig$pathway_clean <- gsub("_", " ", gsea_sig$pathway_clean)
  gsea_sig$pathway_clean <- tolower(gsea_sig$pathway_clean)

  top <- do.call(rbind, lapply(split(gsea_sig, gsea_sig$component), function(d) {
    d <- d[order(d$padj), ]
    head(d, n_top)
  }))

  pw_order <- unique(top$pathway_clean[order(-abs(top$NES))])
  top$pathway_clean <- factor(top$pathway_clean, levels = rev(pw_order))
  top$component <- factor(top$component)

  p <- ggplot(top, aes(x = component, y = pathway_clean,
                        size = -log10(padj), color = NES)) +
    geom_point() +
    scale_color_gradient2(low = "blue", mid = "grey80", high = "red",
                          midpoint = 0, name = "NES") +
    scale_size_continuous(name = expression(-log[10](padj)), range = c(1, 6)) +
    labs(x = NULL, y = NULL, title = "Component Pathway Enrichment",
         subtitle = paste0("fgsea on gene loadings, MSigDB ", collection)) +
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5),
      axis.text.y = element_text(size = 9))

  attr(p, "cremap_data") <- list(gsea_results = gsea_all, top = top)
  p
}
