#' @title SHAP Decomposition and Plots
#'
#' @description Decompose cross-modal component scores into covariate
#'   contributions via Shapley-R2 (LMG) and exact per-cell SHAP. Includes
#'   beeswarm and UMAP overlay plots.


#' Decompose component scores into covariate contributions
#'
#' Computes Shapley-R2 (LMG) attribution and exact per-cell SHAP values for
#' each cross-modal component, based on the stored metadata covariates.
#' Both are obtained from the least-squares fits of all 2^p covariate subsets,
#' so they remain well defined when covariates are nested or collinear (for
#' example a per-sample factor together with a per-sample condition such as
#' Healthy vs CKD). Requires add_metadata() to have been called first.
#'
#' @param x A cremap object with metadata already stored.
#' @param metadata_cols Character vector of metadata column names to use as
#'   covariates (numeric or categorical). If NULL (default), auto-detects
#'   numeric columns from common QC names.
#' @return The cremap object with \code{attribution} populated (contains
#'   attribution_gene, attribution_peak, shap_gene, shap_peak, covariates).
#' @export
decompose_components <- function(x, metadata_cols = NULL) {
  if (!inherits(x, "cremap")) stop("x must be a cremap object.")
  if (is.null(x$metadata)) stop("No metadata stored. Call add_metadata() first.")
  pc_res <- x$pc_res
  if (is.null(pc_res)) stop("No pc_res found. Was adjust_pcs > 0?")

  Z_gene <- pc_res$Z_gene
  Z_peak <- pc_res$Z_peak
  k <- ncol(Z_gene)

  covars <- .auto_detect_covariates(x$metadata, metadata_cols)
  if (ncol(covars) == 0) { warning("No covariates found."); return(x) }
  if (anyNA(covars)) stop("Covariates contain NA values; remove or impute them first.")
  for (col in names(covars)) {
    if (is.factor(covars[[col]])) covars[[col]] <- droplevels(covars[[col]])
  }
  n_lev <- vapply(covars, function(v) if (is.factor(v)) nlevels(v) else 2L, integer(1))
  if (any(n_lev < 2)) {
    message("Dropping constant covariate(s): ", paste(names(covars)[n_lev < 2], collapse = ", "))
    covars <- covars[, n_lev >= 2, drop = FALSE]
  }
  if (ncol(covars) > 12) warning(ncol(covars), " covariates: all-subset attribution fits 2^",
                                 ncol(covars), " models per component and may be slow.")

  comp_names <- paste0("PLS-SVD", seq_len(k))

  message("Decomposing components...")
  res_gene <- .shapley_attrib(Z_gene, covars, comp_names)
  res_peak <- .shapley_attrib(Z_peak, covars, comp_names)

  num_covars <- covars[, vapply(covars, is.numeric, logical(1)), drop = FALSE]
  covar_cor <- if (ncol(num_covars) >= 2) {
    stats::cor(num_covars, use = "pairwise.complete.obs")
  } else NULL

  x$attribution <- list(
    attribution_gene = res_gene$attrib,
    attribution_peak = res_peak$attrib,
    shap_gene = res_gene$shap,
    shap_peak = res_peak$shap,
    covariates = covars,
    covariate_cor = covar_cor,
    method = "lmg_subset_refit",
    comp_names = comp_names,
    k = k,
    has_dual_z = TRUE
  )
  x
}


# ============================================================================
# SHAP beeswarm
# ============================================================================

#' @keywords internal
.shap_beeswarm_panel <- function(attrib, comp_name, side,
                                 covariate_order = NULL, top_n = NULL,
                                 show_x_label = TRUE, show_y_label = TRUE) {
  shap_list <- if (side == "gene") attrib$shap_gene else attrib$shap_peak
  covars <- attrib$covariates
  shap <- shap_list[[comp_name]]

  if (!is.null(covariate_order)) {
    keep <- intersect(covariate_order, colnames(shap))
    shap <- shap[, keep, drop = FALSE]
    imp <- colMeans(abs(shap))[keep]
    cov_levels <- rev(covariate_order)
  } else {
    imp <- sort(colMeans(abs(shap)), decreasing = TRUE)
    if (!is.null(top_n) && top_n < length(imp)) {
      keep <- names(imp)[seq_len(top_n)]
      shap <- shap[, keep, drop = FALSE]
      imp <- imp[keep]
    }
    cov_levels <- rev(names(imp))
  }

  plot_df <- do.call(rbind, lapply(names(imp), function(v) {
    fv <- covars[[v]]
    if (is.numeric(fv)) {
      fv_scaled <- as.numeric(scale(fv))
    } else {
      fv_scaled <- as.numeric(as.integer(fv))
      fv_scaled <- as.numeric(scale(fv_scaled))
    }
    data.frame(
      covariate = v,
      shap_value = shap[, v],
      feature_value = fv_scaled,
      row.names = NULL, stringsAsFactors = FALSE
    )
  }))
  plot_df$covariate <- factor(plot_df$covariate, levels = cov_levels)
  plot_df$feature_value <- pmax(pmin(plot_df$feature_value, 2), -2)

  x_lab <- if (show_x_label) "SHAP value" else NULL
  y_lab <- if (show_y_label) NULL else ""

  p <- ggplot(plot_df, aes(x = shap_value, y = covariate, color = feature_value)) +
    geom_jitter(size = 0.3, alpha = 0.5, height = 0.2) +
    scale_color_gradient2(low = "#2166AC", mid = "grey90", high = "#B2182B",
                          limits = c(-2, 2), name = "Feature value\n(standardized)") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
    labs(x = x_lab, y = y_lab) +
    theme_minimal(base_size = 11) +
    theme(legend.position = "right")

  if (!show_y_label) p <- p + theme(axis.text.y = element_blank())

  attr(p, "cremap_data") <- list(
    shap = shap, covariates = covars, component = comp_name, side = side,
    importance = imp)
  p
}


#' Per-cell SHAP beeswarm plot
#'
#' When component or side have length > 1, returns a grid panel (rows = components,
#' cols = sides) with unified covariate ordering per row and a shared legend.
#'
#' @param cremap_res A cremap object with attribution (from decompose_components()).
#' @param component Integer or character vector of components.
#' @param side Character vector, "gene" and/or "peak".
#' @param top_n Optional integer to show only top-N covariates.
#' @return A ggplot object.
#' @export
plot_shap_beeswarm <- function(cremap_res, component = 1L, side = "gene",
                               top_n = NULL) {
  if (!inherits(cremap_res, "cremap")) stop("cremap_res must be a cremap object.")
  attrib <- cremap_res$attribution
  if (is.null(attrib)) stop("No attribution found. Call decompose_components() first.")

  resolve_comp <- function(c) {
    if (is.character(c)) c else attrib$comp_names[c]
  }
  comp_names <- vapply(component, resolve_comp, character(1))
  for (cn in comp_names) {
    avail <- names(attrib$shap_gene)
    if (!cn %in% avail)
      stop(sprintf("Component '%s' not found. Available: %s",
                   cn, paste(avail, collapse = ", ")))
  }
  sides <- side
  if (!all(sides %in% c("gene", "peak")))
    stop("side must be 'gene', 'peak', or c('gene', 'peak')")

  side_labels <- c(gene = "RNA", peak = "ATAC")

  grid_mode <- length(comp_names) > 1 || length(sides) > 1
  if (grid_mode) {
    covars <- attrib$covariates
    cov_names <- colnames(attrib$shap_gene[[1]])

    cov_orders <- list()
    all_dfs <- list()
    for (cn in comp_names) {
      imp <- colMeans(abs(attrib$shap_gene[[cn]]))[cov_names]
      co <- names(sort(imp, decreasing = TRUE))
      if (!is.null(top_n) && top_n < length(co)) co <- co[seq_len(top_n)]
      cov_orders[[cn]] <- co

      for (sd in sides) {
        sl <- if (sd == "gene") attrib$shap_gene else attrib$shap_peak
        shap <- sl[[cn]]
        for (v in co) {
          fv <- covars[[v]]
          fv_scaled <- if (is.numeric(fv)) as.numeric(scale(fv))
                       else as.numeric(scale(as.numeric(as.integer(fv))))
          all_dfs[[length(all_dfs) + 1]] <- data.frame(
            component = cn, side = side_labels[sd], covariate = v,
            shap_value = shap[, v],
            feature_value = pmax(pmin(fv_scaled, 2), -2),
            row.names = NULL, stringsAsFactors = FALSE)
        }
      }
    }
    plot_df <- do.call(rbind, all_dfs)

    plot_df$cov_label <- paste0(plot_df$component, "||", plot_df$covariate)
    level_order <- unlist(lapply(comp_names, function(cn) {
      paste0(cn, "||", rev(cov_orders[[cn]]))
    }))
    plot_df$cov_label <- factor(plot_df$cov_label, levels = level_order)

    plot_df$component <- factor(plot_df$component, levels = comp_names)
    plot_df$side <- factor(plot_df$side, levels = side_labels[sides])

    max_cells <- 5000L
    n_cells <- nrow(attrib$shap_gene[[1]])
    if (n_cells > max_cells) {
      idx <- sort(sample.int(n_cells, max_cells))
      n_cov <- length(unique(plot_df$covariate))
      n_blocks <- length(comp_names) * length(sides) * n_cov
      keep <- unlist(lapply(seq_len(n_blocks) - 1L, function(b) b * n_cells + idx))
      plot_df <- plot_df[keep, ]
    }

    x_abs <- max(abs(plot_df$shap_value), na.rm = TRUE) * 1.05

    p <- ggplot(plot_df, aes(x = shap_value, y = cov_label, color = feature_value)) +
      geom_jitter(size = 0.3, alpha = 0.5, height = 0.2) +
      scale_color_gradient2(low = "#2166AC", mid = "grey90", high = "#B2182B",
                            limits = c(-2, 2), name = "Feature value\n(standardized)") +
      scale_x_continuous(limits = c(-x_abs, x_abs)) +
      scale_y_discrete(labels = function(x) sub("^.*\\|\\|", "", x)) +
      geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
      facet_grid(component ~ side, scales = "free_y") +
      labs(x = "SHAP value", y = NULL,
           title = "Per-Cell Shapley Decomposition") +
      theme_bw(base_size = 11) +
      theme(plot.title = element_text(face = "bold", hjust = 0.5),
            legend.position = "right",
            strip.background = element_rect(fill = "grey90", color = "grey40"),
            strip.text = element_text(size = 11, face = "bold"),
            panel.grid.major = element_blank(),
            panel.grid.minor = element_blank())

    attr(p, "cremap_data") <- list(
      components = comp_names, sides = sides)
    return(p)
  }

  # Single-panel mode
  sd <- sides[1]
  cn <- comp_names[1]
  p_bee <- .shap_beeswarm_panel(attrib, cn, sd, top_n = top_n)
  p_bee <- p_bee + labs(title = sprintf("Shapley Decomposition: %s %s", side_labels[sd], cn))
  p_bee
}


# ============================================================================
# SHAP UMAP
# ============================================================================

#' SHAP UMAP overlay
#'
#' For each component, shows 3 UMAPs side by side on the WNN joint embedding:
#' (1) top covariate feature value, (2) RNA-side SHAP, (3) ATAC-side SHAP.
#' Rows = components. Confirms cross-modal confounders are spatially coherent.
#'
#' @param cremap_res A cremap object with attribution (from decompose_components()).
#' @param obj Seurat object with a UMAP reduction (wnn.umap, umap.wnn, or umap).
#' @param component Integer or character vector of components (default: all).
#' @return A patchwork object.
#' @export
plot_shap_umap <- function(cremap_res, obj, component = NULL) {
  if (!inherits(cremap_res, "cremap")) stop("cremap_res must be a cremap object.")
  if (!requireNamespace("Seurat", quietly = TRUE)) stop("Seurat is required.")
  if (!requireNamespace("patchwork", quietly = TRUE)) stop("patchwork is required.")

  attrib <- cremap_res$attribution
  if (is.null(attrib)) stop("No attribution found. Call decompose_components() first.")

  umap_embed <- NULL
  umap_used <- NULL
  for (umap_name in c("wnn.umap", "umap.wnn", "umap")) {
    umap_embed <- tryCatch(Seurat::Embeddings(obj, umap_name), error = function(e) NULL)
    if (!is.null(umap_embed)) { umap_used <- umap_name; break }
  }
  if (is.null(umap_embed)) stop("No UMAP embedding found in obj.")

  if (is.null(component)) component <- seq_len(attrib$k)
  resolve_comp <- function(c) {
    if (is.character(c)) c else attrib$comp_names[c]
  }
  comp_names <- vapply(component, resolve_comp, character(1))

  covars <- attrib$covariates
  cov_names <- colnames(attrib$shap_gene[[1]])
  umap_df <- data.frame(UMAP1 = umap_embed[, 1], UMAP2 = umap_embed[, 2])

  umap_base <- theme_bw(base_size = 10) +
    theme(axis.text = element_blank(), axis.ticks = element_blank(),
          axis.title = element_blank(),
          plot.title = element_blank(), plot.margin = margin(2, 2, 2, 2),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank())

  n_comp <- length(comp_names)
  top_vars_gene <- character(n_comp)
  top_vars_peak <- character(n_comp)
  same_top <- logical(n_comp)

  for (i in seq_along(comp_names)) {
    cn <- comp_names[i]
    imp_gene <- colMeans(abs(attrib$shap_gene[[cn]]))
    imp_peak <- colMeans(abs(attrib$shap_peak[[cn]]))
    top_vars_gene[i] <- names(sort(imp_gene, decreasing = TRUE))[1]
    top_vars_peak[i] <- names(sort(imp_peak, decreasing = TRUE))[1]
    same_top[i] <- top_vars_gene[i] == top_vars_peak[i]
  }

  use_4col <- any(!same_top)
  ncols <- if (use_4col) 4L else 3L
  row_plots <- list()

  for (i in seq_along(comp_names)) {
    cn <- comp_names[i]
    tv_gene <- top_vars_gene[i]
    tv_peak <- top_vars_peak[i]

    gene_is_cat <- is.factor(covars[[tv_gene]]) || is.character(covars[[tv_gene]])
    if (gene_is_cat) {
      umap_df$fv_gene <- as.factor(covars[[tv_gene]])
    } else {
      umap_df$fv_gene <- pmax(pmin(as.numeric(scale(covars[[tv_gene]])), 2), -2)
    }
    shap_rna_vals <- attrib$shap_gene[[cn]][, tv_gene]
    shap_atac_vals <- attrib$shap_peak[[cn]][, tv_peak]
    shap_lim_rna <- quantile(shap_rna_vals, c(0.02, 0.98))
    shap_lim_atac <- quantile(shap_atac_vals, c(0.02, 0.98))

    umap_df$shap_rna <- shap_rna_vals
    umap_df$shap_atac <- shap_atac_vals

    p_fv_gene <- ggplot(umap_df, aes(x = UMAP1, y = UMAP2, color = fv_gene)) +
      geom_point(size = 0.3, alpha = 0.5)
    if (gene_is_cat) {
      p_fv_gene <- p_fv_gene +
        scale_color_discrete(name = tv_gene) +
        guides(color = guide_legend(override.aes = list(size = 2, alpha = 1)))
    } else {
      p_fv_gene <- p_fv_gene +
        scale_color_gradient2(low = "#2166AC", mid = "grey90", high = "#B2182B",
                              limits = c(-2, 2), name = tv_gene)
    }
    p_fv_gene <- p_fv_gene +
      umap_base +
      labs(y = cn) +
      theme(axis.title.y = element_text(size = 10, face = "bold"))

    p_shap_rna <- ggplot(umap_df, aes(x = UMAP1, y = UMAP2, color = shap_rna)) +
      geom_point(size = 0.3, alpha = 0.5) +
      scale_color_gradient2(low = "#1B7837", mid = "grey90", high = "#762A83",
                            limits = shap_lim_rna, oob = scales::squish,
                            name = "SHAP") +
      umap_base

    p_shap_atac <- ggplot(umap_df, aes(x = UMAP1, y = UMAP2, color = shap_atac)) +
      geom_point(size = 0.3, alpha = 0.5) +
      scale_color_gradient2(low = "#1B7837", mid = "grey90", high = "#762A83",
                            limits = shap_lim_atac, oob = scales::squish,
                            name = "SHAP") +
      umap_base

    if (use_4col) {
      if (same_top[i]) {
        row_plots <- c(row_plots, list(
          p_fv_gene, p_shap_rna, patchwork::plot_spacer(), p_shap_atac))
      } else {
        peak_is_cat <- is.factor(covars[[tv_peak]]) || is.character(covars[[tv_peak]])
        if (peak_is_cat) {
          umap_df$fv_peak <- as.factor(covars[[tv_peak]])
        } else {
          umap_df$fv_peak <- pmax(pmin(as.numeric(scale(covars[[tv_peak]])), 2), -2)
        }
        p_fv_peak <- ggplot(umap_df, aes(x = UMAP1, y = UMAP2, color = fv_peak)) +
          geom_point(size = 0.3, alpha = 0.5)
        if (peak_is_cat) {
          p_fv_peak <- p_fv_peak +
            scale_color_discrete(name = tv_peak) +
            guides(color = guide_legend(override.aes = list(size = 2, alpha = 1)))
        } else {
          p_fv_peak <- p_fv_peak +
            scale_color_gradient2(low = "#2166AC", mid = "grey90", high = "#B2182B",
                                  limits = c(-2, 2), name = tv_peak)
        }
        p_fv_peak <- p_fv_peak + umap_base
        row_plots <- c(row_plots, list(p_fv_gene, p_shap_rna, p_fv_peak, p_shap_atac))
      }
    } else {
      row_plots <- c(row_plots, list(p_fv_gene, p_shap_rna, p_shap_atac))
    }
  }

  if (use_4col) {
    col_labels <- c("RNA top confounder", "RNA SHAP", "ATAC top confounder", "ATAC SHAP")
  } else {
    col_labels <- c("Top confounder", "RNA SHAP", "ATAC SHAP")
  }

  header <- patchwork::wrap_plots(
    lapply(col_labels, function(lb)
      ggplot() + annotate("text", x = 0.5, y = 0.5, label = lb,
                          size = 4, fontface = "bold") +
        theme_void() + coord_cartesian(clip = "off")),
    ncol = ncols)

  grid <- patchwork::wrap_plots(row_plots, ncol = ncols)
  content <- header / grid + patchwork::plot_layout(heights = c(0.04, 1)) +
    patchwork::plot_annotation(
      title = sprintf("Cross-Modal Confounder Localization (%s)", umap_used),
      theme = theme(plot.title = element_text(face = "bold", hjust = 0.5)))

  content_grob <- patchwork::patchworkGrob(content)
  p <- patchwork::wrap_elements(
    gridExtra::arrangeGrob(content_grob,
      left = grid::textGrob("UMAP2", rot = 90,
                            gp = grid::gpar(fontsize = 10)),
      bottom = grid::textGrob("UMAP1",
                              gp = grid::gpar(fontsize = 10)))
  )

  attr(p, "cremap_data") <- list(
    components = comp_names,
    top_vars_gene = top_vars_gene, top_vars_peak = top_vars_peak,
    umap = umap_used)
  p
}


# ============================================================================
# Internal: exact SHAP for linear models
# ============================================================================

#' Shapley-R2 (LMG) and exact per-cell SHAP from all-subset least-squares fits
#'
#' For each component score z and every subset S of the covariates, fits
#' z ~ S by least squares (pivoted QR, so nested or collinear covariates are
#' handled). LMG of covariate j is the Shapley value of R2; SHAP of covariate j
#' for each cell is the Shapley value of the fitted value.
#' @keywords internal
.shapley_attrib <- function(Z, covars, comp_names) {
  p <- ncol(covars); n <- nrow(covars)
  Xg <- lapply(names(covars), function(cn) {
    stats::model.matrix(~ ., data = covars[, cn, drop = FALSE])[, -1, drop = FALSE]
  })
  subsets <- seq_len(2L^p) - 1L
  memb <- lapply(subsets, function(s) which(as.logical(intToBits(s)[seq_len(p)])))
  size <- vapply(memb, length, integer(1))
  w_of <- function(m) factorial(m) * factorial(p - m - 1L) / factorial(p)
  one <- function(z) {
    zc <- z - mean(z); tss <- sum(zc^2)
    fit <- lapply(memb, function(S) {
      if (!length(S)) rep(0, n)
      else stats::lm.fit(cbind(1, do.call(cbind, Xg[S])), zc)$fitted.values
    })
    # fitted values are centred (intercept in every model)
    r2 <- vapply(fit, function(f) sum(f^2) / tss, numeric(1))
    lmg <- numeric(p)
    shap <- matrix(0, n, p, dimnames = list(NULL, names(covars)))
    for (j in seq_len(p)) {
      bit <- bitwShiftL(1L, j - 1L)
      for (s in subsets[bitwAnd(subsets, bit) == 0L]) {
        w <- w_of(size[s + 1L]); t <- s + bit
        lmg[j] <- lmg[j] + w * (r2[t + 1L] - r2[s + 1L])
        shap[, j] <- shap[, j] + w * (fit[[t + 1L]] - fit[[s + 1L]])
      }
    }
    list(lmg = stats::setNames(lmg, names(covars)), shap = shap)
  }
  res <- lapply(seq_len(ncol(Z)), function(j) one(Z[, j]))
  A <- as.data.frame(do.call(rbind, lapply(res, `[[`, "lmg")))
  rownames(A) <- comp_names
  A$unexplained <- 1 - rowSums(A[, names(covars), drop = FALSE])
  A$dominant <- apply(as.matrix(A[, names(covars), drop = FALSE]), 1, function(r) {
    if (all(r == 0)) "none" else names(covars)[which.max(r)]
  })
  list(attrib = A, shap = stats::setNames(lapply(res, `[[`, "shap"), comp_names))
}
