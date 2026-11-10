#' @title CREMAP S3 Class Definition
#'
#' @description S3 class, accessors, print method, and metadata enrichment
#'   for CREMAP result objects.


#' @useDynLib CREMAP, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#' @import ggplot2
#' @importFrom patchwork plot_layout
#' @importFrom grDevices colorRampPalette
#' @importFrom graphics abline curve hist layout legend lines par plot.new
#'   plot.window points smoothScatter text title
#' @importFrom stats density dnorm lm median nls nls.control predict quantile sd
#' @importFrom utils head
#' @keywords internal
"_PACKAGE"


`%||%` <- function(a, b) if (is.null(a)) b else a


# ============================================================================
# Attribute extraction (shared by all plot functions)
# ============================================================================

#' Extract attributes from a CREMAP result object
#' @param cremap_res Result from CREMAP().
#' @return List with irls_res, nb_disp_list, assay_names, pc_res, seq_depth_list, config.
#' @keywords internal
.extract_cremap_attrs <- function(cremap_res) {
  if (inherits(cremap_res, "cremap")) {
    return(list(
      irls_res = cremap_res$irls_res,
      nb_disp_list = cremap_res$nb_disp_list,
      assay_names = cremap_res$assay_names %||% c("RNA", "ATAC"),
      pc_res = cremap_res$pc_res,
      seq_depth_list = cremap_res$seq_depth_list,
      config = cremap_res$config %||% list(model = "moment", adjust_pcs = 2),
      metadata = cremap_res$metadata,
      gene_chr = cremap_res$gene_chr,
      pair_distances = cremap_res$pair_distances,
      attribution = cremap_res$attribution
    ))
  }
  # Legacy: data.frame with attributes
  irls_res <- attr(cremap_res, "irls_res")
  if (is.null(irls_res)) stop("cremap_res is missing 'irls_res' attribute. Was it produced by CREMAP()?")
  list(
    irls_res = irls_res,
    nb_disp_list = attr(cremap_res, "nb_disp_list"),
    assay_names = attr(cremap_res, "assay_names") %||% c("RNA", "ATAC"),
    pc_res = attr(cremap_res, "pc_res"),
    seq_depth_list = attr(cremap_res, "seq_depth_list"),
    config = attr(cremap_res, "config") %||% list(model = "moment", adjust_pcs = 2),
    metadata = NULL,
    gene_chr = NULL,
    pair_distances = NULL,
    attribution = NULL
  )
}


# ============================================================================
# S3 methods
# ============================================================================

#' @export
print.cremap <- function(x, ...) {
  res <- x$result
  cfg <- x$config
  n_sig <- sum(res$pval < 0.05, na.rm = TRUE)
  n_padj <- sum(res$padj < 0.05, na.rm = TRUE)
  cat(sprintf("CREMAP result: %d pairs, %d sig (p<0.05), %d sig (padj<0.05)\n",
              nrow(res), n_sig, n_padj))
  cat(sprintf("  Model: %s | Adjustment: PLS-SVD k=%d\n",
              cfg$model, cfg$adjust_pcs))
  extras <- c()
  if (!is.null(x$pair_distances)) extras <- c(extras, "distances")
  if (!is.null(x$gene_chr)) extras <- c(extras, "gene_chr")
  if (!is.null(x$metadata)) extras <- c(extras, "metadata")
  if (!is.null(x$attribution)) {
    extras <- c(extras, sprintf("attribution (%d covariates, %s)",
                ncol(x$attribution$covariates), x$attribution$method))
  }
  if (length(extras) > 0)
    cat("  Annotations:", paste(extras, collapse = ", "), "\n")
  invisible(x)
}


#' Extract results data.frame from a CREMAP object
#' @param x A cremap object.
#' @return Data.frame with gene, peak, covar, test_stat, pval, padj, cor columns.
#' @export
results <- function(x) {
  if (inherits(x, "cremap")) return(x$result)
  if (is.data.frame(x)) return(x)
  stop("Expected a cremap object or data.frame")
}


#' @export
`$.cremap` <- function(x, name) {
  if (name %in% names(x)) return(.subset2(x, name))
  if (name %in% names(.subset2(x, "result"))) return(.subset2(x, "result")[[name]])
  NULL
}


#' @export
`[.cremap` <- function(x, i, j, drop = TRUE) {
  if (missing(j)) {
    x$result[i, , drop = drop]
  } else if (missing(i)) {
    x$result[, j, drop = drop]
  } else {
    x$result[i, j, drop = drop]
  }
}


#' @export
dim.cremap <- function(x) dim(x$result)


# ============================================================================
# Enrichment: add_metadata
# ============================================================================

#' Add cell-level metadata and cell cycle scores
#'
#' Stores metadata from the Seurat object. If S.Score / G2M.Score are not
#' already present, computes them from RNA counts.
#'
#' @param x A cremap object.
#' @param obj The Seurat object used in the CREMAP() call.
#' @return The cremap object with \code{metadata} populated.
#' @export
add_metadata <- function(x, obj) {
  if (!inherits(x, "cremap")) stop("x must be a cremap object.")
  metadata <- obj@meta.data
  if (!all(c("S.Score", "G2M.Score") %in% colnames(metadata))) {
    tryCatch({
      cc_genes <- Seurat::cc.genes.updated.2019
      gene_assay <- x$assay_names[1]
      rna_assay <- obj[[gene_assay]]
      if ("data" %in% SeuratObject::Layers(rna_assay)) {
        norm_data <- SeuratObject::LayerData(rna_assay, layer = "data")
      } else {
        counts <- SeuratObject::LayerData(rna_assay, layer = "counts")
        norm_data <- log1p(sweep(counts, 2, Matrix::colSums(counts) / 1e4, `/`))
      }
      metadata$S.Score <- .module_score(norm_data, cc_genes$s.genes)
      metadata$G2M.Score <- .module_score(norm_data, cc_genes$g2m.genes)
    }, error = function(e) {
      warning("Could not compute cell cycle scores: ", conditionMessage(e))
    })
  }
  x$metadata <- metadata
  x
}
