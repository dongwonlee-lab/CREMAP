# CREMAP

**C**ovariance-of-**R**esiduals-based **E**nhancer-gene **Map**ping

A confounder-aware, count-based model for enhancer-gene link inference from single-cell multi-omics data. It (1) models gene expression and peak accessibility counts with cell-specific sequencing depth, using either a moment-based (`"moment"`) or a per-feature negative binomial (`"mle"`) variance model, (2) estimates latent factors of shared variation from the genome-wide covariance between gene and peak residuals, (3) removes these factors from the residuals, and (4) tests the covariance between each gene and its candidate peaks across the cells of a cell type. CREMAP uses Rcpp/RcppArmadillo sparse column-by-column processing to avoid densifying count matrices and increase memory efficiency.

## Installation

```r
install.packages(c("Rcpp", "RcppArmadillo", "Matrix", "data.table", "RSpectra",
                   "ggplot2", "patchwork"))
BiocManager::install(c("Signac", "GenomicRanges", "S4Vectors"))

# From GitHub:
remotes::install_github("dongwonlee-lab/CREMAP")
```

## Usage

```r
library(CREMAP)

obj <- readRDS("processed_multiome.rds")

pairs_df <- get_top_peak_gene_pairs(
  obj, gene_assay = "RNA", peak_assay = "ATAC",
  gene_top = nrow(obj[["RNA"]]), peak_top = nrow(obj[["ATAC"]]),
  distance = 250000
)

res <- CREMAP(obj, pairs_df,
  gene_assay = "RNA", peak_assay = "ATAC",
  model = "moment",
  adjust_pcs = 2,
  verbose = TRUE
)

results(res)   # data.frame of peak-gene pairs
```

## API

```r
CREMAP(obj, pairs_df,
       gene_assay = "RNA", peak_assay = "ATAC",
       seq_depth_list = NULL,
       p.adjust.method = "BH",
       model = "moment",   # "moment" or "mle"
       irls = TRUE,        # IRLS (TRUE) or OLS only (FALSE)
       adjust_pcs = 2,     # PLS-SVD components to regress out (0 = none)
       pc_seed = 42,
       verbose = FALSE)
```

### Parameters

| Parameter | Values | Description |
|-----------|--------|-------------|
| `model` | `"moment"` (default), `"mle"` | Variance model for WLS. `"moment"`: shared median theta (as in scMultiMap). `"mle"`: per-feature NB MLE dispersion. |
| `irls` | `TRUE` (default), `FALSE` | IRLS for mean estimation. `FALSE` uses OLS only. |
| `adjust_pcs` | Integer (default `2`) | Number of cross-modal PLS-SVD components regressed out of the residuals. `0` = no adjustment. |
| `pc_seed` | Integer (default `42`) | Random seed for the PLS-SVD step. |

### Return Value

A `cremap` object. `results(res)` returns a data frame with columns `peak`, `gene`, `pval`, `padj`, `test_stat`, `covar`, `cor`.

## Algorithm

1. **IRLS**: Estimates per-feature means via iteratively reweighted least squares with quasi-NB variance weights. Sparse column-by-column; never densifies the count matrix.

2. **Dispersion**: Moment-based shared dispersion (`"moment"`) or per-feature NB MLE via Newton-Raphson on the log-dispersion scale (`"mle"`).

3. **Cross-modal adjustment**: PLS-SVD of the gene-peak cross-covariance of standardized IRLS residuals (ARPACK on implicit sparse products). The top `adjust_pcs` gene-side and peak-side cell scores are regressed out of the gene and peak residuals, respectively.

4. **WLS**: Weighted least squares test for each peak-gene pair on the adjusted residuals.

## Diagnostics and helpers

| Function | Purpose |
|----------|---------|
| `plot_summary()` / `plot_diagnostics()` | Mean-variance, dispersion (`mle`), MA plot, test statistic by gene expression quartile |
| `plot_cross_modal_svd()` | Variance explained and gene-peak coherence of the PLS-SVD components |
| `plot_cis_adjustment()`, `plot_adjustment_effect()`, `plot_adjustment_scatter()` | Effect of the adjustment on cis and trans pairs |
| `add_metadata()`, `decompose_components()` | Attach cell metadata and attribute each component to covariates (Shapley-R2 and per-cell SHAP from all-subset fits; supports nested covariates such as sample and condition) |
| `plot_component_attribution()`, `plot_shap_beeswarm()`, `plot_shap_umap()` | Visualize the attribution |
| `plot_component_gsea()` | GSEA on PLS-SVD gene loadings (needs `fgsea`, `msigdbr`) |
| `get_top_peak_gene_pairs()`, `make_gene_to_peak_link()`, `validate_with_assay()` | Candidate pairs, link export, overlap with external assays |

Example with sample and condition as covariates:

```r
res <- add_metadata(res, obj)
res <- decompose_components(res, metadata_cols = c("nCount_RNA", "nCount_ATAC",
                                                   "sample", "condition"))
plot_component_attribution(res)
```
