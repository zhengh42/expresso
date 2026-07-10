# Getting started with expresso

## Overview

**expresso** is a toolkit for transcriptome data analysis spanning
quality control, count-matrix preprocessing, gene-level meta-analysis,
and publication-ready visualization. It provides a consistent layer over
established tools (DESeq2, Seurat, DESeq2) and works with either their
native objects or plain data frames.

This vignette covers the visualization layer. For the meta-analysis
toolkit (case/control, continuous, correlation, and survival pooling)
see the [Gene-level
meta-analysis](https://zhengh42.github.io/expresso/articles/meta-analysis.md)
vignette
([`vignette("meta-analysis", package = "expresso")`](https://zhengh42.github.io/expresso/articles/meta-analysis.md)).

Core plotting functions:

| Function | Use case |
|----|----|
| [`plot_volcano()`](https://zhengh42.github.io/expresso/reference/plot_volcano.md) | Volcano plot from DE results |
| [`plot_ma()`](https://zhengh42.github.io/expresso/reference/plot_ma.md) | MA plot from DE results |
| [`plot_pca()`](https://zhengh42.github.io/expresso/reference/plot_pca.md) | PCA biplot of bulk RNA-seq samples |
| [`plot_heatmap()`](https://zhengh42.github.io/expresso/reference/plot_heatmap.md) | Gene expression heatmap |
| [`plot_forest()`](https://zhengh42.github.io/expresso/reference/plot_forest.md) | Forest plot of meta-analysis results |
| [`plot_dimred()`](https://zhengh42.github.io/expresso/reference/plot_dimred.md) | UMAP / t-SNE scatter for single-cell data |
| [`plot_scatter()`](https://zhengh42.github.io/expresso/reference/plot_scatter.md) | Configurable single-cell embedding scatter |
| [`plot_violin()`](https://zhengh42.github.io/expresso/reference/plot_violin.md) | Violin plot by cluster / group |
| [`plot_dotplot()`](https://zhengh42.github.io/expresso/reference/plot_dotplot.md) | Dot plot of marker genes across clusters |

## Themes and colors

expresso ships with two ggplot2 themes and several curated palettes.

``` r

library(ggplot2)

ggplot(mtcars, aes(wt, mpg, colour = factor(cyl))) +
  geom_point(size = 3) +
  scale_color_expresso() +
  labs(title = "theme_expresso()", colour = "Cylinders") +
  theme_expresso()
```

![](expresso_files/figure-html/themes-1.png)

``` r

ggplot(mtcars, aes(wt, mpg, colour = factor(cyl))) +
  geom_point(size = 3) +
  scale_color_expresso() +
  labs(title = "theme_expresso_dark()", colour = "Cylinders") +
  theme_expresso_dark()
```

![](expresso_files/figure-html/dark-theme-1.png)

Example palettes:

``` r

par(mfrow = c(2, 2))
image(matrix(seq_len(10)), col = expresso_colors("categorical"),   main = "categorical")
image(matrix(seq_len(13)), col = expresso_colors("diverging_bwr"),   main = "diverging_bwr")
image(matrix(seq_len(9)), col = expresso_colors("sequential_red"), main = "sequential_red")
image(matrix(seq_len(9)), col = expresso_colors("ylgnbu"),          main = "ylgnbu")
```

![](expresso_files/figure-html/palettes-1.png)

------------------------------------------------------------------------

## Bulk RNA-seq workflow

### Volcano plot

``` r

set.seed(42)
de_results <- data.frame(
  gene           = paste0("Gene", seq_len(500)),
  log2FoldChange = rnorm(500, sd = 2),
  padj           = c(runif(50, 0, 0.01), runif(450, 0, 1))
)

p <- plot_volcano(de_results, fc_cutoff = 1, pval_cutoff = 0.05,
                  title = "Condition A vs B")

# Optionally label the top genes. add_gene_labels() reads the y position from
# `neg_log10_padj`, so add that column first.
de_results$neg_log10_padj <- -log10(de_results$padj)
p <- add_gene_labels(p, de_results, label_col = "gene", n = 10)
p
```

![](expresso_files/figure-html/volcano-1.png)

### MA plot

``` r

de_results$baseMean <- abs(rnorm(500, 500, 300))

plot_ma(de_results, pval_cutoff = 0.05, title = "MA plot: Condition A vs B")
```

![](expresso_files/figure-html/ma-plot-1.png)

### PCA

``` r

set.seed(7)
counts <- matrix(rpois(200 * 30, lambda = 100), nrow = 200)
colnames(counts) <- paste0("Sample", seq_len(30))

meta <- data.frame(
  group     = rep(c("Control", "Treated"), each = 15),
  batch     = rep(c("B1", "B2", "B3"), times = 10),
  row.names = colnames(counts)
)

plot_pca(counts, meta = meta, color_by = "group", shape_by = "batch",
         title = "PCA of bulk RNA-seq samples")
```

![](expresso_files/figure-html/pca-1.png)

------------------------------------------------------------------------

## Single-cell RNA-seq workflow

The single-cell functions work with **Seurat objects** or plain **data
frames** (for backends like Scanpy outputs imported as tables).

### UMAP / dimensionality reduction

``` r

set.seed(99)
# Eight well-separated clusters, each enriched for one canonical marker gene:
# T cells (CD3D), monocytes (CD14), B cells (CD19), neutrophils (FCGR3B),
# platelets (PF4), erythrocytes (HBA1), plasma cells (CD38) and NK/CTL (PRF1).
markers <- c("CD3D", "CD14", "CD19", "FCGR3B", "PF4", "HBA1", "CD38", "PRF1")
per     <- 350
ang     <- head(seq(0, 2 * pi, length.out = length(markers) + 1), -1)
centres <- cbind(6 * cos(ang), 6 * sin(ang))    # cluster centres on a ring
cl      <- rep(seq_along(markers), each = per)

sc_df <- data.frame(
  UMAP_1  = rnorm(length(cl), centres[cl, 1], 0.8),
  UMAP_2  = rnorm(length(cl), centres[cl, 2], 0.8),
  cluster = factor(paste0("C", cl))
)
for (i in seq_along(markers)) {
  expr          <- rgamma(length(cl), shape = 0.4, rate = 4)  # low background
  expr[cl == i] <- rgamma(per, shape = 4, rate = 1)           # enriched in cluster i
  sc_df[[markers[i]]] <- expr
}

plot_dimred(sc_df, x = "UMAP_1", y = "UMAP_2",
            color_by = "cluster", label = TRUE, point_size = 1,
            title = "UMAP colored by cluster")
```

![](expresso_files/figure-html/umap-1.png)

### Feature / gene expression plot

Colour the embedding by a gene’s expression via `color_by`:

``` r

plot_dimred(sc_df, x = "UMAP_1", y = "UMAP_2",
            color_by = "CD3D", point_size = 1, title = "CD3D") +
  theme(plot.title = element_text(face = "italic"))
```

![](expresso_files/figure-html/feature-plot-1.png)

### Embedding scatter with `plot_scatter()`

[`plot_scatter()`](https://zhengh42.github.io/expresso/reference/plot_scatter.md)
is the general-purpose embedding scatter used for most single-cell
plots. Compared with the
[`plot_dimred()`](https://zhengh42.github.io/expresso/reference/plot_dimred.md)
convenience wrapper it gives finer control: explicit `x`/`y` columns,
quantile-clamped continuous colours (`quantile_lower`/`quantile_upper`),
row shuffling to avoid overplotting bias, faceting, and point
rasterization for large cell numbers.

Discrete colouring uses the expresso `categorical` palette by default
(pass a named vector to `colors` to override):

``` r

plot_scatter(sc_df, x = "UMAP_1", y = "UMAP_2",
             color_by = "cluster", color_type = "discrete",
             rasterize = FALSE, axis_labels = TRUE, point_size = 1,
             label = TRUE, repel = TRUE,
             title = "UMAP colored by cluster")
```

![](expresso_files/figure-html/scatter-cluster-1.png)

Colour by a continuous feature instead — outliers are clamped to the
1st/99th percentiles so a few high-expressing cells don’t wash out the
scale:

``` r

plot_scatter(sc_df, x = "UMAP_1", y = "UMAP_2",
             color_by = "CD14", color_type = "continuous",
             rasterize = FALSE, axis_labels = TRUE, point_size = 1,
             title = "CD14") +
  theme(plot.title = element_text(face = "italic"))
```

![](expresso_files/figure-html/scatter-feature-1.png)

For datasets with many thousands of cells keep the default
`rasterize = TRUE` (requires the `ggrastr` package) to render the point
layer as a raster image, keeping the resulting figure small and fast.

### Violin plot

``` r

plot_violin(sc_df, features = c("CD3D", "CD14", "CD19"), group_by = "cluster") +
  theme(strip.text = element_text(face = "italic"))
```

![](expresso_files/figure-html/violin-1.png)

### Dot plot

``` r

# `markers` is the eight marker genes defined above; each is specific to one
# cluster, so the dot plot shows a clean diagonal of expression.
plot_dotplot(sc_df, features = markers, group_by = "cluster", dot_scale = 6)
```

![](expresso_files/figure-html/dotplot-1.png)

------------------------------------------------------------------------

## Session info

``` r

sessionInfo()
#> R version 4.6.1 (2026-06-24)
#> Platform: x86_64-pc-linux-gnu
#> Running under: Ubuntu 24.04.4 LTS
#> 
#> Matrix products: default
#> BLAS:   /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3 
#> LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.26.so;  LAPACK version 3.12.0
#> 
#> locale:
#>  [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8       
#>  [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8   
#>  [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C          
#> [10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C   
#> 
#> time zone: UTC
#> tzcode source: system (glibc)
#> 
#> attached base packages:
#> [1] stats     graphics  grDevices utils     datasets  methods   base     
#> 
#> other attached packages:
#> [1] ggplot2_4.0.3  expresso_0.1.0
#> 
#> loaded via a namespace (and not attached):
#>  [1] gtable_0.3.6       jsonlite_2.0.0     dplyr_1.2.1        compiler_4.6.1    
#>  [5] Rcpp_1.1.2         tidyselect_1.2.1   dichromat_2.0-0.1  jquerylib_0.1.4   
#>  [9] systemfonts_1.3.2  scales_1.4.0       textshaping_1.0.5  yaml_2.3.12       
#> [13] fastmap_1.2.0      R6_2.6.1           labeling_0.4.3     generics_0.1.4    
#> [17] knitr_1.51         htmlwidgets_1.6.4  ggrepel_0.9.8      tibble_3.3.1      
#> [21] desc_1.4.3         bslib_0.11.0       pillar_1.11.1      RColorBrewer_1.1-3
#> [25] rlang_1.3.0        cachem_1.1.0       xfun_0.60          fs_2.1.0          
#> [29] sass_0.4.10        S7_0.2.2           otel_0.2.0         cli_3.6.6         
#> [33] withr_3.0.3        pkgdown_2.2.1      magrittr_2.0.5     digest_0.6.39     
#> [37] grid_4.6.1         lifecycle_1.0.5    vctrs_0.7.3        evaluate_1.0.5    
#> [41] glue_1.8.1         data.table_1.18.4  farver_2.1.2       ragg_1.5.2        
#> [45] rmarkdown_2.31     tools_4.6.1        pkgconfig_2.0.3    htmltools_0.5.9
```
