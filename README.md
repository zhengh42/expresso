# expresso

<!-- badges: start -->
[![R-CMD-check](https://github.com/zhengh42/expresso/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/zhengh42/expresso/actions/workflows/R-CMD-check.yaml)
[![pkgdown](https://github.com/zhengh42/expresso/actions/workflows/pkgdown.yaml/badge.svg)](https://github.com/zhengh42/expresso/actions/workflows/pkgdown.yaml)
[![Lifecycle: experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
<!-- badges: end -->

**Transcriptome data analysis and visualization.**

`expresso` is a toolkit for transcriptome data analysis that spans quality
control, count-matrix preprocessing, gene-level meta-analysis, and
publication-ready visualization. It combines a set of dependency-light analysis
helpers with a consistent plotting layer over established Bioconductor and CRAN
tools, for both bulk and single-cell RNA-seq workflows.

- **Quality control**: per-sample percentages from gene sets (mitochondrial,
  ribosomal, hemoglobin, rRNA, or any custom regex/gene list).
- **Preprocessing**: annotation-based row renaming with duplicate collapsing,
  low-expression filtering, DESeq2 variance-stabilizing transformation, and
  length-and-size-factor normalization.
- **Meta-analysis**: gene-level pooling (Hedges' g / Fisher's z, fixed &
  random effects), per-gene Cox and logistic regression with cross-dataset
  pooling (hazard and odds ratios), and correlation meta-analysis across
  batches — all in base R, no external meta-analysis dependencies. Plus
  gene-signature scoring and cell-type proportions.
- **Visualization** — Bulk RNA-seq: volcano plots, MA plots, PCA, expression
  heatmaps, forest plots. Single-cell RNA-seq: dimensionality reduction
  (UMAP/t-SNE), feature/violin plots, dot plots, alluvial and cell-type
  proportion plots.

## Installation

```r
# install.packages("remotes")
remotes::install_github("zhengh42/expresso")
```

Core plotting depends on `ggplot2`, `data.table`, `scales`, and `rlang`.
Heavier or workflow-specific features load their backends only when
used (all in `Suggests`): `DESeq2`, `edgeR`, `SummarizedExperiment`, `Seurat`,
`ComplexHeatmap`/`circlize`, `survival`, `ggrepel`, `ggrastr`, `ggpubr`,
`ggalluvial`, `ggbeeswarm`, `pals`.

## Quick start

### Volcano plot from differential expression results

```r
library(expresso)

set.seed(42)
de <- data.frame(
  log2FoldChange = rnorm(500, sd = 2),
  padj           = runif(500)
)
plot_volcano(de, fc_cutoff = 1, pval_cutoff = 0.05)
```

### PCA of a bulk expression matrix

```r
mat  <- matrix(rpois(200 * 20, lambda = 100), nrow = 200)
colnames(mat) <- paste0("S", seq_len(20))
meta <- data.frame(group = rep(c("A", "B"), each = 10), row.names = colnames(mat))

plot_pca(mat, meta = meta, color_by = "group")
```

### Single-cell dot plot (Seurat or data frame)

```r
markers <- c("CD3D", "CD8A", "CD4", "FOXP3", "CD19", "MS4A1")
plot_dotplot(seurat_obj, features = markers, group_by = "cell_type")
```

### Gene-level meta-analysis + forest plot

```r
# Build one meta_dataset() per study
ds1 <- meta_dataset(expr1, class = labels1, label = "Study 1")
ds2 <- meta_dataset(expr2, class = labels2, label = "Study 2")

res <- meta_analysis(list(ds1, ds2), method = "random", outcome_type = "binary")
head(res$summary)

fd <- as_forest_data(res, gene = "GENE1")
plot_forest(fd)
```

## Themes and colors

Every plot uses the `theme_expresso()` family and curated palettes:

```r
library(ggplot2)

ggplot(mtcars, aes(wt, mpg, colour = factor(cyl))) +
  geom_point() +
  scale_color_expresso() +
  theme_expresso()
```

Palettes are available directly via `expresso_colors()` (`"categorical"`,
`"discrete_50"`, `"diverging_bwr2"`, `"diverging_bwr"`, `"sequential_blue"`,
`"sequential_red"`, `"ylgnbu"`). Diverging defaults across the package use
`"diverging_bwr2"`; pass `"diverging_bwr"` for the softer ColorBrewer variant.

## License

MIT © Hong Zheng
