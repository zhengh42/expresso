# MA plot for differential expression results

Plots the mean expression (A) vs. log2 fold-change (M) for differential
expression results.

## Usage

``` r
plot_ma(
  data,
  mean_col = "baseMean",
  fc_col = "log2FoldChange",
  pval_col = "padj",
  pval_cutoff = 0.05,
  colors = NULL,
  point_size = 1.2,
  point_alpha = 0.6,
  title = NULL,
  log_mean = TRUE
)
```

## Arguments

- data:

  A data frame with one row per gene. Must contain columns specified by
  `mean_col` and `fc_col`.

- mean_col:

  Column name for mean expression (log scale or counts). Default
  `"baseMean"`.

- fc_col:

  Column name for log2 fold-change. Default `"log2FoldChange"`.

- pval_col:

  Column name for (adjusted) p-value used for coloring. Default
  `"padj"`.

- pval_cutoff:

  Adjusted p-value cutoff for highlighting. Default `0.05`.

- colors:

  Named character vector with colors for `"sig"` and `"ns"` points.

- point_size:

  Size of points. Default `1.2`.

- point_alpha:

  Alpha transparency. Default `0.6`.

- title:

  Plot title. Default `NULL`.

- log_mean:

  Logical; log10-transform the mean expression axis. Default `TRUE`.

## Value

A `ggplot2` plot object.

## Examples

``` r
set.seed(1)
de <- data.frame(
  baseMean       = abs(rnorm(300, mean = 500, sd = 400)),
  log2FoldChange = rnorm(300),
  padj           = runif(300)
)
plot_ma(de)
```
