# Volcano plot for differential expression results

Creates a volcano plot (log2 fold-change vs. -log10 adjusted p-value)
from a differential expression result data frame, as returned by DESeq2,
edgeR, or limma.

## Usage

``` r
plot_volcano(
  data,
  fc_col = "log2FoldChange",
  pval_col = "padj",
  fc_cutoff = 1,
  pval_cutoff = 0.05,
  colors = NULL,
  point_size = 1.5,
  point_alpha = 0.7,
  title = NULL,
  subtitle = NULL,
  xlab = "log<U+2082> fold change",
  ylab = "-log<U+2081><U+2080> adjusted p-value",
  add_cutoff_lines = TRUE
)
```

## Arguments

- data:

  A data frame with one row per gene/feature. Must contain columns
  specified by `fc_col` and `pval_col`.

- fc_col:

  Column name for log2 fold-change. Default `"log2FoldChange"`.

- pval_col:

  Column name for (adjusted) p-value. Default `"padj"`.

- fc_cutoff:

  Fold-change cutoff (absolute log2 scale) for labelling significant
  genes. Default `1`.

- pval_cutoff:

  Adjusted p-value cutoff. Default `0.05`.

- colors:

  Named character vector with colors for `"up"`, `"down"`, and `"ns"`
  (not significant) points. Uses expresso palette by default.

- point_size:

  Size of points. Default `1.5`.

- point_alpha:

  Alpha transparency of points. Default `0.7`.

- title:

  Plot title. Default `NULL` (no title).

- subtitle:

  Plot subtitle. Default `NULL`.

- xlab:

  X-axis label. Default `"log\u2082 fold change"`.

- ylab:

  Y-axis label. Default `"-log\u2081\u2080 adjusted p-value"`.

- add_cutoff_lines:

  Logical; draw dashed reference lines at the cutoffs. Default `TRUE`.

## Value

A `ggplot2` plot object.

## Examples

``` r
set.seed(42)
de <- data.frame(
  log2FoldChange = rnorm(500, sd = 2),
  padj           = runif(500)
)
plot_volcano(de)
```
