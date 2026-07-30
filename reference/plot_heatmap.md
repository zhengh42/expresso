# Expression heatmap

Draws a gene expression heatmap using `ComplexHeatmap`. Rows are genes,
columns are samples.

## Usage

``` r
plot_heatmap(
  mat,
  scale_rows = TRUE,
  color_limit = 3,
  col_annotation = NULL,
  row_annotation = NULL,
  color_palette = NULL,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  show_row_names = NULL,
  title = NULL,
  ...
)
```

## Arguments

- mat:

  A numeric matrix (genes in rows, samples in columns). Values should
  already be on a suitable scale (e.g., log-normalized counts or
  z-scored TPM).

- scale_rows:

  Logical; z-score scale each row (gene) before plotting. Default
  `TRUE`.

- color_limit:

  Numeric. When `scale_rows = TRUE`, the color scale spans the symmetric
  range `[-color_limit, color_limit]` (z-score units); values beyond it
  saturate to the end colors. Default `3`. Ignored when
  `scale_rows = FALSE`, where the color scale instead spans the observed
  data range so the palette is not saturated.

- col_annotation:

  A data frame of sample annotations for the column sidebar. Rownames
  must match `colnames(mat)`. Default `NULL`.

- row_annotation:

  A data frame of gene annotations for the row sidebar. Rownames must
  match `rownames(mat)`. Default `NULL`.

- color_palette:

  Character vector of colors for the heatmap body. When `NULL`
  (default), a palette is chosen to match `scale_rows`: the diverging
  `diverging_bwr2` palette for z-scores (`scale_rows = TRUE`), or the
  sequential `sequential_blue` palette for unscaled expression
  (`scale_rows = FALSE`).

- cluster_rows:

  Logical; cluster rows. Default `TRUE`.

- cluster_cols:

  Logical; cluster columns. Default `TRUE`.

- show_row_names:

  Logical; show row names. Default `TRUE` if fewer than 50 rows,
  otherwise `FALSE`.

- title:

  Plot title. Default `NULL`.

- ...:

  Additional arguments passed to
  [`ComplexHeatmap::Heatmap()`](https://rdrr.io/pkg/ComplexHeatmap/man/Heatmap.html).

## Value

Invisibly returns the heatmap object (class depends on backend used).

## Examples

``` r
set.seed(3)
mat <- matrix(rnorm(50 * 10), nrow = 50)
rownames(mat) <- paste0("Gene", seq_len(50))
colnames(mat) <- paste0("S", seq_len(10))
plot_heatmap(mat)
```
