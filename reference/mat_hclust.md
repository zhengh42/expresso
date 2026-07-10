# Hierarchical clustering order and dendrogram for matrix rows or columns

Computes a distance matrix, runs `hclust`, and returns the leaf order
and dendrogram. Supports Euclidean distance (via
[`stats::dist()`](https://rdrr.io/r/stats/dist.html)) or
correlation-based distances (Pearson / Spearman).

## Usage

``` r
mat_hclust(
  mat,
  along = c("col", "row"),
  dist_method = c("euclidean", "pearson", "spearman"),
  hclust_method = "ward.D2"
)
```

## Arguments

- mat:

  Numeric matrix. Row names or column names are used as labels.

- along:

  `"col"` (default) to cluster columns, or `"row"` to cluster rows.

- dist_method:

  Distance method. One of `"euclidean"` (default), `"pearson"`, or
  `"spearman"`. Pearson/Spearman use `1 - cor` as the distance.

- hclust_method:

  Agglomeration method passed to
  [`stats::hclust()`](https://rdrr.io/r/stats/hclust.html). Default
  `"ward.D2"`.

## Value

A list with two elements:

- `order`:

  Character vector of row/column names in dendrogram leaf order.

- `dend`:

  A [stats::dendrogram](https://rdrr.io/r/stats/dendrogram.html) object
  suitable for passing to `cluster_rows` / `cluster_columns` in
  ComplexHeatmap.
