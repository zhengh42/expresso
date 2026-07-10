# PCA biplot for bulk RNA-seq samples

Computes PCA from a genes-by-samples expression matrix and plots the
first two (or user-specified) principal components.

## Usage

``` r
plot_pca(
  mat,
  assay = "counts",
  meta = NULL,
  color_by = NULL,
  shape_by = NULL,
  pc_x = 1,
  pc_y = 2,
  ntop = 500,
  point_size = 3,
  label = FALSE,
  title = "PCA"
)
```

## Arguments

- mat:

  A numeric matrix (genes in rows, samples in columns) **or** a
  `SummarizedExperiment` / `DESeqDataSet` object. For SE objects the
  `assay` argument selects which assay to use.

- assay:

  Assay name to extract from a `SummarizedExperiment`. Default
  `"counts"`. Ignored when `mat` is a plain matrix.

- meta:

  A data frame of sample metadata with rownames matching
  `colnames(mat)`. Used for coloring/shaping points. Optional.

- color_by:

  Column in `meta` to map to point color. Default `NULL`.

- shape_by:

  Column in `meta` to map to point shape. Default `NULL`.

- pc_x:

  Which principal component for the x-axis. Default `1`.

- pc_y:

  Which principal component for the y-axis. Default `2`.

- ntop:

  Number of most-variable genes to use for PCA. Default `500`.

- point_size:

  Size of points. Default `3`.

- label:

  Logical; label points with sample names. Default `FALSE`.

- title:

  Plot title. Default `"PCA"`.

## Value

A `ggplot2` plot object.

## Examples

``` r
set.seed(7)
mat  <- matrix(rpois(200 * 20, lambda = 100), nrow = 200)
colnames(mat) <- paste0("S", seq_len(20))
meta <- data.frame(group = rep(c("A", "B"), each = 10),
                   row.names = colnames(mat))
plot_pca(mat, meta = meta, color_by = "group")
```
