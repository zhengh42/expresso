# Violin plot of gene expression by group

Plots the distribution of gene expression across cells for one or more
groups (e.g., clusters, cell types, conditions).

## Usage

``` r
plot_violin(
  object,
  features,
  group_by,
  assay = "RNA",
  slot = "data",
  add_jitter = FALSE,
  point_size = 0.3,
  point_alpha = 0.3,
  ncol = 1,
  colors = NULL,
  x_angle = 0
)
```

## Arguments

- object:

  A `Seurat` object or a data frame. For data frames, `feature` must be
  a column name and `group_by` must also be a column.

- features:

  Character vector of gene/feature names.

- group_by:

  Column in Seurat metadata (or data frame column) to group by.

- assay:

  Seurat assay. Default `"RNA"`.

- slot:

  Seurat slot. Default `"data"`.

- add_jitter:

  Logical; overlay jittered points. Default `FALSE`.

- point_size:

  Jitter point size. Default `0.3`.

- point_alpha:

  Jitter alpha. Default `0.3`.

- ncol:

  Number of facet columns when multiple features provided. Default `1`.

- colors:

  Named character vector or `NULL` to use expresso palette.

- x_angle:

  Angle (degrees) for the x-axis group labels. Default `0` (horizontal).
  Non-zero angles are right-justified.

## Value

A `ggplot2` object. With multiple features, the features are laid out as
facets (`ncol` columns) with free y-axes.

## Examples

``` r
if (FALSE) { # \dontrun{
plot_violin(seurat_obj, features = "CD3D", group_by = "seurat_clusters")
} # }
```
