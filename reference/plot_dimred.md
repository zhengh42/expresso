# Dimensionality reduction scatter plot

Plots cells on a 2-D embedding (UMAP, t-SNE, PCA, or any 2-column
layout), colored by a metadata variable.

## Usage

``` r
plot_dimred(
  object,
  reduction = "umap",
  dims = c(1, 2),
  color_by = NULL,
  x = "UMAP_1",
  y = "UMAP_2",
  point_size = 0.5,
  point_alpha = 0.8,
  label = FALSE,
  label_size = 4,
  title = NULL,
  legend_title = NULL,
  rasterize = FALSE
)
```

## Arguments

- object:

  A `Seurat` object **or** a data frame with at least columns `x` and
  `y` (or as specified by `x` and `y`).

- reduction:

  Seurat reduction name (e.g. `"umap"`, `"tsne"`). Ignored when `object`
  is a data frame. Default `"umap"`.

- dims:

  Integer vector of length 2 selecting which dimensions to plot. Default
  `c(1, 2)`.

- color_by:

  Column name in metadata (Seurat) or data frame to color by. Default
  `NULL` (uniform color).

- x:

  Column name for x coordinates when `object` is a data frame. Default
  `"UMAP_1"`.

- y:

  Column name for y coordinates when `object` is a data frame. Default
  `"UMAP_2"`.

- point_size:

  Point size. Default `0.5`.

- point_alpha:

  Alpha transparency. Default `0.8`.

- label:

  Logical; label cluster centroids. Default `FALSE`.

- label_size:

  Label text size. Default `4`.

- title:

  Plot title. Default `NULL`.

- legend_title:

  Legend title. Default `color_by`.

- rasterize:

  Logical; rasterize the point layer (requires `ggrastr`). Useful for
  large datasets. Default `FALSE`.

## Value

A `ggplot2` plot object.

## Examples

``` r
if (FALSE) { # \dontrun{
# Seurat object
plot_dimred(seurat_obj, color_by = "seurat_clusters")

# Data frame
df <- data.frame(UMAP_1 = rnorm(1000), UMAP_2 = rnorm(1000),
                 cluster = sample(letters[1:5], 1000, replace = TRUE))
plot_dimred(df, x = "UMAP_1", y = "UMAP_2", color_by = "cluster")
} # }
```
