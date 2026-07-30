# Dimensionality reduction scatter plot

Plots cells on a 2-D embedding (UMAP, t-SNE, PCA, or any 2-column
layout), colored by a metadata variable. This is a Seurat-aware
convenience wrapper around
[`plot_scatter()`](https://zhengh42.github.io/expresso/reference/plot_scatter.md):
it extracts the embedding and metadata, applies the axis-free embedding
preset (the light
[`theme_expresso()`](https://zhengh42.github.io/expresso/reference/theme_expresso.md)),
and adds cluster-centroid labels, while delegating the point rendering
and colour scales to
[`plot_scatter()`](https://zhengh42.github.io/expresso/reference/plot_scatter.md)
so the two stay visually consistent (including the default palettes).
Continuous features use a light-grey-to-red gradient with
quantile-clamped colours; discrete labels use the `categorical` palette.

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
  point_alpha = 0.4,
  label = FALSE,
  label_size = 4,
  label_fontface = "plain",
  repel = TRUE,
  title = NULL,
  legend_title = NULL,
  rasterize = FALSE,
  colorbar_height = 1.6,
  colorbar_width = 0.05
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

  Alpha transparency. Default `0.4` (matches
  [`plot_scatter()`](https://zhengh42.github.io/expresso/reference/plot_scatter.md)).

- label:

  Logical; label cluster centroids. Default `FALSE`.

- label_size:

  Label text size. Default `4`.

- label_fontface:

  Font face for centroid labels. Default `"plain"` (matches
  [`plot_scatter()`](https://zhengh42.github.io/expresso/reference/plot_scatter.md)).

- repel:

  Use [ggrepel](https://ggrepel.slowkow.com/reference/ggrepel.html) to
  keep centroid labels from overlapping. Default `TRUE`.

- title:

  Plot title. Default `NULL`.

- legend_title:

  Legend title. Default `color_by`.

- rasterize:

  Logical; rasterize the point layer (requires `ggrastr`). Useful for
  large datasets. Default `FALSE`.

- colorbar_height, colorbar_width:

  Size of the continuous colour bar. A bare number is read as cm; a
  [`grid::unit()`](https://rdrr.io/r/grid/unit.html) is used as given.
  Passed through to
  [`plot_scatter()`](https://zhengh42.github.io/expresso/reference/plot_scatter.md);
  only used when `color_by` is numeric. Defaults `1.6` and `0.05` (cm),
  matching
  [`plot_scatter()`](https://zhengh42.github.io/expresso/reference/plot_scatter.md).
  Set either to `NULL` to leave that dimension to the theme.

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
