# Dot plot of marker gene expression across clusters

For each gene and group combination, plots a dot whose size encodes the
fraction of cells expressing the gene and whose fill encodes scaled mean
expression (z-score, optionally clamped). Genes and groups can be
automatically ordered by hierarchical clustering of the expression
matrix.

## Usage

``` r
plot_dotplot(
  object,
  features,
  group_by,
  assay = "RNA",
  slot = "data",
  scale = TRUE,
  max_scale = 1,
  min_pct = 0,
  dot_scale = 2,
  dot_stroke = 0.3,
  cluster_features = TRUE,
  cluster_groups = TRUE,
  colors = NULL,
  feature_fontface = "italic",
  col_fontsize = 8,
  row_fontsize = 8,
  legend_textsize = 8,
  show_axis = TRUE,
  grid = c("none", "both", "x", "y"),
  feature_side = "bottom",
  colorbar_height = 3,
  colorbar_title = NULL,
  title = NULL
)
```

## Arguments

- object:

  A `Seurat` object or a data frame with one column per feature plus a
  `group_by` column (cells in rows).

- features:

  Character vector of genes to plot (x-axis).

- group_by:

  Column in Seurat metadata (or data frame) to group by (y-axis).

- assay:

  Seurat assay. Default `"RNA"`.

- slot:

  Seurat slot. Default `"data"`.

- scale:

  Logical; z-score scale average expression per gene across groups.
  Default `TRUE`.

- max_scale:

  Z-score clamp: values beyond `+/-max_scale` are clipped. Only used
  when `scale = TRUE`. Default `1`.

- min_pct:

  Minimum fraction of cells expressing the gene to show a dot. Default
  `0`.

- dot_scale:

  Maximum dot radius. Default `2`.

- dot_stroke:

  Outline width of each dot. Default `0.3`.

- cluster_features:

  Logical; order genes by hierarchical clustering. Default `TRUE`.

- cluster_groups:

  Logical; order groups by hierarchical clustering. Default `TRUE`.

- colors:

  Character vector of colors for the fill gradient. Defaults to the
  expresso `diverging_bwr2` palette (see
  [`expresso_colors()`](https://zhengh42.github.io/expresso/reference/expresso_colors.md)).

- feature_fontface:

  Font face for feature (x-axis) labels. Default `"italic"`.

- col_fontsize:

  Font size for column (feature) labels on the x-axis. Default `8`.

- row_fontsize:

  Font size for row (group) labels on the y-axis. Default `8`.

- legend_textsize:

  Font size for legend text. Default `8`.

- show_axis:

  Logical; show axis lines and ticks. Default `TRUE`.

- grid:

  Which major gridlines to draw: `"none"` (default), `"both"`, `"x"`, or
  `"y"`.

- feature_side:

  Which side to place feature labels: `"bottom"` (default) or `"top"`.
  `hjust`/`vjust` are adjusted automatically.

- colorbar_height:

  Height of the color bar. A bare number is read as `"line"` units
  (default `3`, i.e. ~1.5 cm on a 12 pt device); a
  [`grid::unit()`](https://rdrr.io/r/grid/unit.html) is used as given.
  `"line"` scales with the device pointsize rather than the theme font
  size, so pass an absolute unit (e.g. `grid::unit(1.5, "cm")`) for
  device-independent figures.

- colorbar_title:

  Title shown to the left of the color bar. Default `NULL` (no title).

- title:

  Plot title. Default `NULL`.

## Value

A `ggplot2` plot object.

## Examples

``` r
if (FALSE) { # \dontrun{
markers <- c("CD3D", "CD8A", "CD4", "FOXP3", "CD19", "MS4A1")
plot_dotplot(seurat_obj, features = markers, group_by = "cell_type")
} # }
```
