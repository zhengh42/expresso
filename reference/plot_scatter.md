# Scatter plot with rasterized points

A general-purpose scatter plot using
[`ggrastr::geom_point_rast()`](https://rdrr.io/pkg/ggrastr/man/geom_point_rast.html)
for rasterized rendering, suitable for large single-cell datasets.
Supports continuous and discrete colour mappings, optional faceting,
point labels, and Spearman correlation annotation.

## Usage

``` r
plot_scatter(
  df,
  x,
  y,
  color_by = NULL,
  facet_by = NULL,
  color_type = c("continuous", "discrete"),
  colors = NULL,
  na_color = "grey87",
  quantile_lower = 0.01,
  quantile_upper = 0.99,
  shuffle = TRUE,
  seed = 42,
  point_size = 0.5,
  point_alpha = 0.4,
  raster_dpi = 100,
  label = FALSE,
  label_df = data.frame(),
  label_size = 2,
  label_fontface = "plain",
  label_alpha = 0.8,
  repel = FALSE,
  add_cor = FALSE,
  cor_size = 3,
  legend_ncol = 1,
  legend_point_size = 2,
  colorbar_height = 1.6,
  colorbar_width = 0.05,
  facet_nrow = 1,
  facet_dir = "h",
  facet_scales = "free",
  rasterize = TRUE,
  show_axis = TRUE,
  grid = c("both", "x", "y", "none"),
  show_facet_label = TRUE,
  axis_labels = FALSE,
  xlab = "",
  ylab = "",
  title = ""
)
```

## Arguments

- df:

  Data frame with one row per observation.

- x:

  Column name for the x-axis.

- y:

  Column name for the y-axis.

- color_by:

  Column name mapped to point colour. `NULL` omits colour mapping.

- facet_by:

  Column name for
  [`ggplot2::facet_wrap()`](https://ggplot2.tidyverse.org/reference/facet_wrap.html).
  `NULL` (default) produces a single panel.

- color_type:

  `"continuous"` (default) or `"discrete"`.

- colors:

  Colour vector. For continuous: a gradient palette. For discrete: a
  named vector whose names match factor levels. When `NULL` (default),
  continuous colouring uses a light-grey-to-red gradient
  (`c("grey88", expresso_colors("sequential_red"))`) and discrete
  colouring uses the `categorical` palette (one colour per level; see
  [`expresso_colors()`](https://zhengh42.github.io/expresso/reference/expresso_colors.md)).

- na_color:

  Colour for `NA` values in discrete mapping. Default `"grey87"`.

- quantile_lower, quantile_upper:

  Quantile bounds for clamping continuous colour values. Defaults `0.01`
  / `0.99`.

- shuffle:

  Randomly shuffle rows before plotting to avoid overplotting bias.
  Default `TRUE`.

- seed:

  Random seed for shuffling. Default `42`.

- point_size:

  Point size. Default `0.5`.

- point_alpha:

  Point alpha transparency. Default `0.4`.

- raster_dpi:

  DPI for rasterized points. Default `100`.

- label:

  Logical; draw labels on the plot. When `label_df` is supplied those
  points are labelled; otherwise one cluster-centroid label per discrete
  `color_by` group is placed at that group's median position. Requires a
  discrete `color_by` for the auto-generated labels. Default `FALSE`.

- label_df:

  Data frame with columns `x`, `y`, `labeltext` for manual label
  placement (drawn when `label = TRUE`).

- label_size:

  Label text size. Default `2`.

- label_fontface:

  Font face for all labels (both `label_df` and the auto-generated
  cluster-centroid labels). Default `"plain"`.

- label_alpha:

  Opacity of the label text. Default `0.8`.

- repel:

  Use [ggrepel](https://ggrepel.slowkow.com/reference/ggrepel.html) to
  avoid label overlaps. Default `FALSE`.

- add_cor:

  Overlay Spearman correlation via
  [`ggpubr::stat_cor()`](https://rpkgs.datanovia.com/ggpubr/reference/stat_cor.html).
  Default `FALSE`.

- cor_size:

  Text size for the `add_cor` correlation annotation. Default `3`.

- legend_ncol:

  Number of columns in discrete legend. Default `1`.

- legend_point_size:

  Override point size in discrete legend. Default `2`.

- colorbar_height, colorbar_width:

  Size of the continuous colour bar. A bare number is read as **cm**; a
  [`grid::unit()`](https://rdrr.io/r/grid/unit.html) is used as given.
  Defaults `1.6` and `0.05` (cm). Set either to `NULL` to leave that
  dimension to the theme's `legend.key.height`/`legend.key.width`
  instead. Only used when `color_type = "continuous"`; a scale-level
  guide overrides `legend.key.height`/`legend.key.width` from
  [`theme_expresso()`](https://zhengh42.github.io/expresso/reference/theme_expresso.md),
  so set the bar size here rather than in the theme. Note
  [`plot_dotplot()`](https://zhengh42.github.io/expresso/reference/plot_dotplot.md)
  reads a bare `colorbar_height` as `"line"` units instead; pass an
  explicit unit when you need the two to match. `"line"` resolves
  against the device pointsize, not the theme font size, so prefer
  absolute units for figures that must render identically across
  devices.

- facet_nrow:

  Number of rows in `facet_wrap`. Default `1`.

- facet_dir:

  Direction for `facet_wrap`: `"h"` (default) or `"v"`.

- facet_scales:

  Scales argument for `facet_wrap`. Default `"free"`.

- rasterize:

  Logical; rasterize the point layer via
  [`ggrastr::geom_point_rast()`](https://rdrr.io/pkg/ggrastr/man/geom_point_rast.html)
  (requires `ggrastr`). Default `TRUE`.

- show_axis:

  Show axis lines, ticks, text, and title. Default `TRUE`. Passed
  through to
  [`theme_expresso()`](https://zhengh42.github.io/expresso/reference/theme_expresso.md).

- grid:

  Which major gridlines to draw: `"both"` (default), `"x"`, `"y"`, or
  `"none"`. Passed through to
  [`theme_expresso()`](https://zhengh42.github.io/expresso/reference/theme_expresso.md).

- show_facet_label:

  Show facet strip labels. Default `TRUE`. Passed through to
  [`theme_expresso()`](https://zhengh42.github.io/expresso/reference/theme_expresso.md).

- axis_labels:

  Logical; draw the x/y axis titles (`xlab`/`ylab`). Default `FALSE` —
  embeddings and most scatters read better without them. Requires
  `show_axis = TRUE`; when `show_axis = FALSE` the axis title element is
  blanked and the titles are hidden regardless of this setting.

- xlab:

  X-axis label. Shown only when `axis_labels = TRUE`; the default `""`
  then falls back to the `x` column name.

- ylab:

  Y-axis label. Shown only when `axis_labels = TRUE`; the default `""`
  then falls back to the `y` column name.

- title:

  Plot title. Default `""`.

## Value

A `ggplot` object.
