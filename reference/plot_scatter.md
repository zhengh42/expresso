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
  label = NULL,
  label_df = data.frame(),
  label_size = 2,
  label_fontface = "plain",
  repel = FALSE,
  add_cor = FALSE,
  legend_ncol = 1,
  legend_point_size = 2,
  facet_nrow = 1,
  facet_dir = "h",
  facet_scales = "free",
  rasterize = TRUE,
  show_axis = TRUE,
  grid = c("both", "x", "y", "none"),
  show_facet_label = TRUE,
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
  named vector whose names match factor levels. Defaults to the expresso
  `diverging_bwr` palette (see
  [`expresso_colors()`](https://zhengh42.github.io/expresso/reference/expresso_colors.md))
  when continuous.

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

  Column name whose values are drawn as labels on each point. `NULL`
  omits labels.

- label_df:

  Data frame with columns `x`, `y`, `labeltext` for manual label
  placement.

- label_size:

  Label text size. Default `2`.

- label_fontface:

  Font face for labels. Default `"plain"`.

- repel:

  Use [ggrepel](https://ggrepel.slowkow.com/reference/ggrepel.html) to
  avoid label overlaps. Default `FALSE`.

- add_cor:

  Overlay Spearman correlation via
  [`ggpubr::stat_cor()`](https://rpkgs.datanovia.com/ggpubr/reference/stat_cor.html).
  Default `FALSE`.

- legend_ncol:

  Number of columns in discrete legend. Default `1`.

- legend_point_size:

  Override point size in discrete legend. Default `2`.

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

- xlab:

  X-axis label. Default `""`.

- ylab:

  Y-axis label. Default `""`.

- title:

  Plot title. Default `""`.

## Value

A `ggplot` object.
