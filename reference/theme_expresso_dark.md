# Dark expresso theme for presentations

A dark-background variant useful for UMAP/tSNE scatter plots and slides.
Inherits the same sizing defaults as
[`theme_expresso()`](https://zhengh42.github.io/expresso/reference/theme_expresso.md).

## Usage

``` r
theme_expresso_dark(
  text_size = EXPRESSO_TEXT_SIZE,
  axis_text_size = EXPRESSO_AXIS_TEXT_SIZE,
  legend_text_size = EXPRESSO_LEGEND_TEXT_SIZE,
  line_size = EXPRESSO_LINE_SIZE,
  show_axis = TRUE,
  grid = c("none", "both", "x", "y"),
  legend_title = FALSE,
  legend_position = "right",
  legend_key_width = 0.1,
  legend_key_height = 0.2,
  legend_justification = c(0, 0.5),
  legend_key_spacing_x = 0.1,
  legend_key_spacing_y = 0.1,
  facet_label_face = "plain",
  show_facet_label = TRUE,
  plot_margin = ggplot2::margin(0.05, 0.05, 0.05, 0.05, "line"),
  bg_color = "#1a1a2e"
)
```

## Arguments

- text_size:

  Base text size in pt. Default `10`.

- axis_text_size:

  Axis tick label size in pt. Default `8`.

- legend_text_size:

  Legend text size in pt. Default `10`.

- line_size:

  Line width for axis lines and ticks. Default `0.1`.

- show_axis:

  Logical; draw axis lines, ticks, text, and titles. Default `TRUE`. Set
  `FALSE` to blank them (e.g. for embeddings).

- grid:

  Which major gridlines to draw: `"both"` (default), `"x"`, `"y"`, or
  `"none"`.

- legend_title:

  Logical; show the legend title. Default `FALSE`.

- legend_position:

  Legend position. Default `"right"`.

- legend_key_width, legend_key_height:

  Legend key width/height in `"line"` units. Defaults `0.1` / `0.2`.

- legend_justification:

  Legend anchor point. Default `c(0, 0.5)`.

- legend_key_spacing_x, legend_key_spacing_y:

  Spacing between legend keys in `"line"` units. Default `0.1` each.

- facet_label_face:

  Font face for facet strip labels. Default `"plain"`.

- show_facet_label:

  Logical; show facet strip labels. Default `TRUE`.

- plot_margin:

  Plot margin, a
  [`ggplot2::margin()`](https://ggplot2.tidyverse.org/reference/element.html)
  object. Default a `0.05` line margin on all sides.

- bg_color:

  Panel and plot background color. Default `"#1a1a2e"`.

## Value

A [`ggplot2::theme`](https://ggplot2.tidyverse.org/reference/theme.html)
object.

## Examples

``` r
library(ggplot2)
ggplot(mtcars, aes(wt, mpg, colour = factor(cyl))) +
  geom_point() +
  theme_expresso_dark()
```
