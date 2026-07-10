# Blank expresso theme with no axes, grid, or border

Equivalent to `mythemenull`: a
[`theme_bw()`](https://ggplot2.tidyverse.org/reference/ggtheme.html)
base stripped of all axes, ticks, and gridlines. Use for UMAP, t-SNE,
and spatial plots where coordinate axes are not meaningful.

## Usage

``` r
theme_expresso_void(
  text_size = EXPRESSO_TEXT_SIZE,
  text_color = EXPRESSO_TEXT_COLOR,
  legend_position = "right"
)
```

## Arguments

- text_size:

  Base text size in pt. Default `10`.

- text_color:

  Color for all text and axis lines. Default `"#252525"`.

- legend_position:

  Legend position. Default `"right"`.

## Value

A [`ggplot2::theme`](https://ggplot2.tidyverse.org/reference/theme.html)
object.

## Examples

``` r
library(ggplot2)
ggplot(mtcars, aes(wt, mpg, colour = factor(cyl))) +
  geom_point() +
  theme_expresso_void()
```
