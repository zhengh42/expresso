# Continuous color scale for expression data

A continuous `ggplot2` color scale using an expresso palette. Suitable
for gene expression intensity on embeddings or heatmaps.

## Usage

``` r
scale_color_expression(palette = "sequential_blue", reverse = FALSE, ...)

scale_colour_expression(palette = "sequential_blue", reverse = FALSE, ...)

scale_fill_expression(palette = "sequential_blue", reverse = FALSE, ...)
```

## Arguments

- palette:

  Palette name. Default `"sequential_blue"`. Use `"diverging_bwr2"` for
  fold-change data centered at zero.

- reverse:

  Logical; reverse the palette. Default `FALSE`.

- ...:

  Additional arguments passed to
  [`ggplot2::scale_color_gradientn()`](https://ggplot2.tidyverse.org/reference/scale_gradient.html).

## Value

A `ggplot2` scale object.

## Examples

``` r
library(ggplot2)
ggplot(mtcars, aes(wt, mpg, colour = mpg)) +
  geom_point() +
  scale_color_expression()
```
