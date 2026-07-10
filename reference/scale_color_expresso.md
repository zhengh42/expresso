# Discrete color scale using expresso categorical palette

A `ggplot2` color scale for discrete variables (cell types, conditions,
cluster labels).

## Usage

``` r
scale_color_expresso(palette = "categorical", reverse = FALSE, ...)

scale_colour_expresso(palette = "categorical", reverse = FALSE, ...)
```

## Arguments

- palette:

  Palette name passed to
  [`expresso_colors()`](https://zhengh42.github.io/expresso/reference/expresso_colors.md).
  Default `"categorical"`.

- reverse:

  Logical; reverse the palette. Default `FALSE`.

- ...:

  Additional arguments passed to
  [`ggplot2::discrete_scale()`](https://ggplot2.tidyverse.org/reference/discrete_scale.html).

## Value

A `ggplot2` scale object.

## Examples

``` r
library(ggplot2)
ggplot(mtcars, aes(wt, mpg, colour = factor(cyl))) +
  geom_point() +
  scale_color_expresso()
```
