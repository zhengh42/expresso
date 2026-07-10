# Discrete fill scale using expresso categorical palette

Discrete fill scale using expresso categorical palette

## Usage

``` r
scale_fill_expresso(palette = "categorical", reverse = FALSE, ...)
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
ggplot(mtcars, aes(factor(cyl), fill = factor(cyl))) +
  geom_bar() +
  scale_fill_expresso()
```
