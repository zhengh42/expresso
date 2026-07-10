# Retrieve an expresso color palette

Returns a character vector of hex color codes for the requested palette.

## Usage

``` r
expresso_colors(
  palette = c("categorical", "discrete_50", "diverging_bwr", "sequential_blue",
    "sequential_red", "ylgnbu"),
  n = NULL,
  reverse = FALSE
)
```

## Arguments

- palette:

  Name of the palette. One of `"categorical"`, `"discrete_50"`,
  `"diverging_bwr"`, `"sequential_blue"`, `"sequential_red"`,
  `"ylgnbu"`. Default `"categorical"`.

  `"discrete_50"` is a 50-color palette ordered from most to least
  distinct, so plots using `n < 50` always receive the most
  distinguishable subset.

  `"diverging_bwr"` is a 13-color blue-white-red palette (blue =
  negative, white = zero, red = positive), suitable for z-scores and
  enrichment scores.

- n:

  Number of colors to return. Default `NULL` returns the full palette.
  Continuous palettes (`"diverging_bwr"`, `"sequential_blue"`,
  `"sequential_red"`, `"ylgnbu"`) are always interpolated across the
  whole palette, so the gradient (and, for `"diverging_bwr"`, its
  symmetry) is preserved for any `n`. Categorical palettes
  (`"categorical"`, `"discrete_50"`) return the leading `n` colors when
  `n` is below the palette length (they are ordered most- to
  least-distinct), and are interpolated only when `n` exceeds it.

- reverse:

  Logical; reverse the palette order. Default `FALSE`.

## Value

A character vector of `n` hex color codes.

## Examples

``` r
expresso_colors("categorical", n = 8)
#> [1] "#F8D626" "#214DC8" "#B0A4E3" "#8CC269" "#DC3023" "#FFA631" "#73DAFF"
#> [8] "#EEA2A4"
expresso_colors("discrete_50", n = 20)
#>  [1] "#E41A1C" "#377EB8" "#4DAF4A" "#FF7F00" "#984EA3" "#A65628" "#F781BF"
#>  [8] "#FFFF33" "#999999" "#1B9E77" "#D95F02" "#7570B3" "#E7298A" "#66A61E"
#> [15] "#E6AB02" "#A6761D" "#666666" "#08519C" "#006D2C" "#00CED1"
expresso_colors("diverging_bwr", n = 13)
#>  [1] "#08306B" "#08519C" "#2171B5" "#4292C6" "#6BAED6" "#C6DBEF" "#FFFFFF"
#>  [8] "#FCBBA1" "#FC9272" "#FB6A4A" "#EF3B2C" "#CB181D" "#67000D"
```
