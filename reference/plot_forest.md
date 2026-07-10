# Forest plot for meta-analysis effect sizes

Draws a forest plot from a data frame produced by
[`as_forest_data()`](https://zhengh42.github.io/expresso/reference/as_forest_data.md),
showing per-study confidence intervals and a pooled summary diamond.
Supports both binary outcomes (Hedges' g) and continuous outcomes
(Fisher's z or back-transformed r), depending on how
[`as_forest_data()`](https://zhengh42.github.io/expresso/reference/as_forest_data.md)
was called.

## Usage

``` r
plot_forest(
  datadf,
  boxsize = 1,
  color = "grey",
  plottitle = NULL,
  xlab = NULL,
  labex = NULL,
  textsize = 8,
  summaryy = c(0, -0.4, 0, 0.4),
  by_rowname = TRUE,
  facet = TRUE,
  facet_font = "plain",
  theme = NULL
)
```

## Arguments

- datadf:

  A data frame produced by
  [`as_forest_data()`](https://zhengh42.github.io/expresso/reference/as_forest_data.md),
  containing columns `estimate`, `lower`, `upper`, `samplesize`,
  `index`, `rowname`, `gene`, and `label`. The `lower` and `upper`
  columns must be pre-computed.

- boxsize:

  Numeric. Multiplier for study square width. Width is scaled so that
  `boxsize = 1` makes the largest square span 5 % of the CI range.
  Default `1`.

- color:

  Color for study squares, error bars, and summary diamond. Default
  `"grey"`.

- plottitle:

  Character. Plot title. Default `NULL`.

- xlab:

  Character. x-axis label. Defaults to the `"xlab"` attribute set by
  [`as_forest_data()`](https://zhengh42.github.io/expresso/reference/as_forest_data.md)
  (`"effect size"` for binary, `"correlation"` for continuous), falling
  back to `"effect size"` if not present. Supply a string to override.

- labex:

  Numeric. x-position for the summary label. `NULL` (default) anchors
  the label to the left edge of the panel.

- textsize:

  Numeric. Base font size for axis and strip text. Default `8`.

- summaryy:

  Numeric vector of length 4. y-coordinates of the summary diamond
  vertices (left, bottom, right, top). Default `c(0, -0.4, 0, 0.4)`.

- by_rowname:

  Logical. If `TRUE` (default), the summary row is identified by
  `rowname == "summary"`; if not found, all rows are treated as
  individual studies and no summary diamond is drawn. If `FALSE`, the
  last row is always treated as the summary.

- facet:

  Logical. If `TRUE` (default), wrap panels by gene using `facet_wrap`.
  Set to `FALSE` to suppress the facet strip entirely.

- facet_font:

  Font face for facet strip labels. One of `"plain"` (default),
  `"bold"`, `"italic"`, or `"bold.italic"`.

- theme:

  Optional
  [`ggplot2::theme()`](https://ggplot2.tidyverse.org/reference/theme.html)
  object layered on top of the built-in theme to override specific
  styling.

## Value

A
[`ggplot2::ggplot()`](https://ggplot2.tidyverse.org/reference/ggplot.html)
object.

## Details

CIs must be pre-computed by
[`as_forest_data()`](https://zhengh42.github.io/expresso/reference/as_forest_data.md)
before calling this function; `plot_forest()` does not compute CIs
itself. This ensures that continuous outcomes are correctly handled on
the Fisher's z scale before display.
