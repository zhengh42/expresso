# Alluvial plot of cluster assignments across resolutions

Draws an alluvial (Sankey-like) diagram showing how cells flow between
cluster assignments across multiple columns (e.g. clustering
resolutions). Strata are colored by numeric cluster index using a parula
gradient.

## Usage

``` r
plot_alluvial(
  labels_df,
  cols,
  top_n_flows = 5000,
  min_count = 50,
  stratum_width = 1/3,
  stratum_linewidth = 0.25
)
```

## Arguments

- labels_df:

  A data frame (or data.table) with one row per cell. Must contain all
  columns named in `cols`.

- cols:

  Character vector of column names to display as alluvial axes, in
  left-to-right order.

- top_n_flows:

  Integer. Maximum number of flows (unique combinations) to retain,
  keeping the most frequent. Default `5000`.

- min_count:

  Integer. Minimum cell count for a flow to be included. Default `50`.

- stratum_width:

  Numeric. Width of each stratum bar as a fraction of the axis spacing.
  Default `1/3`.

- stratum_linewidth:

  Numeric. Border line width of each stratum bar. Default `0.25`.

## Value

A
[`ggplot2::ggplot()`](https://ggplot2.tidyverse.org/reference/ggplot.html)
object.
