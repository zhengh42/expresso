# Stacked bar chart of cell type proportions

Plots a stacked horizontal bar chart of cell type proportions, either
aggregated by group (mean across samples) or per sample.

## Usage

``` r
plot_proportion_bar(
  df,
  group_col,
  cluster_col,
  value_col = "value",
  colors = NULL,
  by = c("group", "sample"),
  sample_col = NULL,
  agg_fun = mean
)
```

## Arguments

- df:

  A data frame or data.table in long format, typically the result of
  melting
  [`cell_proportions()`](https://zhengh42.github.io/expresso/reference/cell_proportions.md)
  output. Must contain `group_col`, `cluster_col`, and `value_col`.

- group_col:

  Character. Column for groups or conditions (x-axis when
  `by = "group"`).

- cluster_col:

  Character. Column for cell types or clusters (fill).

- value_col:

  Character. Column for proportion values. Default `"value"`.

- colors:

  Named character vector of fill colors per cluster. Default `NULL`
  (uses ggplot2 default).

- by:

  One of `"group"` (aggregate mean per group) or `"sample"` (one bar per
  sample). Default `"group"`.

- sample_col:

  Character. Column for sample IDs. Required when `by = "sample"`.
  Default `NULL`.

- agg_fun:

  Function used to aggregate proportions when `by = "group"`. Default
  [mean](https://rdrr.io/r/base/mean.html).

## Value

A
[`ggplot2::ggplot()`](https://ggplot2.tidyverse.org/reference/ggplot.html)
object.

## Examples

``` r
df <- data.frame(
  condition = rep(c("A", "B"), each = 30),
  celltype  = rep(c("T cell", "B cell", "NK"), 20),
  value     = runif(60)
)
plot_proportion_bar(df, group_col = "condition", cluster_col = "celltype")
```
