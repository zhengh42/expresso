# Box plot of cell type proportions by group

Plots per-sample proportions as overlaid boxplots and quasirandom
points, faceted by cell type / cluster. Requires the `ggbeeswarm`
package. Optionally overlays pairwise Wilcoxon p-values via
[`ggpubr::stat_compare_means()`](https://rpkgs.datanovia.com/ggpubr/reference/stat_compare_means.html).

## Usage

``` r
plot_proportion_box(
  df,
  group_col,
  cluster_col,
  value_col = "value",
  colors = NULL,
  batch_col = NULL,
  shapes = NULL,
  comparisons = NULL,
  facet_nrow = 3,
  point_size = 0.2,
  point_alpha = 0.5,
  ylab = "proportion"
)
```

## Arguments

- df:

  A data frame or data.table in long format with per-sample proportions,
  typically the result of melting
  [`cell_proportions()`](https://zhengh42.github.io/expresso/reference/cell_proportions.md)
  output.

- group_col:

  Character. Column for groups or conditions (x-axis).

- cluster_col:

  Character. Column for cell types or clusters (facet).

- value_col:

  Character. Column for proportion values. Default `"value"`.

- colors:

  Named character vector of colors per group. Default `NULL`.

- batch_col:

  Character. Column mapping points to batches or studies, used to set
  point shapes. Default `NULL`.

- shapes:

  Named integer vector of shapes per level of `batch_col`. Default
  `NULL`.

- comparisons:

  A list of length-2 character vectors for pairwise Wilcoxon tests via
  [`ggpubr::stat_compare_means()`](https://rpkgs.datanovia.com/ggpubr/reference/stat_compare_means.html).
  Default `NULL`.

- facet_nrow:

  Integer. Number of rows in the facet grid. Default `3`.

- point_size:

  Numeric. Point size. Default `0.2`.

- point_alpha:

  Numeric. Point transparency. Default `0.5`.

- ylab:

  Character. Y-axis label. Default `"proportion"`.

## Value

A
[`ggplot2::ggplot()`](https://ggplot2.tidyverse.org/reference/ggplot.html)
object.

## Examples

``` r
df <- data.frame(
  condition = rep(c("A", "B"), each = 50),
  celltype  = rep(c("T cell", "B cell"), 50),
  value     = runif(100)
)
plot_proportion_box(df, group_col = "condition", cluster_col = "celltype")
```
