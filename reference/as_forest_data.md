# Reshape meta_analysis() output for plot_forest()

Converts the list returned by
[`meta_analysis()`](https://zhengh42.github.io/expresso/reference/meta_analysis.md)
into the long data frame expected by
[`plot_forest()`](https://zhengh42.github.io/expresso/reference/plot_forest.md),
with one row per study plus a summary row. Confidence intervals are
computed here (not in
[`plot_forest()`](https://zhengh42.github.io/expresso/reference/plot_forest.md))
so that continuous outcomes can be correctly back-transformed from
Fisher's z to r.

## Usage

``` r
as_forest_data(
  meta_out,
  gene = NULL,
  rowname_style = c("n1n0", "n", "name", "none"),
  outcome_type = c("binary", "continuous"),
  conf.level = 0.95,
  backtransform = NULL
)
```

## Arguments

- meta_out:

  List returned by
  [`meta_analysis()`](https://zhengh42.github.io/expresso/reference/meta_analysis.md).

- gene:

  Character. Gene (or feature) name to extract. If `NULL` and only one
  gene is present, it is selected automatically.

- rowname_style:

  How to label per-study rows on the y-axis: `"n1n0"` (default) —
  `"Dataset (N1 = x, N0 = y)"` (binary only); `"n"` —
  `"Dataset (N = x)"`; `"name"` — dataset name only; `"none"` — blank
  labels.

- outcome_type:

  `"binary"` (Hedges' g, default) or `"continuous"` (Fisher's z /
  Spearman r). Auto-detected from the presence of `pooled_r` in the
  summary.

- conf.level:

  Confidence level for the per-study and summary CIs. Default `0.95`.
  CIs are computed on the native effect-size scale (Fisher's z for
  continuous) and optionally back-transformed via `backtransform`.

- backtransform:

  Logical. If `TRUE`, Fisher's z effect sizes and CI bounds are
  back-transformed to Pearson r via
  [`tanh()`](https://rdrr.io/r/base/Hyperbolic.html) before returning.
  Defaults to `TRUE` for continuous outcomes and `FALSE` for binary.

## Value

A data frame with columns `estimate`, `lower`, `upper`, `samplesize`,
`pval`, `rowname`, `index`, `gene`, `label` suitable for
[`plot_forest()`](https://zhengh42.github.io/expresso/reference/plot_forest.md).
For continuous outcomes with `backtransform = TRUE`, `estimate`,
`lower`, and `upper` are on the r scale; otherwise they are Fisher's z
values.
