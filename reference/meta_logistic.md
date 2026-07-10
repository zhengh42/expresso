# Meta-analysis of logistic regression results across datasets

Pools odds ratios across a set of datasets (e.g. cohorts or studies)
using inverse-variance weighting on the log-OR scale. Supports both
fixed-effect and DerSimonian-Laird random-effects models. This is the
logistic analogue of
[`meta_cox()`](https://zhengh42.github.io/expresso/reference/meta_cox.md);
the primary input is the named list produced by running
[`gene_logistic()`](https://zhengh42.github.io/expresso/reference/gene_logistic.md)
separately on each dataset.

## Usage

``` r
meta_logistic(logistic_list, method = c("random", "fixed"), conf.level = 0.95)
```

## Arguments

- logistic_list:

  Named list of logistic results, one element per dataset. Each element
  is the list returned by
  [`gene_logistic()`](https://zhengh42.github.io/expresso/reference/gene_logistic.md)
  (i.e. has a `$summary` data frame with columns `gene`, `log_or`,
  `se`). The list names label the datasets in the output.

- method:

  Pooling method: `"random"` (DerSimonian-Laird, default) or `"fixed"`
  (inverse-variance).

- conf.level:

  Confidence level for the pooled OR interval. Default `0.95`.

## Value

A list with two elements:

- `summary`:

  Data frame with one row per gene/gene-set, ordered by `pooled_p`.
  Columns: `gene_set`, `k` (datasets contributing), `pooled_or`,
  `pooled_or_lo`, `pooled_or_hi`, `pooled_p`, `Q`, `Q_pvalue`, `I2`,
  `tau2`, `FDR`.

- `per_dataset`:

  Data frame with one row per dataset × gene-set: `dataset`, `gene_set`,
  `or`, `or_lo`, `or_hi`, `p_value`, `log_or`, `se`. `dataset` is taken
  from the names of `logistic_list`.
