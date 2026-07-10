# Meta-analysis of Cox proportional hazards results across datasets

Pools hazard ratios across a set of datasets (e.g. cancer types,
cohorts, or studies) using inverse-variance weighting on the log-HR
scale. Supports both fixed-effect and DerSimonian-Laird random-effects
models. The primary input is the named list produced by running
[`gene_cox()`](https://zhengh42.github.io/expresso/reference/gene_cox.md)
separately on each dataset. A common application is pan-cancer pooling,
where each element is one tumour type.

## Usage

``` r
meta_cox(
  cox_list,
  method = c("random", "fixed"),
  conf.level = 0.95,
  cox_conf.level = 0.95
)
```

## Arguments

- cox_list:

  Named list of Cox results, one element per dataset (e.g. cancer type,
  cohort, or study). Each element is the list returned by
  [`gene_cox()`](https://zhengh42.github.io/expresso/reference/gene_cox.md)
  (i.e. has a `$summary` data frame with columns `gene`, `hr`, `hr_lo`,
  `hr_hi`, `p_value`). The list names label the datasets in the output.

- method:

  Pooling method: `"random"` (DerSimonian-Laird, default) or `"fixed"`
  (inverse-variance).

- conf.level:

  Confidence level for the pooled HR interval. Default `0.95`.

- cox_conf.level:

  Confidence level that was used when calling
  [`gene_cox()`](https://zhengh42.github.io/expresso/reference/gene_cox.md)
  to produce `hr_lo`/`hr_hi`. Must match or SE recovery will be
  incorrect. Default `0.95`.

## Value

A list with two elements:

- `summary`:

  Data frame with one row per gene/gene-set, ordered by `pooled_p`.
  Columns: `gene_set`, `k` (datasets contributing), `pooled_hr`,
  `pooled_hr_lo`, `pooled_hr_hi`, `pooled_p`, `Q`, `Q_pvalue`, `I2`,
  `tau2`, `FDR`.

- `per_dataset`:

  Data frame with one row per dataset × gene-set: `dataset`, `gene_set`,
  `hr`, `hr_lo`, `hr_hi`, `p_value`, `log_hr`, `se_loghr`. `dataset` is
  taken from the names of `cox_list`.
