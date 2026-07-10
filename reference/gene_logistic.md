# Per-gene logistic regression against a binary outcome

Fits a logistic regression of a binary outcome on each gene (or gene-set
score) with optional adjustment covariates, returning the odds ratio and
both Wald and likelihood-ratio-test p-values. This is the logistic
analogue of
[`gene_cox()`](https://zhengh42.github.io/expresso/reference/gene_cox.md);
its output feeds
[`meta_logistic()`](https://zhengh42.github.io/expresso/reference/meta_logistic.md)
for cross-dataset pooling.

## Usage

``` r
gene_logistic(
  expr_matrix,
  meta_df,
  event_col,
  covariates = NULL,
  test = c("wald", "lrt"),
  conf.level = 0.95
)
```

## Arguments

- expr_matrix:

  Numeric matrix with genes (or gene-set scores) in rows and samples in
  columns. Row names are the feature identifiers; column names must
  match `rownames(meta_df)`.

- meta_df:

  Data frame of sample metadata; row names identify samples. Must
  contain `event_col` and any `covariates`.

- event_col:

  Name of the binary outcome column in `meta_df`. Values must be `0`/`1`
  or logical (coerced to integer; `1`/`TRUE` = event).

- covariates:

  Character vector of adjustment covariate columns in `meta_df`. Default
  `NULL` (unadjusted).

- test:

  P-value reported in the `p_value` column: `"wald"` (default) or
  `"lrt"` (likelihood-ratio test of the gene term). Both are always
  computed and returned (`p_wald`, `p_lrt`).

- conf.level:

  Confidence level for the odds-ratio interval. Default `0.95`.

## Value

A list with two elements:

- `summary`:

  Data frame, one row per gene: `gene`, `or`, `or_lo`, `or_hi`,
  `log_or`, `se` (SE of `log_or`), `p_wald`, `p_lrt`, `p_value` (the
  selected test), `delta_aic` (AIC of covariate-only model minus full
  model; higher favours the gene), `n`, `n_events`.

- `per_covariate`:

  Data frame of covariate odds ratios per gene (`gene`, `covariate`,
  `or`, `or_lo`, `or_hi`, `p_value`), or `NULL` when no covariates are
  supplied.
