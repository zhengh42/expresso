# Cox proportional hazards regression for each gene

Fits a Cox model for every row (gene) of an expression matrix against a
survival outcome. Supports optional covariates for multivariable
adjustment.

## Usage

``` r
gene_cox(
  expr_matrix,
  meta_df,
  time_col,
  event_col,
  covariates = NULL,
  time_cutoff = NULL,
  time_unit = c("days", "months", "years"),
  test = c("wald", "lrt"),
  conf.level = 0.95
)
```

## Arguments

- expr_matrix:

  Numeric matrix of expression values, genes × samples. Column names
  must match row names of `meta_df`.

- meta_df:

  Data frame of sample metadata. Row names must be sample IDs matching
  column names of `expr_matrix`.

- time_col:

  Character. Column in `meta_df` containing follow-up time (numeric,
  non-negative).

- event_col:

  Character. Column in `meta_df` containing the event indicator (1 =
  event occurred, 0 = censored).

- covariates:

  Character vector of additional column names in `meta_df` to include as
  covariates. Default `NULL` (univariable model).

- time_cutoff:

  Optional numeric. Administrative censoring threshold **in years**
  (e.g. `5` for 5-year OS). Observations with `time > time_cutoff`
  (after unit conversion) are set to `time = time_cutoff` and
  `event = 0`. Default `NULL` (no cutoff).

- time_unit:

  Unit of `time_col`. One of `"days"` (default), `"months"`, or
  `"years"`. Used to convert `time_cutoff` from years to the native
  unit.

- test:

  Significance test for the gene coefficient: `"wald"` (default, the
  Wald z-test from the model summary) or `"lrt"` (likelihood-ratio test
  of the full model against the covariate-only / null model).

- conf.level:

  Confidence level for hazard ratio CIs. Default `0.95`.

## Value

A list with two elements (parallel to
[`meta_analysis()`](https://zhengh42.github.io/expresso/reference/meta_analysis.md)
/
[`meta_corr()`](https://zhengh42.github.io/expresso/reference/meta_corr.md)):

- `summary`:

  Data frame with one row per gene: `gene`, `hr`, `hr_lo`, `hr_hi`,
  `p_value`, `n`, `n_events`. Genes whose Cox fit failed (e.g.
  zero-variance expression, separation) get all-`NA` rows.

- `per_covariate`:

  Data frame with one row per (gene, covariate): `gene`, `covariate`,
  `hr`, `hr_lo`, `hr_hi`, `p_value`. `NULL` when no `covariates` were
  specified.
