# Calculate Hedges' g effect size and variance for each gene in a dataset

Computes per-gene Hedges' g (bias-corrected standardised mean
difference) and its sampling variance for a single expression dataset
with binary case/control labels. NA values in individual samples are
handled per gene.

## Usage

``` r
gene_hedges_g(
  expr_matrix,
  class_vector,
  var_method = c("DeltaMethod", "DeltaMethod2", "plugin", "plugin2", "metaIntegrator",
    "effsize")
)
```

## Arguments

- expr_matrix:

  A numeric gene × sample expression matrix. Row names must be gene
  identifiers.

- class_vector:

  A numeric vector of length `ncol(expr_matrix)`: 0 = control, 1 = case.

- var_method:

  Formula used to estimate Var(Hedges' g). One of `"DeltaMethod"`
  (default), `"DeltaMethod2"`, `"plugin"`, `"plugin2"`,
  `"metaIntegrator"`, or `"effsize"`. See `notes/hedges_g_variance.md`.

## Value

A list with:

- `es`: named numeric vector of Hedges' g per gene.

- `var`: named numeric vector of sampling variances per gene.
