# Construct a validated dataset for meta-analysis

Creates a `meta_dataset` object for use with
[`meta_analysis()`](https://zhengh42.github.io/expresso/reference/meta_analysis.md).
Validates that `expr` is a named matrix and that `class` / `outcome` are
consistent with the number of samples.

## Usage

``` r
meta_dataset(expr, class = NULL, outcome = NULL, label = NULL)
```

## Arguments

- expr:

  A numeric gene × sample matrix with gene IDs as row names.

- class:

  Integer/numeric vector (0 = control, 1 = case). Required for binary
  outcomes; omit for continuous.

- outcome:

  Numeric vector of continuous outcome values. Required for continuous
  outcomes; omit for binary.

- label:

  Optional character label for the dataset (e.g. study name).

## Value

An object of class `meta_dataset` (a named list).

## Examples

``` r
mat <- matrix(rnorm(200), nrow = 20,
              dimnames = list(paste0("G", 1:20), paste0("S", 1:10)))
ds  <- meta_dataset(mat, class = c(rep(0, 5), rep(1, 5)))
```
