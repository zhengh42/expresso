# Calculate Fisher's z-transformed correlation and variance for each gene

Correlates each gene's expression with a continuous outcome variable,
then applies Fisher's z transformation for use in meta-analysis. Pearson
correlation triggers a fast matrix-multiply code path when there are no
missing values.

## Usage

``` r
gene_fishers_z(expr_matrix, outcome, cor_method = "spearman")
```

## Arguments

- expr_matrix:

  A numeric gene × sample expression matrix. Row names must be gene
  identifiers.

- outcome:

  A numeric vector of continuous outcome values (length =
  `ncol(expr_matrix)`).

- cor_method:

  `"spearman"` (default) or `"pearson"`.

## Value

A list with:

- `es`: named numeric vector of Fisher's z values per gene.

- `var`: named numeric vector of sampling variances per gene. For
  Pearson this is `1 / (n - 3)`; for Spearman it carries the Bonett &
  Wright (2000) rank correction `(1 + r^2 / 2) / (n - 3)` (which reduces
  to `1 / (n - 3)` when the correlation is zero).
