# Collapse duplicate rows

Given a genes \\\times\\ samples matrix and a key vector of target row
names, rows sharing the same key are collapsed into a single row by
column- wise aggregation. With the default `agg = "mean"`, `NA` values
within a duplicate group are first imputed with the within-group column
mean before averaging; with `agg = "geom_mean"`,
[`geom_mean()`](https://zhengh42.github.io/expresso/reference/geom_mean.md)
is applied per column with `na.rm = TRUE`. Rows whose key is `NA` are
removed.

## Usage

``` r
collapse_duplicate_rows(mat, keys, agg = c("mean", "geom_mean"))
```

## Arguments

- mat:

  A numeric matrix with named rows.

- keys:

  Character vector of length `nrow(mat)` giving the target row name for
  each row. Rows with the same key value are merged.

- agg:

  Aggregation for duplicate groups: `"mean"` (default) or `"geom_mean"`
  (see
  [`geom_mean()`](https://zhengh42.github.io/expresso/reference/geom_mean.md)).

## Value

A numeric matrix with unique, non-`NA` row names.
