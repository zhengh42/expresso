# Geometric mean

Computes the geometric mean using the log-sum method to avoid numerical
overflow. Zeros are excluded from the log sum but included in the
denominator, making this suitable for sparse expression matrices where
zeros represent dropout rather than true absences.

## Usage

``` r
geom_mean(x, na.rm = TRUE)
```

## Arguments

- x:

  A numeric, complex, or logical vector.

- na.rm:

  Logical. Remove `NA` values before computing. Default `TRUE`.

## Value

A single numeric value.
