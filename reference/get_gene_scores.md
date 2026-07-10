# Compute gene signature scores

Scores each sample (column) of a genes \\\times\\ samples matrix using
the geometric mean of positive-marker genes minus the geometric mean of
negative-marker genes. Genes absent from the matrix are dropped after an
informational message.

## Usage

``` r
get_gene_scores(
  mat,
  pos,
  neg = character(0),
  make_positive = TRUE,
  report_missing = TRUE
)
```

## Arguments

- mat:

  A numeric matrix with genes as rows and samples as columns.

- pos:

  Character vector of positive-marker gene names.

- neg:

  Character vector of negative-marker gene names. Use `character(0)`
  (default) for a purely positive score.

- make_positive:

  Logical. If `mat` contains negative values, shift all values by the
  minimum so they become non-negative before scoring. Default `TRUE`.

- report_missing:

  Logical. Emit a message listing genes requested but absent from `mat`.
  Default `TRUE`.

## Value

A named numeric vector of scores, one per sample (column of `mat`).
