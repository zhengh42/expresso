# Rename matrix rows via an annotation table, collapsing duplicates

Optionally trims a suffix from the row names of `mat` via `trim` (e.g.
`ENSG00000000003.15` -\> `ENSG00000000003`), looks up a replacement
label in `annot[[key_col]]` -\> `annot[[value_col]]` (e.g. ENSEMBL id
-\> gene name), and collapses rows that map to the same label by mean or
geometric mean.

## Usage

``` r
rename_rows_by_annotation(
  mat,
  annot,
  key_col = "id",
  value_col = "name",
  trim = NULL,
  agg = c("mean", "geom_mean"),
  drop_unmatched = TRUE
)
```

## Arguments

- mat:

  A numeric matrix with named rows (e.g. counts, TPM).

- annot:

  A data frame / data.table with the lookup columns below.

- key_col:

  Column in `annot` matched against the (trimmed) row names of `mat`.
  Default `"id"`.

- value_col:

  Column in `annot` providing the new row name. Default `"name"`.

- trim:

  Regex applied via [`base::sub()`](https://rdrr.io/r/base/grep.html) to
  row names of `mat` before matching, or `NULL` (default) to skip
  trimming. Pass `"\\..*$"` to strip an ENSEMBL-style version suffix
  (e.g. `ENSG00000000003.15` -\> `ENSG00000000003`).

- agg:

  Aggregation for rows that collapse to the same `value_col`: `"mean"`
  (default) or `"geom_mean"` (see
  [`geom_mean()`](https://zhengh42.github.io/expresso/reference/geom_mean.md)).

- drop_unmatched:

  Logical. Drop rows whose trimmed id is missing from `annot[[key_col]]`
  or whose `value_col` value is `NA`/empty. Default `TRUE`.

## Value

A numeric matrix with rows named by `annot[[value_col]]`.
