# Per-sample percentage of counts from gene sets (mito / ribo / hemoglobin / ...)

For each sample (column of `mat`), computes the percentage of total
counts contributed by genes matching one or more user-defined feature
sets. By default returns mitochondrial, ribosomal-protein, hemoglobin,
and rRNA percentages using human gene-symbol regexes; supply `features`
to override (e.g. for mouse, use lowercase patterns).

## Usage

``` r
pct_counts_per_sample(
  mat,
  features = list(pct_mito = "^MT-", pct_ribo = "^RP[SL]", pct_hb =
    "^HB[ABDEGMQZ][0-9]?$", pct_rrna = "^RNA(5S|5-8S|18S|28S|45S)"),
  ignore_case = FALSE,
  return = c("data.frame", "matrix")
)
```

## Arguments

- mat:

  A numeric counts matrix with genes as rows (rownames = gene symbols or
  ids) and samples as columns. Negative values are not allowed.

- features:

  Named list of feature sets. Each element is either a regex string
  matched against `rownames(mat)`, or a character vector of explicit
  gene names. List names become column names in the output (e.g.
  `"pct_mito"`).

- ignore_case:

  Logical. Case-insensitive regex matching. Default `FALSE`.

- return:

  Either `"data.frame"` (default; long-friendly with a `sample` column)
  or `"matrix"` (samples x features numeric matrix).

## Value

A data frame or matrix of percentages (0-100), one row per sample and
one column per entry in `features`. An attribute `"matched"` lists the
matched gene names per feature set for inspection.

## Details

Note on overlaps: `pct_ribo` covers cytoplasmic ribosomal *protein*
genes (`RPS*` / `RPL*`), while `pct_rrna` covers nuclear-encoded
ribosomal *RNA* genes (`RNA5S*`, `RNA5-8S*`, `RNA18S*`, `RNA28S*`,
`RNA45S*`). Mitochondrial rRNAs (`MT-RNR1/2`) are counted under
`pct_mito`.
