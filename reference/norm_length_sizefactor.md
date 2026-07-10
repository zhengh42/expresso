# Length-correct counts then apply DESeq2 size factor normalisation

Divides raw counts by gene length (kb) to obtain RPK, then estimates
per-sample size factors using either DESeq2's `ratio` or `poscounts`
method. Size factors are computed on RPK, so they absorb both sequencing
depth and gene-length effects; they will differ in scale from DESeq2
size factors computed on raw counts.

## Usage

``` r
norm_length_sizefactor(
  counts,
  gene_lengths = NULL,
  correct_length = TRUE,
  sf_type = c("poscounts", "ratio"),
  zero_length = c("na", "warn", "error")
)
```

## Arguments

- counts:

  Genes × samples integer (or numeric) matrix of raw counts.

- gene_lengths:

  Either:

  - Named numeric vector of lengths in base pairs. If names are present
    they must cover all `rownames(counts)` and will be reordered to
    match.

  - Genes × samples numeric matrix of per-sample effective lengths (e.g.
    `tximport$length`). Row and column names, if present, must match
    those of `counts`.

- correct_length:

  Logical. If `TRUE` (default), divide counts by gene length (kb) to
  obtain RPK before size-factor estimation. Set to `FALSE` when `counts`
  are already length-corrected (e.g. `lengthScaledTPM`), in which case
  `gene_lengths` is ignored.

- sf_type:

  Size factor estimation method:

  - `"poscounts"` (default): geometric mean uses total-n denominator
    (zeros deflate the reference); median taken over genes with positive
    RPK per sample. Robust for sparse data.

  - `"ratio"`: standard geometric mean (genes with any zero RPK excluded
    entirely); median taken over all remaining genes. Requires dense
    data; matches DESeq2's default `type = "ratio"`.

- zero_length:

  How to handle zero-length genes: `"na"` (default) sets affected RPK
  cells to `NA`, `"warn"` leaves them as `Inf`, `"error"` stops.

## Value

Genes × samples numeric matrix of normalised RPK with attributes:
`size_factors` (named numeric vector), `correct_length` (the logical
passed in), and `length_type` (`"vector"` or `"matrix"`, or `"none"`
when `correct_length = FALSE`).
