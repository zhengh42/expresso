# Filter low-expressed genes and apply variance-stabilising transformation

Removes genes that fail a minimum-expression threshold, then applies
[`DESeq2::varianceStabilizingTransformation()`](https://rdrr.io/pkg/DESeq2/man/varianceStabilizingTransformation.html)
to the filtered count matrix.

## Usage

``` r
vst_counts(
  mat,
  min_count = 1,
  min_frac = 0.6,
  min_sample_total = 1,
  blind = TRUE,
  fit_type = "parametric",
  size_factor_type = "ratio"
)
```

## Arguments

- mat:

  Integer (or coercible) matrix of raw read counts, genes × samples.

- min_count:

  Minimum count threshold per sample. Genes are kept when they reach
  this count in at least `min_frac` of samples. Default `1`.

- min_frac:

  Minimum fraction of samples that must satisfy `min_count`. Value in
  \[0, 1\]. Default `0.6`.

- min_sample_total:

  Minimum total count per sample. Samples with a library size below this
  threshold are removed before VST. Default `1` (removes only completely
  empty samples).

- blind:

  Passed to
  [`DESeq2::varianceStabilizingTransformation()`](https://rdrr.io/pkg/DESeq2/man/varianceStabilizingTransformation.html).
  `TRUE` (default) performs blind dispersion estimation, appropriate for
  QC and unsupervised analysis. Set to `FALSE` when a `DESeqDataSet`
  with a design formula has already been fitted.

- fit_type:

  Dispersion fitting strategy passed to
  [`DESeq2::varianceStabilizingTransformation()`](https://rdrr.io/pkg/DESeq2/man/varianceStabilizingTransformation.html).
  One of `"parametric"` (default), `"local"`, or `"mean"`.

- size_factor_type:

  Size factor estimation method passed to
  `DESeq2::estimateSizeFactors()`. One of `"ratio"` (default, standard
  geometric-mean method), `"poscounts"` (robust to zeros), or
  `"iterate"`.

## Value

A numeric matrix of VST-transformed values, genes × samples.

## Examples

``` r
if (FALSE) { # \dontrun{
vst_mat <- vst_counts(raw_counts, min_count = 1, min_frac = 0.6)
} # }
```
