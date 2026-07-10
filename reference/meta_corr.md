# Meta-analysis of pairwise correlations across batches

For each pair of variables, computes per-batch correlations via Fisher's
z-transformation, then pools them by inverse-variance weighting under a
fixed-effect or DerSimonian-Laird random-effects model (selected via
`method`).

## Usage

``` r
meta_corr(
  df,
  vars,
  batch = "batch",
  method = c("random", "fixed"),
  cor_method = c("spearman", "pearson"),
  min_batches = 2L,
  min_n = 4L,
  conf.level = 0.95
)
```

## Arguments

- df:

  A data frame containing all variables and the batch column.

- vars:

  Character vector of variable names to correlate. All pairwise
  combinations are tested. The order is preserved in the output.

- batch:

  Name of the batch/grouping column in `df`. Default `"batch"`.

- method:

  Pooling model: `"random"` (default, DerSimonian-Laird) or `"fixed"`
  (inverse-variance). Determines which effect is reported and the suffix
  on the output columns (`_random` or `_fixed`).

- cor_method:

  Correlation method: `"spearman"` (default) or `"pearson"`. For
  Spearman, the Fisher's z variance carries the Bonett & Wright (2000)
  rank correction `(1 + r^2 / 2) / (n - 3)`; Pearson uses `1 / (n - 3)`.

- min_batches:

  Minimum number of batches required for a pair to be included in the
  summary. Default `2`.

- min_n:

  Minimum per-batch sample size for that batch to enter `per_batch` and
  the pooled estimate. Default `4L` — the smallest n for which the
  Fisher's z variance `1/(n-3)` is mathematically defined. Pass `3L` to
  retain n=3 batches (their per-batch `r` is real but `se_z` is
  effectively infinite, so their pooling weight is ~`1e-9` and the
  pooled estimate is unaffected; useful only when you want the n=3 row
  visible in tables or forest plots).

- conf.level:

  Confidence level for intervals. Default `0.95`.

## Value

A list with two elements:

- `summary`:

  Data frame with one row per variable pair (in input order): `var1`,
  `var2`, `k`, `n_total`, then `r`, `se`, `p`, and CI bounds for the
  chosen model (suffixed `_random` or `_fixed`, e.g. `r_random`,
  `ci_random_lo`, `ci_random_hi`), plus `Q`, `Q_pvalue`, `tau2`, `I2`,
  and `FDR_<method>`.

- `per_batch`:

  Data frame with per-batch correlations: `pair`, `var1`, `var2`,
  `batch`, `n`, `r`, `se_z`, `ci_lo`, `ci_hi`. `se_z` is the Fisher
  z-scale standard error.
