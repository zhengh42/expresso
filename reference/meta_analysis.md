# Run gene-level meta-analysis across multiple datasets

Computes per-gene effect sizes for each dataset and pools them using
inverse-variance weighting. Implements fixed-effects (standard IVW) and
DerSimonian-Laird random-effects models. No external package
dependencies beyond base R.

## Usage

``` r
meta_analysis(
  datasets,
  method = "random",
  outcome_type = "binary",
  cor_method = "spearman",
  min_datasets = NULL,
  var_method = c("DeltaMethod", "DeltaMethod2", "plugin", "plugin2", "metaIntegrator",
    "effsize")
)
```

## Arguments

- datasets:

  A list of
  [`meta_dataset()`](https://zhengh42.github.io/expresso/reference/meta_dataset.md)
  objects.

- method:

  `"random"` (default, DerSimonian-Laird) or `"fixed"`.

- outcome_type:

  `"binary"` (default, Hedges' g) or `"continuous"` (Fisher's z of
  Spearman/Pearson correlation).

- cor_method:

  Correlation method for continuous outcomes: `"spearman"` (default) or
  `"pearson"`.

- min_datasets:

  Minimum number of datasets a gene must appear in. An integer (e.g.
  `2`) or a proportion (e.g. `0.8` = 80% of studies). Default `NULL`
  requires the gene to be present in **all** datasets.

- var_method:

  Formula used to estimate Var(Hedges' g) for binary outcomes. One of
  `"DeltaMethod"` (default), `"DeltaMethod2"`, `"plugin"`, `"plugin2"`,
  `"metaIntegrator"`, or `"effsize"`. Ignored for continuous outcomes.
  See `notes/hedges_g_variance.md` for details.

## Value

A list with two elements:

- `summary`:

  Data frame sorted by p-value with columns: `gene`, `pooled_ES`, `SE`,
  `CI_lower`, `CI_upper`, `z`, `p_value`, `tau2`, `Q`, `Q_pvalue`, `I2`,
  `n_datasets`, `FDR`. For continuous outcomes three additional columns
  are appended: `pooled_r`, `CI_lower_r`, `CI_upper_r` (back-transformed
  via
  [`fisher_z_to_r()`](https://zhengh42.github.io/expresso/reference/fisher_z_to_r.md)).

- `per_dataset`:

  Data frame with per-dataset statistics: `gene`, `dataset`, `ES`, `SE`,
  `CI_lower`, `CI_upper`, `z`, `p_value`. For continuous outcomes also:
  `r`, `CI_lower_r`, `CI_upper_r`. `dataset` uses the `label` from each
  [`meta_dataset()`](https://zhengh42.github.io/expresso/reference/meta_dataset.md),
  falling back to `"dataset_i"`.
