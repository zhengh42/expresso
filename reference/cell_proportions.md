# Compute cell type proportions per sample

For each sample, counts cells per cluster/cell type and converts to
proportions. Returns a wide data.table with one row per sample, one
column per cluster, plus a `n_cells` column with the total cell count.

## Usage

``` r
cell_proportions(df, sample_col, cluster_col)
```

## Arguments

- df:

  A data frame or data.table with one row per cell.

- sample_col:

  Character. Name of the column identifying samples.

- cluster_col:

  Character. Name of the column identifying cell types or clusters.

## Value

A data.table with columns: `sample_col`, one numeric proportion column
per cluster (values in \[0, 1\]), and `n_cells` (total cells per
sample). Clusters absent in a sample are filled with `0`.

## Examples

``` r
df <- data.frame(
  sampleid = rep(c("S1", "S2"), each = 100),
  celltype = sample(c("T cell", "B cell", "NK"), 200, replace = TRUE)
)
cell_proportions(df, sample_col = "sampleid", cluster_col = "celltype")
#> Key: <sampleid>
#>    sampleid B cell    NK T cell n_cells
#>      <char>  <num> <num>  <num>   <num>
#> 1:       S1   0.35  0.32   0.33     100
#> 2:       S2   0.27  0.36   0.37     100
```
