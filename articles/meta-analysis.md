# Gene-level meta-analysis with expresso

## Overview

When the same biological question is asked across several independent
studies, meta-analysis pools the per-study effect sizes into a single,
better powered estimate. **expresso** implements this in base R for
several common settings:

| Setting | Effect size | Entry point |
|----|----|----|
| Case vs. control (binary) | Hedges’ *g* | [`meta_dataset()`](https://zhengh42.github.io/expresso/reference/meta_dataset.md) + [`meta_analysis()`](https://zhengh42.github.io/expresso/reference/meta_analysis.md) |
| Continuous phenotype | Fisher’s *z* (Spearman/Pearson) | [`meta_dataset()`](https://zhengh42.github.io/expresso/reference/meta_dataset.md) + [`meta_analysis()`](https://zhengh42.github.io/expresso/reference/meta_analysis.md) |
| Pairwise correlation | Fisher’s *z* (Spearman/Pearson) | [`meta_corr()`](https://zhengh42.github.io/expresso/reference/meta_corr.md) |
| Survival across cohorts | log hazard ratio | [`gene_cox()`](https://zhengh42.github.io/expresso/reference/gene_cox.md) + [`meta_cox()`](https://zhengh42.github.io/expresso/reference/meta_cox.md) |
| Binary outcome (regression) | log odds ratio | [`gene_logistic()`](https://zhengh42.github.io/expresso/reference/gene_logistic.md) + [`meta_logistic()`](https://zhengh42.github.io/expresso/reference/meta_logistic.md) |

Throughout, the per-dataset input is a feature × sample matrix whose
rows are **genes or gene-set signature scores** — the pooling machinery
is identical either way.

All pooling uses inverse-variance weighting, with a choice of
**fixed-effect** or **DerSimonian–Laird random-effects** models. Every
summary table reports between-study heterogeneity (`Q`, `I2`, `tau2`)
and BH-adjusted p-values (`FDR`). Results feed directly into
[`as_forest_data()`](https://zhengh42.github.io/expresso/reference/as_forest_data.md)
→
[`plot_forest()`](https://zhengh42.github.io/expresso/reference/plot_forest.md).

------------------------------------------------------------------------

## 1. Binary outcome: case vs. control

A binary outcome can be meta-analysed two ways. This section uses
**Hedges’ *g***: the label defines two groups and the effect size is the
standardized difference in a gene’s *expression* between them (the
classic differential-expression meta-analysis). If instead you want to
treat the label as the *modelled outcome* and estimate an odds ratio per
unit expression — optionally adjusting for covariates — see [Section
5](#binary-outcome-via-logistic-regression).

The workflow has three steps:

1.  Wrap each study’s expression matrix + class labels in a
    [`meta_dataset()`](https://zhengh42.github.io/expresso/reference/meta_dataset.md).
2.  Pool them with
    [`meta_analysis()`](https://zhengh42.github.io/expresso/reference/meta_analysis.md).
3.  Visualise a gene of interest with a forest plot.

### Simulate three studies

We build three studies of different sizes in which three genes
(`GENE1–3`) are genuinely up-regulated in cases, and the rest are null.

``` r

set.seed(42)

sim_study <- function(n_case, n_ctrl, n_genes = 150,
                      de_genes = c("GENE1", "GENE2", "GENE3"), effect = 2) {
  genes <- paste0("GENE", seq_len(n_genes))
  n     <- n_case + n_ctrl
  mat   <- matrix(rnorm(n_genes * n), nrow = n_genes,
                  dimnames = list(genes, paste0("S", seq_len(n))))
  class <- c(rep(1L, n_case), rep(0L, n_ctrl))
  # add a real up-regulation to the DE genes in the case samples
  mat[de_genes, class == 1] <- mat[de_genes, class == 1] + effect
  list(expr = mat, class = class)
}

s1 <- sim_study(n_case = 20, n_ctrl = 20)
s2 <- sim_study(n_case = 15, n_ctrl = 25)
s3 <- sim_study(n_case = 30, n_ctrl = 18)
```

### Build `meta_dataset` objects

[`meta_dataset()`](https://zhengh42.github.io/expresso/reference/meta_dataset.md)
validates the inputs and records an optional `label` used throughout the
output. For binary outcomes, `class` must be `0` (control) or `1`
(case).

``` r

ds1 <- meta_dataset(s1$expr, class = s1$class, label = "GSE-A")
ds2 <- meta_dataset(s2$expr, class = s2$class, label = "GSE-B")
ds3 <- meta_dataset(s3$expr, class = s3$class, label = "GSE-C")

ds1   # print method summarises genes, samples, and case/control counts
#> meta_dataset [GSE-A]
#>   150 genes x 40 samples
#>   binary outcome: 20 cases / 20 controls
```

### Pool with `meta_analysis()`

Pass a list of datasets. `outcome_type = "binary"` selects Hedges’ *g*;
`method = "random"` (the default) uses DerSimonian–Laird random effects.

``` r

res <- meta_analysis(list(ds1, ds2, ds3),
                     method       = "random",
                     outcome_type = "binary")
#> Effect size: Hedges' g | Model: random-effects
#> Calculating effect sizes for each dataset...
#>   Dataset 1: 40 samples (20 cases, 20 controls)
#>   Dataset 2: 40 samples (15 cases, 25 controls)
#>   Dataset 3: 48 samples (30 cases, 18 controls)
#> 150 genes present in >= 3 of 3 datasets
#> Running meta-analysis for each gene...
#> Done! Found 3 significant genes at FDR < 0.05

head(res$summary)
#>      gene  pooled_ES        SE   CI_lower    CI_upper         z      p_value
#> 1   GENE2  2.2421010 0.2263909  1.7983748  2.68582729  9.903669 4.012770e-23
#> 2   GENE1  1.7358094 0.3329492  1.0832290  2.38838978  5.213437 1.853739e-07
#> 3   GENE3  1.6710233 0.4160254  0.8556135  2.48643318  4.016637 5.903446e-05
#> 4  GENE21  0.4777945 0.1805598  0.1238973  0.83169181  2.646184 8.140554e-03
#> 5  GENE83  0.4639998 0.1798935  0.1114087  0.81659102  2.579304 9.899971e-03
#> 6 GENE116 -0.4444827 0.2024829 -0.8413491 -0.04761624 -2.195162 2.815199e-02
#>         tau2         Q   Q_pvalue       I2 n_datasets          FDR
#> 1 0.00000000 1.1606793 0.55970822  0.00000          3 6.019155e-21
#> 2 0.19902498 4.9885653 0.08255565 59.90831          3 1.390305e-05
#> 3 0.38588573 7.8746874 0.01949994 74.60217          3 2.951723e-03
#> 4 0.00000000 1.7770125 0.41126963  0.00000          3 2.969991e-01
#> 5 0.00000000 0.6242182 0.73190169  0.00000          3 2.969991e-01
#> 6 0.02514858 2.5129945 0.28464934 20.41367          3 7.037998e-01
```

The `summary` table is sorted by p-value. Key columns:

- `pooled_ES` — pooled Hedges’ *g* (the meta-analytic effect size).
- `SE`, `CI_lower`, `CI_upper`, `z`, `p_value` — inference on the pooled
  effect.
- `tau2`, `Q`, `Q_pvalue`, `I2` — between-study heterogeneity. `I2` is
  the percentage of variance due to heterogeneity rather than sampling
  error.
- `n_datasets` — how many studies actually contributed to this gene.
- `FDR` — Benjamini–Hochberg adjusted p-value across all genes.

`res$per_dataset` holds the per-study effect size for every gene — this
is what the forest plot draws from.

``` r

res$per_dataset[res$per_dataset$gene == "GENE1", ]
#>    gene dataset n_total n_case n_ctrl       ES        SE  CI_lower CI_upper
#> 1 GENE1   GSE-A      40     20     20 2.084161 0.3877661 1.3241393 2.844182
#> 2 GENE1   GSE-B      40     15     25 2.083777 0.3959128 1.3077878 2.859766
#> 3 GENE1   GSE-C      48     30     18 1.145847 0.3157137 0.5270487 1.764646
#>          z      p_value
#> 1 5.374789 7.667254e-08
#> 2 5.263222 1.415525e-07
#> 3 3.629388 2.840937e-04
```

### Forest plot for one gene

[`as_forest_data()`](https://zhengh42.github.io/expresso/reference/as_forest_data.md)
reshapes the result for a single gene (computing CIs on the correct
scale), and
[`plot_forest()`](https://zhengh42.github.io/expresso/reference/plot_forest.md)
draws it. Each row is a study; the diamond is the pooled estimate.

``` r

fd <- as_forest_data(res, gene = "GENE1")
plot_forest(fd, plottitle = "GENE1 - case vs. control",
            facet_font = "italic", labex = 0.1)
#> `height` was translated to `width`.
```

![](meta-analysis_files/figure-html/forest-binary-1.png)

The per-study row labels default to
`"Dataset (N1 = cases, N0 = controls)"`; use `rowname_style = "n"`,
`"name"`, or `"none"` for alternatives.

### Choosing genes present in only some studies

By default a gene must appear in **every** dataset. Relax this with
`min_datasets`, either as a count or a proportion:

``` r

# keep genes measured in at least 2 of the 3 studies
meta_analysis(list(ds1, ds2, ds3), min_datasets = 2)

# ... or in at least 80% of studies
meta_analysis(list(ds1, ds2, ds3), min_datasets = 0.8)
```

### A note on the variance estimator

The variance of Hedges’ *g* can be written several (nearly equivalent)
ways.
[`meta_analysis()`](https://zhengh42.github.io/expresso/reference/meta_analysis.md)
exposes six via `var_method`, defaulting to `"DeltaMethod"`
(`J² · (N/(n₁n₀) + d²/2N)`). The alternatives — `"plugin"`, `"plugin2"`,
`"DeltaMethod2"`, `"metaIntegrator"`, `"effsize"` — differ only in small
samples; for typical transcriptomic data they give near-identical pooled
estimates. See `notes/hedges_g_variance.md` in the package source for
the full derivation and comparison.

------------------------------------------------------------------------

## 2. Continuous outcome

When the phenotype is continuous (e.g. a drug response score or a
clinical measurement), set `outcome_type = "continuous"`. Each gene is
correlated with the outcome (Spearman by default), the correlation is
Fisher *z*-transformed for pooling, and the pooled estimate is
back-transformed to a correlation *r*.

``` r

set.seed(42)

sim_cont <- function(n, n_genes = 150,
                     assoc_genes = c("GENE1", "GENE2"), rho = 0.6) {
  genes   <- paste0("GENE", seq_len(n_genes))
  outcome <- rnorm(n)
  mat     <- matrix(rnorm(n_genes * n), nrow = n_genes,
                    dimnames = list(genes, paste0("S", seq_len(n))))
  # make a couple of genes track the outcome
  for (g in assoc_genes)
    mat[g, ] <- rho * outcome + sqrt(1 - rho^2) * rnorm(n)
  list(expr = mat, outcome = outcome)
}

c1 <- sim_cont(40); c2 <- sim_cont(35); c3 <- sim_cont(50)

dc1 <- meta_dataset(c1$expr, outcome = c1$outcome, label = "Cohort-1")
dc2 <- meta_dataset(c2$expr, outcome = c2$outcome, label = "Cohort-2")
dc3 <- meta_dataset(c3$expr, outcome = c3$outcome, label = "Cohort-3")

res_c <- meta_analysis(list(dc1, dc2, dc3),
                       outcome_type = "continuous",
                       cor_method   = "spearman")
#> Effect size: Fisher's z | Model: random-effects
#> Calculating effect sizes for each dataset...
#>   Dataset 1: 40 samples (continuous outcome)
#>   Dataset 2: 35 samples (continuous outcome)
#>   Dataset 3: 50 samples (continuous outcome)
#> 150 genes present in >= 3 of 3 datasets
#> Running meta-analysis for each gene...
#> Done! Found 2 significant genes at FDR < 0.05

head(res_c$summary[, c("gene", "pooled_ES", "pooled_r", "p_value", "FDR")])
#>      gene  pooled_ES   pooled_r      p_value          FDR
#> 1   GENE2  0.8565024  0.6944513 1.204966e-16 1.807449e-14
#> 2   GENE1  0.6920136  0.5992740 6.762396e-12 5.071797e-10
#> 3  GENE79 -0.2593663 -0.2537027 6.037325e-03 3.018662e-01
#> 4 GENE109 -0.2153829 -0.2121131 2.194985e-02 6.448811e-01
#> 5  GENE98  0.2138883  0.2106852 2.305109e-02 6.448811e-01
#> 6 GENE146 -0.2087016 -0.2057234 2.660385e-02 6.448811e-01
```

For continuous outcomes the summary gains `pooled_r`, `CI_lower_r`,
`CI_upper_r` — the pooled effect on the interpretable correlation scale.
The forest plot back-transforms automatically:

``` r

fd_c <- as_forest_data(res_c, gene = "GENE1")   # detects continuous outcome
plot_forest(fd_c, plottitle = "GENE1 - correlation with phenotype",
            facet_font = "italic", labex = 0.1)
#> `height` was translated to `width`.
```

![](meta-analysis_files/figure-html/forest-continuous-1.png)

------------------------------------------------------------------------

## 3. Correlation meta-analysis across batches

[`meta_corr()`](https://zhengh42.github.io/expresso/reference/meta_corr.md)
answers a different question: *given one data frame with a batch column,
how do pairs of variables correlate once batch effects are accounted
for?* It computes each pairwise correlation within every batch, then
pools the Fisher *z* values across batches.

``` r

set.seed(42)
n  <- 300
df <- data.frame(
  batch = sample(paste0("B", 1:4), n, replace = TRUE),
  geneX = rnorm(n)
)
df$geneY <- 0.5 * df$geneX + rnorm(n)          # correlated with geneX
df$geneZ <- rnorm(n)                            # independent

mc <- meta_corr(df, vars = c("geneX", "geneY", "geneZ"),
                batch = "batch", method = "random")

mc$summary[, c("var1", "var2", "k", "r_random", "p_random", "I2")]
#>    var1  var2 k     r_random     p_random I2
#> 1 geneX geneY 4  0.380622537 5.121826e-11  0
#> 2 geneX geneZ 4 -0.062137229 2.917904e-01  0
#> 3 geneY geneZ 4 -0.007956211 8.927123e-01  0
```

`summary` has one row per variable pair; the effect columns are suffixed
by the model (`_random` or `_fixed`). `per_batch` holds the underlying
within-batch correlations, which you can also forest-plot.

------------------------------------------------------------------------

## 4. Survival meta-analysis

For survival endpoints, fit a per-gene Cox model in each cohort with
[`gene_cox()`](https://zhengh42.github.io/expresso/reference/gene_cox.md),
then pool the log hazard ratios across cohorts with
[`meta_cox()`](https://zhengh42.github.io/expresso/reference/meta_cox.md).

[`gene_cox()`](https://zhengh42.github.io/expresso/reference/gene_cox.md)
needs the `survival` package and a metadata frame whose row names match
the expression-matrix columns.

``` r

set.seed(42)

sim_cohort <- function(n, n_genes = 40, risk_gene = "GENE1", beta = 0.8) {
  genes <- paste0("GENE", seq_len(n_genes))
  mat   <- matrix(rnorm(n_genes * n), nrow = n_genes,
                  dimnames = list(genes, paste0("P", seq_len(n))))
  # higher risk-gene expression -> shorter survival
  lp    <- beta * mat[risk_gene, ]
  time  <- rexp(n, rate = 0.1 * exp(lp))
  event <- rbinom(n, 1, 0.7)
  meta  <- data.frame(time = time, status = event, row.names = colnames(mat))
  list(expr = mat, meta = meta)
}

# one gene_cox() result per dataset
pan <- lapply(c("CancerA", "CancerB", "CancerC"), function(ct) {
  co <- sim_cohort(n = 80)
  gene_cox(co$expr, co$meta, time_col = "time", event_col = "status")
})
names(pan) <- c("CancerA", "CancerB", "CancerC")

# per-cohort HR for the risk gene
pan$CancerA$summary[pan$CancerA$summary$gene == "GENE1", ]
#>    gene       hr    hr_lo    hr_hi      p_value  n n_events
#> 1 GENE1 2.641647 1.872545 3.726639 3.148765e-08 80       56

# pool across cohorts
pooled <- meta_cox(pan, method = "random")
head(pooled$summary[, c("gene_set", "k", "pooled_hr",
                        "pooled_hr_lo", "pooled_hr_hi", "pooled_p", "I2")])
#>   gene_set k pooled_hr pooled_hr_lo pooled_hr_hi     pooled_p        I2
#> 1    GENE1 3 2.3768272    1.9803140     2.852733 1.439753e-20  0.000000
#> 2    GENE3 3 1.1311933    0.9784343     1.307802 9.582839e-02  0.000000
#> 3   GENE13 3 1.1286834    0.9564741     1.331898 1.518248e-01  3.581027
#> 4   GENE15 3 0.8883557    0.7509602     1.050889 1.672945e-01  0.000000
#> 5   GENE17 3 1.1180657    0.9534864     1.311053 1.695393e-01  0.000000
#> 6   GENE40 3 0.8884969    0.7458789     1.058385 1.853939e-01 11.470475
```

`pooled$summary` gives the pooled hazard ratio (`pooled_hr`) with CI and
heterogeneity for each gene; `pooled$per_dataset` holds the per-dataset
log-HR and its standard error, recovered from the stored confidence
intervals.

------------------------------------------------------------------------

## 5. Binary outcome via logistic regression

When the outcome is a binary label (responder vs. non-responder, relapse
vs. remission), fit a per-gene logistic regression in each dataset with
[`gene_logistic()`](https://zhengh42.github.io/expresso/reference/gene_logistic.md),
then pool the log odds ratios across datasets with
[`meta_logistic()`](https://zhengh42.github.io/expresso/reference/meta_logistic.md)
— the logistic analogue of the
[`gene_cox()`](https://zhengh42.github.io/expresso/reference/gene_cox.md)
/
[`meta_cox()`](https://zhengh42.github.io/expresso/reference/meta_cox.md)
pair above.

This complements the Hedges’ *g* workflow in [Section
1](#binary-outcome-case-vs.-control): there the group label defines the
comparison and the effect is a standardized mean difference in
expression; here the label is the modelled outcome and the effect is an
odds ratio, with optional covariate adjustment.

[`gene_logistic()`](https://zhengh42.github.io/expresso/reference/gene_logistic.md)
reports both a Wald and a likelihood-ratio-test p-value, and
[`meta_logistic()`](https://zhengh42.github.io/expresso/reference/meta_logistic.md)
pools with the same base-R inverse-variance engine used throughout (no
external meta-analysis dependency).

``` r

set.seed(42)

sim_binary_cohort <- function(n, n_genes = 40, risk_gene = "GENE1", beta = 1.1) {
  genes <- paste0("GENE", seq_len(n_genes))
  mat   <- matrix(rnorm(n_genes * n), nrow = n_genes,
                  dimnames = list(genes, paste0("P", seq_len(n))))
  # higher risk-gene expression -> higher probability of the event
  prob  <- plogis(beta * mat[risk_gene, ])
  resp  <- rbinom(n, 1, prob)
  meta  <- data.frame(response = resp, row.names = colnames(mat))
  list(expr = mat, meta = meta)
}

# one gene_logistic() result per dataset
cohorts <- lapply(c("Cohort-1", "Cohort-2", "Cohort-3"), function(ct) {
  co <- sim_binary_cohort(n = 120)
  gene_logistic(co$expr, co$meta, event_col = "response")
})
names(cohorts) <- c("Cohort-1", "Cohort-2", "Cohort-3")

# per-cohort odds ratio for the risk gene (Wald and LRT p-values shown)
cohorts$`Cohort-1`$summary[
  cohorts$`Cohort-1`$summary$gene == "GENE1",
  c("gene", "or", "p_wald", "p_lrt", "n", "n_events")]
#>    gene       or       p_wald        p_lrt   n n_events
#> 1 GENE1 3.476408 3.171841e-06 3.534763e-08 120       62

# pool across datasets
pooled_or <- meta_logistic(cohorts, method = "random")
head(pooled_or$summary[, c("gene_set", "k", "pooled_or",
                           "pooled_or_lo", "pooled_or_hi", "pooled_p", "FDR")])
#>   gene_set k pooled_or pooled_or_lo pooled_or_hi     pooled_p          FDR
#> 1    GENE1 3 3.6359784    2.6805670     4.931919 1.046276e-16 4.185105e-15
#> 2   GENE33 3 1.2246618    0.9897227     1.515370 6.219484e-02 7.281690e-01
#> 3   GENE19 3 0.8255098    0.6620996     1.029251 8.842005e-02 7.281690e-01
#> 4    GENE5 3 1.1669378    0.9611644     1.416765 1.188130e-01 7.281690e-01
#> 5    GENE8 3 0.8393034    0.6717693     1.048619 1.230572e-01 7.281690e-01
#> 6   GENE21 3 0.8514298    0.6890850     1.052022 1.361944e-01 7.281690e-01
```

The planted risk gene rises to the top with a pooled OR well above 1.
`pooled_or$per_dataset` holds the per-dataset log-OR and its standard
error, mirroring the survival workflow. To adjust for confounders, pass
`covariates = c("age", "sex")` to
[`gene_logistic()`](https://zhengh42.github.io/expresso/reference/gene_logistic.md);
the adjusted covariate odds ratios are returned in each result’s
`$per_covariate`.

------------------------------------------------------------------------

## Session info

``` r

sessionInfo()
#> R version 4.6.1 (2026-06-24)
#> Platform: x86_64-pc-linux-gnu
#> Running under: Ubuntu 24.04.4 LTS
#> 
#> Matrix products: default
#> BLAS:   /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3 
#> LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.26.so;  LAPACK version 3.12.0
#> 
#> locale:
#>  [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8       
#>  [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8   
#>  [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C          
#> [10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C   
#> 
#> time zone: UTC
#> tzcode source: system (glibc)
#> 
#> attached base packages:
#> [1] stats     graphics  grDevices utils     datasets  methods   base     
#> 
#> other attached packages:
#> [1] expresso_0.1.0
#> 
#> loaded via a namespace (and not attached):
#>  [1] Matrix_1.7-5       gtable_0.3.6       jsonlite_2.0.0     dplyr_1.2.1       
#>  [5] compiler_4.6.1     tidyselect_1.2.1   dichromat_2.0-1    jquerylib_0.1.4   
#>  [9] splines_4.6.1      systemfonts_1.3.2  scales_1.4.0       textshaping_1.0.5 
#> [13] yaml_2.3.12        fastmap_1.2.0      lattice_0.22-9     ggplot2_4.0.3     
#> [17] R6_2.6.1           labeling_0.4.3     generics_0.1.4     knitr_1.51        
#> [21] htmlwidgets_1.6.4  tibble_3.3.1       desc_1.4.3         pillar_1.11.1     
#> [25] bslib_0.11.0       RColorBrewer_1.1-3 rlang_1.3.0        cachem_1.1.0      
#> [29] xfun_0.60          fs_2.1.0           sass_0.4.10        S7_0.2.2          
#> [33] otel_0.2.0         cli_3.6.6          withr_3.0.3        pkgdown_2.2.1     
#> [37] magrittr_2.0.5     digest_0.6.39      grid_4.6.1         lifecycle_1.0.5   
#> [41] vctrs_0.7.3        evaluate_1.0.5     glue_1.8.1         data.table_1.18.4 
#> [45] farver_2.1.2       ragg_1.5.2         stats4_4.6.1       survival_3.8-6    
#> [49] rmarkdown_2.31     pkgconfig_2.0.3    tools_4.6.1        htmltools_0.5.9
```
