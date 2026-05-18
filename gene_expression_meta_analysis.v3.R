###############################################################################
# Gene Expression Meta-Analysis using Inverse Variance Model
# (Replicates MetaIntegrator's approach)
#
# This script:
# 1. Calculates per-gene effect sizes from expression data
#    - Case/control (binary): Hedges' g (standardized mean difference)
#    - Continuous outcome:    Fisher's z (transformed correlation)
# 2. Performs fixed-effects OR random-effects inverse variance meta-analysis
#    - Fixed: standard inverse-variance weighting
#    - Random: DerSimonian-Laird
# 3. Adjusts for multiple testing (FDR)
# 4. Outputs a summary table of results
###############################################################################

# ============================================================================
# Internal helpers (vectorized for performance)
# ============================================================================

# Vectorized row variances (sample variance, divisor n-1).
# Equivalent to apply(x, 1, var, na.rm = na.rm) but ~10-50x faster on large matrices.
.rowVars <- function(x, na.rm = FALSE) {
  n  <- if (na.rm) rowSums(!is.na(x)) else ncol(x)
  mu <- rowMeans(x, na.rm = na.rm)
  ss <- rowSums((x - mu)^2, na.rm = na.rm)
  ss / (n - 1L)
}

# Vectorized row-wise correlation of each row of x with a single vector y.
# Uses matrix multiplication for Pearson on complete data (fastest path).
# Falls back to apply() for Spearman or when NAs are present (requires
# per-gene rank computation / subsetting).
.rowcor <- function(x, y, method = "pearson") {
  if (method == "pearson" && !anyNA(x) && !anyNA(y)) {
    E     <- x - rowMeans(x)      # center each row (recycles G-vector column-wise)
    y_c   <- y - mean(y)
    numer <- as.vector(E %*% y_c) # G x 1 via matrix-vector multiply
    denom <- sqrt(rowSums(E^2) * sum(y_c^2))
    r     <- numer / denom
    names(r) <- rownames(x)
    return(r)
  }
  # NA-safe / Spearman path: apply() with per-gene complete-case subsetting
  apply(x, 1, function(xi) {
    comp <- !is.na(xi) & !is.na(y)
    if (sum(comp) < 4) return(NA_real_)
    cor(xi[comp], y[comp], method = method)
  })
}

# ============================================================================
# PART 1a: Effect Sizes for Binary Outcome (Hedges' g) per gene per dataset
# ============================================================================

#' Calculate Hedges' g effect size and variance for each gene in a dataset
#'
#' @param expr_matrix  A gene x sample expression matrix (rows = genes, cols = samples)
#' @param class_vector A numeric vector: 0 = control, 1 = case (length = ncol(expr_matrix))
#' @return A list with components:
#'   - es: named vector of Hedges' g effect sizes per gene
#'   - var: named vector of variances per gene

gene_hedges_g <- function(expr_matrix, class_vector) {

  if (is.null(rownames(expr_matrix)))
    stop("expr_matrix must have rownames (gene identifiers).")

  case_idx    <- which(class_vector == 1)
  control_idx <- which(class_vector == 0)

  if (length(case_idx) < 2 || length(control_idx) < 2)
    stop("Need at least 2 samples in each group.")

  mat_case <- expr_matrix[, case_idx, drop = FALSE]
  mat_ctrl <- expr_matrix[, control_idx, drop = FALSE]

  # Per-gene effective sample sizes (excluding NAs)
  n1 <- rowSums(!is.na(mat_case))
  n0 <- rowSums(!is.na(mat_ctrl))

  # Mean and variance per gene per group, ignoring NAs
  mean_case    <- rowMeans(mat_case, na.rm = TRUE)
  mean_control <- rowMeans(mat_ctrl, na.rm = TRUE)
  var_case     <- .rowVars(mat_case, na.rm = TRUE)
  var_control  <- .rowVars(mat_ctrl, na.rm = TRUE)

  # Pooled standard deviation using per-gene df
  df <- n1 + n0 - 2
  sp <- sqrt(((n1 - 1) * var_case + (n0 - 1) * var_control) / df)

  # Handle zero-variance genes
  d <- ifelse(sp == 0, 0, (mean_case - mean_control) / sp)

  # Hedges' g correction factor (per-gene df)
  J <- 1 - 3 / (4 * df - 1)
  g <- d * J

  # Variance of Hedges' g (per-gene n1, n0)
  var_g <- J^2 * (((n1 + n0) / (n1 * n0)) + (d^2 / (2 * df)))

  # Genes with too few valid observations: set to NA
  too_few <- n1 < 2 | n0 < 2
  g[too_few]     <- NA_real_
  var_g[too_few] <- NA_real_

  # Zero-variance genes: assign large variance (low weight)
  var_g[sp == 0 & !too_few] <- 1

  list(es = g, var = var_g)
}


# ============================================================================
# PART 1b: Effect Sizes for Continuous Outcome (Fisher's z) per gene per dataset
# ============================================================================

#' Calculate Fisher's z-transformed correlation and variance for each gene
#'
#' Correlates each gene's expression with a continuous outcome variable,
#' then applies Fisher's z transformation for meta-analysis.
#'
#' @param expr_matrix A gene x sample expression matrix (rows = genes, cols = samples)
#' @param outcome     A numeric vector of continuous outcome values (length = ncol(expr_matrix))
#' @param cor_method  Correlation method: "spearman" (default) or "pearson"
#' @return A list with components:
#'   - es: named vector of Fisher's z effect sizes per gene
#'   - var: named vector of variances per gene

gene_fishers_z <- function(expr_matrix, outcome,
                                              cor_method = "spearman") {

  if (is.null(rownames(expr_matrix)))
    stop("expr_matrix must have rownames (gene identifiers).")

  n <- length(outcome)
  if (n < 4) stop("Need at least 4 samples for correlation-based effect sizes.")
  if (n != ncol(expr_matrix)) stop("Length of outcome must match ncol(expr_matrix).")

  # Per-gene sample sizes (vectorized: sweep outcome NA mask across columns)
  n_per_gene <- rowSums(sweep(!is.na(expr_matrix), 2, !is.na(outcome), `&`))

  # Correlation for each gene with the outcome (fast Pearson path when no NAs)
  r <- .rowcor(expr_matrix, outcome, method = cor_method)

  # Clamp |r| < 1 to avoid Inf in Fisher's z (can happen with very few samples)
  r <- pmin(pmax(r, -0.9999), 0.9999)

  # Fisher's z transformation: z = 0.5 * ln((1+r)/(1-r)) = atanh(r)
  z <- atanh(r)

  # Variance of Fisher's z = 1 / (n_eff - 3), using per-gene complete-case n
  var_z <- 1 / (n_per_gene - 3)

  # Handle edge cases
  var_z[n_per_gene < 4] <- NA
  z[is.na(r)] <- NA

  names(z)     <- rownames(expr_matrix)
  names(var_z) <- rownames(expr_matrix)

  list(es = z, var = var_z)
}

#' Back-transform pooled Fisher's z to correlation coefficient
#'
#' @param z Fisher's z value
#' @return Pearson correlation r
fisher_z_to_r <- function(z) tanh(z)


# ============================================================================
# PART 2: Fixed-Effects Inverse Variance Meta-Analysis
# ============================================================================

#' Perform fixed-effects inverse variance meta-analysis for a single gene
#'
#' @param effect_sizes Numeric vector of effect sizes from each dataset
#' @param variances    Numeric vector of variances from each dataset
#' @return A list with pooled effect size, SE, CI, p-value, heterogeneity stats

.fixed_meta <- function(effect_sizes, variances) {

  k <- length(effect_sizes)

  # Inverse-variance weights
  w <- 1 / variances

  # Pooled estimate
  mu <- sum(w * effect_sizes) / sum(w)
  se <- sqrt(1 / sum(w))

  # Z-test
  z <- mu / se
  p <- 2 * pnorm(-abs(z))

  # Cochran's Q and I^2 (still useful for reporting heterogeneity)
  Q  <- sum(w * (effect_sizes - mu)^2)
  I2 <- ifelse(k > 1, max(0, (Q - (k - 1)) / Q) * 100, 0)

  list(
    pooled_effect = mu,
    se            = se,
    ci_lower      = mu - 1.96 * se,
    ci_upper      = mu + 1.96 * se,
    z             = z,
    p_value       = p,
    tau2          = 0,
    Q             = Q,
    I2            = I2,
    df            = k - 1,
    Q_pvalue      = ifelse(k > 1, pchisq(Q, df = k - 1, lower.tail = FALSE), 1)
  )
}


# ============================================================================
# PART 3: Random-Effects Inverse Variance Meta-Analysis (DerSimonian-Laird)
# ============================================================================

#' Perform random-effects meta-analysis for a single gene across datasets
#'
#' @param effect_sizes Numeric vector of effect sizes from each dataset
#' @param variances    Numeric vector of variances from each dataset
#' @return A list with pooled effect size, SE, CI, p-value, heterogeneity stats

.random_meta <- function(effect_sizes, variances) {

  k <- length(effect_sizes)

  # Fixed-effect weights
  w <- 1 / variances

  # Fixed-effect pooled estimate
  mu_fixed <- sum(w * effect_sizes) / sum(w)

  # Cochran's Q
  Q <- sum(w * (effect_sizes - mu_fixed)^2)

  # DerSimonian-Laird tau^2
  C    <- sum(w) - sum(w^2) / sum(w)
  tau2 <- max(0, (Q - (k - 1)) / C)

  # Random-effects weights
  w_re <- 1 / (variances + tau2)

  # Pooled estimate
  mu_re <- sum(w_re * effect_sizes) / sum(w_re)
  se_re <- sqrt(1 / sum(w_re))

  # Z-test
  z <- mu_re / se_re
  p <- 2 * pnorm(-abs(z))

  # Heterogeneity
  I2 <- max(0, (Q - (k - 1)) / Q) * 100

  list(
    pooled_effect = mu_re,
    se            = se_re,
    ci_lower      = mu_re - 1.96 * se_re,
    ci_upper      = mu_re + 1.96 * se_re,
    z             = z,
    p_value       = p,
    tau2          = tau2,
    Q             = Q,
    I2            = I2,
    df            = k - 1,
    Q_pvalue      = pchisq(Q, df = k - 1, lower.tail = FALSE)
  )
}


# ============================================================================
# PART 4: Unified Meta-Analysis Function (handles k=1 edge case)
# ============================================================================

#' Wrapper that handles edge cases and dispatches to fixed or random effects
#'
#' @param effect_sizes Numeric vector of effect sizes
#' @param variances    Numeric vector of variances
#' @param method       "random" (default) or "fixed"
#' @return A list with meta-analysis results

.meta_gene <- function(effect_sizes, variances, method = "random") {

  k <- length(effect_sizes)

  # Single study: return its own values (no between-study variance to estimate)
  if (k == 1) {
    se <- sqrt(variances[1])
    z  <- effect_sizes[1] / se
    p  <- 2 * pnorm(-abs(z))
    return(list(
      pooled_effect = effect_sizes[1],
      se            = se,
      ci_lower      = effect_sizes[1] - 1.96 * se,
      ci_upper      = effect_sizes[1] + 1.96 * se,
      z             = z,
      p_value       = p,
      tau2          = 0,
      Q             = 0,
      I2            = 0,
      df            = 0,
      Q_pvalue      = 1
    ))
  }

  if (method == "fixed") {
    .fixed_meta(effect_sizes, variances)
  } else {
    .random_meta(effect_sizes, variances)
  }
}


# ============================================================================
# PART 5: Run Meta-Analysis Across All Genes
# ============================================================================

#' Run gene-level meta-analysis across multiple datasets
#'
#' @param datasets A list of datasets; each dataset is a list with:
#'   For outcome_type = "binary" (default):
#'     - expr:  gene x sample expression matrix (rownames = gene names)
#'     - class: numeric vector (0 = control, 1 = case)
#'   For outcome_type = "continuous":
#'     - expr:    gene x sample expression matrix (rownames = gene names)
#'     - outcome: numeric vector of continuous outcome values
#' @param method       "random" (default, DerSimonian-Laird) or "fixed"
#' @param outcome_type "binary" (default, Hedges' g) or "continuous" (Fisher's z)
#' @param cor_method   For continuous: "spearman" (default) or "pearson"
#' @param min_datasets Minimum number of datasets a gene must appear in to be
#'   included. An integer (e.g. `2`) or a proportion of datasets (e.g. `0.8`
#'   = 80%). Default `NULL` requires the gene to be present in all datasets.
#' @return A data.frame with meta-analysis results per gene

meta_analysis <- function(datasets, method = "random",
                              outcome_type = "binary",
                              cor_method = "spearman",
                              min_datasets = NULL) {

  method       <- match.arg(method, c("random", "fixed"))
  outcome_type <- match.arg(outcome_type, c("binary", "continuous"))

  n_ds     <- length(datasets)
  es_label <- if (outcome_type == "binary") "Hedges' g" else "Fisher's z"
  message("Effect size: ", es_label, " | Model: ", method, "-effects")

  # Step 1: Calculate effect sizes for each dataset
  message("Calculating effect sizes for each dataset...")
  es_list <- lapply(seq_along(datasets), function(i) {
    ds <- datasets[[i]]
    n_samples <- ncol(ds$expr)

    if (outcome_type == "binary") {
      n_case <- sum(ds$class == 1)
      n_ctrl <- sum(ds$class == 0)
      message("  Dataset ", i, ": ", n_samples, " samples (",
              n_case, " cases, ", n_ctrl, " controls)")
      gene_hedges_g(ds$expr, ds$class)
    } else {
      message("  Dataset ", i, ": ", n_samples, " samples (continuous outcome)")
      gene_fishers_z(ds$expr, ds$outcome,
                                        cor_method = cor_method)
    }
  })

  # Step 2: Find genes present in at least min_datasets datasets
  # min_datasets: integer (e.g. 2) or proportion (e.g. 0.8 = 80% of datasets).
  # Default NULL requires all datasets (original behaviour).
  gene_lists <- lapply(es_list, function(x) names(x$es))

  if (is.null(min_datasets)) {
    min_k <- n_ds
  } else if (min_datasets > 0 & min_datasets < 1) {
    min_k <- ceiling(min_datasets * n_ds)   # proportion → count
  } else {
    min_k <- as.integer(min_datasets)
  }
  min_k <- max(1L, min(min_k, n_ds))

  all_genes    <- Reduce(union, gene_lists)
  gene_counts  <- vapply(all_genes,
                         function(g) sum(vapply(gene_lists, function(gl) g %in% gl,
                                                logical(1L))),
                         integer(1L))
  common_genes <- all_genes[gene_counts >= min_k]
  message(length(common_genes), " genes present in >= ", min_k, " of ",
          n_ds, " datasets")

  if (length(common_genes) == 0) stop("No genes meet the min_datasets threshold.")

  # Step 3: Meta-analyze each gene
  message("Running meta-analysis for each gene...")
  results <- do.call(rbind, lapply(common_genes, function(gene) {

    es_vals  <- sapply(es_list, function(x) x$es[gene])
    var_vals <- sapply(es_list, function(x) x$var[gene])

    # Skip genes with NA, Inf, or non-positive variance
    valid <- is.finite(es_vals) & is.finite(var_vals) & var_vals > 0
    if (sum(valid) == 0) {
      return(data.frame(
        gene = gene, pooled_ES = NA, SE = NA, CI_lower = NA, CI_upper = NA,
        z = NA, p_value = NA, tau2 = NA, Q = NA, Q_pvalue = NA, I2 = NA,
        n_datasets = 0, stringsAsFactors = FALSE
      ))
    }

    res <- .meta_gene(es_vals[valid], var_vals[valid], method = method)

    data.frame(
      gene       = gene,
      pooled_ES  = res$pooled_effect,
      SE         = res$se,
      CI_lower   = res$ci_lower,
      CI_upper   = res$ci_upper,
      z          = res$z,
      p_value    = res$p_value,
      tau2       = res$tau2,
      Q          = res$Q,
      Q_pvalue   = res$Q_pvalue,
      I2         = res$I2,
      n_datasets = sum(valid),
      stringsAsFactors = FALSE
    )
  }))

  # Step 4: FDR correction
  results$FDR <- p.adjust(results$p_value, method = "BH")

  # For continuous outcome, back-transform pooled Fisher's z to correlation
  if (outcome_type == "continuous") {
    results$pooled_r  <- fisher_z_to_r(results$pooled_ES)
    results$CI_lower_r <- fisher_z_to_r(results$CI_lower)
    results$CI_upper_r <- fisher_z_to_r(results$CI_upper)
  }

  # Sort by p-value
  results <- results[order(results$p_value), ]
  rownames(results) <- NULL

  message("Done! Found ", sum(results$FDR < 0.05, na.rm = TRUE),
          " significant genes at FDR < 0.05")

  results
}


# ============================================================================
# PART 6: Example with Simulated Data
# ============================================================================

set.seed(42)

n_genes <- 500
all_genes <- paste0("Gene_", 1:n_genes)
true_de_genes <- paste0("Gene_", 1:20)  # first 20 genes are truly DE/correlated


# ------ 6a: Binary outcome (case/control) example ------

simulate_binary_dataset <- function(n_cases, n_controls, gene_names,
                                    de_genes, de_effect = 1.0) {
  n_samples <- n_cases + n_controls

  expr <- matrix(rnorm(length(gene_names) * n_samples, mean = 6, sd = 1),
                 nrow = length(gene_names), ncol = n_samples)
  rownames(expr) <- gene_names
  colnames(expr) <- paste0("Sample_", 1:n_samples)

  class_vec <- c(rep(1, n_cases), rep(0, n_controls))

  de_idx <- which(gene_names %in% de_genes)
  for (i in de_idx) {
    effect_i <- de_effect + rnorm(1, sd = 0.2)
    expr[i, 1:n_cases] <- expr[i, 1:n_cases] + effect_i
  }

  list(expr = expr, class = class_vec)
}

datasets_binary <- list(
  simulate_binary_dataset(30, 30, all_genes, true_de_genes, de_effect = 0.8),
  simulate_binary_dataset(20, 25, all_genes, true_de_genes, de_effect = 1.0),
  simulate_binary_dataset(40, 35, all_genes, true_de_genes, de_effect = 0.7)
)

cat("\n##############################################\n")
cat("# BINARY OUTCOME: RANDOM-EFFECTS META-ANALYSIS\n")
cat("##############################################\n")
results_binary_re <- meta_analysis(datasets_binary, method = "random",
                                       outcome_type = "binary")
cat("\nTop 10 results:\n")
print(head(results_binary_re, 10))

cat("\n##############################################\n")
cat("# BINARY OUTCOME: FIXED-EFFECTS META-ANALYSIS\n")
cat("##############################################\n")
results_binary_fe <- meta_analysis(datasets_binary, method = "fixed",
                                       outcome_type = "binary")
cat("\nTop 10 results:\n")
print(head(results_binary_fe, 10))

# Performance check
cat("\n========== BINARY: PERFORMANCE ==========\n")
for (label in c("Random", "Fixed")) {
  res <- if (label == "Random") results_binary_re else results_binary_fe
  sig <- res$gene[res$FDR < 0.05]
  cat(label, "effects - Sig genes:", length(sig),
      "| TP:", sum(sig %in% true_de_genes),
      "| FP:", sum(!sig %in% true_de_genes), "\n")
}


# ------ 6b: Continuous outcome example ------

simulate_continuous_dataset <- function(n_samples, gene_names,
                                        corr_genes, true_r = 0.4) {
  # Generate a continuous outcome (e.g., age, survival time, clinical score)
  outcome <- rnorm(n_samples, mean = 50, sd = 10)

  expr <- matrix(rnorm(length(gene_names) * n_samples, mean = 6, sd = 1),
                 nrow = length(gene_names), ncol = n_samples)
  rownames(expr) <- gene_names
  colnames(expr) <- paste0("Sample_", 1:n_samples)

  # For correlated genes, inject correlation with outcome
  corr_idx <- which(gene_names %in% corr_genes)
  for (i in corr_idx) {
    r_i <- true_r + rnorm(1, sd = 0.05)
    # Generate expression correlated with outcome:
    # x = r * z_outcome + sqrt(1-r^2) * z_noise  (both standardized)
    z_outcome <- scale(outcome)[, 1]
    z_noise   <- rnorm(n_samples)
    expr[i, ] <- 6 + (r_i * z_outcome + sqrt(1 - r_i^2) * z_noise)
  }

  list(expr = expr, outcome = outcome)
}

datasets_continuous <- list(
  simulate_continuous_dataset(60, all_genes, true_de_genes, true_r = 0.35),
  simulate_continuous_dataset(45, all_genes, true_de_genes, true_r = 0.40),
  simulate_continuous_dataset(80, all_genes, true_de_genes, true_r = 0.30)
)

cat("\n####################################################\n")
cat("# CONTINUOUS OUTCOME: RANDOM-EFFECTS META-ANALYSIS\n")
cat("####################################################\n")
results_cont_re <- meta_analysis(datasets_continuous, method = "random",
                                     outcome_type = "continuous")
cat("\nTop 10 results (note pooled_r column):\n")
print(head(results_cont_re, 10))

cat("\n####################################################\n")
cat("# CONTINUOUS OUTCOME: FIXED-EFFECTS META-ANALYSIS\n")
cat("####################################################\n")
results_cont_fe <- meta_analysis(datasets_continuous, method = "fixed",
                                     outcome_type = "continuous")
cat("\nTop 10 results:\n")
print(head(results_cont_fe, 10))

# Performance check
cat("\n========== CONTINUOUS: PERFORMANCE ==========\n")
for (label in c("Random", "Fixed")) {
  res <- if (label == "Random") results_cont_re else results_cont_fe
  sig <- res$gene[res$FDR < 0.05]
  cat(label, "effects - Sig genes:", length(sig),
      "| TP:", sum(sig %in% true_de_genes),
      "| FP:", sum(!sig %in% true_de_genes), "\n")
}


# ============================================================================
# PART 7: Using with Your Own Data
# ============================================================================

# --- Binary outcome (case/control) ---
#
#   dataset <- list(
#     expr  = your_expression_matrix,   # genes in rows, samples in columns
#     class = your_class_vector          # 0 = control, 1 = case
#   )
#   datasets <- list(dataset1, dataset2, ...)
#   results  <- meta_analysis(datasets, method = "random", outcome_type = "binary")
#
# --- Continuous outcome ---
#
#   dataset <- list(
#     expr    = your_expression_matrix,  # genes in rows, samples in columns
#     outcome = your_outcome_vector       # continuous numeric (e.g., age, score)
#   )
#   datasets <- list(dataset1, dataset2, ...)
#   results  <- meta_analysis(datasets, method = "random",
#                                 outcome_type = "continuous",
#                                 cor_method = "spearman")   # default; or "pearson"
#
# Make sure:
#   - rownames(expr) are gene symbols/IDs (consistent across datasets)
#   - Expression data is log-transformed and normalized
#   - For binary: class vector length matches ncol(expr)
#   - For continuous: outcome vector length matches ncol(expr)
