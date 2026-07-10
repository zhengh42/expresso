# ══ Shared fixtures ══════════════════════════════════════════════════════════

.make_expr <- function(n_genes = 20, n_samples = 20, seed = 1) {
  set.seed(seed)
  mat <- matrix(abs(rnorm(n_genes * n_samples)), nrow = n_genes,
                dimnames = list(paste0("G", seq_len(n_genes)),
                                paste0("S", seq_len(n_samples))))
  mat
}

# Binary dataset: cases have higher expression for first 5 genes
.make_binary_ds <- function(n_genes = 20, n_ctrl = 10, n_case = 10,
                             effect = 2, seed = 1, label = NULL) {
  set.seed(seed)
  mat <- matrix(abs(rnorm((n_ctrl + n_case) * n_genes)), nrow = n_genes,
                dimnames = list(paste0("G", seq_len(n_genes)),
                                paste0("S", seq_len(n_ctrl + n_case))))
  mat[1:5, (n_ctrl + 1):(n_ctrl + n_case)] <-
    mat[1:5, (n_ctrl + 1):(n_ctrl + n_case)] + effect
  meta_dataset(mat, class = c(rep(0, n_ctrl), rep(1, n_case)), label = label)
}

# Continuous dataset: first 5 genes correlated with outcome
.make_continuous_ds <- function(n_genes = 20, n_samples = 30, seed = 1,
                                label = NULL) {
  set.seed(seed)
  outcome <- rnorm(n_samples)
  mat <- matrix(rnorm(n_genes * n_samples), nrow = n_genes,
                dimnames = list(paste0("G", seq_len(n_genes)),
                                paste0("S", seq_len(n_samples))))
  mat[1:5, ] <- mat[1:5, ] + outer(rep(1, 5), outcome) * 2
  meta_dataset(mat, outcome = outcome, label = label)
}

# ══ meta_dataset() ════════════════════════════════════════════════════════════

test_that("meta_dataset() returns a meta_dataset object", {
  mat <- .make_expr()
  ds  <- meta_dataset(mat, class = c(rep(0, 10), rep(1, 10)))
  expect_s3_class(ds, "meta_dataset")
  expect_named(ds, c("expr", "class", "outcome", "label"))
})

test_that("meta_dataset() errors when expr is not a matrix", {
  expect_error(meta_dataset(data.frame(a = 1:5)), "`expr` must be a matrix")
})

test_that("meta_dataset() errors when expr has no rownames", {
  mat <- matrix(1:20, nrow = 4)
  expect_error(meta_dataset(mat), "rownames")
})

test_that("meta_dataset() errors when class length mismatches ncol", {
  mat <- .make_expr(n_samples = 10)
  expect_error(meta_dataset(mat, class = rep(0, 5)), "length")
})

test_that("meta_dataset() errors when class contains invalid values", {
  mat <- .make_expr(n_samples = 10)
  expect_error(meta_dataset(mat, class = rep(2, 10)), "0 \\(control\\) and 1 \\(case\\)")
})

test_that("meta_dataset() errors when outcome is non-numeric", {
  mat <- .make_expr(n_samples = 10)
  expect_error(meta_dataset(mat, outcome = letters[1:10]), "numeric")
})

test_that("meta_dataset() errors when outcome length mismatches ncol", {
  mat <- .make_expr(n_samples = 10)
  expect_error(meta_dataset(mat, outcome = 1:5), "length")
})

test_that("meta_dataset() stores label correctly", {
  mat <- .make_expr(n_samples = 10)
  ds  <- meta_dataset(mat, class = rep(c(0, 1), 5), label = "GSE123")
  expect_equal(ds$label, "GSE123")
})

test_that("print.meta_dataset() works without error", {
  ds <- .make_binary_ds(label = "test")
  expect_output(print(ds), "meta_dataset")
  expect_output(print(ds), "test")
  expect_output(print(ds), "cases")
})

# ══ gene_hedges_g() ═══════════════════════════════════════════════════════════

test_that("gene_hedges_g() returns named es and var vectors", {
  mat <- .make_expr()
  res <- gene_hedges_g(mat, class_vector = c(rep(0, 10), rep(1, 10)))
  expect_named(res, c("es", "var"))
  expect_length(res$es, nrow(mat))
  expect_equal(names(res$es), rownames(mat))
  expect_length(res$var, nrow(mat))
})

test_that("gene_hedges_g() variances are positive", {
  mat <- .make_expr()
  res <- gene_hedges_g(mat, class_vector = c(rep(0, 10), rep(1, 10)))
  expect_true(all(res$var > 0, na.rm = TRUE))
})

test_that("gene_hedges_g() effect direction is correct", {
  set.seed(99)
  n <- 20
  mat <- matrix(c(rep(0, n / 2), rep(5, n / 2)), nrow = 1,
                dimnames = list("G1", paste0("S", 1:n)))
  mat <- mat + matrix(rnorm(n, sd = 0.1), nrow = 1)
  res <- gene_hedges_g(mat, class_vector = c(rep(0, n / 2), rep(1, n / 2)))
  expect_gt(res$es["G1"], 0)
})

test_that("gene_hedges_g() Hedges' g ≈ 0 when groups are identical", {
  set.seed(42)
  mat <- matrix(rnorm(200), nrow = 10,
                dimnames = list(paste0("G", 1:10), paste0("S", 1:20)))
  res <- gene_hedges_g(mat, class_vector = c(rep(0, 10), rep(1, 10)))
  # With truly random data most effects should be small
  expect_lt(mean(abs(res$es), na.rm = TRUE), 1.5)
})

test_that("gene_hedges_g() errors when expr_matrix has no rownames", {
  mat <- matrix(1:20, nrow = 2)
  expect_error(gene_hedges_g(mat, c(0, 0, 0, 0, 0, 1, 1, 1, 1, 1)), "rownames")
})

test_that("gene_hedges_g() errors when groups have fewer than 2 samples", {
  mat <- .make_expr(n_samples = 5)
  expect_error(gene_hedges_g(mat, class_vector = c(0, 1, 1, 1, 1)), "at least 2")
})

test_that("gene_hedges_g() returns NA for zero-variance genes", {
  set.seed(1)
  mat <- rbind(const = rep(1, 20), G2 = rnorm(20))
  dimnames(mat) <- list(c("const", "G2"), paste0("S", 1:20))
  res <- gene_hedges_g(mat, class_vector = c(rep(0, 10), rep(1, 10)))
  expect_true(is.na(res$es["const"]))
  expect_true(is.na(res$var["const"]))
})

# ══ gene_fishers_z() ══════════════════════════════════════════════════════════

test_that("gene_fishers_z() returns named es and var vectors", {
  mat <- .make_expr(n_samples = 30)
  out <- rnorm(30)
  res <- gene_fishers_z(mat, outcome = out)
  expect_named(res, c("es", "var"))
  expect_length(res$es, nrow(mat))
  expect_equal(names(res$es), rownames(mat))
})

test_that("gene_fishers_z() Pearson variances equal 1/(n-3)", {
  mat <- .make_expr(n_genes = 5, n_samples = 20)
  res <- gene_fishers_z(mat, outcome = rnorm(20), cor_method = "pearson")
  expect_equal(unname(res$var), rep(1 / (20 - 3), 5), tolerance = 1e-10)
})

test_that("gene_fishers_z() Spearman variances carry the Bonett-Wright correction", {
  mat <- .make_expr(n_genes = 5, n_samples = 20)
  out <- rnorm(20)
  res <- gene_fishers_z(mat, outcome = out, cor_method = "spearman")
  r_manual <- apply(mat, 1, function(g) cor(g, out, method = "spearman"))
  expected <- (1 + r_manual^2 / 2) / (20 - 3)   # Bonett & Wright (2000)
  expect_equal(unname(res$var), unname(expected), tolerance = 1e-10)
  # correction is strictly >= the Pearson value, with equality only at r = 0
  expect_true(all(res$var >= 1 / (20 - 3) - 1e-12))
})

test_that("gene_fishers_z() z is atanh(r)", {
  set.seed(7)
  mat <- .make_expr(n_genes = 1, n_samples = 30)
  out <- rnorm(30)
  res <- gene_fishers_z(mat, outcome = out)
  r_manual <- cor(as.numeric(mat), out, method = "spearman")
  expect_equal(unname(res$es[1]), atanh(r_manual), tolerance = 1e-8)
})

test_that("gene_fishers_z() errors when fewer than 4 samples", {
  mat <- .make_expr(n_genes = 5, n_samples = 3)
  expect_error(gene_fishers_z(mat, outcome = 1:3), "at least 4")
})

test_that("gene_fishers_z() errors when outcome length mismatches ncol", {
  mat <- .make_expr(n_samples = 20)
  expect_error(gene_fishers_z(mat, outcome = 1:10), "ncol")
})

test_that("gene_fishers_z() detects positive correlation direction", {
  set.seed(5)
  n <- 40
  out <- rnorm(n)
  mat <- matrix(out + rnorm(n, sd = 0.1), nrow = 1,
                dimnames = list("G1", paste0("S", 1:n)))
  res <- gene_fishers_z(mat, outcome = out)
  expect_gt(res$es["G1"], 1)   # strong positive z
})

# ══ fisher_z_to_r() ═══════════════════════════════════════════════════════════

test_that("fisher_z_to_r() is the inverse of atanh", {
  z <- c(-2, -1, 0, 0.5, 1, 2)
  expect_equal(fisher_z_to_r(z), tanh(z))
})

test_that("fisher_z_to_r() maps 0 to 0", {
  expect_equal(fisher_z_to_r(0), 0)
})

# ══ meta_analysis() — binary ══════════════════════════════════════════════════

test_that("meta_analysis() returns list with summary and per_dataset", {
  ds_list <- list(
    .make_binary_ds(seed = 1),
    .make_binary_ds(seed = 2),
    .make_binary_ds(seed = 3)
  )
  res <- suppressMessages(meta_analysis(ds_list, outcome_type = "binary"))
  expect_named(res, c("summary", "per_dataset"))
})

test_that("meta_analysis() summary has required columns (binary)", {
  ds_list <- list(.make_binary_ds(seed = 1), .make_binary_ds(seed = 2))
  res <- suppressMessages(meta_analysis(ds_list, outcome_type = "binary"))
  expected_cols <- c("gene", "pooled_ES", "SE", "CI_lower", "CI_upper",
                     "z", "p_value", "tau2", "Q", "Q_pvalue", "I2",
                     "n_datasets", "FDR")
  expect_true(all(expected_cols %in% names(res$summary)))
})

test_that("meta_analysis() per_dataset has required columns", {
  ds_list <- list(.make_binary_ds(seed = 1), .make_binary_ds(seed = 2))
  res <- suppressMessages(meta_analysis(ds_list, outcome_type = "binary"))
  expected_cols <- c("gene", "dataset", "n_total", "ES", "SE",
                     "CI_lower", "CI_upper", "z", "p_value")
  expect_true(all(expected_cols %in% names(res$per_dataset)))
})

test_that("meta_analysis() CI contains pooled_ES", {
  ds_list <- list(.make_binary_ds(seed = 1), .make_binary_ds(seed = 2))
  res <- suppressMessages(meta_analysis(ds_list))
  expect_true(all(res$summary$CI_lower <= res$summary$pooled_ES + 1e-10, na.rm = TRUE))
  expect_true(all(res$summary$CI_upper >= res$summary$pooled_ES - 1e-10, na.rm = TRUE))
})

test_that("meta_analysis() detects up-regulated genes correctly (binary)", {
  # G1-G5 up-regulated with large effect; run 3 datasets
  ds_list <- lapply(1:3, function(s) .make_binary_ds(effect = 3, seed = s))
  res <- suppressMessages(meta_analysis(ds_list, outcome_type = "binary"))
  top5 <- head(res$summary$gene, 5)
  expect_true(length(intersect(top5, paste0("G", 1:5))) >= 3)
})

test_that("meta_analysis() n_datasets matches number of valid studies", {
  ds_list <- lapply(1:3, function(s) .make_binary_ds(seed = s))
  res <- suppressMessages(meta_analysis(ds_list))
  expect_true(all(res$summary$n_datasets <= 3))
  expect_true(all(res$summary$n_datasets >= 1, na.rm = TRUE))
})

test_that("meta_analysis() FDR is in [0, 1]", {
  ds_list <- lapply(1:2, function(s) .make_binary_ds(seed = s))
  res <- suppressMessages(meta_analysis(ds_list))
  fdr <- res$summary$FDR[!is.na(res$summary$FDR)]
  expect_true(all(fdr >= 0 & fdr <= 1))
})

test_that("meta_analysis() min_datasets filters genes correctly", {
  # Two datasets share all genes; min_datasets = 2 should keep all
  ds1 <- .make_binary_ds(n_genes = 10, seed = 1)
  # Dataset with different genes
  set.seed(99)
  mat2 <- matrix(abs(rnorm(100)), nrow = 10,
                 dimnames = list(paste0("X", 1:10), paste0("S", 1:10)))
  ds2 <- meta_dataset(mat2, class = rep(c(0, 1), 5))

  # min_datasets = 1 → all genes from both
  res1 <- suppressMessages(meta_analysis(list(ds1, ds2), min_datasets = 1))
  expect_equal(nrow(res1$summary), 20)

  # min_datasets = 2 → no genes in common → error
  expect_error(
    suppressMessages(meta_analysis(list(ds1, ds2), min_datasets = 2)),
    "No genes"
  )
})

test_that("meta_analysis() uses dataset labels in per_dataset", {
  ds_list <- list(
    .make_binary_ds(seed = 1, label = "studyA"),
    .make_binary_ds(seed = 2, label = "studyB")
  )
  res <- suppressMessages(meta_analysis(ds_list))
  expect_true("studyA" %in% res$per_dataset$dataset)
  expect_true("studyB" %in% res$per_dataset$dataset)
})

test_that("meta_analysis() fixed effects gives same direction as random effects", {
  ds_list <- lapply(1:3, function(s) .make_binary_ds(effect = 2, seed = s))
  res_r <- suppressMessages(meta_analysis(ds_list, method = "random"))
  res_f <- suppressMessages(meta_analysis(ds_list, method = "fixed"))
  # Both should rank G1-G5 among top hits
  top_r <- head(res_r$summary$gene, 5)
  top_f <- head(res_f$summary$gene, 5)
  expect_gt(length(intersect(top_r, top_f)), 2)
})

test_that("meta_analysis() works with a single common gene", {
  ds_list <- lapply(1:3, function(s) {
    set.seed(s)
    mat <- matrix(abs(rnorm(20)), nrow = 1,
                  dimnames = list("G1", paste0("S", 1:20)))
    meta_dataset(mat, class = rep(c(0L, 1L), 10))
  })
  res <- suppressMessages(meta_analysis(ds_list, outcome_type = "binary"))
  expect_equal(nrow(res$summary), 1L)
  expect_equal(res$summary$gene, "G1")
  expect_equal(nrow(res$per_dataset), 3L)
})

test_that("meta_analysis() errors on non-meta_dataset input", {
  expect_error(meta_analysis(list(list(a = 1))), "meta_dataset")
})

test_that("meta_analysis() errors on empty list", {
  expect_error(meta_analysis(list()), "non-empty list")
})

# ══ meta_analysis() — continuous ══════════════════════════════════════════════

test_that("meta_analysis() continuous returns pooled_r columns", {
  ds_list <- lapply(1:2, function(s) .make_continuous_ds(seed = s))
  res <- suppressMessages(
    meta_analysis(ds_list, outcome_type = "continuous", cor_method = "pearson")
  )
  expect_true(all(c("pooled_r", "CI_lower_r", "CI_upper_r") %in% names(res$summary)))
})

test_that("meta_analysis() continuous pooled_r is in [-1, 1]", {
  ds_list <- lapply(1:3, function(s) .make_continuous_ds(seed = s))
  res <- suppressMessages(
    meta_analysis(ds_list, outcome_type = "continuous")
  )
  r <- res$summary$pooled_r[!is.na(res$summary$pooled_r)]
  expect_true(all(r >= -1 & r <= 1))
})

test_that("meta_analysis() continuous detects positively-correlated genes", {
  ds_list <- lapply(1:3, function(s) .make_continuous_ds(seed = s))
  res <- suppressMessages(
    meta_analysis(ds_list, outcome_type = "continuous")
  )
  # G1-G5 are constructed with positive correlation
  top5 <- head(res$summary$gene[res$summary$pooled_r > 0], 5)
  expect_gt(length(intersect(top5, paste0("G", 1:5))), 2)
})

test_that("meta_analysis() continuous per_dataset includes r columns", {
  ds_list <- lapply(1:2, function(s) .make_continuous_ds(seed = s))
  res <- suppressMessages(
    meta_analysis(ds_list, outcome_type = "continuous")
  )
  expect_true(all(c("r", "CI_lower_r", "CI_upper_r") %in% names(res$per_dataset)))
  r_vals <- res$per_dataset$r[!is.na(res$per_dataset$r)]
  expect_true(all(r_vals >= -1 & r_vals <= 1))
})

# ══ meta_corr() ═══════════════════════════════════════════════════════════════

.make_corr_df <- function(n_batches = 4, n_per_batch = 15, seed = 1) {
  set.seed(seed)
  n_total <- n_batches * n_per_batch
  x <- rnorm(n_total)
  data.frame(
    A     = x + rnorm(n_total, sd = 0.3),
    B     = x + rnorm(n_total, sd = 0.3),   # strongly correlated with A
    C     = rnorm(n_total),                  # unrelated
    batch = rep(paste0("B", 1:n_batches), each = n_per_batch)
  )
}

test_that("meta_corr() returns list with summary and per_batch", {
  df  <- .make_corr_df()
  res <- meta_corr(df, vars = c("A", "B", "C"), batch = "batch")
  expect_named(res, c("summary", "per_batch"))
})

test_that("meta_corr() summary columns carry the chosen method suffix", {
  df  <- .make_corr_df()
  res <- meta_corr(df, vars = c("A", "B", "C"), batch = "batch")  # default random
  expected <- c("var1", "var2", "k", "n_total",
                "r_random", "se_random", "p_random",
                "ci_random_lo", "ci_random_hi",
                "Q", "Q_pvalue", "tau2", "I2", "FDR_random")
  expect_true(all(expected %in% names(res$summary)))
  # fixed-effect columns are absent under the default (random) model
  expect_false(any(grepl("_fixed", names(res$summary))))

  res_f <- meta_corr(df, vars = c("A", "B", "C"), batch = "batch",
                     method = "fixed")
  expect_true(all(c("r_fixed", "se_fixed", "p_fixed", "ci_fixed_lo",
                    "ci_fixed_hi", "FDR_fixed") %in% names(res_f$summary)))
  expect_false(any(grepl("_random", names(res_f$summary))))
})

test_that("meta_corr() fixed and random effects agree in direction", {
  df  <- .make_corr_df()
  res_r <- meta_corr(df, vars = c("A", "B", "C"), batch = "batch",
                     method = "random")
  res_f <- meta_corr(df, vars = c("A", "B", "C"), batch = "batch",
                     method = "fixed")
  ok <- !is.na(res_r$summary$r_random) & !is.na(res_f$summary$r_fixed)
  expect_equal(sign(res_r$summary$r_random[ok]),
               sign(res_f$summary$r_fixed[ok]))
})

test_that("meta_corr() has one row per variable pair", {
  df  <- .make_corr_df()
  res <- meta_corr(df, vars = c("A", "B", "C"), batch = "batch")
  # combn(3, 2) = 3 pairs
  expect_equal(nrow(res$summary), 3)
})

test_that("meta_corr() per_batch has one row per (pair, batch)", {
  df  <- .make_corr_df(n_batches = 4)
  res <- meta_corr(df, vars = c("A", "B"), batch = "batch")
  expect_equal(nrow(res$per_batch), 4)
})

test_that("meta_corr() r values are in [-1, 1]", {
  df  <- .make_corr_df()
  res <- meta_corr(df, vars = c("A", "B", "C"), batch = "batch")
  r_random <- res$summary$r_random[!is.na(res$summary$r_random)]
  expect_true(all(r_random >= -1 & r_random <= 1))
})

test_that("meta_corr() detects strong positive correlation", {
  df  <- .make_corr_df()
  res <- meta_corr(df, vars = c("A", "B", "C"), batch = "batch")
  ab_row <- res$summary[res$summary$var1 == "A" & res$summary$var2 == "B", ]
  expect_gt(ab_row$r_random, 0.5)
})

test_that("meta_corr() k matches number of batches contributing", {
  df  <- .make_corr_df(n_batches = 4)
  res <- meta_corr(df, vars = c("A", "B"), batch = "batch")
  expect_equal(res$summary$k, 4L)
})

test_that("meta_corr() FDR is in [0, 1]", {
  df  <- .make_corr_df()
  res <- meta_corr(df, vars = c("A", "B", "C"), batch = "batch")
  fdr <- res$summary$FDR_random
  fdr <- fdr[!is.na(fdr)]
  expect_true(all(fdr >= 0 & fdr <= 1))
})

test_that("meta_corr() min_batches filters pairs with too few batches", {
  df  <- .make_corr_df(n_batches = 3)
  # min_batches = 4 > 3 available → summary row gets NA
  res <- meta_corr(df, vars = c("A", "B"), batch = "batch", min_batches = 4L)
  expect_true(is.na(res$summary$r_random))
})

test_that("meta_corr() min_n excludes small batches", {
  set.seed(42)
  df <- data.frame(
    A     = rnorm(20),
    B     = rnorm(20),
    batch = c(rep("big", 15), rep("tiny", 5))
  )
  res_default <- meta_corr(df, vars = c("A", "B"), batch = "batch",
                            min_n = 4L)
  res_strict  <- meta_corr(df, vars = c("A", "B"), batch = "batch",
                            min_n = 10L)
  # Default includes both batches; strict only the big one
  expect_equal(nrow(res_default$per_batch), 2L)
  expect_equal(nrow(res_strict$per_batch),  1L)
})

test_that("meta_corr() errors when min_n < 3", {
  df <- .make_corr_df()
  expect_error(meta_corr(df, vars = c("A", "B"), batch = "batch", min_n = 2L),
               "min_n must be >= 3")
})

test_that("meta_corr() errors when vars are missing from df", {
  df <- .make_corr_df()
  expect_error(meta_corr(df, vars = c("A", "Z"), batch = "batch"),
               "Z")
})

test_that("meta_corr() spearman and pearson give similar direction", {
  df  <- .make_corr_df()
  res_sp <- meta_corr(df, vars = c("A", "B"), batch = "batch", cor_method = "spearman")
  res_pe <- meta_corr(df, vars = c("A", "B"), batch = "batch", cor_method = "pearson")
  expect_equal(sign(res_sp$summary$r_random), sign(res_pe$summary$r_random))
})
