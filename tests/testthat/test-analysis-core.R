# Tests for the non-meta analysis helpers in R/analysis.R and R/utils.R

# ══ geom_mean() ══════════════════════════════════════════════════════════════

test_that("geom_mean() matches the log-sum definition", {
  x <- c(1, 4, 16)
  expect_equal(geom_mean(x), exp(mean(log(x))))
})

test_that("geom_mean() excludes zeros from the log sum but keeps them in n", {
  # log-sum over positives only, divided by full length
  x <- c(0, 2, 8)
  expect_equal(geom_mean(x), exp((log(2) + log(8)) / 3))
})

test_that("geom_mean() drops NA when na.rm = TRUE", {
  expect_equal(geom_mean(c(1, 4, NA)), geom_mean(c(1, 4)))
})

test_that("geom_mean() errors on negative values", {
  expect_error(geom_mean(c(-1, 2)), "negative")
})

test_that("geom_mean() of all zeros is 0", {
  expect_equal(geom_mean(c(0, 0, 0)), 0)
})

test_that("geom_mean() of no observations is NaN", {
  expect_true(is.nan(geom_mean(c(NA, NA))))
})

test_that("geom_mean() warns and returns NA for non-numeric input", {
  expect_warning(res <- geom_mean("a"), "not numeric")
  expect_true(is.na(res))
})

# ══ get_gene_scores() ════════════════════════════════════════════════════════

.score_mat <- function() {
  matrix(c(10, 1, 5,
           12, 2, 6,
           8,  1, 4),
         nrow = 3, byrow = TRUE,
         dimnames = list(c("POS1", "POS2", "NEG1"), c("s1", "s2", "s3")))
}

test_that("get_gene_scores() returns one score per sample", {
  m <- .score_mat()
  s <- get_gene_scores(m, pos = c("POS1", "POS2"), report_missing = FALSE)
  expect_length(s, ncol(m))
  expect_named(s, colnames(m))
})

test_that("get_gene_scores() subtracts negative markers", {
  m <- .score_mat()
  both <- get_gene_scores(m, pos = "POS1", neg = "NEG1", report_missing = FALSE)
  pos  <- get_gene_scores(m, pos = "POS1", report_missing = FALSE)
  expect_true(all(both < pos))
})

test_that("get_gene_scores() reports missing genes", {
  m <- .score_mat()
  expect_message(
    get_gene_scores(m, pos = c("POS1", "NOPE"), report_missing = TRUE),
    "Missing genes.*NOPE"
  )
})

test_that("get_gene_scores() errors when no requested genes are present", {
  m <- .score_mat()
  expect_error(
    get_gene_scores(m, pos = "NOPE", report_missing = FALSE),
    "No genes"
  )
})

# ══ pct_counts_per_sample() ══════════════════════════════════════════════════

.pct_mat <- function() {
  matrix(c(10, 20,
           30, 10,
           60, 70),
         nrow = 3, byrow = TRUE,
         dimnames = list(c("MT-ND1", "RPL3", "GENE1"), c("s1", "s2")))
}

test_that("pct_counts_per_sample() computes per-sample percentages", {
  res <- pct_counts_per_sample(.pct_mat())
  expect_s3_class(res, "data.frame")
  expect_equal(res$sample, c("s1", "s2"))
  # MT-ND1 is 10/100 and 20/100 of the two samples
  expect_equal(res$pct_mito, c(10, 20))
})

test_that("pct_counts_per_sample() supports matrix return with matched attr", {
  res <- pct_counts_per_sample(.pct_mat(), return = "matrix")
  expect_true(is.matrix(res))
  expect_equal(rownames(res), c("s1", "s2"))
  expect_true("MT-ND1" %in% attr(res, "matched")$pct_mito)
})

test_that("pct_counts_per_sample() accepts explicit gene-list features", {
  res <- pct_counts_per_sample(.pct_mat(),
                               features = list(myset = c("GENE1", "RPL3")))
  expect_equal(res$myset, c(90, 80))
})

test_that("pct_counts_per_sample() errors on missing rownames or negatives", {
  m <- .pct_mat()
  rownames(m) <- NULL
  expect_error(pct_counts_per_sample(m), "rownames")
  m2 <- .pct_mat(); m2[1, 1] <- -1
  expect_error(pct_counts_per_sample(m2), "negative")
})

# ══ collapse_duplicate_rows() ════════════════════════════════════════════════

test_that("collapse_duplicate_rows() averages duplicate keys", {
  m <- matrix(c(1, 3, 5, 7, 9, 11), nrow = 3, byrow = TRUE,
              dimnames = list(c("a", "b", "c"), c("s1", "s2")))
  res <- collapse_duplicate_rows(m, c("g1", "g1", "g2"))
  expect_equal(res["g1", ], c(s1 = 3, s2 = 5))
  expect_equal(res["g2", ], c(s1 = 9, s2 = 11))
})

test_that("collapse_duplicate_rows() renames rows even without duplicates", {
  m <- matrix(1:4, nrow = 2, dimnames = list(c("a", "b"), c("s1", "s2")))
  res <- collapse_duplicate_rows(m, c("x", "y"))
  expect_equal(sort(rownames(res)), c("x", "y"))
})

test_that("collapse_duplicate_rows() drops NA-keyed rows (unique and duplicate)", {
  m <- matrix(1:8, nrow = 4, dimnames = list(letters[1:4], c("s1", "s2")))
  res <- collapse_duplicate_rows(m, c("g1", NA, "g2", "g2"))
  expect_false(any(is.na(rownames(res))))
  expect_setequal(rownames(res), c("g1", "g2"))
})

# ══ rename_rows_by_annotation() ══════════════════════════════════════════════

test_that("rename_rows_by_annotation() maps ids to names and trims versions", {
  m <- matrix(1:6, nrow = 3,
              dimnames = list(c("ENSG1.1", "ENSG2.4", "ENSG3.2"), c("s1", "s2")))
  annot <- data.frame(id   = c("ENSG1", "ENSG2", "ENSG3"),
                      name = c("A", "B", "C"),
                      stringsAsFactors = FALSE)
  res <- rename_rows_by_annotation(m, annot, trim = "\\..*$")
  expect_setequal(rownames(res), c("A", "B", "C"))
})

test_that("rename_rows_by_annotation() drops unmatched rows by default", {
  m <- matrix(1:4, nrow = 2,
              dimnames = list(c("ENSG1.1", "ENSGX.1"), c("s1", "s2")))
  annot <- data.frame(id = "ENSG1", name = "A", stringsAsFactors = FALSE)
  res <- rename_rows_by_annotation(m, annot, trim = "\\..*$")
  expect_equal(rownames(res), "A")
})

test_that("rename_rows_by_annotation() does not trim by default", {
  m <- matrix(1:4, nrow = 2,
              dimnames = list(c("ENSG1.1", "ENSG1"), c("s1", "s2")))
  annot <- data.frame(id = c("ENSG1.1", "ENSG1"), name = c("A", "B"),
                      stringsAsFactors = FALSE)
  res <- rename_rows_by_annotation(m, annot)  # trim = NULL: exact-id match
  expect_setequal(rownames(res), c("A", "B"))
})

# ══ mat_hclust() ═════════════════════════════════════════════════════════════

test_that("mat_hclust() returns leaf order and a dendrogram", {
  set.seed(1)
  m <- matrix(rnorm(40), nrow = 5,
              dimnames = list(paste0("g", 1:5), paste0("s", 1:8)))
  res <- mat_hclust(m, along = "col")
  expect_named(res, c("order", "dend"))
  expect_setequal(res$order, colnames(m))
  expect_s3_class(res$dend, "dendrogram")
})

test_that("mat_hclust() supports correlation distance and NA imputation", {
  set.seed(2)
  m <- matrix(rnorm(40), nrow = 5, dimnames = list(paste0("g", 1:5), NULL))
  m[1, 1] <- NA
  res <- mat_hclust(m, along = "row", dist_method = "pearson")
  expect_setequal(res$order, rownames(m))
})

# ══ cell_proportions() ═══════════════════════════════════════════════════════

test_that("cell_proportions() returns proportions summing to 1 per sample", {
  set.seed(3)
  df <- data.frame(
    sampleid = rep(c("S1", "S2"), each = 100),
    celltype = sample(c("T", "B", "NK"), 200, replace = TRUE)
  )
  res <- cell_proportions(df, sample_col = "sampleid", cluster_col = "celltype")
  cluster_cols <- setdiff(names(res), c("sampleid", "n_cells"))
  row_sums <- rowSums(as.matrix(res[, cluster_cols, with = FALSE]))
  expect_equal(unname(row_sums), c(1, 1))
  expect_equal(res$n_cells, c(100, 100))
})

# ══ norm_length_sizefactor() ═════════════════════════════════════════════════

test_that("norm_length_sizefactor() returns normalized RPK with size factors", {
  set.seed(4)
  counts <- matrix(rpois(50 * 6, lambda = 100), nrow = 50,
                   dimnames = list(paste0("g", 1:50), paste0("s", 1:6)))
  lengths <- stats::setNames(round(runif(50, 500, 5000)), rownames(counts))
  res <- suppressMessages(norm_length_sizefactor(counts, gene_lengths = lengths))
  expect_equal(dim(res), dim(counts))
  sf <- attr(res, "size_factors")
  expect_length(sf, ncol(counts))
  expect_true(all(is.finite(sf) & sf > 0))
})

test_that("norm_length_sizefactor() can skip length correction", {
  set.seed(5)
  counts <- matrix(rpois(50 * 4, lambda = 100), nrow = 50,
                   dimnames = list(paste0("g", 1:50), paste0("s", 1:4)))
  res <- suppressMessages(
    norm_length_sizefactor(counts, correct_length = FALSE)
  )
  expect_equal(attr(res, "length_type"), "none")
})

# ══ gene_cox() ═══════════════════════════════════════════════════════════════

test_that("gene_cox() returns summary and NULL per_covariate when univariable", {
  skip_if_not_installed("survival")
  set.seed(6)
  n <- 60
  expr <- matrix(rnorm(3 * n), nrow = 3,
                 dimnames = list(c("G1", "G2", "G3"), paste0("s", 1:n)))
  meta <- data.frame(
    time  = rexp(n, rate = 0.1),
    event = rbinom(n, 1, 0.6),
    row.names = paste0("s", 1:n)
  )
  res <- gene_cox(expr, meta, time_col = "time", event_col = "event")
  expect_named(res, c("summary", "per_covariate"))
  expect_equal(nrow(res$summary), 3)
  expect_true(all(c("hr", "hr_lo", "hr_hi", "p_value") %in% names(res$summary)))
  expect_null(res$per_covariate)
})

test_that("gene_cox() populates per_covariate when covariates supplied", {
  skip_if_not_installed("survival")
  set.seed(7)
  n <- 80
  expr <- matrix(rnorm(2 * n), nrow = 2,
                 dimnames = list(c("G1", "G2"), paste0("s", 1:n)))
  meta <- data.frame(
    time  = rexp(n, rate = 0.1),
    event = rbinom(n, 1, 0.6),
    age   = rnorm(n, 60, 10),
    row.names = paste0("s", 1:n)
  )
  res <- gene_cox(expr, meta, time_col = "time", event_col = "event",
                  covariates = "age")
  expect_s3_class(res$per_covariate, "data.frame")
  expect_true(all(res$per_covariate$covariate == "age"))
})

# ══ meta_cox() ═══════════════════════════════════════════════════════════

test_that("meta_cox() pools per-dataset gene_cox summaries", {
  # Build two synthetic gene_cox-style results for the same gene set
  mk <- function(hr, lo, hi, p) {
    list(summary = data.frame(gene = c("G1", "G2"), hr = hr,
                              hr_lo = lo, hr_hi = hi, p_value = p,
                              stringsAsFactors = FALSE))
  }
  pan <- list(
    CancerA = mk(c(1.5, 0.8), c(1.1, 0.6), c(2.0, 1.1), c(0.01, 0.3)),
    CancerB = mk(c(1.4, 0.9), c(1.0, 0.7), c(1.9, 1.2), c(0.04, 0.5))
  )
  res <- meta_cox(pan, method = "fixed")
  expect_named(res, c("summary", "per_dataset"))
  expect_setequal(res$summary$gene_set, c("G1", "G2"))
  expect_true(all(res$summary$k == 2))
  expect_true(all(res$summary$FDR >= 0 & res$summary$FDR <= 1, na.rm = TRUE))
})

# ══ gene_logistic() ══════════════════════════════════════════════════════════

test_that("gene_logistic() returns summary and NULL per_covariate when univariable", {
  set.seed(11)
  n <- 120
  expr <- matrix(rnorm(3 * n), nrow = 3,
                 dimnames = list(c("G1", "G2", "G3"), paste0("s", 1:n)))
  meta <- data.frame(resp = rbinom(n, 1, 0.5), row.names = paste0("s", 1:n))
  res  <- gene_logistic(expr, meta, event_col = "resp")
  expect_named(res, c("summary", "per_covariate"))
  expect_equal(nrow(res$summary), 3)
  expect_true(all(c("or", "or_lo", "or_hi", "log_or", "se",
                    "p_wald", "p_lrt", "p_value", "delta_aic",
                    "n", "n_events") %in% names(res$summary)))
  expect_null(res$per_covariate)
})

test_that("gene_logistic() recovers a planted association and respects `test`", {
  set.seed(12)
  n <- 200
  expr <- matrix(rnorm(2 * n), nrow = 2,
                 dimnames = list(c("RISK", "NULLG"), paste0("s", 1:n)))
  p    <- stats::plogis(1.3 * expr["RISK", ])
  meta <- data.frame(resp = rbinom(n, 1, p), row.names = paste0("s", 1:n))

  res_w <- gene_logistic(expr, meta, event_col = "resp", test = "wald")
  res_l <- gene_logistic(expr, meta, event_col = "resp", test = "lrt")
  risk  <- res_w$summary[res_w$summary$gene == "RISK", ]
  expect_gt(risk$or, 1)
  expect_lt(risk$p_value, 0.05)
  # `test` selects which p-value populates p_value; both are always reported.
  expect_equal(res_w$summary$p_value, res_w$summary$p_wald)
  expect_equal(res_l$summary$p_value, res_l$summary$p_lrt)
})

test_that("gene_logistic() populates per_covariate when covariates supplied", {
  set.seed(13)
  n <- 150
  expr <- matrix(rnorm(2 * n), nrow = 2,
                 dimnames = list(c("G1", "G2"), paste0("s", 1:n)))
  meta <- data.frame(
    resp = rbinom(n, 1, 0.5),
    age  = rnorm(n, 60, 10),
    row.names = paste0("s", 1:n)
  )
  res <- gene_logistic(expr, meta, event_col = "resp", covariates = "age")
  expect_s3_class(res$per_covariate, "data.frame")
  expect_true(all(res$per_covariate$covariate == "age"))
  expect_true(all(c("or", "or_lo", "or_hi", "p_value") %in% names(res$per_covariate)))
})

# ══ meta_logistic() ══════════════════════════════════════════════════════════

test_that("meta_logistic() pools per-dataset gene_logistic summaries", {
  # Build two synthetic gene_logistic-style results for the same gene set
  mk <- function(log_or, se, p) {
    list(summary = data.frame(
      gene   = c("G1", "G2"),
      or     = exp(log_or), or_lo = exp(log_or - 1.96 * se),
      or_hi  = exp(log_or + 1.96 * se), log_or = log_or, se = se,
      p_value = p, stringsAsFactors = FALSE))
  }
  cohorts <- list(
    C1 = mk(c(0.7, -0.1), c(0.2, 0.25), c(0.001, 0.6)),
    C2 = mk(c(0.6,  0.05), c(0.25, 0.3), c(0.02, 0.8))
  )
  res <- meta_logistic(cohorts, method = "fixed")
  expect_named(res, c("summary", "per_dataset"))
  expect_setequal(res$summary$gene_set, c("G1", "G2"))
  expect_true(all(res$summary$k == 2))
  expect_true(all(c("pooled_or", "pooled_or_lo", "pooled_or_hi") %in% names(res$summary)))
  expect_true(all(res$summary$FDR >= 0 & res$summary$FDR <= 1, na.rm = TRUE))
  # G1 has a consistent positive log-OR -> pooled OR clearly above 1
  expect_gt(res$summary$pooled_or[res$summary$gene_set == "G1"], 1)
})
