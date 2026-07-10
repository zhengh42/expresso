# ---------------------------------------------------------------------------
# Gene score computation
# ---------------------------------------------------------------------------

#' Geometric mean 
#'
#' Computes the geometric mean using the log-sum method to avoid numerical
#' overflow. Zeros are excluded from the log sum but included in the
#' denominator, making this suitable for sparse expression matrices where zeros
#' represent dropout rather than true absences.
#'
#' @param x A numeric, complex, or logical vector.
#' @param na.rm Logical. Remove `NA` values before computing. Default `TRUE`.
#'
#' @return A single numeric value.
#' @export
geom_mean <- function(x, na.rm = TRUE) {
  if (!is.numeric(x) && !is.complex(x) && !is.logical(x)) {
    warning("argument is not numeric or logical: returning NA")
    return(as.numeric(NA))
  }
  if (na.rm) x <- x[!is.na(x)]
  if (any(x < 0)) stop("'x' contains negative value(s)")
  if (length(x) == 0) return(NaN)      # no observations: undefined
  if (!any(x > 0))    return(0)        # all zeros: geometric mean is 0
  # log-sum method avoids overflow from prod(x)^(1/n)
  exp(sum(log(x[x > 0])) / length(x))
}

#' Compute gene signature scores
#'
#' Scores each sample (column) of a genes \eqn{\times} samples matrix using the
#' geometric mean of positive-marker genes minus the geometric mean of
#' negative-marker genes. Genes absent from the matrix are dropped after an
#' informational message.
#'
#' @param mat A numeric matrix with genes as rows and samples as columns.
#' @param pos Character vector of positive-marker gene names.
#' @param neg Character vector of negative-marker gene names. Use
#'   `character(0)` (default) for a purely positive score.
#' @param make_positive Logical. If `mat` contains negative values, shift all
#'   values by the minimum so they become non-negative before scoring.
#'   Default `TRUE`.
#' @param report_missing Logical. Emit a message listing genes requested but
#'   absent from `mat`. Default `TRUE`.
#'
#' @return A named numeric vector of scores, one per sample (column of `mat`).
#' @export
get_gene_scores <- function(mat,
                            pos,
                            neg            = character(0),
                            make_positive  = TRUE,
                            report_missing = TRUE) {
  if (report_missing) {
    missing <- setdiff(unique(c(pos, neg)), rownames(mat))
    if (length(missing))
      message("Missing genes: ", paste(missing, collapse = ", "))
  }

  pos <- pos[pos %in% rownames(mat)]
  neg <- neg[neg %in% rownames(mat)]

  if (length(pos) == 0 && length(neg) == 0)
    stop("No genes from 'pos' or 'neg' are present in 'mat'.")

  if (make_positive && any(mat < 0, na.rm = TRUE))
    mat <- mat - min(mat, na.rm = TRUE)

  if (length(pos) >= 1 && length(neg) >= 1) {
    pos_scores <- apply(mat[pos, , drop = FALSE], 2, geom_mean, na.rm = TRUE)
    neg_scores <- apply(mat[neg, , drop = FALSE], 2, geom_mean, na.rm = TRUE)
    scores     <- pos_scores - neg_scores

    # If only one side is NaN, fall back to the other side alone
    pos_only <- is.nan(scores) & !is.nan(pos_scores) &  is.nan(neg_scores)
    neg_only <- is.nan(scores) &  is.nan(pos_scores) & !is.nan(neg_scores)
    scores[pos_only] <- pos_scores[pos_only]
    scores[neg_only] <- neg_scores[neg_only]
  } else if (length(pos) >= 1) {
    scores <- apply(mat[pos, , drop = FALSE], 2, geom_mean, na.rm = TRUE)
  } else {
    scores <- -apply(mat[neg, , drop = FALSE], 2, geom_mean, na.rm = TRUE)
  }

  scores
}

# ---------------------------------------------------------------------------
# Quality-control metrics
# ---------------------------------------------------------------------------

#' Per-sample percentage of counts from gene sets (mito / ribo / hemoglobin / ...)
#'
#' For each sample (column of `mat`), computes the percentage of total counts
#' contributed by genes matching one or more user-defined feature sets. By
#' default returns mitochondrial, ribosomal-protein, hemoglobin, and rRNA
#' percentages using human gene-symbol regexes; supply `features` to override
#' (e.g. for mouse, use lowercase patterns).
#'
#' Note on overlaps: `pct_ribo` covers cytoplasmic ribosomal *protein* genes
#' (`RPS*` / `RPL*`), while `pct_rrna` covers nuclear-encoded ribosomal *RNA*
#' genes (`RNA5S*`, `RNA5-8S*`, `RNA18S*`, `RNA28S*`, `RNA45S*`).
#' Mitochondrial rRNAs (`MT-RNR1/2`) are counted under `pct_mito`.
#'
#' @param mat A numeric counts matrix with genes as rows (rownames = gene
#'   symbols or ids) and samples as columns. Negative values are not allowed.
#' @param features Named list of feature sets. Each element is either a regex
#'   string matched against `rownames(mat)`, or a character vector of explicit
#'   gene names. List names become column names in the output (e.g.
#'   `"pct_mito"`).
#' @param ignore_case Logical. Case-insensitive regex matching. Default `FALSE`.
#' @param return Either `"data.frame"` (default; long-friendly with a `sample`
#'   column) or `"matrix"` (samples x features numeric matrix).
#'
#' @return A data frame or matrix of percentages (0-100), one row per sample
#'   and one column per entry in `features`. An attribute `"matched"` lists
#'   the matched gene names per feature set for inspection.
#' @export
pct_counts_per_sample <- function(mat,
                                  features = list(
                                    pct_mito = "^MT-",
                                    pct_ribo = "^RP[SL]",
                                    pct_hb   = "^HB[ABDEGMQZ][0-9]?$",
                                    pct_rrna = "^RNA(5S|5-8S|18S|28S|45S)"
                                  ),
                                  ignore_case = FALSE,
                                  return      = c("data.frame", "matrix")) {
  return <- match.arg(return)
  if (is.null(rownames(mat))) stop("`mat` must have rownames (gene names).")
  if (!is.list(features) || is.null(names(features)) || any(!nzchar(names(features))))
    stop("`features` must be a named list.")
  if (any(mat < 0, na.rm = TRUE)) stop("`mat` contains negative values.")

  total <- colSums(mat, na.rm = TRUE)

  matched <- lapply(features, function(f) {
    # Length-1 character is treated as a regex; longer vectors as gene lists
    if (is.character(f) && length(f) == 1) {
      grep(f, rownames(mat), value = TRUE, ignore.case = ignore_case)
    } else {
      intersect(as.character(f), rownames(mat))
    }
  })

  pct <- vapply(matched, function(g) {
    if (length(g) == 0) return(rep(0, ncol(mat)))
    sub_sums <- colSums(mat[g, , drop = FALSE], na.rm = TRUE)
    100 * sub_sums / total
  }, numeric(ncol(mat)))

  # Single sample collapses to a vector; restore matrix shape
  if (is.null(dim(pct))) pct <- matrix(pct, nrow = ncol(mat),
                                       dimnames = list(colnames(mat), names(features)))
  rownames(pct) <- colnames(mat)

  if (return == "matrix") {
    attr(pct, "matched") <- matched
    return(pct)
  }
  out <- data.frame(sample = rownames(pct), pct, row.names = NULL,
                    check.names = FALSE, stringsAsFactors = FALSE)
  attr(out, "matched") <- matched
  out
}

# ---------------------------------------------------------------------------
# Count matrix preprocessing
# ---------------------------------------------------------------------------

#' Rename matrix rows via an annotation table, collapsing duplicates
#'
#' Optionally trims a suffix from the row names of `mat` via `trim` (e.g.
#' `ENSG00000000003.15` -> `ENSG00000000003`), looks up a replacement label in
#' `annot[[key_col]]` -> `annot[[value_col]]` (e.g. ENSEMBL id -> gene name),
#' and collapses rows that map to the same label by mean or geometric mean.
#'
#' @param mat        A numeric matrix with named rows (e.g. counts, TPM).
#' @param annot      A data frame / data.table with the lookup columns below.
#' @param key_col    Column in `annot` matched against the (trimmed) row names
#'   of `mat`. Default `"id"`.
#' @param value_col  Column in `annot` providing the new row name. Default
#'   `"name"`.
#' @param trim       Regex applied via [base::sub()] to row names of `mat`
#'   before matching, or `NULL` (default) to skip trimming. Pass `"\\..*$"` to
#'   strip an ENSEMBL-style version suffix (e.g. `ENSG00000000003.15` ->
#'   `ENSG00000000003`).
#' @param agg        Aggregation for rows that collapse to the same
#'   `value_col`: `"mean"` (default) or `"geom_mean"` (see [geom_mean()]).
#' @param drop_unmatched Logical. Drop rows whose trimmed id is missing from
#'   `annot[[key_col]]` or whose `value_col` value is `NA`/empty. Default `TRUE`.
#'
#' @return A numeric matrix with rows named by `annot[[value_col]]`.
#' @export
rename_rows_by_annotation <- function(mat,
                                      annot,
                                      key_col        = "id",
                                      value_col      = "name",
                                      trim           = NULL,
                                      agg            = c("mean", "geom_mean"),
                                      drop_unmatched = TRUE) {
  agg <- match.arg(agg)
  if (is.null(rownames(mat))) stop("`mat` must have rownames.")
  annot <- as.data.frame(annot)
  .check_cols(annot, c(key_col, value_col), arg_name = "annot")

  ids <- rownames(mat)
  if (!is.null(trim)) ids <- sub(trim, "", ids)

  # Build id -> label lookup; keep first non-NA label per id to be deterministic
  k <- as.character(annot[[key_col]])
  v <- as.character(annot[[value_col]])
  ok <- !is.na(k) & nzchar(k)
  k <- k[ok]; v <- v[ok]
  lut <- v[!duplicated(k)]
  names(lut) <- k[!duplicated(k)]

  new_keys <- lut[ids]
  if (drop_unmatched) {
    keep <- !is.na(new_keys) & nzchar(new_keys)
    if (!any(keep)) stop("No rows of `mat` matched `annot[[\"", key_col, "\"]]`.")
    mat <- mat[keep, , drop = FALSE]
    new_keys <- new_keys[keep]
  }

  collapse_duplicate_rows(mat, new_keys, agg = agg)
}

#' Collapse duplicate rows
#'
#' Given a genes \eqn{\times} samples matrix and a key vector of target row
#' names, rows sharing the same key are collapsed into a single row by column-
#' wise aggregation. With the default `agg = "mean"`, `NA` values within a
#' duplicate group are first imputed with the within-group column mean before
#' averaging; with `agg = "geom_mean"`, [geom_mean()] is applied per column
#' with `na.rm = TRUE`. Rows whose key is `NA` are removed.
#'
#' @param mat A numeric matrix with named rows.
#' @param keys Character vector of length `nrow(mat)` giving the target row
#'   name for each row. Rows with the same key value are merged.
#' @param agg Aggregation for duplicate groups: `"mean"` (default) or
#'   `"geom_mean"` (see [geom_mean()]).
#'
#' @return A numeric matrix with unique, non-`NA` row names.
#' @export
collapse_duplicate_rows <- function(mat, keys, agg = c("mean", "geom_mean")) {
  agg <- match.arg(agg)
  stopifnot(length(keys) == nrow(mat))

  # Drop rows with an NA key up front (applies to unique and duplicate rows alike)
  if (anyNA(keys)) {
    keep <- !is.na(keys)
    mat  <- mat[keep, , drop = FALSE]
    keys <- keys[keep]
  }
  if (!anyDuplicated(keys)) {
    rownames(mat) <- as.character(keys)
    return(mat)
  }

  dup_vals <- unique(keys[duplicated(keys)])
  is_dup   <- keys %in% dup_vals

  # Non-duplicate rows: rename directly
  unique_mat           <- mat[!is_dup, , drop = FALSE]
  rownames(unique_mat) <- as.character(keys[!is_dup])

  merged <- do.call(rbind, lapply(dup_vals, function(val) {
    rows <- mat[which(keys == val), , drop = FALSE]
    if (agg == "mean") {
      # Impute within-group NA with column mean then average
      if (anyNA(rows)) {
        rows <- apply(rows, 2, function(col) {
          col[is.na(col)] <- mean(col, na.rm = TRUE)
          col
        })
      }
      colMeans(rows)
    } else {
      apply(rows, 2, geom_mean, na.rm = TRUE)
    }
  }))
  rownames(merged) <- dup_vals

  # NA keys were dropped up front, so both blocks have valid rownames.
  rbind(unique_mat, merged)
}

#' Filter low-expressed genes and apply variance-stabilising transformation
#'
#' Removes genes that fail a minimum-expression threshold, then applies
#' [DESeq2::varianceStabilizingTransformation()] to the filtered count matrix.
#'
#' @param mat Integer (or coercible) matrix of raw read counts, genes × samples.
#' @param min_count Minimum count threshold per sample. Genes are kept when
#'   they reach this count in at least `min_frac` of samples. Default `1`.
#' @param min_frac Minimum fraction of samples that must satisfy `min_count`.
#'   Value in \[0, 1\]. Default `0.6`.
#' @param blind Passed to [DESeq2::varianceStabilizingTransformation()].
#'   `TRUE` (default) performs blind dispersion estimation, appropriate for QC
#'   and unsupervised analysis. Set to `FALSE` when a `DESeqDataSet` with a
#'   design formula has already been fitted.
#' @param fit_type Dispersion fitting strategy passed to
#'   [DESeq2::varianceStabilizingTransformation()]. One of `"parametric"`
#'   (default), `"local"`, or `"mean"`.
#' @param min_sample_total Minimum total count per sample. Samples with a
#'   library size below this threshold are removed before VST. Default `1`
#'   (removes only completely empty samples).
#' @param size_factor_type Size factor estimation method passed to
#'   `DESeq2::estimateSizeFactors()`. One of `"ratio"` (default, standard
#'   geometric-mean method), `"poscounts"` (robust to zeros), or `"iterate"`.
#'
#' @return A numeric matrix of VST-transformed values, genes × samples.
#' @export
#'
#' @examples
#' \dontrun{
#' vst_mat <- vst_counts(raw_counts, min_count = 1, min_frac = 0.6)
#' }
vst_counts <- function(mat, min_count = 1, min_frac = 0.6,
                        min_sample_total = 1,
                        blind = TRUE, fit_type = "parametric",
                        size_factor_type = "ratio") {
  if (!requireNamespace("DESeq2", quietly = TRUE))
    rlang::abort("Package 'DESeq2' is required. Install with: BiocManager::install('DESeq2')")
  if (!is.matrix(mat) && !is.data.frame(mat))
    stop("`mat` must be a matrix or data frame.")
  if (min_frac < 0 || min_frac > 1)
    stop("`min_frac` must be in [0, 1].")

  # Coerce to matrix: downstream integer casting and DESeq2 require a matrix.
  if (is.data.frame(mat)) mat <- as.matrix(mat)

  # Drop rows with NA or empty rownames (DESeq2 requires valid rownames)
  rn <- rownames(mat)
  if (!is.null(rn)) {
    valid_rn  <- !is.na(rn) & nzchar(rn)
    if (any(!valid_rn)) {
      message(sprintf("Removing %d row(s) with NA/empty rownames", sum(!valid_rn)))
      mat <- mat[valid_rn, , drop = FALSE]
    }
  }

  # Drop samples below min_sample_total
  col_sums  <- colSums(mat, na.rm = TRUE)
  keep_cols <- col_sums >= min_sample_total
  if (any(!keep_cols)) {
    message(sprintf("Removing %d sample(s) with total counts < %d: %s",
                    sum(!keep_cols), min_sample_total,
                    paste(colnames(mat)[!keep_cols], collapse = ", ")))
    mat <- mat[, keep_cols, drop = FALSE]
  }

  # Filter: keep genes expressed (>= min_count) in >= min_frac of samples
  n_nonzero <- sum(rowSums(mat > 0) == ncol(mat))
  message(sprintf(
    "Genes with non-zero counts in ALL %d samples: %d / %d (%.1f%%)",
    ncol(mat), n_nonzero, nrow(mat), 100 * n_nonzero / nrow(mat)
  ))
  n_pass    <- rowSums(mat >= min_count)
  rows2keep <- n_pass >= ncol(mat) * min_frac
  message(sprintf(
    "Gene filter (count >= %d in >= %.0f%% of samples): %d / %d kept",
    min_count, min_frac * 100, sum(rows2keep), nrow(mat)
  ))
  mat <- mat[rows2keep, , drop = FALSE]

  # VST requires integer counts
  mat <- round(mat, digits = 0)
  storage.mode(mat) <- "integer"

  # Build DESeqDataSet and estimate size factors with poscounts (handles zeros)
  dds <- DESeq2::DESeqDataSetFromMatrix(
    countData = mat,
    colData   = data.frame(row.names = colnames(mat)),
    design    = ~1
  )
  dds <- DESeq2::estimateSizeFactors(dds, type = size_factor_type)

  SummarizedExperiment::assay(
    DESeq2::varianceStabilizingTransformation(dds, blind = blind, fitType = fit_type)
  )
}

#' Length-correct counts then apply DESeq2 size factor normalisation
#'
#' Divides raw counts by gene length (kb) to obtain RPK, then estimates
#' per-sample size factors using either DESeq2's \code{ratio} or
#' \code{poscounts} method. Size factors are computed on RPK, so they absorb
#' both sequencing depth and gene-length effects; they will differ in scale
#' from DESeq2 size factors computed on raw counts.
#'
#' @param counts Genes × samples integer (or numeric) matrix of raw counts.
#' @param gene_lengths Either:
#'   \itemize{
#'     \item Named numeric vector of lengths in base pairs. If names are
#'       present they must cover all \code{rownames(counts)} and will be
#'       reordered to match.
#'     \item Genes × samples numeric matrix of per-sample effective lengths
#'       (e.g. \code{tximport$length}). Row and column names, if present,
#'       must match those of \code{counts}.
#'   }
#' @param correct_length Logical. If \code{TRUE} (default), divide counts by
#'   gene length (kb) to obtain RPK before size-factor estimation. Set to
#'   \code{FALSE} when \code{counts} are already length-corrected (e.g.
#'   \code{lengthScaledTPM}), in which case \code{gene_lengths} is ignored.
#' @param sf_type Size factor estimation method:
#'   \itemize{
#'     \item \code{"poscounts"} (default): geometric mean uses total-n
#'       denominator (zeros deflate the reference); median taken over genes
#'       with positive RPK per sample. Robust for sparse data.
#'     \item \code{"ratio"}: standard geometric mean (genes with any zero RPK
#'       excluded entirely); median taken over all remaining genes. Requires
#'       dense data; matches DESeq2's default \code{type = "ratio"}.
#'   }
#' @param zero_length How to handle zero-length genes:
#'   \code{"na"} (default) sets affected RPK cells to \code{NA},
#'   \code{"warn"} leaves them as \code{Inf},
#'   \code{"error"} stops.
#'
#' @return Genes × samples numeric matrix of normalised RPK with attributes:
#'   \code{size_factors} (named numeric vector),
#'   \code{correct_length} (the logical passed in), and
#'   \code{length_type} (\code{"vector"} or \code{"matrix"}, or \code{"none"}
#'   when \code{correct_length = FALSE}).
#' @export
norm_length_sizefactor <- function(counts, gene_lengths = NULL,
                                   correct_length = TRUE,
                                   sf_type     = c("poscounts", "ratio"),
                                   zero_length = c("na", "warn", "error")) {
  stopifnot(is.matrix(counts))
  sf_type     <- match.arg(sf_type)
  zero_length <- match.arg(zero_length)

  if (correct_length && is.null(gene_lengths))
    stop("gene_lengths must be provided when correct_length = TRUE")

  # ── Resolve gene_lengths to a genes × samples matrix ──────────────────────
  if (correct_length) {
    if (is.matrix(gene_lengths)) {
      stopifnot(nrow(gene_lengths) == nrow(counts),
                ncol(gene_lengths) == ncol(counts))
      if (!is.null(rownames(gene_lengths)) && !is.null(rownames(counts))) {
        missing <- setdiff(rownames(counts), rownames(gene_lengths))
        if (length(missing) > 0)
          stop("gene_lengths matrix is missing rows for ", length(missing),
               " gene(s): ", paste(head(missing, 5), collapse = ", "),
               if (length(missing) > 5) " ..." else "")
        gene_lengths <- gene_lengths[rownames(counts), , drop = FALSE]
      }
      if (!is.null(colnames(gene_lengths)) && !is.null(colnames(counts)))
        stopifnot(identical(colnames(gene_lengths), colnames(counts)))
      length_type <- "matrix"
    } else if (is.numeric(gene_lengths) && is.null(dim(gene_lengths))) {
      if (!is.null(names(gene_lengths)) && !is.null(rownames(counts))) {
        missing <- setdiff(rownames(counts), names(gene_lengths))
        if (length(missing) > 0)
          stop("gene_lengths is missing lengths for ", length(missing),
               " gene(s): ", paste(head(missing, 5), collapse = ", "),
               if (length(missing) > 5) " ..." else "")
        gene_lengths <- gene_lengths[rownames(counts)]  # reorder to match
      } else {
        stopifnot(length(gene_lengths) == nrow(counts))
      }
      length_type <- "vector"
    } else {
      stop("gene_lengths must be a numeric vector or a genes x samples matrix")
    }
  }

  # ── Diagnostics ───────────────────────────────────────────────────────────
  n_nonzero_all <- sum(rowSums(counts > 0, na.rm = TRUE) == ncol(counts))
  message(sprintf(
    "Genes with non-zero counts in ALL %d samples: %d / %d (%.1f%%)",
    ncol(counts), n_nonzero_all, nrow(counts), 100 * n_nonzero_all / nrow(counts)
  ))

  # ── Step 1: Length correction → RPK (skipped for lengthScaledTPM counts) ──
  if (correct_length) {
    # Vector case: sweep() avoids expanding gene_lengths to a full genes × samples
    # matrix (saves ~n_genes × n_samples × 8 bytes of RAM).
    if (length_type == "vector") {
      rpk        <- sweep(counts, 1, gene_lengths / 1e3, FUN = "/")
      zero_cells <- is.finite(gene_lengths) & gene_lengths == 0
      if (any(zero_cells)) {
        if (zero_length == "error") stop("Zero gene lengths detected; cannot compute RPK.")
        if (zero_length == "warn")  warning("Zero gene lengths detected; affected RPK values are Inf")
        if (zero_length == "na")    rpk[zero_cells, ] <- NA_real_
      }
    } else {
      rpk        <- counts / (gene_lengths / 1e3)
      zero_cells <- is.finite(gene_lengths) & gene_lengths == 0
      if (any(zero_cells)) {
        if (zero_length == "error") stop("Zero gene lengths detected; cannot compute RPK.")
        if (zero_length == "warn")  warning("Zero gene lengths detected; affected RPK values are Inf")
        if (zero_length == "na")    rpk[zero_cells] <- NA_real_
      }
    }
  } else {
    rpk <- counts  # length already corrected upstream (e.g. lengthScaledTPM)
  }

  # ── Step 2: Size factors on RPK ───────────────────────────────────────────
  n_samples <- ncol(rpk)
  log_rpk   <- log(rpk)                    # -Inf for zeros, NA for NA cells

  if (sf_type == "poscounts") {
    # Geo mean: zeros treated as log(1) = 0, denominator = n_total.
    # Deflates reference for rarely-expressed genes; robust for sparse data.
    log_rpk_pos <- log_rpk
    log_rpk_pos[!is.finite(log_rpk_pos)] <- 0
    geo_means <- exp(rowSums(log_rpk_pos) / n_samples)
    geo_means[rowSums(rpk > 0, na.rm = TRUE) == 0] <- 0  # all-zero genes → 0

    log_geo   <- log(geo_means)            # -Inf for all-zero genes
    valid     <- is.finite(log_geo)        # genes detected in >= 1 sample
    log_rpk_v <- log_rpk[valid, , drop = FALSE]
    log_geo_v <- log_geo[valid]

    size_factors <- apply(log_rpk_v, 2, function(lr) {
      keep <- is.finite(lr)               # positive RPK in this sample
      if (!any(keep)) return(NA_real_)
      exp(median(lr[keep] - log_geo_v[keep]))
    })

  } else {
    # ratio: standard geometric mean via rowMeans — genes with any non-finite
    # log RPK (zeros or NA) get geo_mean = -Inf and are excluded entirely.
    log_geo   <- rowMeans(log_rpk)         # -Inf if any zero/NA in the row
    valid     <- is.finite(log_geo)        # genes with positive RPK in ALL samples
    log_rpk_v <- log_rpk[valid, , drop = FALSE]
    log_geo_v <- log_geo[valid]

    size_factors <- apply(log_rpk_v, 2, function(lr) {
      exp(median(lr - log_geo_v))         # all entries finite by construction
    })
  }
  names(size_factors) <- colnames(counts)
  message(sprintf(
    "Genes used for size factor estimation (%s): %d / %d (%.1f%%)",
    sf_type, sum(valid), nrow(counts), 100 * sum(valid) / nrow(counts)
  ))

  bad_sf <- !is.finite(size_factors) | size_factors == 0
  if (any(bad_sf))
    warning("Zero or non-finite size factors for sample(s): ",
            paste(names(size_factors)[bad_sf], collapse = ", "),
            ". No usable non-zero counts after length correction.")

  # ── Step 3: Divide RPK by size factors ────────────────────────────────────
  normalized <- t(t(rpk) / size_factors)
  attr(normalized, "size_factors")    <- size_factors
  attr(normalized, "correct_length")  <- correct_length
  attr(normalized, "length_type")     <- if (correct_length) length_type else "none"
  normalized
}

# ---------------------------------------------------------------------------
# Meta-analysis (gene-level, inverse-variance; no external dependencies)
# ---------------------------------------------------------------------------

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
    stats::cor(xi[comp], y[comp], method = method)
  })
}

#' Calculate Hedges' g effect size and variance for each gene in a dataset
#'
#' Computes per-gene Hedges' g (bias-corrected standardised mean difference)
#' and its sampling variance for a single expression dataset with binary
#' case/control labels. NA values in individual samples are handled per gene.
#'
#' @param expr_matrix  A numeric gene × sample expression matrix.
#'   Row names must be gene identifiers.
#' @param class_vector A numeric vector of length `ncol(expr_matrix)`:
#'   0 = control, 1 = case.
#' @param var_method Formula used to estimate Var(Hedges' g). One of
#'   `"DeltaMethod"` (default), `"DeltaMethod2"`, `"plugin"`, `"plugin2"`,
#'   `"metaIntegrator"`, or `"effsize"`. See `notes/hedges_g_variance.md`.
#' @return A list with:
#'   - `es`: named numeric vector of Hedges' g per gene.
#'   - `var`: named numeric vector of sampling variances per gene.
#' @export
gene_hedges_g <- function(expr_matrix, class_vector,
                          var_method = c("DeltaMethod", "DeltaMethod2",
                                         "plugin", "plugin2",
                                         "metaIntegrator", "effsize")) {
  var_method <- match.arg(var_method)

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

  # Zero-variance genes yield NA — excluded from pooling downstream
  d <- ifelse(sp == 0, NA_real_, (mean_case - mean_control) / sp)

  # Hedges' g correction factor (per-gene df)
  J <- 1 - 3 / (4 * df - 1)
  g <- d * J

  # Variance of Hedges' g — formula selected by var_method.
  # See notes/hedges_g_variance.md for derivation details.
  # NA propagates naturally for invariant genes (d = NA above).
  N <- n1 + n0
  var_g <- switch(var_method,
    plugin    = N / (n1 * n0) + g^2 / (2 * N),
    plugin2    = N / (n1 * n0) + g^2 / (2 * df),
    DeltaMethod    = J^2 * (N / (n1 * n0) + d^2 / (2 * N)),
    DeltaMethod2    = J^2 * (N / (n1 * n0) + d^2 / (2 * df)),
    metaIntegrator = N / (n1 * n0) + g^2 / (2 * (N - 3.94)),
    effsize        = J^2 * (N / (n1 * n0) + g^2 / (2 * N))
  )

  # Genes with too few valid observations: set to NA
  too_few <- n1 < 2 | n0 < 2
  g[too_few]     <- NA_real_
  var_g[too_few] <- NA_real_

  list(es = g, var = var_g)
}

#' Calculate Fisher's z-transformed correlation and variance for each gene
#'
#' Correlates each gene's expression with a continuous outcome variable,
#' then applies Fisher's z transformation for use in meta-analysis.
#' Pearson correlation triggers a fast matrix-multiply code path when
#' there are no missing values.
#'
#' @param expr_matrix A numeric gene × sample expression matrix.
#'   Row names must be gene identifiers.
#' @param outcome     A numeric vector of continuous outcome values
#'   (length = `ncol(expr_matrix)`).
#' @param cor_method  `"spearman"` (default) or `"pearson"`.
#' @return A list with:
#'   - `es`: named numeric vector of Fisher's z values per gene.
#'   - `var`: named numeric vector of sampling variances per gene. For Pearson
#'     this is `1 / (n - 3)`; for Spearman it carries the Bonett & Wright (2000)
#'     rank correction `(1 + r^2 / 2) / (n - 3)` (which reduces to `1 / (n - 3)`
#'     when the correlation is zero).
#' @export
gene_fishers_z <- function(expr_matrix, outcome, cor_method = "spearman") {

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

  # Variance of Fisher's z, using per-gene complete-case n. Pearson: 1/(n-3).
  # Spearman: the rank transform inflates it, so apply the Bonett & Wright
  # (2000) factor (1 + r^2/2), which reduces to 1/(n-3) at r = 0.
  # Undefined for n_eff < 4 (denominator <= 0), so leave those as NA.
  var_z <- rep(NA_real_, length(n_per_gene))
  ok    <- n_per_gene >= 4
  bw    <- if (identical(cor_method, "spearman")) 1 + r[ok]^2 / 2 else 1
  var_z[ok] <- bw / (n_per_gene[ok] - 3)
  z[is.na(r)] <- NA

  names(z)     <- rownames(expr_matrix)
  names(var_z) <- rownames(expr_matrix)

  list(es = z, var = var_z)
}

#' Back-transform pooled Fisher's z to a correlation coefficient
#'
#' @param z A numeric scalar or vector of Fisher's z values.
#' @return Pearson correlation(s) r.
#' @export
fisher_z_to_r <- function(z) tanh(z)

# Fixed-effects inverse-variance pooling for a single gene (internal).
.fixed_meta <- function(effect_sizes, variances) {
  k  <- length(effect_sizes)
  w  <- 1 / variances
  mu <- sum(w * effect_sizes) / sum(w)
  se <- sqrt(1 / sum(w))
  z  <- mu / se
  p  <- 2 * stats::pnorm(-abs(z))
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
    Q_pvalue      = ifelse(k > 1, stats::pchisq(Q, df = k - 1, lower.tail = FALSE), 1)
  )
}

# DerSimonian-Laird random-effects pooling for a single gene (internal).
.random_meta <- function(effect_sizes, variances) {
  k        <- length(effect_sizes)
  w        <- 1 / variances
  mu_fixed <- sum(w * effect_sizes) / sum(w)
  Q        <- sum(w * (effect_sizes - mu_fixed)^2)
  C        <- sum(w) - sum(w^2) / sum(w)
  tau2     <- max(0, (Q - (k - 1)) / C)
  w_re     <- 1 / (variances + tau2)
  mu_re    <- sum(w_re * effect_sizes) / sum(w_re)
  se_re    <- sqrt(1 / sum(w_re))
  z        <- mu_re / se_re
  p        <- 2 * stats::pnorm(-abs(z))
  I2       <- max(0, (Q - (k - 1)) / Q) * 100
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
    Q_pvalue      = stats::pchisq(Q, df = k - 1, lower.tail = FALSE)
  )
}

# Dispatches to fixed or random effects; handles k = 1 edge case (internal).
.meta_gene <- function(effect_sizes, variances, method = "random") {
  k <- length(effect_sizes)
  if (k == 1) {
    se <- sqrt(variances[1])
    z  <- effect_sizes[1] / se
    p  <- 2 * stats::pnorm(-abs(z))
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
  if (method == "fixed") .fixed_meta(effect_sizes, variances)
  else                   .random_meta(effect_sizes, variances)
}

#' Construct a validated dataset for meta-analysis
#'
#' Creates a `meta_dataset` object for use with [meta_analysis()]. Validates
#' that `expr` is a named matrix and that `class` / `outcome` are consistent
#' with the number of samples.
#'
#' @param expr        A numeric gene × sample matrix with gene IDs as row names.
#' @param class       Integer/numeric vector (0 = control, 1 = case). Required
#'   for binary outcomes; omit for continuous.
#' @param outcome     Numeric vector of continuous outcome values. Required for
#'   continuous outcomes; omit for binary.
#' @param label       Optional character label for the dataset (e.g. study name).
#'
#' @return An object of class `meta_dataset` (a named list).
#' @export
#'
#' @examples
#' mat <- matrix(rnorm(200), nrow = 20,
#'               dimnames = list(paste0("G", 1:20), paste0("S", 1:10)))
#' ds  <- meta_dataset(mat, class = c(rep(0, 5), rep(1, 5)))
meta_dataset <- function(expr, class = NULL, outcome = NULL, label = NULL) {
  if (!is.matrix(expr))
    stop("`expr` must be a matrix.")
  if (is.null(rownames(expr)))
    stop("`expr` must have rownames (gene identifiers).")
  if (!is.null(class)) {
    if (length(class) != ncol(expr))
      stop("`class` length (", length(class), ") must equal ncol(expr) (",
           ncol(expr), ").")
    if (!all(class %in% c(0, 1, NA)))
      stop("`class` must contain only 0 (control) and 1 (case).")
  }
  if (!is.null(outcome)) {
    if (length(outcome) != ncol(expr))
      stop("`outcome` length (", length(outcome), ") must equal ncol(expr) (",
           ncol(expr), ").")
    if (!is.numeric(outcome))
      stop("`outcome` must be numeric.")
  }
  structure(
    list(expr = expr, class = class, outcome = outcome, label = label),
    class = "meta_dataset"
  )
}

#' @export
print.meta_dataset <- function(x, ...) {
  lbl <- if (!is.null(x$label)) paste0(" [", x$label, "]") else ""
  cat("meta_dataset", lbl, "\n",
      "  ", nrow(x$expr), " genes x ", ncol(x$expr), " samples\n", sep = "")
  if (!is.null(x$class))
    cat("  binary outcome:", sum(x$class == 1, na.rm = TRUE), "cases /",
        sum(x$class == 0, na.rm = TRUE), "controls\n")
  if (!is.null(x$outcome))
    cat("  continuous outcome: range [",
        round(min(x$outcome, na.rm = TRUE), 2), ",",
        round(max(x$outcome, na.rm = TRUE), 2), "]\n")
  invisible(x)
}

#' Run gene-level meta-analysis across multiple datasets
#'
#' Computes per-gene effect sizes for each dataset and pools them using
#' inverse-variance weighting. Implements fixed-effects (standard IVW) and
#' DerSimonian-Laird random-effects models. No external package dependencies
#' beyond base R.
#'
#' @param datasets A list of [meta_dataset()] objects.
#' @param method       `"random"` (default, DerSimonian-Laird) or `"fixed"`.
#' @param outcome_type `"binary"` (default, Hedges' g) or `"continuous"`
#'   (Fisher's z of Spearman/Pearson correlation).
#' @param cor_method   Correlation method for continuous outcomes:
#'   `"spearman"` (default) or `"pearson"`.
#' @param min_datasets Minimum number of datasets a gene must appear in.
#'   An integer (e.g. `2`) or a proportion (e.g. `0.8` = 80% of studies).
#'   Default `NULL` requires the gene to be present in **all** datasets.
#' @param var_method  Formula used to estimate Var(Hedges' g) for binary
#'   outcomes. One of `"DeltaMethod"` (default), `"DeltaMethod2"`,
#'   `"plugin"`, `"plugin2"`, `"metaIntegrator"`, or `"effsize"`. Ignored for
#'   continuous outcomes. See `notes/hedges_g_variance.md` for details.
#' @return A list with two elements:
#'   \describe{
#'     \item{`summary`}{Data frame sorted by p-value with columns: `gene`,
#'       `pooled_ES`, `SE`, `CI_lower`, `CI_upper`, `z`, `p_value`, `tau2`,
#'       `Q`, `Q_pvalue`, `I2`, `n_datasets`, `FDR`. For continuous outcomes
#'       three additional columns are appended: `pooled_r`, `CI_lower_r`,
#'       `CI_upper_r` (back-transformed via [fisher_z_to_r()]).}
#'     \item{`per_dataset`}{Data frame with per-dataset statistics: `gene`,
#'       `dataset`, `ES`, `SE`, `CI_lower`, `CI_upper`, `z`, `p_value`.
#'       For continuous outcomes also: `r`, `CI_lower_r`, `CI_upper_r`.
#'       `dataset` uses the `label` from each [meta_dataset()], falling back
#'       to `"dataset_i"`.}
#'   }
#' @export
meta_analysis <- function(datasets, method = "random",
                          outcome_type = "binary",
                          cor_method   = "spearman",
                          min_datasets = NULL,
                          var_method   = c("DeltaMethod", "DeltaMethod2",
                                           "plugin", "plugin2",
                                           "metaIntegrator", "effsize")) {
  var_method <- match.arg(var_method)

  if (!is.list(datasets) || length(datasets) == 0)
    stop("`datasets` must be a non-empty list of meta_dataset objects.")
  not_ds <- !vapply(datasets, inherits, logical(1L), "meta_dataset")
  if (any(not_ds))
    stop("Element(s) ", paste(which(not_ds), collapse = ", "),
         " of `datasets` are not meta_dataset objects. ",
         "Use meta_dataset() to construct each element.")

  method       <- match.arg(method, c("random", "fixed"))
  outcome_type <- match.arg(outcome_type, c("binary", "continuous"))

  n_ds     <- length(datasets)
  es_label <- if (outcome_type == "binary") "Hedges' g" else "Fisher's z"
  message("Effect size: ", es_label, " | Model: ", method, "-effects")

  # Step 1: Calculate effect sizes for each dataset; also record sample sizes
  message("Calculating effect sizes for each dataset...")
  per_ds <- lapply(seq_along(datasets), function(i) {
    ds        <- datasets[[i]]
    n_samples <- ncol(ds$expr)
    if (outcome_type == "binary") {
      n_case <- sum(ds$class == 1, na.rm = TRUE)
      n_ctrl <- sum(ds$class == 0, na.rm = TRUE)
      message("  Dataset ", i, ": ", n_samples, " samples (",
              n_case, " cases, ", n_ctrl, " controls)")
      list(
        es   = gene_hedges_g(ds$expr, ds$class, var_method = var_method),
        size = list(n_total = n_samples, n_case = n_case, n_ctrl = n_ctrl)
      )
    } else {
      message("  Dataset ", i, ": ", n_samples, " samples (continuous outcome)")
      list(
        es   = gene_fishers_z(ds$expr, ds$outcome, cor_method = cor_method),
        size = list(n_total = n_samples, n_case = NA_integer_, n_ctrl = NA_integer_)
      )
    }
  })
  es_list  <- lapply(per_ds, `[[`, "es")
  ds_sizes <- lapply(per_ds, `[[`, "size")

  # Step 2: Find genes present in at least min_datasets datasets
  gene_lists <- lapply(es_list, function(x) names(x$es))
  if (is.null(min_datasets)) {
    min_k <- n_ds
  } else if (min_datasets > 0 & min_datasets < 1) {
    min_k <- ceiling(min_datasets * n_ds)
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

  # Dataset labels (use $label if set, else "dataset_i")
  ds_labels <- vapply(seq_along(datasets), function(i) {
    lbl <- datasets[[i]]$label
    if (!is.null(lbl)) lbl else paste0("dataset_", i)
  }, character(1L))

  # Step 3: Meta-analyze each gene; collect pooled + per-dataset rows
  message("Running meta-analysis for each gene...")
  pooled_rows <- vector("list", length(common_genes))
  ds_rows     <- vector("list", length(common_genes))

  # Precompute per-dataset sample-size vectors once (constant across genes)
  n_total_vec <- vapply(ds_sizes, `[[`, integer(1L), "n_total")
  n_case_vec  <- vapply(ds_sizes, `[[`, integer(1L), "n_case")
  n_ctrl_vec  <- vapply(ds_sizes, `[[`, integer(1L), "n_ctrl")

  # Precompute (gene x dataset) effect-size and variance matrices once instead
  # of looking up `x$es[gene]` per gene per dataset inside the loop.
  es_mat  <- vapply(es_list, function(x) x$es[common_genes],  numeric(length(common_genes)))
  var_mat <- vapply(es_list, function(x) x$var[common_genes], numeric(length(common_genes)))
  # vapply returns a vector (not a matrix) when length(common_genes) == 1
  if (!is.matrix(es_mat))  es_mat  <- matrix(es_mat,  nrow = 1)
  if (!is.matrix(var_mat)) var_mat <- matrix(var_mat, nrow = 1)
  rownames(es_mat) <- rownames(var_mat) <- common_genes

  for (gi in seq_along(common_genes)) {
    gene     <- common_genes[gi]
    es_vals  <- es_mat[gi, ]
    var_vals <- var_mat[gi, ]
    valid    <- is.finite(es_vals) & is.finite(var_vals) & var_vals > 0

    # Per-dataset stats (individual z-test for each study)
    se_vals <- sqrt(pmax(var_vals, 0))
    z_vals  <- ifelse(se_vals > 0, es_vals / se_vals, NA_real_)
    ds_rows[[gi]] <- data.frame(
      gene     = gene,
      dataset  = ds_labels,
      n_total  = n_total_vec,
      n_case   = n_case_vec,
      n_ctrl   = n_ctrl_vec,
      ES       = es_vals,
      SE       = se_vals,
      CI_lower = es_vals - 1.96 * se_vals,
      CI_upper = es_vals + 1.96 * se_vals,
      z        = z_vals,
      p_value  = 2 * stats::pnorm(-abs(z_vals)),
      stringsAsFactors = FALSE
    )

    # Pooled stats
    if (sum(valid) == 0) {
      pooled_rows[[gi]] <- data.frame(
        gene = gene, pooled_ES = NA, SE = NA, CI_lower = NA, CI_upper = NA,
        z = NA, p_value = NA, tau2 = NA, Q = NA, Q_pvalue = NA, I2 = NA,
        n_datasets = 0, stringsAsFactors = FALSE
      )
    } else {
      res <- .meta_gene(es_vals[valid], var_vals[valid], method = method)
      pooled_rows[[gi]] <- data.frame(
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
    }
  }

  results    <- do.call(rbind, pooled_rows)
  per_ds_out <- do.call(rbind, ds_rows)

  # Step 4: FDR correction
  results$FDR <- stats::p.adjust(results$p_value, method = "BH")

  # For continuous: back-transform Fisher's z to r in both tables
  if (outcome_type == "continuous") {
    results$pooled_r   <- fisher_z_to_r(results$pooled_ES)
    results$CI_lower_r <- fisher_z_to_r(results$CI_lower)
    results$CI_upper_r <- fisher_z_to_r(results$CI_upper)

    per_ds_out$r        <- fisher_z_to_r(per_ds_out$ES)
    per_ds_out$CI_lower_r <- fisher_z_to_r(per_ds_out$CI_lower)
    per_ds_out$CI_upper_r <- fisher_z_to_r(per_ds_out$CI_upper)
  }

  results              <- results[order(results$p_value), ]
  rownames(results)    <- NULL
  rownames(per_ds_out) <- NULL
  message("Done! Found ", sum(results$FDR < 0.05, na.rm = TRUE),
          " significant genes at FDR < 0.05")

  list(summary = results, per_dataset = per_ds_out)
}

#' Meta-analysis of pairwise correlations across batches
#'
#' For each pair of variables, computes per-batch correlations via Fisher's
#' z-transformation, then pools them by inverse-variance weighting under a
#' fixed-effect or DerSimonian-Laird random-effects model (selected via
#' `method`).
#'
#' @param df A data frame containing all variables and the batch column.
#' @param vars Character vector of variable names to correlate. All pairwise
#'   combinations are tested. The order is preserved in the output.
#' @param batch Name of the batch/grouping column in `df`. Default `"batch"`.
#' @param method Pooling model: `"random"` (default, DerSimonian-Laird) or
#'   `"fixed"` (inverse-variance). Determines which effect is reported and the
#'   suffix on the output columns (`_random` or `_fixed`).
#' @param cor_method Correlation method: `"spearman"` (default) or `"pearson"`.
#'   For Spearman, the Fisher's z variance carries the Bonett & Wright (2000)
#'   rank correction `(1 + r^2 / 2) / (n - 3)`; Pearson uses `1 / (n - 3)`.
#' @param min_batches Minimum number of batches required for a pair to be
#'   included in the summary. Default `2`.
#' @param min_n Minimum per-batch sample size for that batch to enter
#'   `per_batch` and the pooled estimate. Default `4L` — the smallest n for
#'   which the Fisher's z variance `1/(n-3)` is mathematically defined. Pass
#'   `3L` to retain n=3 batches (their per-batch `r` is real but `se_z` is
#'   effectively infinite, so their pooling weight is ~`1e-9` and the
#'   pooled estimate is unaffected; useful only when you want the n=3 row
#'   visible in tables or forest plots).
#' @param conf.level Confidence level for intervals. Default `0.95`.
#'
#' @return A list with two elements:
#'   \describe{
#'     \item{`summary`}{Data frame with one row per variable pair (in input
#'       order): `var1`, `var2`, `k`, `n_total`, then `r`, `se`, `p`, and CI
#'       bounds for the chosen model (suffixed `_random` or `_fixed`, e.g.
#'       `r_random`, `ci_random_lo`, `ci_random_hi`), plus `Q`, `Q_pvalue`,
#'       `tau2`, `I2`, and `FDR_<method>`.}
#'     \item{`per_batch`}{Data frame with per-batch correlations: `pair`,
#'       `var1`, `var2`, `batch`, `n`, `r`, `se_z`, `ci_lo`, `ci_hi`.
#'       `se_z` is the Fisher z-scale standard error.}
#'   }
#'
#' @export
meta_corr <- function(df, vars, batch = "batch",
                      method       = c("random", "fixed"),
                      cor_method   = c("spearman", "pearson"),
                      min_batches  = 2L,
                      min_n        = 4L,
                      conf.level   = 0.95) {
  method     <- match.arg(method)
  cor_method <- match.arg(cor_method)
  .check_cols(df, c(vars, batch))
  df <- as.data.frame(df)
  if (min_n < 3L) stop("min_n must be >= 3 (correlation is undefined for n < 3).")

  z_crit  <- stats::qnorm((1 + conf.level) / 2)
  B       <- df[[batch]]
  batches <- split(seq_len(nrow(df)), B)
  pairs   <- t(utils::combn(vars, 2))

  res       <- vector("list", nrow(pairs))
  per_batch <- vector("list", nrow(pairs))

  fisher_cap <- function(r) pmax(pmin(r, 0.999999), -0.999999)

  # Fisher's z variance factor. Pearson: 1 (i.e. Var = 1/(n-3)). Spearman: the
  # Bonett & Wright (2000) rank correction (1 + r^2/2), reducing to 1 at r = 0.
  bw_factor <- function(r) if (identical(cor_method, "spearman")) 1 + r^2 / 2 else 1

  # Model-specific columns use generic names during the loop; they are suffixed
  # with the chosen `method` (_random / _fixed) once, after rbind.
  na_row <- function(v1, v2) data.frame(
    var1 = v1, var2 = v2, k = 0L, n_total = 0L,
    r = NA_real_, se = NA_real_, p = NA_real_,
    ci_lo = NA_real_, ci_hi = NA_real_,
    Q = NA_real_, Q_pvalue = NA_real_, tau2 = NA_real_, I2 = NA_real_
  )

  for (pi in seq_len(nrow(pairs))) {
    v1 <- pairs[pi, 1]
    v2 <- pairs[pi, 2]

    rb <- lapply(names(batches), function(bn) {
      ix <- batches[[bn]]
      x  <- df[[v1]][ix]
      y  <- df[[v2]][ix]
      ok <- is.finite(x) & is.finite(y)
      x  <- x[ok]; y <- y[ok]; n <- length(x)
      if (n < min_n) return(NULL)

      r    <- suppressWarnings(stats::cor(x, y, method = cor_method))
      z    <- atanh(fisher_cap(r))
      # Fisher's z variance is undefined for n <= 3; epsilon-guard the SE so
      # n = 3 batches (when opted in via min_n = 3) get a large but finite SE
      # and ~zero pooling weight. Spearman carries the Bonett-Wright factor.
      se_z <- sqrt(bw_factor(r) / pmax(n - 3, 1e-9))
      ci_z <- z + c(-1, 1) * z_crit * se_z

      data.frame(
        pair = paste(v1, v2, sep = "~"),
        var1 = v1, var2 = v2, batch = bn,
        n = n, r = r, se_z = se_z,
        ci_lo = tanh(ci_z[1]), ci_hi = tanh(ci_z[2]),
        stringsAsFactors = FALSE
      )
    })
    rb              <- do.call(rbind, rb)
    per_batch[[pi]] <- rb

    # Exclude batches where cor() returned NA (e.g. invariant column) from
    # pooling, but keep them in per_batch for display purposes.
    rb_valid <- if (!is.null(rb)) rb[!is.na(rb$r), ] else NULL

    if (is.null(rb_valid) || nrow(rb_valid) < min_batches) {
      res[[pi]] <- na_row(v1, v2)
      next
    }

    z  <- atanh(fisher_cap(rb_valid$r))
    # epsilon-guard parallels the per-batch SE: only matters when min_n = 3.
    # Spearman carries the Bonett-Wright (1 + r^2/2) rank correction.
    vi <- bw_factor(rb_valid$r) / pmax(rb_valid$n - 3, 1e-9)
    k  <- nrow(rb_valid)

    # Pool on the Fisher-z scale using the shared inverse-variance helper
    # (fixed or DerSimonian-Laird random effects). CIs use the requested
    # conf.level, then everything is back-transformed to r via tanh().
    pooled <- .meta_gene(z, vi, method = method)
    ci     <- tanh(pooled$pooled_effect + c(-1, 1) * z_crit * pooled$se)

    res[[pi]] <- data.frame(
      var1 = v1, var2 = v2, k = k, n_total = sum(rb_valid$n),
      r = tanh(pooled$pooled_effect), se = pooled$se, p = pooled$p_value,
      ci_lo = ci[1], ci_hi = ci[2],
      Q = pooled$Q, Q_pvalue = pooled$Q_pvalue, tau2 = pooled$tau2, I2 = pooled$I2,
      stringsAsFactors = FALSE
    )
  }

  out <- do.call(rbind, res)
  rownames(out) <- NULL

  # Suffix the model-specific columns with the chosen method and add its FDR.
  ren <- c(r = paste0("r_", method),  se = paste0("se_", method),
           p = paste0("p_", method),  ci_lo = paste0("ci_", method, "_lo"),
           ci_hi = paste0("ci_", method, "_hi"))
  names(out)[match(names(ren), names(out))] <- ren
  out[[paste0("FDR_", method)]] <-
    stats::p.adjust(out[[paste0("p_", method)]], method = "BH")

  pb <- do.call(rbind, per_batch)
  rownames(pb) <- NULL

  list(summary = out, per_batch = pb)
}

# ---------------------------------------------------------------------------
# Survival analysis
# ---------------------------------------------------------------------------

#' Cox proportional hazards regression for each gene
#'
#' Fits a Cox model for every row (gene) of an expression matrix against a
#' survival outcome. Supports optional covariates for multivariable adjustment.
#'
#' @param expr_matrix Numeric matrix of expression values, genes × samples.
#'   Column names must match row names of `meta_df`.
#' @param meta_df Data frame of sample metadata. Row names must be sample IDs
#'   matching column names of `expr_matrix`.
#' @param time_col Character. Column in `meta_df` containing follow-up time
#'   (numeric, non-negative).
#' @param event_col Character. Column in `meta_df` containing the event
#'   indicator (1 = event occurred, 0 = censored).
#' @param covariates Character vector of additional column names in `meta_df`
#'   to include as covariates. Default `NULL` (univariable model).
#' @param time_cutoff Optional numeric. Administrative censoring threshold
#'   **in years** (e.g. `5` for 5-year OS). Observations with
#'   `time > time_cutoff` (after unit conversion) are set to
#'   `time = time_cutoff` and `event = 0`. Default `NULL` (no cutoff).
#' @param time_unit Unit of `time_col`. One of `"days"` (default), `"months"`,
#'   or `"years"`. Used to convert `time_cutoff` from years to the native unit.
#' @param test Significance test for the gene coefficient: `"wald"` (default,
#'   the Wald z-test from the model summary) or `"lrt"` (likelihood-ratio test
#'   of the full model against the covariate-only / null model).
#' @param conf.level Confidence level for hazard ratio CIs. Default `0.95`.
#'
#' @return A list with two elements (parallel to [meta_analysis()] /
#'   [meta_corr()]):
#'   \describe{
#'     \item{`summary`}{Data frame with one row per gene: `gene`, `hr`,
#'       `hr_lo`, `hr_hi`, `p_value`, `n`, `n_events`. Genes whose Cox
#'       fit failed (e.g. zero-variance expression, separation) get
#'       all-`NA` rows.}
#'     \item{`per_covariate`}{Data frame with one row per (gene, covariate):
#'       `gene`, `covariate`, `hr`, `hr_lo`, `hr_hi`, `p_value`. `NULL`
#'       when no `covariates` were specified.}
#'   }
#' @export
gene_cox <- function(expr_matrix, meta_df,
                     time_col, event_col,
                     covariates  = NULL,
                     time_cutoff = NULL,
                     time_unit   = c("days", "months", "years"),
                     test        = c("wald", "lrt"),
                     conf.level  = 0.95) {
  if (!requireNamespace("survival", quietly = TRUE))
    rlang::abort("Package 'survival' is required. Install with: install.packages('survival')")

  time_unit <- match.arg(time_unit)
  test      <- match.arg(test)
  .check_cols(meta_df, c(time_col, event_col, covariates))

  common_samples <- intersect(colnames(expr_matrix), rownames(meta_df))
  if (length(common_samples) < 3L)
    stop("Fewer than 3 samples matched between `expr_matrix` columns and `meta_df` row names.")

  expr_matrix <- expr_matrix[, common_samples, drop = FALSE]
  meta_sub    <- meta_df[common_samples, , drop = FALSE]

  # Administrative censoring (time_cutoff is in years; convert to time_col units)
  if (!is.null(time_cutoff)) {
    cutoff_native <- time_cutoff * switch(time_unit,
                                          days   = 365.25,
                                          months = 12,
                                          years  = 1)
    over <- meta_sub[[time_col]] > cutoff_native
    meta_sub[[time_col]][over]  <- cutoff_native
    meta_sub[[event_col]][over] <- 0
  }

  cov_str <- if (length(covariates) > 0L)
    paste("+", paste(covariates, collapse = " + ")) else ""
  fml <- stats::as.formula(
    paste0("survival::Surv(", time_col, ", ", event_col, ") ~ .gene", cov_str)
  )
  fml0 <- if (length(covariates) > 0L)
    stats::as.formula(
      paste0("survival::Surv(", time_col, ", ", event_col, ") ~", paste(covariates, collapse = " + "))
    ) else NULL

  z_crit <- stats::qnorm((1 + conf.level) / 2)

  na_cov <- if (length(covariates) > 0L)
    stats::setNames(
      lapply(covariates, function(v)
        list(hr = NA_real_, hr_lo = NA_real_, hr_hi = NA_real_, p_value = NA_real_)),
      covariates
    ) else NULL

  na_result <- list(hr = NA_real_, hr_lo = NA_real_, hr_hi = NA_real_,
                    p_value = NA_real_, n = NA_integer_, n_events = NA_integer_,
                    covariates = na_cov)

  results <- lapply(rownames(expr_matrix), function(gene) {
    fit_df <- cbind(
      meta_sub[, c(time_col, event_col, covariates), drop = FALSE],
      .gene = as.numeric(expr_matrix[gene, ])
    )
    fit <- tryCatch(
      survival::coxph(fml, data = fit_df),
      error = function(e) NULL
    )
    if (is.null(fit)) return(na_result)

    fit0 <- NULL
    if (test == "lrt" && !is.null(fml0)) {
      fit0 <- tryCatch(survival::coxph(fml0, data = fit_df), error = function(e) NULL)
    }

    s        <- summary(fit)
    coef_row <- s$coefficients[".gene", , drop = FALSE]
    log_hr   <- coef_row[, "coef"]
    se_hr    <- coef_row[, "se(coef)"]

    # Guard against numerical instability (complete separation, non-convergence):
    # an |log-HR| > log(1e5) or SE > 10 signals a degenerate model.
    if (!is.finite(log_hr) || !is.finite(se_hr) ||
        abs(log_hr) > log(1e5) || se_hr > 10) {
      return(na_result)
    }

    # Also check covariate SEs: if any covariate (e.g. stage) has SE > 10
    # it indicates separation/instability that can inflate the gene HR.
    if (length(covariates) > 0L) {
      cov_rows <- rownames(s$coefficients)[rownames(s$coefficients) != ".gene"]
      cov_ses  <- s$coefficients[cov_rows, "se(coef)", drop = TRUE]
      if (any(!is.finite(cov_ses)) || any(cov_ses > 10)) return(na_result)
    }

    cov_results <- if (length(covariates) > 0L)
      stats::setNames(lapply(covariates, function(v) {
        # Factor covariates expand to "varLevel" (e.g. "genderMALE"); match by prefix
        matched <- rownames(s$coefficients)[startsWith(rownames(s$coefficients), v)]
        if (length(matched) == 0L)
          return(list(hr = NA_real_, hr_lo = NA_real_, hr_hi = NA_real_, p_value = NA_real_))
        crow <- s$coefficients[matched[1L], , drop = FALSE]
        lhr  <- crow[, "coef"]
        shr  <- crow[, "se(coef)"]
        list(hr      = exp(lhr),
             hr_lo   = exp(lhr - z_crit * shr),
             hr_hi   = exp(lhr + z_crit * shr),
             p_value = crow[, "Pr(>|z|)"])
      }), covariates) else NULL

    p_value <- if (test == "wald") {
      coef_row[, "Pr(>|z|)"]
    } else {
      # No covariates: compare full model vs. null using fit$loglik[1] (baseline).
      # With covariates: compare full model vs. covariate-only model (fit0).
      null_loglik <- if (is.null(fml0)) fit$loglik[1] else if (!is.null(fit0)) fit0$loglik[2] else NA_real_
      if (is.na(null_loglik)) NA_real_ else {
        lrt_stat <- 2 * (fit$loglik[2] - null_loglik)
        stats::pchisq(lrt_stat, df = 1, lower.tail = FALSE)
      }
    }

    list(
      hr         = exp(log_hr),
      hr_lo      = exp(log_hr - z_crit * se_hr),
      hr_hi      = exp(log_hr + z_crit * se_hr),
      p_value    = p_value,
      n          = s$n,
      n_events   = s$nevent,
      covariates = cov_results
    )
  })
  names(results) <- rownames(expr_matrix)

  # ── Reshape into summary + per_covariate data frames ───────────────────────
  gene_names <- rownames(expr_matrix)
  summary_df <- data.frame(
    gene     = gene_names,
    hr       = vapply(results, `[[`, numeric(1L), "hr"),
    hr_lo    = vapply(results, `[[`, numeric(1L), "hr_lo"),
    hr_hi    = vapply(results, `[[`, numeric(1L), "hr_hi"),
    p_value  = vapply(results, `[[`, numeric(1L), "p_value"),
    n        = vapply(results, function(r) if (is.null(r$n))        NA_integer_ else as.integer(r$n),        integer(1L)),
    n_events = vapply(results, function(r) if (is.null(r$n_events)) NA_integer_ else as.integer(r$n_events), integer(1L)),
    stringsAsFactors = FALSE
  )
  rownames(summary_df) <- NULL

  per_cov <- if (length(covariates) > 0L) {
    rows <- lapply(gene_names, function(g) {
      cv <- results[[g]]$covariates
      if (is.null(cv)) return(NULL)
      do.call(rbind, lapply(names(cv), function(v) {
        data.frame(
          gene      = g,
          covariate = v,
          hr        = cv[[v]]$hr,
          hr_lo     = cv[[v]]$hr_lo,
          hr_hi     = cv[[v]]$hr_hi,
          p_value   = cv[[v]]$p_value,
          stringsAsFactors = FALSE
        )
      }))
    })
    pc <- do.call(rbind, rows)
    rownames(pc) <- NULL
    pc
  } else NULL

  list(summary = summary_df, per_covariate = per_cov)
}

#' Meta-analysis of Cox proportional hazards results across datasets
#'
#' Pools hazard ratios across a set of datasets (e.g. cancer types, cohorts, or
#' studies) using inverse-variance weighting on the log-HR scale. Supports both
#' fixed-effect and DerSimonian-Laird random-effects models. The primary input
#' is the named list produced by running [gene_cox()] separately on each
#' dataset. A common application is pan-cancer pooling, where each element is
#' one tumour type.
#'
#' @param cox_list Named list of Cox results, one element per dataset (e.g.
#'   cancer type, cohort, or study). Each element is the list returned by
#'   [gene_cox()] (i.e. has a `$summary` data frame with columns `gene`, `hr`,
#'   `hr_lo`, `hr_hi`, `p_value`). The list names label the datasets in the
#'   output.
#' @param method Pooling method: `"random"` (DerSimonian-Laird, default) or
#'   `"fixed"` (inverse-variance).
#' @param conf.level Confidence level for the pooled HR interval. Default
#'   `0.95`.
#' @param cox_conf.level Confidence level that was used when calling
#'   [gene_cox()] to produce `hr_lo`/`hr_hi`. Must match or SE recovery will
#'   be incorrect. Default `0.95`.
#'
#' @return A list with two elements:
#'   \describe{
#'     \item{`summary`}{Data frame with one row per gene/gene-set, ordered by
#'       `pooled_p`. Columns: `gene_set`, `k` (datasets contributing),
#'       `pooled_hr`, `pooled_hr_lo`, `pooled_hr_hi`, `pooled_p`, `Q`,
#'       `Q_pvalue`, `I2`, `tau2`, `FDR`.}
#'     \item{`per_dataset`}{Data frame with one row per dataset × gene-set:
#'       `dataset`, `gene_set`, `hr`, `hr_lo`, `hr_hi`, `p_value`, `log_hr`,
#'       `se_loghr`. `dataset` is taken from the names of `cox_list`.}
#'   }
#' @export
meta_cox <- function(cox_list,
                     method         = c("random", "fixed"),
                     conf.level     = 0.95,
                     cox_conf.level = 0.95) {
  method        <- match.arg(method)
  dataset_names <- names(cox_list)

  z_cox <- stats::qnorm((1 + cox_conf.level) / 2)  # to recover SE from stored CIs
  z_out <- stats::qnorm((1 + conf.level) / 2)       # for output CIs

  # ── Build per-dataset long data frame ────────────────────────────────────────
  # Each cox_list[[ds]] is a gene_cox() result: list(summary, per_covariate).
  per_dataset_rows <- lapply(dataset_names, function(ds) {
    summ <- cox_list[[ds]]$summary
    if (is.null(summ) || !is.data.frame(summ))
      rlang::abort(paste0("`cox_list[['", ds, "']]` does not look like a gene_cox() result ",
                          "(missing `$summary` data frame)."))
    log_hr   <- log(summ$hr)
    se_loghr <- ifelse(!is.na(summ$hr_lo) & !is.na(summ$hr_hi) &
                       summ$hr_lo > 0 & summ$hr_hi > 0,
                       (log(summ$hr_hi) - log(summ$hr_lo)) / (2 * z_cox),
                       NA_real_)
    data.frame(dataset  = ds,
               gene_set = summ$gene,
               hr       = summ$hr,
               hr_lo    = summ$hr_lo,
               hr_hi    = summ$hr_hi,
               p_value  = summ$p_value,
               log_hr   = log_hr,
               se_loghr = se_loghr,
               stringsAsFactors = FALSE)
  })
  per_dataset <- do.call(rbind, per_dataset_rows)
  rownames(per_dataset) <- NULL
  gene_sets   <- unique(per_dataset$gene_set)

  # ── Meta-analyze each gene set ───────────────────────────────────────────────
  summary_rows <- lapply(gene_sets, function(gs) {
    sub   <- per_dataset[per_dataset$gene_set == gs, , drop = FALSE]
    valid <- is.finite(sub$log_hr) & is.finite(sub$se_loghr) & sub$se_loghr > 0
    k     <- sum(valid)

    if (k == 0L) {
      return(data.frame(gene_set = gs, k = 0L,
                        pooled_hr = NA_real_, pooled_hr_lo = NA_real_,
                        pooled_hr_hi = NA_real_, pooled_p = NA_real_,
                        Q = NA_real_, Q_pvalue = NA_real_,
                        I2 = NA_real_, tau2 = NA_real_,
                        stringsAsFactors = FALSE))
    }

    res <- .meta_gene(sub$log_hr[valid], sub$se_loghr[valid]^2, method = method)
    data.frame(
      gene_set     = gs,
      k            = k,
      pooled_hr    = exp(res$pooled_effect),
      pooled_hr_lo = exp(res$pooled_effect - z_out * res$se),
      pooled_hr_hi = exp(res$pooled_effect + z_out * res$se),
      pooled_p     = res$p_value,
      Q            = res$Q,
      Q_pvalue     = res$Q_pvalue,
      I2           = res$I2,
      tau2         = res$tau2,
      stringsAsFactors = FALSE
    )
  })

  summary_df      <- do.call(rbind, summary_rows)
  summary_df$FDR  <- stats::p.adjust(summary_df$pooled_p, method = "BH")
  summary_df      <- summary_df[order(summary_df$pooled_p), ]
  rownames(summary_df) <- NULL

  list(summary = summary_df, per_dataset = per_dataset)
}

# ---------------------------------------------------------------------------
# Logistic regression
# ---------------------------------------------------------------------------

#' Per-gene logistic regression against a binary outcome
#'
#' Fits a logistic regression of a binary outcome on each gene (or gene-set
#' score) with optional adjustment covariates, returning the odds ratio and
#' both Wald and likelihood-ratio-test p-values. This is the logistic analogue
#' of [gene_cox()]; its output feeds [meta_logistic()] for cross-dataset pooling.
#'
#' @param expr_matrix Numeric matrix with genes (or gene-set scores) in rows and
#'   samples in columns. Row names are the feature identifiers; column names must
#'   match `rownames(meta_df)`.
#' @param meta_df Data frame of sample metadata; row names identify samples.
#'   Must contain `event_col` and any `covariates`.
#' @param event_col Name of the binary outcome column in `meta_df`. Values must
#'   be `0`/`1` or logical (coerced to integer; `1`/`TRUE` = event).
#' @param covariates Character vector of adjustment covariate columns in
#'   `meta_df`. Default `NULL` (unadjusted).
#' @param test P-value reported in the `p_value` column: `"wald"` (default) or
#'   `"lrt"` (likelihood-ratio test of the gene term). Both are always computed
#'   and returned (`p_wald`, `p_lrt`).
#' @param conf.level Confidence level for the odds-ratio interval. Default
#'   `0.95`.
#'
#' @return A list with two elements:
#'   \describe{
#'     \item{`summary`}{Data frame, one row per gene: `gene`, `or`, `or_lo`,
#'       `or_hi`, `log_or`, `se` (SE of `log_or`), `p_wald`, `p_lrt`, `p_value`
#'       (the selected test), `delta_aic` (AIC of covariate-only model minus full
#'       model; higher favours the gene), `n`, `n_events`.}
#'     \item{`per_covariate`}{Data frame of covariate odds ratios per gene
#'       (`gene`, `covariate`, `or`, `or_lo`, `or_hi`, `p_value`), or `NULL`
#'       when no covariates are supplied.}
#'   }
#' @export
gene_logistic <- function(expr_matrix, meta_df, event_col,
                          covariates = NULL,
                          test       = c("wald", "lrt"),
                          conf.level = 0.95) {
  test <- match.arg(test)
  .check_cols(meta_df, c(event_col, covariates))

  common_samples <- intersect(colnames(expr_matrix), rownames(meta_df))
  if (length(common_samples) < 3L)
    stop("Fewer than 3 samples matched between `expr_matrix` columns and `meta_df` row names.")

  expr_matrix <- expr_matrix[, common_samples, drop = FALSE]
  meta_sub    <- meta_df[common_samples, , drop = FALSE]

  z_crit <- stats::qnorm((1 + conf.level) / 2)

  cov_str <- if (length(covariates) > 0L)
    paste("+", paste(covariates, collapse = " + ")) else ""
  fml  <- stats::as.formula(paste0(event_col, " ~ .gene", cov_str))
  # Null model for the LRT: covariate-only (or intercept-only when unadjusted).
  fml0 <- if (length(covariates) > 0L)
    stats::as.formula(paste0(event_col, " ~ ", paste(covariates, collapse = " + ")))
  else
    stats::as.formula(paste0(event_col, " ~ 1"))

  na_cov <- if (length(covariates) > 0L)
    stats::setNames(
      lapply(covariates, function(v)
        list(or = NA_real_, or_lo = NA_real_, or_hi = NA_real_, p_value = NA_real_)),
      covariates
    ) else NULL

  na_result <- list(or = NA_real_, or_lo = NA_real_, or_hi = NA_real_,
                    log_or = NA_real_, se = NA_real_, p_wald = NA_real_,
                    p_lrt = NA_real_, delta_aic = NA_real_,
                    n = NA_integer_, n_events = NA_integer_, covariates = na_cov)

  results <- lapply(rownames(expr_matrix), function(gene) {
    fit_df <- cbind(
      meta_sub[, c(event_col, covariates), drop = FALSE],
      .gene = as.numeric(expr_matrix[gene, ])
    )
    fit_df[[event_col]] <- as.integer(fit_df[[event_col]])

    # Restrict fit and fit0 to complete cases on all variables in the larger
    # model, so the LRT compares nested models on identical data.
    keep <- stats::complete.cases(
      fit_df[, c(".gene", event_col, covariates), drop = FALSE])
    fit_df <- fit_df[keep, , drop = FALSE]
    if (nrow(fit_df) < 3L) return(na_result)

    fit  <- tryCatch(stats::glm(fml,  data = fit_df, family = stats::binomial()),
                     error = function(e) NULL)
    fit0 <- tryCatch(stats::glm(fml0, data = fit_df, family = stats::binomial()),
                     error = function(e) NULL)
    if (is.null(fit) || is.null(fit0)) return(na_result)
    if (stats::nobs(fit) != stats::nobs(fit0)) return(na_result)  # guard N mismatch

    s <- summary(fit)
    if (!(".gene" %in% rownames(s$coefficients))) return(na_result)
    coef_row <- s$coefficients[".gene", ]
    log_or   <- unname(coef_row["Estimate"])
    se_or    <- unname(coef_row["Std. Error"])

    # Guard against separation / non-convergence (as in gene_cox()).
    if (!is.finite(log_or) || !is.finite(se_or) ||
        abs(log_or) > log(1e5) || se_or > 10) {
      return(na_result)
    }

    lrt_stat <- 2 * as.numeric(stats::logLik(fit) - stats::logLik(fit0))
    p_lrt    <- stats::pchisq(lrt_stat, df = 1, lower.tail = FALSE)

    cov_results <- if (length(covariates) > 0L)
      stats::setNames(lapply(covariates, function(v) {
        # Factor covariates expand to "varLevel"; match by prefix as in gene_cox().
        matched <- rownames(s$coefficients)[startsWith(rownames(s$coefficients), v)]
        if (length(matched) == 0L)
          return(list(or = NA_real_, or_lo = NA_real_, or_hi = NA_real_, p_value = NA_real_))
        crow <- s$coefficients[matched[1L], ]
        lor  <- unname(crow["Estimate"]); sor <- unname(crow["Std. Error"])
        list(or      = exp(lor),
             or_lo   = exp(lor - z_crit * sor),
             or_hi   = exp(lor + z_crit * sor),
             p_value = unname(crow["Pr(>|z|)"]))
      }), covariates) else NULL

    list(
      or        = exp(log_or),
      or_lo     = exp(log_or - z_crit * se_or),
      or_hi     = exp(log_or + z_crit * se_or),
      log_or    = log_or,
      se        = se_or,
      p_wald    = unname(coef_row["Pr(>|z|)"]),
      p_lrt     = p_lrt,
      delta_aic = stats::AIC(fit0) - stats::AIC(fit),
      n         = as.integer(stats::nobs(fit)),
      n_events  = sum(fit_df[[event_col]] == 1L),
      covariates = cov_results
    )
  })
  names(results) <- rownames(expr_matrix)

  gene_names <- rownames(expr_matrix)
  p_sel <- if (test == "wald")
    vapply(results, `[[`, numeric(1L), "p_wald")
  else
    vapply(results, `[[`, numeric(1L), "p_lrt")

  summary_df <- data.frame(
    gene      = gene_names,
    or        = vapply(results, `[[`, numeric(1L), "or"),
    or_lo     = vapply(results, `[[`, numeric(1L), "or_lo"),
    or_hi     = vapply(results, `[[`, numeric(1L), "or_hi"),
    log_or    = vapply(results, `[[`, numeric(1L), "log_or"),
    se        = vapply(results, `[[`, numeric(1L), "se"),
    p_wald    = vapply(results, `[[`, numeric(1L), "p_wald"),
    p_lrt     = vapply(results, `[[`, numeric(1L), "p_lrt"),
    p_value   = p_sel,
    delta_aic = vapply(results, `[[`, numeric(1L), "delta_aic"),
    n         = vapply(results, function(r) if (is.null(r$n))        NA_integer_ else as.integer(r$n),        integer(1L)),
    n_events  = vapply(results, function(r) if (is.null(r$n_events)) NA_integer_ else as.integer(r$n_events), integer(1L)),
    stringsAsFactors = FALSE
  )
  rownames(summary_df) <- NULL

  per_cov <- if (length(covariates) > 0L) {
    rows <- lapply(gene_names, function(g) {
      cv <- results[[g]]$covariates
      if (is.null(cv)) return(NULL)
      do.call(rbind, lapply(names(cv), function(v) {
        data.frame(
          gene      = g,
          covariate = v,
          or        = cv[[v]]$or,
          or_lo     = cv[[v]]$or_lo,
          or_hi     = cv[[v]]$or_hi,
          p_value   = cv[[v]]$p_value,
          stringsAsFactors = FALSE
        )
      }))
    })
    pc <- do.call(rbind, rows)
    rownames(pc) <- NULL
    pc
  } else NULL

  list(summary = summary_df, per_covariate = per_cov)
}

#' Meta-analysis of logistic regression results across datasets
#'
#' Pools odds ratios across a set of datasets (e.g. cohorts or studies) using
#' inverse-variance weighting on the log-OR scale. Supports both fixed-effect
#' and DerSimonian-Laird random-effects models. This is the logistic analogue
#' of [meta_cox()]; the primary input is the named list produced by running
#' [gene_logistic()] separately on each dataset.
#'
#' @param logistic_list Named list of logistic results, one element per dataset.
#'   Each element is the list returned by [gene_logistic()] (i.e. has a
#'   `$summary` data frame with columns `gene`, `log_or`, `se`). The list names
#'   label the datasets in the output.
#' @param method Pooling method: `"random"` (DerSimonian-Laird, default) or
#'   `"fixed"` (inverse-variance).
#' @param conf.level Confidence level for the pooled OR interval. Default
#'   `0.95`.
#'
#' @return A list with two elements:
#'   \describe{
#'     \item{`summary`}{Data frame with one row per gene/gene-set, ordered by
#'       `pooled_p`. Columns: `gene_set`, `k` (datasets contributing),
#'       `pooled_or`, `pooled_or_lo`, `pooled_or_hi`, `pooled_p`, `Q`,
#'       `Q_pvalue`, `I2`, `tau2`, `FDR`.}
#'     \item{`per_dataset`}{Data frame with one row per dataset × gene-set:
#'       `dataset`, `gene_set`, `or`, `or_lo`, `or_hi`, `p_value`, `log_or`,
#'       `se`. `dataset` is taken from the names of `logistic_list`.}
#'   }
#' @export
meta_logistic <- function(logistic_list,
                          method     = c("random", "fixed"),
                          conf.level = 0.95) {
  method        <- match.arg(method)
  dataset_names <- names(logistic_list)

  z_out <- stats::qnorm((1 + conf.level) / 2)  # for output CIs

  # ── Build per-dataset long data frame ────────────────────────────────────────
  # Each logistic_list[[ds]] is a gene_logistic() result: list(summary, per_covariate).
  per_dataset_rows <- lapply(dataset_names, function(ds) {
    summ <- logistic_list[[ds]]$summary
    if (is.null(summ) || !is.data.frame(summ))
      rlang::abort(paste0("`logistic_list[['", ds, "']]` does not look like a ",
                          "gene_logistic() result (missing `$summary` data frame)."))
    data.frame(dataset  = ds,
               gene_set = summ$gene,
               or       = summ$or,
               or_lo    = summ$or_lo,
               or_hi    = summ$or_hi,
               p_value  = summ$p_value,
               log_or   = summ$log_or,
               se       = summ$se,
               stringsAsFactors = FALSE)
  })
  per_dataset <- do.call(rbind, per_dataset_rows)
  rownames(per_dataset) <- NULL
  gene_sets   <- unique(per_dataset$gene_set)

  # ── Meta-analyze each gene set ───────────────────────────────────────────────
  summary_rows <- lapply(gene_sets, function(gs) {
    sub   <- per_dataset[per_dataset$gene_set == gs, , drop = FALSE]
    valid <- is.finite(sub$log_or) & is.finite(sub$se) & sub$se > 0
    k     <- sum(valid)

    if (k == 0L) {
      return(data.frame(gene_set = gs, k = 0L,
                        pooled_or = NA_real_, pooled_or_lo = NA_real_,
                        pooled_or_hi = NA_real_, pooled_p = NA_real_,
                        Q = NA_real_, Q_pvalue = NA_real_,
                        I2 = NA_real_, tau2 = NA_real_,
                        stringsAsFactors = FALSE))
    }

    res <- .meta_gene(sub$log_or[valid], sub$se[valid]^2, method = method)
    data.frame(
      gene_set     = gs,
      k            = k,
      pooled_or    = exp(res$pooled_effect),
      pooled_or_lo = exp(res$pooled_effect - z_out * res$se),
      pooled_or_hi = exp(res$pooled_effect + z_out * res$se),
      pooled_p     = res$p_value,
      Q            = res$Q,
      Q_pvalue     = res$Q_pvalue,
      I2           = res$I2,
      tau2         = res$tau2,
      stringsAsFactors = FALSE
    )
  })

  summary_df      <- do.call(rbind, summary_rows)
  summary_df$FDR  <- stats::p.adjust(summary_df$pooled_p, method = "BH")
  summary_df      <- summary_df[order(summary_df$pooled_p), ]
  rownames(summary_df) <- NULL

  list(summary = summary_df, per_dataset = per_dataset)
}

# ---------------------------------------------------------------------------
# Cell type proportions
# ---------------------------------------------------------------------------

#' Compute cell type proportions per sample
#'
#' For each sample, counts cells per cluster/cell type and converts to
#' proportions. Returns a wide data.table with one row per sample, one
#' column per cluster, plus a `n_cells` column with the total cell count.
#'
#' @param df A data frame or data.table with one row per cell.
#' @param sample_col Character. Name of the column identifying samples.
#' @param cluster_col Character. Name of the column identifying cell types
#'   or clusters.
#'
#' @return A data.table with columns: `sample_col`, one numeric proportion
#'   column per cluster (values in \[0, 1\]), and `n_cells` (total cells per
#'   sample). Clusters absent in a sample are filled with `0`.
#' @export
#'
#' @examples
#' df <- data.frame(
#'   sampleid = rep(c("S1", "S2"), each = 100),
#'   celltype = sample(c("T cell", "B cell", "NK"), 200, replace = TRUE)
#' )
#' cell_proportions(df, sample_col = "sampleid", cluster_col = "celltype")
cell_proportions <- function(df, sample_col, cluster_col) {
  dt <- data.table::as.data.table(df)
  .check_cols(dt, c(sample_col, cluster_col))

  counts <- dt[, .N, by = c(sample_col, cluster_col)]
  wide <- data.table::dcast(
    counts,
    stats::as.formula(paste(sample_col, "~", cluster_col)),
    value.var = "N",
    fill = 0L
  )

  cluster_cols <- setdiff(names(wide), sample_col)
  total <- rowSums(wide[, cluster_cols, with = FALSE])

  wide[, (cluster_cols) := lapply(.SD, function(x) x / total),
       .SDcols = cluster_cols]
  wide[, n_cells := total]

  wide
}
