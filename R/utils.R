#' Internal utility functions for expresso
#'
#' These helpers are not exported and are intended for use within the package.
#'
#' @importFrom data.table := .SD as.data.table data.table melt
#' @name expresso-utils
#' @keywords internal
NULL

# ---------------------------------------------------------------------------
# Column / input validation
# ---------------------------------------------------------------------------

#' Check that required columns exist in a data frame
#'
#' @param df A data frame.
#' @param cols Character vector of required column names.
#' @param arg_name Name of the argument to mention in the error message.
#' @noRd
.check_cols <- function(df, cols, arg_name = "data") {
  missing_cols <- setdiff(cols, colnames(df))
  if (length(missing_cols) > 0) {
    rlang::abort(
      paste0(
        "`", arg_name, "` must contain column(s): ",
        paste(missing_cols, collapse = ", "), "."
      )
    )
  }
  invisible(df)
}

#' Check that an object is (or can be coerced to) a data frame
#' @noRd
.as_df <- function(x, arg_name = "data") {
  if (!is.data.frame(x)) {
    tryCatch(
      x <- as.data.frame(x),
      error = function(e) {
        rlang::abort(paste0("`", arg_name, "` must be a data frame or coercible to one."))
      }
    )
  }
  x
}

# ---------------------------------------------------------------------------
# Label / annotation helpers
# ---------------------------------------------------------------------------

#' Add gene labels to the top N significant points on a plot
#'
#' Annotates the most significant features (e.g., genes) on a scatter plot
#' using `ggrepel` if available, falling back to `ggplot2::geom_text()`.
#'
#' @param p A `ggplot2` plot object.
#' @param data A data frame with at least the columns mapped to `x`, `y`, and
#'   a label column.
#' @param label_col Column name (string) containing gene/feature labels.
#' @param x_col Column name mapped to the x aesthetic. Default `"log2FoldChange"`.
#' @param y_col Column name mapped to the y aesthetic. Default `"neg_log10_padj"`.
#' @param n Top N features to label, ranked by `|x|` then `y`. Default `10`.
#' @param size Text size. Default `3`.
#' @param color Text color. Default `"grey20"`.
#'
#' @return The input `ggplot2` plot with labels added.
#' @export
#'
#' @examples
#' \dontrun{
#' p <- plot_volcano(de_results)
#' p <- add_gene_labels(p, de_results, label_col = "gene")
#' }
add_gene_labels <- function(p, data, label_col,
                             x_col = "log2FoldChange",
                             y_col = "neg_log10_padj",
                             n = 10,
                             size = 3,
                             color = "grey20") {
  .check_cols(data, c(label_col, x_col, y_col))

  # Select top N by significance then effect size
  top <- data[order(-data[[y_col]], -abs(data[[x_col]])), ]
  top <- utils::head(top, n)

  if (requireNamespace("ggrepel", quietly = TRUE)) {
    p <- p + ggrepel::geom_text_repel(
      data    = top,
      mapping = ggplot2::aes(
        x     = .data[[x_col]],
        y     = .data[[y_col]],
        label = .data[[label_col]]
      ),
      size    = size,
      colour  = color,
      segment.colour = "grey60",
      segment.size   = 0.3,
      box.padding    = 0.4,
      max.overlaps   = Inf,
      inherit.aes    = FALSE
    )
  } else {
    p <- p + ggplot2::geom_text(
      data    = top,
      mapping = ggplot2::aes(
        x     = .data[[x_col]],
        y     = .data[[y_col]],
        label = .data[[label_col]]
      ),
      size   = size,
      colour = color,
      inherit.aes = FALSE
    )
  }
  p
}

# ---------------------------------------------------------------------------
# Clustering helpers
# ---------------------------------------------------------------------------

#' Hierarchical clustering order and dendrogram for matrix rows or columns
#'
#' Computes a distance matrix, runs `hclust`, and returns the leaf order and
#' dendrogram. Supports Euclidean distance (via [stats::dist()]) or
#' correlation-based distances (Pearson / Spearman).
#'
#' @param mat Numeric matrix. Row names or column names are used as labels.
#' @param along `"col"` (default) to cluster columns, or `"row"` to cluster
#'   rows.
#' @param dist_method Distance method. One of `"euclidean"` (default),
#'   `"pearson"`, or `"spearman"`. Pearson/Spearman use `1 - cor` as the
#'   distance.
#' @param hclust_method Agglomeration method passed to [stats::hclust()].
#'   Default `"ward.D2"`.
#'
#' @return A list with two elements:
#'   \describe{
#'     \item{`order`}{Character vector of row/column names in dendrogram leaf
#'       order.}
#'     \item{`dend`}{A [stats::dendrogram] object suitable for passing to
#'       `cluster_rows` / `cluster_columns` in ComplexHeatmap.}
#'   }
#' @export
mat_hclust <- function(mat,
                       along        = c("col", "row"),
                       dist_method  = c("euclidean", "pearson", "spearman"),
                       hclust_method = "ward.D2") {
  along       <- match.arg(along)
  dist_method <- match.arg(dist_method)

  # Work on the dimension to be clustered as rows
  m    <- if (along == "col") t(mat) else mat
  nms  <- rownames(m)

  # NA imputation: replace with row mean (neutral for both HR and z-score data)
  if (anyNA(m)) {
    row_means <- rowMeans(m, na.rm = TRUE)
    for (k in seq_len(nrow(m))) {
      m[k, is.na(m[k, ])] <- row_means[k]
    }
  }

  d <- if (dist_method %in% c("pearson", "spearman")) {
    cor_mat <- cor(t(m), method = dist_method, use = "pairwise.complete.obs")
    cor_mat[is.na(cor_mat)] <- 0
    as.dist(1 - cor_mat)
  } else {
    dist(m, method = dist_method)
  }

  hc <- hclust(d, method = hclust_method)
  list(order = nms[hc$order],
       dend  = as.dendrogram(hc))
}

# ---------------------------------------------------------------------------
# Misc helpers
# ---------------------------------------------------------------------------

#' Compute -log10(p) with a floor for zero p-values
#' @noRd
.neg_log10 <- function(p, floor = 1e-300) {
  -log10(pmax(p, floor))
}

#' Clamp values to [lo, hi]
#' @noRd
.clamp <- function(x, lo, hi) pmin(pmax(x, lo), hi)

#' Diverging blue-white-red palette with dichromat fallback
#'
#' Returns the 12-color DarkRedtoBlue palette from `scales::dichromat_pal()`
#' when available; otherwise falls back to the built-in `"diverging_bwr"`.
#' @noRd
.diverging_colors <- function(n = 12) {
  tryCatch(
    scales::dichromat_pal("DarkRedtoBlue.12")(n),
    error = function(e) expresso_colors("diverging_bwr", n = n)
  )
}
