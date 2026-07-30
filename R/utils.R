#' Internal utility functions for expresso
#'
#' These helpers are not exported and are intended for use within the package.
#'
#' @importFrom data.table := .SD as.data.table data.table melt
#' @importFrom rlang "%||%"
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

#' Evaluate an expression under a fixed seed without disturbing the global RNG
#'
#' Sets the seed, evaluates `expr`, then restores the caller's `.Random.seed`
#' (or removes it if none existed) so functions that shuffle/sample internally
#' do not leak a deterministic seed into the user's session.
#' @noRd
.with_seed <- function(seed, expr) {
  if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
    old <- get(".Random.seed", envir = .GlobalEnv)
    on.exit(assign(".Random.seed", old, envir = .GlobalEnv), add = TRUE)
  } else {
    on.exit(suppressWarnings(rm(".Random.seed", envir = .GlobalEnv)), add = TRUE)
  }
  set.seed(seed)
  expr
}

#' Coerce a size argument to a grid unit
#'
#' Size arguments (colour bar height/width, ...) accept either a bare number,
#' interpreted in `default_unit`, or a [grid::unit()] object, which is passed
#' through untouched. `NULL` stays `NULL` so callers can fall back to the theme.
#'
#' `default_unit` differs per function for backward compatibility — `"cm"` in
#' [plot_scatter()], `"line"` in [plot_dotplot()] — so pass an explicit unit
#' when the distinction matters.
#' @noRd
.as_unit <- function(x, default_unit = "cm", arg = "size") {
  if (is.null(x) || grid::is.unit(x)) return(x)
  if (!is.numeric(x) || length(x) != 1L || is.na(x))
    rlang::abort(paste0("`", arg, "` must be a single number or a grid::unit(), not ",
                        class(x)[1], " of length ", length(x), "."))
  grid::unit(x, default_unit)
}
