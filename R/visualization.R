#' expresso visualization functions
#'
#' @description
#' Functions for visualizing transcriptome data, covering both bulk RNA-seq
#' (volcano, MA, PCA, heatmap) and single-cell RNA-seq (dimensionality
#' reduction, feature, violin, dot plot) workflows.
#'
#' @name expresso-vis
NULL

# ---------------------------------------------------------------------------
# Volcano plot
# ---------------------------------------------------------------------------

#' Volcano plot for differential expression results
#'
#' Creates a volcano plot (log2 fold-change vs. -log10 adjusted p-value) from
#' a differential expression result data frame, as returned by DESeq2, edgeR,
#' or limma.
#'
#' @param data A data frame with one row per gene/feature. Must contain columns
#'   specified by `fc_col` and `pval_col`.
#' @param fc_col Column name for log2 fold-change. Default `"log2FoldChange"`.
#' @param pval_col Column name for (adjusted) p-value. Default `"padj"`.
#' @param fc_cutoff Fold-change cutoff (absolute log2 scale) for labelling
#'   significant genes. Default `1`.
#' @param pval_cutoff Adjusted p-value cutoff. Default `0.05`.
#' @param colors Named character vector with colors for `"up"`, `"down"`, and
#'   `"ns"` (not significant) points. Uses expresso palette by default.
#' @param point_size Size of points. Default `1.5`.
#' @param point_alpha Alpha transparency of points. Default `0.7`.
#' @param title Plot title. Default `NULL` (no title).
#' @param subtitle Plot subtitle. Default `NULL`.
#' @param xlab X-axis label. Default `"log2 fold change"`.
#' @param ylab Y-axis label. Default `"-log10 adjusted p-value"`.
#' @param add_cutoff_lines Logical; draw dashed reference lines at the cutoffs.
#'   Default `TRUE`.
#'
#' @return A `ggplot2` plot object.
#' @export
#'
#' @examples
#' set.seed(42)
#' de <- data.frame(
#'   log2FoldChange = rnorm(500, sd = 2),
#'   padj           = runif(500)
#' )
#' plot_volcano(de)
plot_volcano <- function(data,
                         fc_col    = "log2FoldChange",
                         pval_col  = "padj",
                         fc_cutoff   = 1,
                         pval_cutoff = 0.05,
                         colors    = NULL,
                         point_size  = 1.5,
                         point_alpha = 0.7,
                         title     = NULL,
                         subtitle  = NULL,
                         xlab      = "log2 fold change",
                         ylab      = "-log10 adjusted p-value",
                         add_cutoff_lines = TRUE) {

  data <- .as_df(data)
  .check_cols(data, c(fc_col, pval_col))

  # -log10(p) with a floor so p = 0 does not produce Inf
  neg_log10 <- function(p) -log10(pmax(p, 1e-300))

  # Defaults colors
  if (is.null(colors)) {
    colors <- c(up = "#C44E52", down = "#4C72B0", ns = "grey70")
  }

  # Classify genes
  data$.fc   <- data[[fc_col]]
  data$.pval <- data[[pval_col]]
  data$.y    <- neg_log10(data$.pval)

  data$.sig <- "ns"
  data$.sig[data$.fc >  fc_cutoff & !is.na(data$.pval) & data$.pval < pval_cutoff] <- "up"
  data$.sig[data$.fc < -fc_cutoff & !is.na(data$.pval) & data$.pval < pval_cutoff] <- "down"
  data$.sig <- factor(data$.sig, levels = c("up", "down", "ns"))

  # Remove rows with NA in key columns
  data <- data[!is.na(data$.fc) & !is.na(data$.pval), ]

  p <- ggplot2::ggplot(data, ggplot2::aes(x = .fc, y = .y, colour = .sig)) +
    ggplot2::geom_point(size = point_size, alpha = point_alpha) +
    ggplot2::scale_colour_manual(
      values = colors,
      labels = c(
        up   = paste0("Up (FC > ", fc_cutoff, ")"),
        down = paste0("Down (FC < -", fc_cutoff, ")"),
        ns   = "Not significant"
      ),
      name = NULL,
      drop = FALSE
    ) +
    ggplot2::labs(title = title, subtitle = subtitle, x = xlab, y = ylab) +
    theme_expresso(grid = "none") +
    ggplot2::theme(legend.position = "top")

  if (add_cutoff_lines) {
    y_cut <- neg_log10(pval_cutoff)
    p <- p +
      ggplot2::geom_hline(yintercept = y_cut, linetype = "dashed",
                          colour = "grey40", linewidth = 0.4) +
      ggplot2::geom_vline(xintercept = c(-fc_cutoff, fc_cutoff),
                          linetype = "dashed", colour = "grey40", linewidth = 0.4)
  }

  p
}

# ---------------------------------------------------------------------------
# Gene labels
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
#' @param fontface Font face for the labels. Default `"italic"` (the usual
#'   convention for gene symbols).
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
                             color = "grey20",
                             fontface = "italic") {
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
      size     = size,
      colour   = color,
      fontface = fontface,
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
      size     = size,
      colour   = color,
      fontface = fontface,
      inherit.aes = FALSE
    )
  }
  p
}

# ---------------------------------------------------------------------------
# MA plot
# ---------------------------------------------------------------------------

#' MA plot for differential expression results
#'
#' Plots the mean expression (A) vs. log2 fold-change (M) for differential
#' expression results.
#'
#' @param data A data frame with one row per gene. Must contain columns
#'   specified by `mean_col` and `fc_col`.
#' @param mean_col Column name for mean expression (log scale or counts).
#'   Default `"baseMean"`.
#' @param fc_col Column name for log2 fold-change. Default `"log2FoldChange"`.
#' @param pval_col Column name for (adjusted) p-value used for coloring.
#'   Default `"padj"`.
#' @param pval_cutoff Adjusted p-value cutoff for highlighting. Default `0.05`.
#' @param colors Named character vector with colors for `"sig"` and `"ns"` points.
#' @param point_size Size of points. Default `1.2`.
#' @param point_alpha Alpha transparency. Default `0.6`.
#' @param title Plot title. Default `NULL`.
#' @param log_mean Logical; log10-transform the mean expression axis. Default `TRUE`.
#'
#' @return A `ggplot2` plot object.
#' @export
#'
#' @examples
#' set.seed(1)
#' de <- data.frame(
#'   baseMean       = abs(rnorm(300, mean = 500, sd = 400)),
#'   log2FoldChange = rnorm(300),
#'   padj           = runif(300)
#' )
#' plot_ma(de)
plot_ma <- function(data,
                    mean_col    = "baseMean",
                    fc_col      = "log2FoldChange",
                    pval_col    = "padj",
                    pval_cutoff = 0.05,
                    colors      = NULL,
                    point_size  = 1.2,
                    point_alpha = 0.6,
                    title       = NULL,
                    log_mean    = TRUE) {

  data <- .as_df(data)
  .check_cols(data, c(mean_col, fc_col, pval_col))

  if (is.null(colors)) {
    colors <- c(sig = "#C44E52", ns = "grey70")
  }

  data$.mean <- data[[mean_col]]
  data$.fc   <- data[[fc_col]]
  data$.pval <- data[[pval_col]]
  data$.sig  <- ifelse(!is.na(data$.pval) & data$.pval < pval_cutoff, "sig", "ns")
  data$.sig  <- factor(data$.sig, levels = c("sig", "ns"))

  data <- data[!is.na(data$.mean) & !is.na(data$.fc), ]

  xlab <- if (log_mean) "log10 mean expression" else "Mean expression"
  if (log_mean) data$.mean <- log10(data$.mean + 1)

  ggplot2::ggplot(data, ggplot2::aes(x = .mean, y = .fc, colour = .sig)) +
    ggplot2::geom_point(size = point_size, alpha = point_alpha) +
    ggplot2::geom_hline(yintercept = 0, linetype = "solid",
                        colour = "grey30", linewidth = 0.5) +
    ggplot2::scale_colour_manual(
      values = colors,
      labels = c(sig = paste0("p < ", pval_cutoff), ns = "Not significant"),
      name   = NULL
    ) +
    ggplot2::labs(title = title,
                  x = xlab,
                  y = "log2 fold change") +
    theme_expresso(grid = "both") +
    ggplot2::theme(legend.position = "top")
}

# ---------------------------------------------------------------------------
# PCA plot
# ---------------------------------------------------------------------------

#' PCA biplot for bulk RNA-seq samples
#'
#' Computes PCA from a genes-by-samples expression matrix and plots the first
#' two (or user-specified) principal components.
#'
#' @param mat A numeric matrix (genes in rows, samples in columns) **or** a
#'   `SummarizedExperiment` / `DESeqDataSet` object. For SE objects the `assay`
#'   argument selects which assay to use.
#' @param assay Assay name to extract from a `SummarizedExperiment`. Default
#'   `"counts"`. Ignored when `mat` is a plain matrix.
#' @param meta A data frame of sample metadata with rownames matching
#'   `colnames(mat)`. Used for coloring/shaping points. Optional.
#' @param color_by Column in `meta` to map to point color. Default `NULL`.
#' @param shape_by Column in `meta` to map to point shape. Default `NULL`.
#' @param pc_x Which principal component for the x-axis. Default `1`.
#' @param pc_y Which principal component for the y-axis. Default `2`.
#' @param ntop Number of most-variable genes to use for PCA. Default `500`.
#' @param point_size Size of points. Default `3`.
#' @param label Logical; label points with sample names. Default `FALSE`.
#' @param title Plot title. Default `"PCA"`.
#'
#' @return A `ggplot2` plot object.
#' @export
#'
#' @examples
#' set.seed(7)
#' mat  <- matrix(rpois(200 * 20, lambda = 100), nrow = 200)
#' colnames(mat) <- paste0("S", seq_len(20))
#' meta <- data.frame(group = rep(c("A", "B"), each = 10),
#'                    row.names = colnames(mat))
#' plot_pca(mat, meta = meta, color_by = "group")
plot_pca <- function(mat,
                     assay      = "counts",
                     meta       = NULL,
                     color_by   = NULL,
                     shape_by   = NULL,
                     pc_x       = 1,
                     pc_y       = 2,
                     ntop       = 500,
                     point_size = 3,
                     label      = FALSE,
                     title      = "PCA") {

  # Extract matrix from SummarizedExperiment-like objects
  if (inherits(mat, "SummarizedExperiment")) {
    if (!requireNamespace("SummarizedExperiment", quietly = TRUE)) {
      rlang::abort("Install the 'SummarizedExperiment' package to use SE objects.")
    }
    mat <- SummarizedExperiment::assay(mat, assay)
  }

  if (!is.matrix(mat)) mat <- as.matrix(mat)

  # Select most variable genes (vectorized row variance)
  rv   <- .rowVars(mat)
  top  <- order(rv, decreasing = TRUE)[seq_len(min(ntop, nrow(mat)))]
  mat  <- mat[top, , drop = FALSE]

  # PCA (on transposed: samples in rows)
  pca_res  <- stats::prcomp(t(mat), scale. = TRUE)
  pct_var  <- round(100 * pca_res$sdev^2 / sum(pca_res$sdev^2), 1)

  plot_df <- as.data.frame(pca_res$x[, c(pc_x, pc_y)])
  colnames(plot_df) <- c("PC_x", "PC_y")
  plot_df$.sample <- rownames(plot_df)

  if (!is.null(meta)) {
    common <- intersect(rownames(plot_df), rownames(meta))
    plot_df <- cbind(plot_df[common, ], meta[common, , drop = FALSE])
  }

  aes_args <- ggplot2::aes(x = PC_x, y = PC_y)

  p <- ggplot2::ggplot(plot_df, aes_args) +
    ggplot2::labs(
      title = title,
      x = paste0("PC", pc_x, " (", pct_var[pc_x], "%)"),
      y = paste0("PC", pc_y, " (", pct_var[pc_y], "%)")
    ) +
    theme_expresso()

  # Build geom_point call with optional color/shape
  geom_args <- list(size = point_size)
  point_aes <- list()
  if (!is.null(color_by) && color_by %in% colnames(plot_df)) {
    point_aes$colour <- ggplot2::sym(color_by)
  }
  if (!is.null(shape_by) && shape_by %in% colnames(plot_df)) {
    point_aes$shape <- ggplot2::sym(shape_by)
  }

  p <- p + ggplot2::geom_point(
    mapping = do.call(ggplot2::aes, point_aes),
    size    = point_size
  )

  if (!is.null(color_by) && color_by %in% colnames(plot_df)) {
    if (is.factor(plot_df[[color_by]]) || is.character(plot_df[[color_by]])) {
      p <- p + scale_color_expresso()
    }
  }

  if (label) {
    if (requireNamespace("ggrepel", quietly = TRUE)) {
      p <- p + ggrepel::geom_text_repel(
        ggplot2::aes(label = .sample), size = 3, colour = "grey20"
      )
    } else {
      p <- p + ggplot2::geom_text(
        ggplot2::aes(label = .sample), size = 3, colour = "grey20", vjust = -0.5
      )
    }
  }

  p
}

# ---------------------------------------------------------------------------
# Heatmap
# ---------------------------------------------------------------------------

#' Expression heatmap
#'
#' Draws a gene expression heatmap using `ComplexHeatmap`. Rows are genes,
#' columns are samples.
#'
#' @param mat A numeric matrix (genes in rows, samples in columns). Values
#'   should already be on a suitable scale (e.g., log-normalized counts or
#'   z-scored TPM).
#' @param scale_rows Logical; z-score scale each row (gene) before plotting.
#'   Default `TRUE`.
#' @param color_limit Numeric. When `scale_rows = TRUE`, the color scale spans
#'   the symmetric range `[-color_limit, color_limit]` (z-score units); values
#'   beyond it saturate to the end colors. Default `3`. Ignored when
#'   `scale_rows = FALSE`, where the color scale instead spans the observed data
#'   range so the palette is not saturated.
#' @param col_annotation A data frame of sample annotations for the column
#'   sidebar. Rownames must match `colnames(mat)`. Default `NULL`.
#' @param row_annotation A data frame of gene annotations for the row sidebar.
#'   Rownames must match `rownames(mat)`. Default `NULL`.
#' @param color_palette Character vector of colors for the heatmap body. When
#'   `NULL` (default), a palette is chosen to match `scale_rows`: the diverging
#'   `diverging_bwr2` palette for z-scores (`scale_rows = TRUE`), or the
#'   sequential `sequential_blue` palette for unscaled expression
#'   (`scale_rows = FALSE`).
#' @param cluster_rows Logical; cluster rows. Default `TRUE`.
#' @param cluster_cols Logical; cluster columns. Default `TRUE`.
#' @param show_row_names Logical; show row names. Default `TRUE` if fewer than
#'   50 rows, otherwise `FALSE`.
#' @param title Plot title. Default `NULL`.
#' @param ... Additional arguments passed to `ComplexHeatmap::Heatmap()`.
#'
#' @return Invisibly returns the heatmap object (class depends on backend used).
#' @export
#'
#' @examples
#' set.seed(3)
#' mat <- matrix(rnorm(50 * 10), nrow = 50)
#' rownames(mat) <- paste0("Gene", seq_len(50))
#' colnames(mat) <- paste0("S", seq_len(10))
#' plot_heatmap(mat)
plot_heatmap <- function(mat,
                         scale_rows     = TRUE,
                         color_limit    = 3,
                         col_annotation = NULL,
                         row_annotation = NULL,
                         color_palette  = NULL,
                         cluster_rows   = TRUE,
                         cluster_cols   = TRUE,
                         show_row_names = NULL,
                         title          = NULL,
                         ...) {

  if (!is.matrix(mat)) mat <- as.matrix(mat)

  if (scale_rows) {
    mat <- t(scale(t(mat)))
  }

  # Default palette: diverging (centered at 0) for z-scores, sequential for
  # raw/unscaled expression where a fixed zero-centered midpoint is meaningless.
  if (is.null(color_palette)) {
    color_palette <- if (scale_rows)
      expresso_colors("diverging_bwr2", n = 101)
    else
      expresso_colors("sequential_blue", n = 101)
  }

  if (is.null(show_row_names)) {
    show_row_names <- nrow(mat) < 50
  }

  if (!requireNamespace("ComplexHeatmap", quietly = TRUE) ||
      !requireNamespace("circlize", quietly = TRUE)) {
    rlang::abort(
      "Install 'ComplexHeatmap' and 'circlize' to use plot_heatmap()."
    )
  }

  # Color breakpoints: symmetric [-color_limit, color_limit] for z-scores;
  # for unscaled data, span the observed range so the palette isn't saturated.
  if (scale_rows) {
    breaks <- seq(-color_limit, color_limit, length.out = length(color_palette))
  } else {
    rng <- range(mat, na.rm = TRUE)
    if (!all(is.finite(rng)) || diff(rng) == 0)
      rng <- rng[1] + c(-1, 1) * (abs(rng[1]) + 1)  # degenerate/constant matrix
    breaks <- seq(rng[1], rng[2], length.out = length(color_palette))
  }
  col_fun <- circlize::colorRamp2(breaks, color_palette)

  top_annot  <- NULL
  left_annot <- NULL

  if (!is.null(col_annotation)) {
    top_annot <- ComplexHeatmap::HeatmapAnnotation(
      df = col_annotation[colnames(mat), , drop = FALSE]
    )
  }
  if (!is.null(row_annotation)) {
    left_annot <- ComplexHeatmap::rowAnnotation(
      df = row_annotation[rownames(mat), , drop = FALSE]
    )
  }

  ht <- ComplexHeatmap::Heatmap(
    mat,
    col                  = col_fun,
    name                 = if (scale_rows) "z-score" else "expression",
    cluster_rows         = cluster_rows,
    cluster_columns      = cluster_cols,
    show_row_names       = show_row_names,
    top_annotation       = top_annot,
    left_annotation      = left_annot,
    column_title         = title,
    ...
  )
  ComplexHeatmap::draw(ht)
  invisible(ht)
}

# ---------------------------------------------------------------------------
# Internal helper: extract embedding + metadata from Seurat or data frame
# ---------------------------------------------------------------------------

#' @keywords internal
.get_embedding <- function(object, reduction = "umap", dims = c(1, 2)) {
  if (inherits(object, "Seurat")) {
    if (!requireNamespace("Seurat", quietly = TRUE)) {
      rlang::abort("Install 'Seurat' to use Seurat objects.")
    }
    emb <- Seurat::Embeddings(object, reduction = reduction)[, dims, drop = FALSE]
    meta <- object@meta.data
    list(embedding = as.data.frame(emb), meta = meta)
  } else {
    rlang::abort(
      paste0(
        "`object` must be a Seurat object or a pre-built data frame. ",
        "For a data frame, use `plot_dimred(data = df, x = 'UMAP_1', y = 'UMAP_2')`."
      )
    )
  }
}

# ---------------------------------------------------------------------------
# Dimensionality reduction scatter (UMAP / tSNE / PCA)
# ---------------------------------------------------------------------------

#' Dimensionality reduction scatter plot
#'
#' Plots cells on a 2-D embedding (UMAP, t-SNE, PCA, or any 2-column layout),
#' colored by a metadata variable. This is a Seurat-aware convenience wrapper
#' around [plot_scatter()]: it extracts the embedding and metadata, applies the
#' axis-free embedding preset (the light [theme_expresso()]), and adds
#' cluster-centroid labels, while
#' delegating the point rendering and colour scales to [plot_scatter()] so the
#' two stay visually consistent (including the default palettes). Continuous
#' features use a light-grey-to-red gradient with quantile-clamped colours;
#' discrete labels use the `categorical` palette.
#'
#' @param object A `Seurat` object **or** a data frame with at least columns
#'   `x` and `y` (or as specified by `x` and `y`).
#' @param reduction Seurat reduction name (e.g. `"umap"`, `"tsne"`). Ignored
#'   when `object` is a data frame. Default `"umap"`.
#' @param dims Integer vector of length 2 selecting which dimensions to plot.
#'   Default `c(1, 2)`.
#' @param color_by Column name in metadata (Seurat) or data frame to color by.
#'   Default `NULL` (uniform color).
#' @param x Column name for x coordinates when `object` is a data frame.
#'   Default `"UMAP_1"`.
#' @param y Column name for y coordinates when `object` is a data frame.
#'   Default `"UMAP_2"`.
#' @param point_size Point size. Default `0.5`.
#' @param point_alpha Alpha transparency. Default `0.4` (matches
#'   [plot_scatter()]).
#' @param label Logical; label cluster centroids. Default `FALSE`.
#' @param label_size Label text size. Default `4`.
#' @param label_fontface Font face for centroid labels. Default `"plain"`
#'   (matches [plot_scatter()]).
#' @param repel Use [ggrepel] to keep centroid labels from overlapping.
#'   Default `TRUE`.
#' @param title Plot title. Default `NULL`.
#' @param legend_title Legend title. Default `color_by`.
#' @param rasterize Logical; rasterize the point layer (requires `ggrastr`).
#'   Useful for large datasets. Default `FALSE`.
#' @param colorbar_height,colorbar_width Size of the continuous colour bar.
#'   A bare number is read as cm; a [grid::unit()] is used as given. Passed
#'   through to [plot_scatter()]; only used when `color_by` is numeric.
#'   Defaults `1.6` and `0.05` (cm), matching [plot_scatter()]. Set either to
#'   `NULL` to leave that dimension to the theme.
#'
#' @return A `ggplot2` plot object.
#' @export
#'
#' @examples
#' \dontrun{
#' # Seurat object
#' plot_dimred(seurat_obj, color_by = "seurat_clusters")
#'
#' # Data frame
#' df <- data.frame(UMAP_1 = rnorm(1000), UMAP_2 = rnorm(1000),
#'                  cluster = sample(letters[1:5], 1000, replace = TRUE))
#' plot_dimred(df, x = "UMAP_1", y = "UMAP_2", color_by = "cluster")
#' }
plot_dimred <- function(object,
                        reduction    = "umap",
                        dims         = c(1, 2),
                        color_by     = NULL,
                        x            = "UMAP_1",
                        y            = "UMAP_2",
                        point_size   = 0.5,
                        point_alpha  = 0.4,
                        label        = FALSE,
                        label_size   = 4,
                        label_fontface = "plain",
                        repel        = TRUE,
                        title        = NULL,
                        legend_title = NULL,
                        rasterize    = FALSE,
                        colorbar_height = 1.6,
                        colorbar_width  = 0.05) {

  # Build plot_df ---------------------------------------------------------
  if (is.data.frame(object)) {
    .check_cols(object, c(x, y))
    plot_df <- as.data.frame(object)
    xlab <- x; ylab <- y
  } else {
    extracted <- .get_embedding(object, reduction = reduction, dims = dims)
    emb  <- extracted$embedding
    meta <- extracted$meta
    xlab <- colnames(emb)[1]; ylab <- colnames(emb)[2]
    colnames(emb) <- c("._x", "._y")
    plot_df <- cbind(emb, meta)
    x <- "._x"; y <- "._y"
  }

  # A color_by absent from the data means uniform colour (lenient, as before).
  if (!is.null(color_by) && !color_by %in% colnames(plot_df)) color_by <- NULL
  if (is.null(legend_title) && !is.null(color_by)) legend_title <- color_by

  # Delegate the point layer + colour scales to plot_scatter() so the two
  # functions render identically, including the default colour palettes
  # (continuous grey -> sequential red; discrete categorical).
  color_type <- if (!is.null(color_by) && is.numeric(plot_df[[color_by]]))
    "continuous" else "discrete"

  p <- plot_scatter(
    plot_df, x = x, y = y,
    color_by    = color_by,
    color_type  = color_type,
    colors      = NULL,
    point_size  = point_size,
    point_alpha = point_alpha,
    rasterize   = rasterize,
    label       = label, label_size = label_size,
    label_fontface = label_fontface, repel = repel,
    colorbar_height = colorbar_height, colorbar_width = colorbar_width,
    axis_labels = TRUE, xlab = xlab, ylab = ylab,
    title       = if (is.null(title)) "" else title
  )

  # Embedding preset: keep the default light theme_expresso() from
  # plot_scatter(), just hide the (meaningless) axis ticks/text/lines and set
  # the legend title.
  p <- p +
    ggplot2::theme(
      axis.text  = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      axis.line  = ggplot2::element_blank()
    ) +
    ggplot2::labs(colour = legend_title)

  # Restore the larger, opaque legend keys for discrete labels (a colourbar is
  # kept as-is for continuous features).
  if (!is.null(color_by) && color_type == "discrete")
    p <- p + ggplot2::guides(colour = ggplot2::guide_legend(
      override.aes = list(size = 3, alpha = 1)
    ))

  # Cluster-centroid labels are generated by plot_scatter() (via label = TRUE).

  p
}

# ---------------------------------------------------------------------------
# Violin plot
# ---------------------------------------------------------------------------

#' Violin plot of gene expression by group
#'
#' Plots the distribution of gene expression across cells for one or more
#' groups (e.g., clusters, cell types, conditions).
#'
#' @param object A `Seurat` object or a data frame. For data frames, `feature`
#'   must be a column name and `group_by` must also be a column.
#' @param features Character vector of gene/feature names.
#' @param group_by Column in Seurat metadata (or data frame column) to group by.
#' @param assay Seurat assay. Default `"RNA"`.
#' @param slot Seurat slot. Default `"data"`.
#' @param add_jitter Logical; overlay jittered points. Default `FALSE`.
#' @param point_size Jitter point size. Default `0.3`.
#' @param point_alpha Jitter alpha. Default `0.3`.
#' @param ncol Number of facet columns when multiple features provided.
#'   Default `1`.
#' @param colors Named character vector or `NULL` to use expresso palette.
#' @param x_angle Angle (degrees) for the x-axis group labels. Default `0`
#'   (horizontal). Non-zero angles are right-justified.
#'
#' @return A `ggplot2` object. With multiple features, the features are laid out
#'   as facets (`ncol` columns) with free y-axes.
#' @export
#'
#' @examples
#' \dontrun{
#' plot_violin(seurat_obj, features = "CD3D", group_by = "seurat_clusters")
#' }
plot_violin <- function(object,
                        features,
                        group_by,
                        assay       = "RNA",
                        slot        = "data",
                        add_jitter  = FALSE,
                        point_size  = 0.3,
                        point_alpha = 0.3,
                        ncol        = 1,
                        colors      = NULL,
                        x_angle     = 0) {

  # Build one long data frame (.expr, .group, .feature) across all features,
  # then facet by feature — a single ggplot, no cross-plot assembly needed.
  parts <- lapply(features, function(feat) {
    if (is.data.frame(object)) {
      .check_cols(object, c(feat, group_by))
      data.frame(.expr    = object[[feat]],
                 .group   = as.character(object[[group_by]]),
                 .feature = feat,
                 stringsAsFactors = FALSE)
    } else {
      expr <- tryCatch(
        as.numeric(Seurat::FetchData(object, vars = feat, layer = slot)[[1]]),
        error = function(e) {
          rlang::warn(paste0("Could not fetch '", feat, "': ", conditionMessage(e)))
          NULL
        }
      )
      if (is.null(expr)) return(NULL)
      data.frame(.expr    = expr,
                 .group   = as.character(object@meta.data[[group_by]]),
                 .feature = feat,
                 stringsAsFactors = FALSE)
    }
  })

  parts <- Filter(Negate(is.null), parts)
  if (length(parts) == 0) rlang::abort("No valid features to plot.")

  plot_df <- do.call(rbind, parts)
  plot_df$.group <- factor(plot_df$.group)
  # Preserve the requested feature order in the facet strips
  kept <- features[features %in% unique(plot_df$.feature)]
  plot_df$.feature <- factor(plot_df$.feature, levels = kept)

  # Color scale (the grouping column is shared across features)
  n_groups  <- nlevels(plot_df$.group)
  fill_vals <- if (!is.null(colors)) colors else expresso_colors("categorical", n = n_groups)
  names(fill_vals) <- levels(plot_df$.group)

  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = .group, y = .expr, fill = .group)) +
    ggplot2::geom_violin(trim = TRUE, scale = "width", alpha = 0.8) +
    ggplot2::scale_fill_manual(values = fill_vals, guide = "none") +
    ggplot2::labs(x = group_by, y = "Expression") +
    theme_expresso(grid = "both") +
    ggplot2::theme(axis.text.x = ggplot2::element_text(
      angle = x_angle, hjust = if (x_angle == 0) 0.5 else 1
    ))

  if (add_jitter) {
    p <- p + ggplot2::geom_jitter(
      width = 0.2, size = point_size, alpha = point_alpha, colour = "grey30"
    )
  }

  # One feature -> title; several -> facet grid with independent y-axes.
  if (nlevels(plot_df$.feature) == 1) {
    p + ggplot2::labs(title = levels(plot_df$.feature))
  } else {
    p + ggplot2::facet_wrap(~ .feature, scales = "free_y", ncol = ncol)
  }
}

# ---------------------------------------------------------------------------
# Dot plot
# ---------------------------------------------------------------------------

#' Dot plot of marker gene expression across clusters
#'
#' For each gene and group combination, plots a dot whose size encodes the
#' fraction of cells expressing the gene and whose fill encodes scaled mean
#' expression (z-score, optionally clamped). Genes and groups can be
#' automatically ordered by hierarchical clustering of the expression matrix.
#'
#' @param object A `Seurat` object or a data frame with one column per feature
#'   plus a `group_by` column (cells in rows).
#' @param features Character vector of genes to plot (x-axis).
#' @param group_by Column in Seurat metadata (or data frame) to group by (y-axis).
#' @param assay Seurat assay. Default `"RNA"`.
#' @param slot Seurat slot. Default `"data"`.
#' @param scale Logical; z-score scale average expression per gene across groups.
#'   Default `TRUE`.
#' @param max_scale Z-score clamp: values beyond `+/-max_scale` are clipped.
#'   Only used when `scale = TRUE`. Default `1`.
#' @param min_pct Minimum fraction of cells expressing the gene to show a dot.
#'   Default `0`.
#' @param dot_scale Maximum dot radius. Default `2`.
#' @param dot_stroke Outline width of each dot. Default `0.3`.
#' @param cluster_features Logical; order genes by hierarchical clustering.
#'   Default `TRUE`.
#' @param cluster_groups Logical; order groups by hierarchical clustering.
#'   Default `TRUE`.
#' @param colors Character vector of colors for the fill gradient. Defaults to
#'   the expresso `diverging_bwr2` palette (see [expresso_colors()]).
#' @param feature_fontface Font face for feature (x-axis) labels. Default
#'   `"italic"`.
#' @param col_fontsize Font size for column (feature) labels on the x-axis.
#'   Default `8`.
#' @param row_fontsize Font size for row (group) labels on the y-axis.
#'   Default `8`.
#' @param legend_textsize Font size for legend text. Default `8`.
#' @param show_axis Logical; show axis lines and ticks. Default `TRUE`.
#' @param grid Which major gridlines to draw: `"none"` (default), `"both"`,
#'   `"x"`, or `"y"`.
#' @param feature_side Which side to place feature labels: `"bottom"` (default)
#'   or `"top"`. `hjust`/`vjust` are adjusted automatically.
#' @param colorbar_height Height of the color bar. A bare number is read as
#'   `"line"` units (default `3`, i.e. ~1.5 cm on a 12 pt device); a
#'   [grid::unit()] is used as given. `"line"` scales with the device
#'   pointsize rather than the theme font size, so pass an absolute unit
#'   (e.g. `grid::unit(1.5, "cm")`) for device-independent figures.
#' @param colorbar_title Title shown to the left of the color bar. Default `NULL`
#'   (no title).
#' @param title Plot title. Default `NULL`.
#'
#' @return A `ggplot2` plot object.
#' @export
#'
#' @examples
#' \dontrun{
#' markers <- c("CD3D", "CD8A", "CD4", "FOXP3", "CD19", "MS4A1")
#' plot_dotplot(seurat_obj, features = markers, group_by = "cell_type")
#' }
plot_dotplot <- function(object,
                         features,
                         group_by,
                         assay            = "RNA",
                         slot             = "data",
                         scale            = TRUE,
                         max_scale        = 1,
                         min_pct          = 0,
                         dot_scale        = 2,
                         dot_stroke       = 0.3,
                         cluster_features = TRUE,
                         cluster_groups   = TRUE,
                         colors           = NULL,
                         feature_fontface = "italic",
                         col_fontsize     = 8,
                         row_fontsize     = 8,
                         legend_textsize  = 8,
                         show_axis        = TRUE,
                         grid             = c("none", "both", "x", "y"),
                         feature_side     = "bottom",
                         colorbar_height  = 3,
                         colorbar_title   = NULL,
                         title            = NULL) {

  grid <- match.arg(grid)

  # ── 1. Build cells x features data.table + group vector ───────────────────
  if (is.data.frame(object)) {
    if (data.table::is.data.table(object)) object <- as.data.frame(object)
    .check_cols(object, c(features, group_by))
    grp_col      <- object[[group_by]]
    input_levels <- if (is.factor(grp_col)) levels(grp_col) else NULL
    groups       <- as.character(grp_col)
    expr_dt      <- data.table::as.data.table(object[, features, drop = FALSE])
  } else {
    expr_mat <- tryCatch(
      as.matrix(Seurat::FetchData(object, vars = features, layer = slot)),
      error = function(e) rlang::abort(paste0("Could not fetch features: ", conditionMessage(e)))
    )
    grp_col      <- object@meta.data[[group_by]]
    input_levels <- if (is.factor(grp_col)) levels(grp_col) else NULL
    groups       <- as.character(grp_col)
    expr_dt      <- data.table::as.data.table(expr_mat)
  }
  expr_dt[, .group := groups]

  # ── 2. Per-group summaries ─────────────────────────────────────────────────
  mean_dt <- expr_dt[, lapply(.SD, function(x) mean(x, na.rm = TRUE)),
                     by = ".group", .SDcols = features]
  pct_dt  <- expr_dt[, lapply(.SD, function(x) mean(x > 0, na.rm = TRUE)),
                     by = ".group", .SDcols = features]

  group_names <- mean_dt[[".group"]]

  # ── 3. Scale and clamp ─────────────────────────────────────────────────────
  mat_expr <- as.matrix(mean_dt[, -".group"])
  rownames(mat_expr) <- group_names

  if (scale) {
    mat_expr <- scale(mat_expr, center = TRUE, scale = TRUE)
    mat_expr[is.nan(mat_expr)] <- 0                          # zero-variance guard
    mat_expr <- pmax(pmin(mat_expr, max_scale), -max_scale)  # clamp
  }

  mat_pct <- as.matrix(pct_dt[, -".group"])
  rownames(mat_pct) <- group_names

  # ── 4. Hierarchical clustering for axis order ──────────────────────────────
  .hclust_order <- function(m) {
    hclust(stats::dist(m, method = "euclidean"), method = "ward.D2")$order
  }

  group_order <- if (cluster_groups && nrow(mat_expr) > 1) {
    group_names[.hclust_order(mat_expr)]
  } else if (!is.null(input_levels)) {
    intersect(input_levels, group_names)   # honour input factor level order
  } else {
    group_names
  }
  feature_order <- if (cluster_features && ncol(mat_expr) > 1)
                     colnames(mat_expr)[.hclust_order(t(mat_expr))] else features

  # ── 5. Reshape to long format and join ────────────────────────────────────
  dt_expr <- data.table::melt(
    data.table::data.table(.group = rownames(mat_expr), as.data.frame(mat_expr)),
    id.vars = ".group", variable.name = "feature", value.name = "expr"
  )
  dt_pct <- data.table::melt(
    data.table::data.table(.group = rownames(mat_pct), as.data.frame(mat_pct)),
    id.vars = ".group", variable.name = "feature", value.name = "pct"
  )

  dot_dt <- dt_expr[dt_pct, on = c(".group", "feature")]
  dot_dt[, expr := as.numeric(expr)]
  dot_dt[, pct  := as.numeric(pct)]
  dot_dt <- dot_dt[pct >= min_pct]

  dot_dt[, .group  := factor(.group,  levels = group_order)]
  dot_dt[, feature := factor(feature, levels = feature_order)]

  dot_df <- as.data.frame(dot_dt)

  # ── 6. Color palette ───────────────────────────────────────────────────────
  if (is.null(colors)) colors <- expresso_colors("diverging_bwr2")

  # ── 7. Build plot ──────────────────────────────────────────────────────────
  fill_limits <- if (scale) c(-max_scale, max_scale) else NULL

  ggplot2::ggplot(dot_df, ggplot2::aes(x = feature, y = .group)) +
    ggplot2::geom_point(ggplot2::aes(size = pct, fill = expr),
                        colour = "grey67", shape = 21, stroke = dot_stroke) +
    ggplot2::scale_fill_gradientn(
      colours = colors,
      limits  = fill_limits,
      name    = if (scale) "scaled expr" else "avg expr"
    ) +
    ggplot2::scale_size_continuous(
      range  = c(0.5, dot_scale),
      limits = c(0, 1),
      labels = scales::percent,
      name   = "% expressed"
    ) +
    ggplot2::scale_x_discrete(position = feature_side) +
    # Guide sizing/title styling live in the guide's own theme (ggplot2 >= 3.5);
    # the older barheight/title.position arguments are only kept alive by a
    # deprecation shim, and would be silently ignored if a theme were also set.
    ggplot2::guides(fill = ggplot2::guide_colorbar(
                             title = colorbar_title,
                             theme = ggplot2::theme(
                               legend.title.position = "left",
                               legend.title      = ggplot2::element_text(angle = 90, hjust = 0.5, size = legend_textsize),
                               legend.key.height = .as_unit(colorbar_height, "line", "colorbar_height"),
                               legend.key.width  = ggplot2::unit(0.2, "line")))) +
    ggplot2::labs(x = NULL, y = NULL, title = title) +
    theme_expresso(show_axis = show_axis, legend_text_size = legend_textsize, legend_key_spacing_y = 0.1, legend_key_height = 0) +
    ggplot2::theme(
      axis.text.x     = ggplot2::element_text(
                          angle = 90, hjust = 1, vjust = 0.5,
                          face  = feature_fontface,
                          size  = col_fontsize,
                          margin = ggplot2::margin(t = 0.1, unit = "line")),
      axis.text.x.top = if (feature_side == "top")
                          ggplot2::element_text(
                            angle = 90, hjust = 0, vjust = 0.5,
                            face  = feature_fontface,
                            size  = col_fontsize,
                            margin = ggplot2::margin(b = 0.1, unit = "line"))
                        else NULL,
      axis.text.y      = ggplot2::element_text(size = row_fontsize,
                           margin = ggplot2::margin(r = 0.1, unit = "line")),
      legend.box.spacing = ggplot2::unit(2, "pt"),
      panel.grid.major.x = if (grid %in% c("both", "x")) ggplot2::element_line() else ggplot2::element_blank(),
      panel.grid.major.y = if (grid %in% c("both", "y")) ggplot2::element_line() else ggplot2::element_blank()
    )
}

# ---------------------------------------------------------------------------
# Scatter plot
# ---------------------------------------------------------------------------

#' Scatter plot with rasterized points
#'
#' A general-purpose scatter plot using [ggrastr::geom_point_rast()] for
#' rasterized rendering, suitable for large single-cell datasets. Supports
#' continuous and discrete colour mappings, optional faceting, point labels,
#' and Spearman correlation annotation.
#'
#' @param df Data frame with one row per observation.
#' @param x Column name for the x-axis.
#' @param y Column name for the y-axis.
#' @param color_by Column name mapped to point colour. `NULL` omits colour
#'   mapping.
#' @param facet_by Column name for [ggplot2::facet_wrap()]. `NULL` (default)
#'   produces a single panel.
#' @param color_type `"continuous"` (default) or `"discrete"`.
#' @param colors Colour vector. For continuous: a gradient palette. For
#'   discrete: a named vector whose names match factor levels. When `NULL`
#'   (default), continuous colouring uses a light-grey-to-red gradient
#'   (`c("grey88", expresso_colors("sequential_red"))`) and discrete colouring
#'   uses the `categorical` palette (one colour per level; see
#'   [expresso_colors()]).
#' @param na_color Colour for `NA` values in discrete mapping. Default
#'   `"grey87"`.
#' @param quantile_lower,quantile_upper Quantile bounds for clamping continuous
#'   colour values. Defaults `0.01` / `0.99`.
#' @param shuffle Randomly shuffle rows before plotting to avoid overplotting
#'   bias. Default `TRUE`.
#' @param seed Random seed for shuffling. Default `42`.
#' @param point_size Point size. Default `0.5`.
#' @param point_alpha Point alpha transparency. Default `0.4`.
#' @param rasterize Logical; rasterize the point layer via
#'   [ggrastr::geom_point_rast()] (requires `ggrastr`). Default `TRUE`.
#' @param raster_dpi DPI for rasterized points. Default `100`.
#' @param label Logical; draw labels on the plot. When `label_df` is supplied
#'   those points are labelled; otherwise one cluster-centroid label per discrete
#'   `color_by` group is placed at that group's median position. Requires a
#'   discrete `color_by` for the auto-generated labels. Default `FALSE`.
#' @param label_df Data frame with columns `x`, `y`, `labeltext` for manual
#'   label placement (drawn when `label = TRUE`).
#' @param label_size Label text size. Default `2`.
#' @param label_fontface Font face for all labels (both `label_df` and the
#'   auto-generated cluster-centroid labels). Default `"plain"`.
#' @param label_alpha Opacity of the label text. Default `0.8`.
#' @param repel Use [ggrepel] to avoid label overlaps. Default `FALSE`.
#' @param add_cor Overlay Spearman correlation via [ggpubr::stat_cor()].
#'   Default `FALSE`.
#' @param cor_size Text size for the `add_cor` correlation annotation.
#'   Default `3`.
#' @param legend_ncol Number of columns in discrete legend. Default `1`.
#' @param legend_point_size Override point size in discrete legend. Default
#'   `2`.
#' @param colorbar_height,colorbar_width Size of the continuous colour bar.
#'   A bare number is read as **cm**; a [grid::unit()] is used as given.
#'   Defaults `1.6` and `0.05` (cm). Set either to `NULL` to leave that
#'   dimension to the theme's `legend.key.height`/`legend.key.width` instead.
#'   Only used when `color_type = "continuous"`; a scale-level guide overrides
#'   `legend.key.height`/`legend.key.width` from [theme_expresso()], so set the
#'   bar size here rather than in the theme.
#'   Note [plot_dotplot()] reads a bare `colorbar_height` as `"line"` units
#'   instead; pass an explicit unit when you need the two to match. `"line"`
#'   resolves against the device pointsize, not the theme font size, so prefer
#'   absolute units for figures that must render identically across devices.
#' @param facet_nrow Number of rows in `facet_wrap`. Default `1`.
#' @param facet_dir Direction for `facet_wrap`: `"h"` (default) or `"v"`.
#' @param facet_scales Scales argument for `facet_wrap`. Default `"free"`.
#' @param show_axis Show axis lines, ticks, text, and title. Default `TRUE`.
#'   Passed through to [theme_expresso()].
#' @param grid Which major gridlines to draw: `"both"` (default), `"x"`,
#'   `"y"`, or `"none"`. Passed through to [theme_expresso()].
#' @param show_facet_label Show facet strip labels. Default `TRUE`. Passed
#'   through to [theme_expresso()].
#' @param axis_labels Logical; draw the x/y axis titles (`xlab`/`ylab`).
#'   Default `FALSE` — embeddings and most scatters read better without them.
#'   Requires `show_axis = TRUE`; when `show_axis = FALSE` the axis title
#'   element is blanked and the titles are hidden regardless of this setting.
#' @param xlab X-axis label. Shown only when `axis_labels = TRUE`; the default
#'   `""` then falls back to the `x` column name.
#' @param ylab Y-axis label. Shown only when `axis_labels = TRUE`; the default
#'   `""` then falls back to the `y` column name.
#' @param title Plot title. Default `""`.
#'
#' @return A `ggplot` object.
#' @export
plot_scatter <- function(df,
                         x,
                         y,
                         color_by               = NULL,
                         facet_by               = NULL,
                         color_type             = c("continuous", "discrete"),
                         colors                 = NULL,
                         na_color               = "grey87",
                         quantile_lower         = 0.01,
                         quantile_upper         = 0.99,
                         shuffle                = TRUE,
                         seed                   = 42,
                         point_size             = 0.5,
                         point_alpha            = 0.4,
                         raster_dpi             = 100,
                         label                  = FALSE,
                         label_df               = data.frame(),
                         label_size             = 2,
                         label_fontface         = "plain",
                         label_alpha            = 0.8,
                         repel                  = FALSE,
                         add_cor                = FALSE,
                         cor_size               = 3,
                         legend_ncol            = 1,
                         legend_point_size      = 2,
                         colorbar_height        = 1.6,
                         colorbar_width         = 0.05,
                         facet_nrow             = 1,
                         facet_dir              = "h",
                         facet_scales           = "free",
                         rasterize              = TRUE,
                         show_axis              = TRUE,
                         grid                   = c("both", "x", "y", "none"),
                         show_facet_label       = TRUE,
                         axis_labels            = FALSE,
                         xlab                   = "",
                         ylab                   = "",
                         title                  = "") {

  if (rasterize && !requireNamespace("ggrastr", quietly = TRUE))
    rlang::abort("Package 'ggrastr' is required for rasterize = TRUE. Install with: install.packages('ggrastr')")

  if (data.table::is.data.table(df)) df <- as.data.frame(df)

  color_type <- match.arg(color_type)
  .check_cols(df, c(x, y))

  # ── Colour setup ─────────────────────────────────────────────────────────────
  if (!is.null(color_by)) {
    .check_cols(df, color_by)
    if (!is.null(colors) && color_type == "discrete" && !is.null(names(colors)))
      df[[color_by]] <- factor(df[[color_by]], levels = names(colors))
    if (is.null(colors) && color_type == "discrete") {
      # Default discrete palette: one expresso categorical colour per level.
      lvls   <- levels(factor(df[[color_by]]))   # sorted unique, NA dropped
      colors <- stats::setNames(
        expresso_colors("categorical", n = length(lvls)), lvls)
      df[[color_by]] <- factor(df[[color_by]], levels = lvls)
    }
    if (is.null(colors) && color_type == "continuous")
      colors <- c("grey88", expresso_colors("sequential_red"))
    if (color_type == "continuous") {
      lo <- stats::quantile(df[[color_by]], quantile_lower, na.rm = TRUE)
      hi <- stats::quantile(df[[color_by]], quantile_upper, na.rm = TRUE)
      df[[color_by]] <- pmin(pmax(df[[color_by]], lo), hi)
    }
  }

  # ── Shuffle rows (fixed seed, without clobbering the global RNG) ──────────────
  if (shuffle) {
    df <- df[.with_seed(seed, sample(nrow(df))), ]
  }

  # ── Base plot ────────────────────────────────────────────────────────────────
  x_sym <- rlang::sym(x)
  y_sym <- rlang::sym(y)
  p <- ggplot2::ggplot(df, ggplot2::aes(x = !!x_sym, y = !!y_sym))

  # ── Points ───────────────────────────────────────────────────────────────────
  .point_geom <- if (rasterize) {
    function(...) ggrastr::geom_point_rast(..., raster.dpi = raster_dpi)
  } else {
    function(...) ggplot2::geom_point(...)
  }

  if (!is.null(color_by)) {
    col_sym <- rlang::sym(color_by)
    p <- p + .point_geom(ggplot2::aes(color = !!col_sym),
                         size = point_size, stroke = 0, alpha = point_alpha, shape = 16)
  } else {
    p <- p + .point_geom(size = point_size, stroke = 0, alpha = point_alpha, shape = 16)
  }

  p <- p +
    ggplot2::scale_x_continuous(breaks = scales::pretty_breaks()) +
    ggplot2::scale_y_continuous(breaks = scales::pretty_breaks())

  # ── Facet ────────────────────────────────────────────────────────────────────
  if (!is.null(facet_by)) {
    .check_cols(df, facet_by)
    p <- p + ggplot2::facet_wrap(
      ggplot2::vars(!!rlang::sym(facet_by)),
      nrow = facet_nrow, scales = facet_scales, dir = facet_dir
    )
  }

  # ── Colour scale ─────────────────────────────────────────────────────────────
  if (!is.null(color_by)) {
    if (color_type == "continuous") {
      col_vals   <- df[[color_by]]
      col_lo     <- min(col_vals, na.rm = TRUE)
      col_hi     <- max(col_vals, na.rm = TRUE)
      col_breaks <- c(col_lo, (col_lo + col_hi) / 2, col_hi)
      # A scale-level guide wins over legend.key.height/width from the theme, so
      # the bar is sized here; the default is taller than theme_expresso's small
      # legend keys so the min/mid/max labels are not cramped vertically. Only
      # the elements the caller actually specified are set: passing
      # `legend.key.width = NULL` to theme() means "unset" (falling back to
      # ggplot2's 1.2-line default), not "inherit from the plot theme".
      cb_theme <- list()
      if (!is.null(colorbar_height))
        cb_theme$legend.key.height <- .as_unit(colorbar_height, "cm", "colorbar_height")
      if (!is.null(colorbar_width))
        cb_theme$legend.key.width  <- .as_unit(colorbar_width,  "cm", "colorbar_width")

      p <- p +
        ggplot2::scale_color_gradientn(
          colours = colors, breaks = col_breaks,
          labels  = scales::label_number(accuracy = 0.1),
          guide = ggplot2::guide_colourbar(theme = do.call(ggplot2::theme, cb_theme))
        )
    } else {
      p <- p +
        ggplot2::scale_color_manual(values = colors, name = NULL,
                                    na.value = na_color) +
        ggplot2::guides(
          color = ggplot2::guide_legend(
            ncol = legend_ncol, label.hjust = 0,
            override.aes = list(size = legend_point_size, alpha = 0.7)
          )
        )
    }
  }

  # ── Theme ────────────────────────────────────────────────────────────────────
  p <- p +
    ggplot2::labs(x     = if (axis_labels) (if (identical(xlab, "")) x else xlab) else NULL,
                  y     = if (axis_labels) (if (identical(ylab, "")) y else ylab) else NULL,
                  title = if (identical(title, "")) NULL else title) +
    theme_expresso(show_axis        = show_axis,
                   grid             = match.arg(grid),
                   show_facet_label = show_facet_label)

  # ── Labels ───────────────────────────────────────────────────────────────────
  # label = TRUE draws either the supplied label_df, or — when none is given —
  # one cluster-centroid label per discrete colour group (at its median x/y).
  # Both are normalised to a single (.lx, .ly, .text) frame and rendered by the
  # same code path, so the plotting behaviour is identical either way.
  if (isTRUE(label)) {
    lab_df <- NULL
    if (nrow(label_df) > 0) {
      lab_df <- data.frame(.lx = label_df$x, .ly = label_df$y,
                           .text = label_df$labeltext, stringsAsFactors = FALSE)
    } else if (!is.null(color_by) && color_type == "discrete") {
      dt  <- data.table::as.data.table(df)
      cen <- as.data.frame(dt[
        , list(mx = stats::median(.SD[[1]], na.rm = TRUE),
               my = stats::median(.SD[[2]], na.rm = TRUE)),
        by = color_by, .SDcols = c(x, y)])
      lab_df <- data.frame(.lx = cen$mx, .ly = cen$my,
                           .text = cen[[color_by]], stringsAsFactors = FALSE)
    }

    if (!is.null(lab_df) && nrow(lab_df) > 0) {
      lab_aes <- ggplot2::aes(x = .data[[".lx"]], y = .data[[".ly"]],
                              label = .data[[".text"]])
      if (repel) {
        if (!requireNamespace("ggrepel", quietly = TRUE))
          rlang::abort("Package 'ggrepel' is required for repel = TRUE. Install with: install.packages('ggrepel')")
        p <- p + ggrepel::geom_text_repel(
          data = lab_df, mapping = lab_aes,
          size = label_size, colour = EXPRESSO_TEXT_COLOR, alpha = label_alpha,
          force = 0.05, fontface = label_fontface, inherit.aes = FALSE
        )
      } else {
        p <- p + ggplot2::geom_text(
          data = lab_df, mapping = lab_aes,
          size = label_size, colour = EXPRESSO_TEXT_COLOR, alpha = label_alpha,
          fontface = label_fontface, inherit.aes = FALSE
        )
      }
    }
  }

  # ── Correlation annotation ───────────────────────────────────────────────────
  if (add_cor) {
    if (!requireNamespace("ggpubr", quietly = TRUE))
      rlang::abort("Package 'ggpubr' is required for add_cor = TRUE. Install with: install.packages('ggpubr')")
    p <- p + ggpubr::stat_cor(
      method = "spearman", label.x.npc = 0, label.y.npc = 0.95,
      size = cor_size, color = "grey67"
    )
  }

  p
}

# ---------------------------------------------------------------------------
# Forest plots
# ---------------------------------------------------------------------------

#' Reshape meta_analysis() output for plot_forest()
#'
#' Converts the list returned by [meta_analysis()] into the long data frame
#' expected by [plot_forest()], with one row per study plus a summary row.
#' Confidence intervals are computed here (not in [plot_forest()]) so that
#' continuous outcomes can be correctly back-transformed from Fisher's z to r.
#'
#' @param meta_out      List returned by [meta_analysis()].
#' @param gene          Character. Gene (or feature) name to extract. If `NULL`
#'   and only one gene is present, it is selected automatically.
#' @param rowname_style How to label per-study rows on the y-axis:
#'   `"n1n0"` (default) — `"Dataset (N1 = x, N0 = y)"` (binary only);
#'   `"n"` — `"Dataset (N = x)"`; `"name"` — dataset name only;
#'   `"none"` — blank labels.
#' @param outcome_type `"binary"` (Hedges' g, default) or `"continuous"`
#'   (Fisher's z / Spearman r). Auto-detected from the presence of `pooled_r`
#'   in the summary.
#' @param conf.level Confidence level for the per-study and summary CIs.
#'   Default `0.95`. CIs are computed on the native effect-size scale (Fisher's
#'   z for continuous) and optionally back-transformed via `backtransform`.
#' @param backtransform Logical. If `TRUE`, Fisher's z effect sizes and CI
#'   bounds are back-transformed to Pearson r via `tanh()` before returning.
#'   Defaults to `TRUE` for continuous outcomes and `FALSE` for binary.
#'
#' @return A data frame with columns `estimate`, `lower`, `upper`, `samplesize`,
#'   `pval`, `rowname`, `index`, `gene`, `label` suitable for [plot_forest()].
#'   For continuous outcomes with `backtransform = TRUE`, `estimate`, `lower`,
#'   and `upper` are on the r scale; otherwise they are Fisher's z values.
#' @export
as_forest_data <- function(meta_out, gene = NULL,
                           rowname_style = c("n1n0", "n", "name", "none"),
                           outcome_type  = c("binary", "continuous"),
                           conf.level    = 0.95,
                           backtransform = NULL) {
  if (!all(c("summary", "per_dataset") %in% names(meta_out)))
    stop("`meta_out` must be the list returned by meta_analysis().")

  outcome_type  <- match.arg(outcome_type)
  rowname_style <- match.arg(rowname_style)

  # Auto-detect continuous outcome if pooled_r column is present
  if (outcome_type == "binary" && "pooled_r" %in% names(meta_out$summary))
    outcome_type <- "continuous"

  # Default backtransform: TRUE for continuous, FALSE for binary
  if (is.null(backtransform))
    backtransform <- outcome_type == "continuous"

  genes_avail <- unique(meta_out$summary$gene)
  if (is.null(gene)) {
    if (length(genes_avail) != 1L)
      stop("Multiple genes found; specify `gene`.")
    gene <- genes_avail
  }
  if (!gene %in% genes_avail)
    stop("Gene '", gene, "' not found in meta_out$summary.")

  ds  <- meta_out$per_dataset[meta_out$per_dataset$gene == gene, ]
  smr <- meta_out$summary[meta_out$summary$gene == gene, ]
  n_ds   <- nrow(ds)
  z_crit <- stats::qnorm((1 + conf.level) / 2)

  # Study row labels
  rownames_ds <- if (rowname_style == "none") {
    rep("", n_ds)
  } else if (rowname_style == "name") {
    ds$dataset
  } else if (rowname_style == "n1n0" && outcome_type == "binary" &&
             !is.null(ds$n_case) && !all(is.na(ds$n_case))) {
    paste0(ds$dataset, " (N1 = ", ds$n_case, ", N0 = ", ds$n_ctrl, ")")
  } else {
    paste0(ds$dataset, " (N = ", ds$n_total, ")")
  }

  # Compute CIs on the native scale (z scale for both outcome types), then
  # optionally back-transform to r via tanh() for continuous outcomes.
  ds_lo  <- ds$ES  - z_crit * ds$SE
  ds_hi  <- ds$ES  + z_crit * ds$SE
  smr_lo <- smr$pooled_ES - z_crit * smr$SE
  smr_hi <- smr$pooled_ES + z_crit * smr$SE

  es_ds  <- ds$ES
  es_smr <- smr$pooled_ES

  if (backtransform) {
    es_ds  <- tanh(es_ds);  ds_lo  <- tanh(ds_lo);  ds_hi  <- tanh(ds_hi)
    es_smr <- tanh(es_smr); smr_lo <- tanh(smr_lo); smr_hi <- tanh(smr_hi)
  }

  if (outcome_type == "binary") {
    es_label  <- round(smr$pooled_ES, 2)
    es_prefix <- "ES"
  } else {
    es_label  <- round(if (backtransform) tanh(smr$pooled_ES) else smr$pooled_ES, 2)
    es_prefix <- if (backtransform) "r" else "z"
  }
  summary_label <- paste0(es_prefix, ":", es_label,
                           "\npval:", formatC(smr$p_value, format = "e", digits = 1))

  out <- rbind(
    data.frame(
      estimate   = es_ds,
      lower      = ds_lo,
      upper      = ds_hi,
      samplesize = ds$n_total,
      pval       = ds$p_value,
      rowname    = rownames_ds,
      index      = rev(seq_len(n_ds)),
      gene       = gene,
      label      = NA_character_,
      stringsAsFactors = FALSE
    ),
    data.frame(
      estimate   = es_smr,
      lower      = smr_lo,
      upper      = smr_hi,
      samplesize = NA_real_,
      pval       = smr$p_value,
      rowname    = if (rowname_style == "none") "" else "summary",
      index      = 0L,
      gene       = gene,
      label      = summary_label,
      stringsAsFactors = FALSE
    )
  )
  attr(out, "xlab") <- if (outcome_type == "binary") "effect size" else "correlation"
  out
}

# ---------------------------------------------------------------------------
# Internal helper: shared forest plot layers
# ---------------------------------------------------------------------------

.forest_build <- function(datadf, facet_col, facet = TRUE, xlab, tile_height,
                           has_summary, dfpolygon, datadfsummary, y_min,
                           labex, color, plottitle, textsize, strip_bg,
                           facet_font = "plain", extra_theme) {
  # The summary row carries NA lower/upper/tile_width (it is drawn as a diamond
  # polygon, not an errorbar/tile). Feed those two layers only the study rows so
  # ggplot does not drop the NA row and emit a "Removed 1 row" warning.
  studydf <- datadf[!is.na(datadf[["lower"]]) & !is.na(datadf[["tile_width"]]), ]
  Filter(Negate(is.null), list(
    ggplot2::theme_bw(),
    ggplot2::geom_vline(xintercept = 0, linetype = 1, alpha = 0.6,
                        color = "grey75", linewidth = 0.2),
    if (has_summary) ggplot2::geom_hline(
      yintercept = c(-0.5, 0.5), linetype = 1, alpha = 1,
      color = EXPRESSO_TEXT_COLOR, linewidth = EXPRESSO_LINE_SIZE),
    ggplot2::geom_errorbarh(
      data = studydf,
      alpha = 0.8, height = 0.3, linewidth = 0.4,
      ggplot2::aes(xmax = .data[["upper"]], xmin = .data[["lower"]]),
      color = color
    ),
    ggplot2::geom_tile(
      data = studydf,
      ggplot2::aes(width = .data[["tile_width"]]),
      height = tile_height, fill = color, color = NA
    ),
    if (has_summary) ggplot2::geom_polygon(
      data    = dfpolygon,
      ggplot2::aes(x = .data[["x"]], y = .data[["y"]]),
      fill = color, color = NA
    ),
    ggplot2::scale_y_continuous(
      position = "right", breaks = datadf$index, labels = datadf$rowname,
      limits   = c(y_min, max(datadf$index) + 0.51), expand = c(0, 0)
    ),
    ggplot2::labs(x = xlab, title = plottitle, y = NULL),
    if (facet) ggplot2::facet_wrap(stats::as.formula(paste(". ~", facet_col)),
                                   scales = "free_x", nrow = 1),
    if (has_summary) {
      if (is.null(labex)) {
        ggplot2::geom_text(
          data    = data.frame(y = 0, label = datadfsummary$label),
          mapping = ggplot2::aes(y = .data[["y"]], label = .data[["label"]]),
          x = -Inf, hjust = 0,
          color = "grey17", size = 2, parse = FALSE, lineheight = 0.7
        )
      } else {
        ggplot2::geom_text(
          data    = data.frame(x = labex, y = 0, label = datadfsummary$label),
          mapping = ggplot2::aes(x = .data[["x"]], y = .data[["y"]],
                                 label = .data[["label"]]),
          hjust = 0, color = "grey17", size = 2, parse = FALSE, lineheight = 0.7
        )
      }
    },
    ggplot2::theme(
      panel.grid.minor   = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_line(color = scales::alpha("grey50", 0.8),
                                                  linewidth = 0.05, linetype = 2),
      panel.grid.major.y = ggplot2::element_blank(),
      panel.background   = ggplot2::element_rect(color = NA, linewidth = 0,
                                                  fill = "white"),
      panel.border       = ggplot2::element_blank(),
      axis.ticks         = ggplot2::element_blank(),
      axis.line          = ggplot2::element_blank(),
      axis.text          = ggplot2::element_text(size = textsize,
                             color = EXPRESSO_TEXT_COLOR,
                             margin = ggplot2::margin(0, 0, 0, 0, "line")),
      axis.text.y        = ggplot2::element_text(size = textsize,
                             color = EXPRESSO_TEXT_COLOR,
                             margin = ggplot2::margin(0, 0, 0, 0, "line")),
      plot.title         = ggplot2::element_text(size = textsize,
                             margin = ggplot2::margin(0, 0, 0, 0, "line")),
      axis.title         = ggplot2::element_text(size = textsize,
                             color = EXPRESSO_TEXT_COLOR),
      axis.title.x       = ggplot2::element_text(size = textsize,
                             color = EXPRESSO_TEXT_COLOR,
                             margin = ggplot2::margin(0, 0, 0, 0, "null")),
      axis.title.y       = ggplot2::element_text(size = textsize,
                             color = EXPRESSO_TEXT_COLOR),
      strip.background   = strip_bg,
      strip.text.x       = ggplot2::element_text(
                             face   = facet_font,
                             margin = ggplot2::margin(0.08, 0, 0.08, 0, "line")),
      strip.text.y       = ggplot2::element_text(size = textsize,
                             margin = ggplot2::margin(0, 0, 0, 0, "line")),
      plot.margin        = ggplot2::margin(0.1, 0.1, 0.1, 0.1, "line")
    ),
    extra_theme
  ))
}

# ---------------------------------------------------------------------------
# Forest plot
# ---------------------------------------------------------------------------

#' Forest plot for meta-analysis effect sizes
#'
#' Draws a forest plot from a data frame produced by [as_forest_data()], showing
#' per-study confidence intervals and a pooled summary diamond. Supports both
#' binary outcomes (Hedges' g) and continuous outcomes (Fisher's z or
#' back-transformed r), depending on how [as_forest_data()] was called.
#'
#' CIs must be pre-computed by [as_forest_data()] before calling this function;
#' `plot_forest()` does not compute CIs itself. This ensures that continuous
#' outcomes are correctly handled on the Fisher's z scale before display.
#'
#' @param datadf A data frame produced by [as_forest_data()], containing columns
#'   `estimate`, `lower`, `upper`, `samplesize`, `index`, `rowname`, `gene`,
#'   and `label`. The `lower` and `upper` columns must be pre-computed.
#' @param boxsize Numeric. Multiplier for study square width. Width is scaled
#'   so that `boxsize = 1` makes the largest square span 5 % of the CI range.
#'   Default `1`.
#' @param color Color for study squares, error bars, and summary diamond.
#'   Default `"grey"`.
#' @param plottitle Character. Plot title. Default `NULL`.
#' @param xlab Character. x-axis label. Defaults to the `"xlab"` attribute set
#'   by [as_forest_data()] (`"effect size"` for binary, `"correlation"` for
#'   continuous), falling back to `"effect size"` if not present. Supply a
#'   string to override.
#' @param labex Numeric. x-position for the summary label. `NULL` (default)
#'   anchors the label to the left edge of the panel.
#' @param textsize Numeric. Base font size for axis and strip text. Default `8`.
#' @param summaryy Numeric vector of length 4. y-coordinates of the summary
#'   diamond vertices (left, bottom, right, top). Default `c(0, -0.4, 0, 0.4)`.
#' @param by_rowname Logical. If `TRUE` (default), the summary row is identified
#'   by `rowname == "summary"`; if not found, all rows are treated as individual
#'   studies and no summary diamond is drawn. If `FALSE`, the last row is always
#'   treated as the summary.
#' @param facet Logical. If `TRUE` (default), wrap panels by gene using
#'   `facet_wrap`. Set to `FALSE` to suppress the facet strip entirely.
#' @param facet_font Font face for facet strip labels. One of `"plain"`
#'   (default), `"bold"`, `"italic"`, or `"bold.italic"`.
#' @param theme Optional [ggplot2::theme()] object layered on top of the
#'   built-in theme to override specific styling.
#'
#' @return A [ggplot2::ggplot()] object.
#' @export
plot_forest <- function(datadf, boxsize = 1, color = "grey",
                        plottitle = NULL, xlab = NULL,
                        labex = NULL, textsize = 8,
                        summaryy = c(0, -0.4, 0, 0.4), by_rowname = TRUE,
                        facet = TRUE, facet_font = "plain", theme = NULL) {
  xlab   <- xlab %||% attr(datadf, "xlab") %||% "effect size"
  datadf <- as.data.frame(datadf)
  if (!all(c("lower", "upper") %in% names(datadf)))
    stop("`datadf` must contain pre-computed `lower` and `upper` columns. ",
         "Use as_forest_data() to prepare input for plot_forest().")

  # Drop study rows with NA estimate; keep the summary row regardless.
  is_summary <- datadf$rowname == "summary"
  drop       <- is.na(datadf$estimate) & !is_summary
  datadf     <- datadf[!drop, ]

  # Re-sequence index so there are no gaps after dropping rows.
  study_idx         <- which(datadf$rowname != "summary")
  datadf$index[study_idx] <- rev(seq_along(study_idx))

  datadf$samplesize <- datadf$samplesize / max(datadf$samplesize, na.rm = TRUE)
  x_span            <- diff(range(c(datadf$lower, datadf$upper, datadf$estimate),
                                  na.rm = TRUE))
  datadf$tile_width <- datadf$samplesize * boxsize * x_span * 0.05

  summary_idx <- if (by_rowname) {
    if ("summary" %in% datadf$rowname) which(datadf$rowname == "summary") else NULL
  } else {
    nrow(datadf)
  }
  has_summary <- !is.null(summary_idx)

  if (has_summary) {
    datadfsummary <- datadf[summary_idx, ]
    dfpolygon <- data.table::data.table(
      x = c(datadfsummary$lower, datadfsummary$estimate,
            datadfsummary$upper, datadfsummary$estimate),
      y = summaryy
    )
    datadf[summary_idx, c("lower", "upper", "samplesize", "tile_width")] <- list(NA, NA, NA, NA)
  } else {
    datadfsummary <- NULL
    dfpolygon     <- NULL
  }

  ggplot2::ggplot(datadf, ggplot2::aes(x = .data[["estimate"]], y = .data[["index"]])) +
    .forest_build(
      datadf        = datadf,
      facet_col     = "gene",
      facet         = facet,
      xlab          = xlab,
      tile_height   = 0.5,
      has_summary   = has_summary,
      dfpolygon     = dfpolygon,
      datadfsummary = datadfsummary,
      y_min         = if (has_summary) -0.51 else 0.49,
      labex         = labex,
      color         = color,
      plottitle     = plottitle,
      textsize      = textsize,
      strip_bg      = ggplot2::element_rect(color = NA, fill = "grey89", linewidth = 1),
      facet_font    = facet_font,
      extra_theme   = theme
    )
}

# ---------------------------------------------------------------------------
# Alluvial plot
# ---------------------------------------------------------------------------

#' Alluvial plot of cluster assignments across resolutions
#'
#' Draws an alluvial (Sankey-like) diagram showing how cells flow between
#' cluster assignments across multiple columns (e.g. clustering resolutions).
#' Strata are colored by numeric cluster index using a parula gradient.
#'
#' @param labels_df A data frame (or data.table) with one row per cell. Must
#'   contain all columns named in `cols`.
#' @param cols Character vector of column names to display as alluvial axes,
#'   in left-to-right order.
#' @param top_n_flows Integer. Maximum number of flows (unique combinations)
#'   to retain, keeping the most frequent. Default `5000`.
#' @param min_count Integer. Minimum cell count for a flow to be included.
#'   Default `50`.
#' @param stratum_width Numeric. Width of each stratum bar as a fraction of
#'   the axis spacing. Default `1/3`.
#' @param stratum_linewidth Numeric. Border line width of each stratum bar.
#'   Default `0.25`.
#'
#' @return A [ggplot2::ggplot()] object.
#' @export
plot_alluvial <- function(labels_df, cols, top_n_flows = 5000, min_count = 50,
                          stratum_width = 1/3, stratum_linewidth = 0.25) {
  if (!requireNamespace("ggalluvial", quietly = TRUE))
    rlang::abort("Package 'ggalluvial' is required. Install with: install.packages('ggalluvial')")

  if (!requireNamespace("pals", quietly = TRUE))
    rlang::abort("Package 'pals' is required for parula colors. Install with: install.packages('pals')")

  labels_df <- as.data.frame(labels_df)
  stopifnot(all(cols %in% names(labels_df)))

  # Keep requested columns and coerce to character
  df <- labels_df[, cols, drop = FALSE]
  for (col in cols) df[[col]] <- as.character(df[[col]])

  # Factor with numeric ordering where possible (sort levels by their numeric
  # interpretation; fall back to alphabetical for non-numeric columns)
  for (col in cols) {
    uvals <- unique(df[[col]])
    nvals <- suppressWarnings(as.numeric(uvals))
    if (!any(is.na(nvals))) {
      df[[col]] <- factor(df[[col]], levels = uvals[order(nvals)])
    } else {
      df[[col]] <- factor(df[[col]])
    }
  }

  # Frequency table
  dt   <- data.table::as.data.table(df)
  Freq <- dt[, .(n = .N), by = cols]
  data.table::setorder(Freq, -n)
  Freq <- Freq[n >= min_count]
  if (nrow(Freq) == 0L) stop("No flows after filtering; lower min_count.")
  if (nrow(Freq) > top_n_flows) Freq <- Freq[seq_len(top_n_flows)]
  Freq[, id := seq_len(.N)]

  # Pivot to long format
  df_long <- data.table::melt(
    Freq,
    id.vars       = c("n", "id"),
    measure.vars  = cols,
    variable.name = "axis",
    value.name    = "cluster"
  )
  df_long[, cluster_num := suppressWarnings(as.numeric(as.character(cluster)))]

  ggplot2::ggplot(
    df_long,
    ggplot2::aes(
      x        = .data[["axis"]],
      stratum  = .data[["cluster"]],
      alluvium = .data[["id"]],
      y        = .data[["n"]],
      fill     = .data[["cluster_num"]],
      label    = .data[["cluster"]]
    )
  ) +
    ggalluvial::geom_flow(stat = "alluvium", lode.guidance = "frontback", alpha = 0.6) +
    ggalluvial::geom_stratum(color = "black", linewidth = stratum_linewidth, width = stratum_width) +
    ggplot2::scale_fill_gradientn(colours = pals::parula(256), name = "cluster") +
    ggplot2::scale_x_discrete(limits = cols) +
    ggplot2::scale_y_continuous(
      breaks = scales::breaks_extended(5),
      labels = scales::label_scientific(),
      expand = ggplot2::expansion(mult = c(0, 0.05))
    ) +
    ggplot2::labs(x = NULL, y = "cells") +
    theme_expresso() +
    ggplot2::theme(
      legend.position    = "right",
      panel.grid.major.x = ggplot2::element_blank(),
      axis.ticks.length  = ggplot2::unit(0, "lines"),
      legend.key.width   = ggplot2::unit(0.3, "line")
    )
}

# ---------------------------------------------------------------------------
# Cell type proportion plots
# ---------------------------------------------------------------------------

#' Stacked bar chart of cell type proportions
#'
#' Plots a stacked horizontal bar chart of cell type proportions, either
#' aggregated by group (mean across samples) or per sample.
#'
#' @param df A data frame or data.table in long format, typically the result
#'   of melting [cell_proportions()] output. Must contain `group_col`,
#'   `cluster_col`, and `value_col`.
#' @param group_col Character. Column for groups or conditions (x-axis when
#'   `by = "group"`).
#' @param cluster_col Character. Column for cell types or clusters (fill).
#' @param value_col Character. Column for proportion values. Default `"value"`.
#' @param colors Named character vector of fill colors per cluster. Default
#'   `NULL` (uses ggplot2 default).
#' @param by One of `"group"` (aggregate mean per group) or `"sample"` (one
#'   bar per sample). Default `"group"`.
#' @param sample_col Character. Column for sample IDs. Required when
#'   `by = "sample"`. Default `NULL`.
#' @param agg_fun Function used to aggregate proportions when `by = "group"`.
#'   Default [mean].
#'
#' @return A [ggplot2::ggplot()] object.
#' @export
#'
#' @examples
#' df <- data.frame(
#'   condition = rep(c("A", "B"), each = 30),
#'   celltype  = rep(c("T cell", "B cell", "NK"), 20),
#'   value     = runif(60)
#' )
#' plot_proportion_bar(df, group_col = "condition", cluster_col = "celltype")
plot_proportion_bar <- function(df,
                                 group_col,
                                 cluster_col,
                                 value_col  = "value",
                                 colors     = NULL,
                                 by         = c("group", "sample"),
                                 sample_col = NULL,
                                 agg_fun    = mean) {
  by <- match.arg(by)
  dt <- data.table::as.data.table(df)

  if (by == "group") {
    agg     <- dt[, .(value__ = agg_fun(get(value_col))),
                  by = c(group_col, cluster_col)]
    x_col   <- group_col
    y_col   <- "value__"
    plot_df <- as.data.frame(agg)
  } else {
    if (is.null(sample_col))
      stop("'sample_col' is required when by = 'sample'")
    x_col   <- sample_col
    y_col   <- value_col
    plot_df <- as.data.frame(dt)
  }

  x_sym    <- rlang::sym(x_col)
  y_sym    <- rlang::sym(y_col)
  fill_sym <- rlang::sym(cluster_col)

  p <- ggplot2::ggplot(
    plot_df,
    ggplot2::aes(x = !!x_sym, y = !!y_sym, fill = !!fill_sym)
  ) +
    ggplot2::geom_bar(stat = "identity", alpha = 0.8) +
    ggplot2::scale_y_continuous(
      expand   = c(0, 0),
      breaks   = seq(0, 1, 0.2),
      labels   = seq(0, 1, 0.2),
      position = "right"
    ) +
    ggplot2::scale_x_discrete(position = "top") +
    ggplot2::labs(x = NULL, y = NULL) +
    ggplot2::coord_flip() +
    theme_expresso(grid = "none") +
    ggplot2::theme(
      panel.border         = ggplot2::element_blank(),
      legend.title         = ggplot2::element_blank(),
      legend.text          = ggplot2::element_text(face = "italic"),
      legend.key.width     = ggplot2::unit(0.2, "line"),
      legend.key.height    = ggplot2::unit(0.2, "line"),
      legend.key.spacing.x = ggplot2::unit(0.1, "line"),
      legend.key.spacing.y = ggplot2::unit(0.1, "line")
    )

  if (!is.null(colors))
    p <- p +
      ggplot2::scale_fill_manual(values = colors, name = "") +
      ggplot2::guides(fill = ggplot2::guide_legend(ncol = 1, byrow = TRUE))

  p
}

# ---------------------------------------------------------------------------
# Cell type proportion box plot
# ---------------------------------------------------------------------------

#' Box plot of cell type proportions by group
#'
#' Plots per-sample proportions as overlaid boxplots and quasirandom points,
#' faceted by cell type / cluster. Requires the `ggbeeswarm` package.
#' Optionally overlays pairwise Wilcoxon p-values via [ggpubr::stat_compare_means()].
#'
#' @param df A data frame or data.table in long format with per-sample
#'   proportions, typically the result of melting [cell_proportions()] output.
#' @param group_col Character. Column for groups or conditions (x-axis).
#' @param cluster_col Character. Column for cell types or clusters (facet).
#' @param value_col Character. Column for proportion values. Default `"value"`.
#' @param colors Named character vector of colors per group. Default `NULL`.
#' @param batch_col Character. Column mapping points to batches or studies,
#'   used to set point shapes. Default `NULL`.
#' @param shapes Named integer vector of shapes per level of `batch_col`.
#'   Default `NULL`.
#' @param comparisons A list of length-2 character vectors for pairwise
#'   Wilcoxon tests via [ggpubr::stat_compare_means()]. Default `NULL`.
#' @param facet_nrow Integer. Number of rows in the facet grid. Default `3`.
#' @param point_size Numeric. Point size. Default `0.2`.
#' @param point_alpha Numeric. Point transparency. Default `0.5`.
#' @param ylab Character. Y-axis label. Default `"proportion"`.
#'
#' @return A [ggplot2::ggplot()] object.
#' @export
#'
#' @examples
#' df <- data.frame(
#'   condition = rep(c("A", "B"), each = 50),
#'   celltype  = rep(c("T cell", "B cell"), 50),
#'   value     = runif(100)
#' )
#' plot_proportion_box(df, group_col = "condition", cluster_col = "celltype")
plot_proportion_box <- function(df,
                                 group_col,
                                 cluster_col,
                                 value_col   = "value",
                                 colors      = NULL,
                                 batch_col   = NULL,
                                 shapes      = NULL,
                                 comparisons = NULL,
                                 facet_nrow  = 3,
                                 point_size  = 0.2,
                                 point_alpha = 0.5,
                                 ylab        = "proportion") {
  if (!requireNamespace("ggbeeswarm", quietly = TRUE))
    rlang::abort("Package 'ggbeeswarm' is required. Install with: install.packages('ggbeeswarm')")

  plot_df <- as.data.frame(data.table::as.data.table(df))
  x_sym   <- rlang::sym(group_col)
  y_sym   <- rlang::sym(value_col)

  p <- ggplot2::ggplot(
    plot_df,
    ggplot2::aes(x = !!x_sym, y = !!y_sym, color = !!x_sym)
  )

  if (!is.null(batch_col)) {
    p <- p + ggbeeswarm::geom_quasirandom(
      ggplot2::aes(shape = !!rlang::sym(batch_col)),
      size = point_size, stroke = 0.2, width = 0.2,
      alpha = point_alpha, varwidth = FALSE, show.legend = TRUE
    )
  } else {
    p <- p + ggbeeswarm::geom_quasirandom(
      size = point_size, stroke = 0.2, width = 0.2,
      alpha = point_alpha, varwidth = FALSE
    )
  }

  p <- p +
    ggplot2::geom_boxplot(
      width = 0.2, linewidth = 0.2, outlier.shape = NA, alpha = 0.8, fill = NA
    ) +
    ggplot2::labs(y = ylab, x = NULL) +
    ggplot2::scale_y_continuous(breaks = scales::pretty_breaks()) +
    ggplot2::facet_wrap(
      ggplot2::vars(!!rlang::sym(cluster_col)),
      nrow = facet_nrow, scales = "free"
    ) +
    theme_expresso(grid = "both") +
    ggplot2::theme(
      axis.text.x        = ggplot2::element_blank(),
      axis.ticks.x       = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_blank(),
      plot.margin        = ggplot2::margin(0.2, 0.2, 0.2, 0.2, "line")
    ) +
    ggplot2::guides(
      colour = ggplot2::guide_legend(override.aes = list(size = 2)),
      shape  = ggplot2::guide_legend(override.aes = list(size = 2))
    )

  if (!is.null(colors))
    p <- p +
      ggplot2::scale_color_manual(values = colors) +
      ggplot2::scale_fill_manual(values = colors)

  if (!is.null(shapes))
    p <- p + ggplot2::scale_shape_manual(values = shapes)

  if (!is.null(comparisons)) {
    if (!requireNamespace("ggpubr", quietly = TRUE))
      rlang::abort("Package 'ggpubr' is required for comparisons. Install with: install.packages('ggpubr')")
    p <- p + ggpubr::stat_compare_means(
      comparisons  = comparisons,
      method       = "wilcox.test",
      label        = "p.format",
      size         = 1.8,
      color        = "grey17",
      bracket.size = 0.1,
      tip.length   = 0.01
    )
  }

  p
}
