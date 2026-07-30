# ══ Shared fixtures ══════════════════════════════════════════════════════════

.make_sc_df <- function(seed = 42) {
  set.seed(seed)
  data.frame(
    CD3D    = c(rgamma(50, 2, 1), rep(0, 100)),
    CD8A    = c(rep(0, 50), rgamma(50, 2, 1), rep(0, 50)),
    CD4     = c(rgamma(50, 2, 1), rep(0, 100)),
    MS4A1   = c(rep(0, 100), rgamma(50, 2, 1)),
    cluster = rep(c("T_CD4", "T_CD8", "B"), each = 50)
  )
}

.make_scatter_df <- function(seed = 42) {
  set.seed(seed)
  data.frame(
    UMAP1   = rnorm(200),
    UMAP2   = rnorm(200),
    score   = runif(200),
    cluster = rep(c("A", "B", "C", "D"), each = 50)
  )
}

FEATURES <- c("CD3D", "CD8A", "CD4", "MS4A1")

# ══ plot_dotplot() ════════════════════════════════════════════════════════════

# ── Return type ───────────────────────────────────────────────────────────────

test_that("plot_dotplot() returns a ggplot from a data frame", {
  p <- plot_dotplot(.make_sc_df(), features = FEATURES, group_by = "cluster")
  expect_s3_class(p, "ggplot")
})

# ── Input validation ──────────────────────────────────────────────────────────

test_that("plot_dotplot() errors when a feature column is missing", {
  df <- .make_sc_df()
  expect_error(
    plot_dotplot(df, features = c("CD3D", "NOTHERE"), group_by = "cluster")
  )
})

test_that("plot_dotplot() errors when group_by column is missing", {
  df <- .make_sc_df()
  expect_error(
    plot_dotplot(df, features = FEATURES, group_by = "no_such_col")
  )
})

# ── Axis ordering ─────────────────────────────────────────────────────────────

test_that("cluster_features = FALSE preserves input feature order on x-axis", {
  p      <- plot_dotplot(.make_sc_df(), features = FEATURES, group_by = "cluster",
                         cluster_features = FALSE, cluster_groups = FALSE)
  built  <- ggplot2::ggplot_build(p)
  expect_equal(levels(built$plot$data$feature), FEATURES)
})

test_that("cluster_groups = FALSE preserves input group order on y-axis", {
  df         <- .make_sc_df()
  df$cluster <- factor(df$cluster, levels = c("B", "T_CD4", "T_CD8"))
  p          <- plot_dotplot(df, features = FEATURES, group_by = "cluster",
                              cluster_features = FALSE, cluster_groups = FALSE)
  built      <- ggplot2::ggplot_build(p)
  expect_equal(levels(built$plot$data$.group), c("B", "T_CD4", "T_CD8"))
})

test_that("cluster_features = TRUE changes feature order from input order", {
  p_clust     <- plot_dotplot(.make_sc_df(), features = FEATURES, group_by = "cluster",
                               cluster_features = TRUE,  cluster_groups = FALSE)
  p_raw       <- plot_dotplot(.make_sc_df(), features = FEATURES, group_by = "cluster",
                               cluster_features = FALSE, cluster_groups = FALSE)
  order_clust <- levels(ggplot2::ggplot_build(p_clust)$plot$data$feature)
  order_raw   <- levels(ggplot2::ggplot_build(p_raw)$plot$data$feature)
  expect_false(identical(order_clust, order_raw))
})

# ── Scaling and clamping ──────────────────────────────────────────────────────

test_that("scale = TRUE produces expr values within [-max_scale, max_scale]", {
  max_s     <- 1.5
  p         <- plot_dotplot(.make_sc_df(), features = FEATURES, group_by = "cluster",
                             scale = TRUE, max_scale = max_s,
                             cluster_features = FALSE, cluster_groups = FALSE)
  expr_vals <- ggplot2::ggplot_build(p)$plot$data$expr
  expect_true(all(expr_vals >= -max_s - 1e-9 & expr_vals <= max_s + 1e-9))
})

test_that("scale = FALSE keeps expr values as raw means (all non-negative)", {
  p         <- plot_dotplot(.make_sc_df(), features = FEATURES, group_by = "cluster",
                             scale = FALSE,
                             cluster_features = FALSE, cluster_groups = FALSE)
  expr_vals <- ggplot2::ggplot_build(p)$plot$data$expr
  expect_true(all(expr_vals >= 0))
})

# ── min_pct filtering ─────────────────────────────────────────────────────────

test_that("min_pct removes dots below the expression threshold", {
  # MS4A1 is zero in T_CD4 and T_CD8 clusters (pct = 0), should be dropped
  p_filtered   <- plot_dotplot(.make_sc_df(), features = FEATURES, group_by = "cluster",
                                min_pct = 0.01,
                                cluster_features = FALSE, cluster_groups = FALSE)
  p_unfiltered <- plot_dotplot(.make_sc_df(), features = FEATURES, group_by = "cluster",
                                min_pct = 0,
                                cluster_features = FALSE, cluster_groups = FALSE)
  expect_lt(nrow(ggplot2::ggplot_build(p_filtered)$plot$data),
            nrow(ggplot2::ggplot_build(p_unfiltered)$plot$data))
})

# ── Custom colors ─────────────────────────────────────────────────────────────

test_that("custom colors are accepted without error", {
  expect_no_error(
    plot_dotplot(.make_sc_df(), features = FEATURES, group_by = "cluster",
                 colors = c("navy", "white", "firebrick"))
  )
})

# ── Edge cases ────────────────────────────────────────────────────────────────

test_that("plot_dotplot() works with a single feature", {
  p <- plot_dotplot(.make_sc_df(), features = "CD3D", group_by = "cluster")
  expect_s3_class(p, "ggplot")
})

test_that("plot_dotplot() works with a single group", {
  df         <- .make_sc_df()
  df$cluster <- "all"
  p          <- plot_dotplot(df, features = FEATURES, group_by = "cluster")
  expect_s3_class(p, "ggplot")
})

# ══ plot_scatter() ════════════════════════════════════════════════════════════

# ── Return type ───────────────────────────────────────────────────────────────

test_that("plot_scatter() returns a ggplot with continuous color", {
  skip_if_not_installed("ggrastr")
  p <- plot_scatter(.make_scatter_df(), x = "UMAP1", y = "UMAP2",
                    color_by = "score", color_type = "continuous")
  expect_s3_class(p, "ggplot")
})

test_that("plot_scatter() returns a ggplot with discrete color", {
  skip_if_not_installed("ggrastr")
  p <- plot_scatter(.make_scatter_df(), x = "UMAP1", y = "UMAP2",
                    color_by = "cluster", color_type = "discrete")
  expect_s3_class(p, "ggplot")
})

test_that("plot_scatter() returns a ggplot with no color mapping", {
  skip_if_not_installed("ggrastr")
  p <- plot_scatter(.make_scatter_df(), x = "UMAP1", y = "UMAP2")
  expect_s3_class(p, "ggplot")
})

test_that("plot_scatter() colorbar_height/width size the continuous colour bar", {
  skip_if_not_installed("ggrastr")
  .bar <- function(...) {
    p <- plot_scatter(.make_scatter_df(), x = "UMAP1", y = "UMAP2",
                      color_by = "score", color_type = "continuous", ...)
    key <- p$scales$get_scales("colour")$guide$params$theme
    c(h = as.numeric(grid::convertHeight(key$legend.key.height, "cm")),
      w = if (is.null(key$legend.key.width)) NA_real_
          else as.numeric(grid::convertWidth(key$legend.key.width, "cm")))
  }
  expect_equal(unname(.bar()), c(1.6, 0.05))      # defaults, in cm
  expect_equal(unname(.bar(colorbar_height = 0.6, colorbar_width = 0.15)),
               c(0.6, 0.15))
  # NULL leaves that dimension to the theme rather than pinning it
  expect_true(is.na(.bar(colorbar_width = NULL)["w"]))
  # bare numbers are cm; grid units pass through untouched
  expect_equal(unname(.bar(colorbar_height = grid::unit(6, "mm"))["h"]), 0.6)
  expect_error(.bar(colorbar_height = c(1, 2)), "single number or a grid::unit")

  # Rendered width, not just the guide params: an explicit colorbar_width = NULL
  # must inherit legend.key.width from the theme rather than resetting it to
  # ggplot2's 1.2-line default (which is ~12x wider than theme_expresso's).
  .rendered_bar_w <- function(...) {
    p <- plot_scatter(.make_scatter_df(), x = "UMAP1", y = "UMAP2",
                      color_by = "score", color_type = "continuous", ...) +
      theme_expresso()
    g <- ggplot2::ggplotGrob(p)
    inner <- g$grobs[[grep("guide-box-right", g$layout$name)]]$grobs[[1]]
    grid::convertWidth(inner$widths[2], "cm", valueOnly = TRUE)
  }
  theme_w <- grid::convertWidth(
    grid::unit(eval(formals(theme_expresso)$legend_key_width), "line"),
    "cm", valueOnly = TRUE)
  expect_equal(.rendered_bar_w(colorbar_width = NULL), theme_w, tolerance = 1e-3)
  expect_equal(.rendered_bar_w(), 0.05, tolerance = 1e-3)
  expect_equal(.rendered_bar_w(colorbar_width = 0.15), 0.15, tolerance = 1e-3)
})

test_that("plot_dotplot() colorbar_height keeps line units for bare numbers", {
  df <- data.frame(g1 = rnorm(30), g2 = rnorm(30), g3 = rnorm(30),
                   grp = rep(c("a", "b", "c"), 10))
  .h <- function(...) {
    p <- plot_dotplot(df, features = c("g1", "g2", "g3"), group_by = "grp", ...)
    g <- ggplot2::ggplotGrob(p)
    i <- grep("guide-box-right", g$layout$name)
    grid::convertHeight(sum(g$grobs[[i]]$heights), "cm", valueOnly = TRUE)
  }
  # the default `3` is 3 lines, not 3 cm — an explicit equivalent unit matches
  expect_equal(.h(), .h(colorbar_height = grid::unit(3, "line")))
  expect_equal(.h(), .h(colorbar_height = grid::unit(1.524, "cm")), tolerance = 1e-3)
  expect_gt(.h(colorbar_height = 6), .h())
})

# ── Input validation ──────────────────────────────────────────────────────────

test_that("plot_scatter() errors when x column is missing", {
  skip_if_not_installed("ggrastr")
  expect_error(
    plot_scatter(.make_scatter_df(), x = "NOTHERE", y = "UMAP2")
  )
})

test_that("plot_scatter() errors when color_by column is missing", {
  skip_if_not_installed("ggrastr")
  expect_error(
    plot_scatter(.make_scatter_df(), x = "UMAP1", y = "UMAP2",
                 color_by = "NOTHERE")
  )
})

# ── Continuous clamping ───────────────────────────────────────────────────────

test_that("quantile clamping restricts color_by values in the plot data", {
  skip_if_not_installed("ggrastr")
  df <- .make_scatter_df()
  lo <- quantile(df$score, 0.10)
  hi <- quantile(df$score, 0.90)
  p  <- plot_scatter(df, x = "UMAP1", y = "UMAP2",
                     color_by = "score", color_type = "continuous",
                     quantile_lower = 0.10, quantile_upper = 0.90,
                     shuffle = FALSE)
  vals <- ggplot2::ggplot_build(p)$plot$data$score
  expect_true(all(vals >= lo - 1e-9 & vals <= hi + 1e-9))
})

# ── Faceting ──────────────────────────────────────────────────────────────────

test_that("facet_by creates one panel per group", {
  skip_if_not_installed("ggrastr")
  p      <- plot_scatter(.make_scatter_df(), x = "UMAP1", y = "UMAP2",
                         facet_by = "cluster")
  layout <- ggplot2::ggplot_build(p)$layout$layout
  expect_equal(nrow(layout), 4L)
})

test_that("facet_by = NULL produces a single panel", {
  skip_if_not_installed("ggrastr")
  p      <- plot_scatter(.make_scatter_df(), x = "UMAP1", y = "UMAP2")
  layout <- ggplot2::ggplot_build(p)$layout$layout
  expect_equal(nrow(layout), 1L)
})

# ── Shuffle ───────────────────────────────────────────────────────────────────

test_that("shuffle = FALSE preserves original row order in plot data", {
  skip_if_not_installed("ggrastr")
  df <- .make_scatter_df()
  p  <- plot_scatter(df, x = "UMAP1", y = "UMAP2",
                     color_by = "score", shuffle = FALSE)
  # UMAP1/UMAP2 are never clamped, so they reflect raw row order
  expect_equal(ggplot2::ggplot_build(p)$plot$data$UMAP1, df$UMAP1)
})

test_that("shuffle = TRUE does not disturb the caller's global RNG", {
  df <- data.frame(x = rnorm(40), y = rnorm(40))
  set.seed(123)
  before <- runif(3)
  set.seed(123)
  invisible(plot_scatter(df, x = "x", y = "y", shuffle = TRUE, rasterize = FALSE))
  after <- runif(3)
  expect_equal(before, after)
})

# ── Custom colors ─────────────────────────────────────────────────────────────

test_that("custom discrete colors are accepted without error", {
  skip_if_not_installed("ggrastr")
  cols <- c(A = "tomato", B = "steelblue", C = "forestgreen", D = "gold")
  expect_no_error(
    plot_scatter(.make_scatter_df(), x = "UMAP1", y = "UMAP2",
                 color_by = "cluster", color_type = "discrete",
                 colors = cols)
  )
})

# ── Rasterize toggle ──────────────────────────────────────────────────────────

test_that("rasterize = FALSE returns a ggplot without ggrastr", {
  # No skip_if_not_installed — this must work even without ggrastr
  p <- plot_scatter(.make_scatter_df(), x = "UMAP1", y = "UMAP2",
                    rasterize = FALSE)
  expect_s3_class(p, "ggplot")
})

test_that("rasterize = FALSE with color_by returns a ggplot", {
  p <- plot_scatter(.make_scatter_df(), x = "UMAP1", y = "UMAP2",
                    color_by = "score", color_type = "continuous",
                    rasterize = FALSE)
  expect_s3_class(p, "ggplot")
})

# ── Facet label toggle ────────────────────────────────────────────────────────

test_that("show_facet_label = FALSE collapses strip text to size 0", {
  skip_if_not_installed("ggrastr")
  p          <- plot_scatter(.make_scatter_df(), x = "UMAP1", y = "UMAP2",
                              facet_by = "cluster", show_facet_label = FALSE)
  strip_size <- ggplot2::ggplot_build(p)$plot$theme$strip.text$size
  expect_equal(strip_size, 0)
})

test_that("show_facet_label = TRUE (default) preserves strip text", {
  skip_if_not_installed("ggrastr")
  p          <- plot_scatter(.make_scatter_df(), x = "UMAP1", y = "UMAP2",
                              facet_by = "cluster", show_facet_label = TRUE)
  strip_size <- ggplot2::ggplot_build(p)$plot$theme$strip.text$size
  # Default theme_expresso strip size equals EXPRESSO_TEXT_SIZE (not 0)
  expect_false(isTRUE(strip_size == 0))
})

# ── Axis / grid toggles ───────────────────────────────────────────────────────

test_that("show_axis = TRUE keeps axis elements visible", {
  skip_if_not_installed("ggrastr")
  p    <- plot_scatter(.make_scatter_df(), x = "UMAP1", y = "UMAP2",
                       show_axis = TRUE)
  # axis.line should not be element_blank
  ax   <- ggplot2::ggplot_build(p)$plot$theme$axis.line
  expect_false(inherits(ax, "element_blank"))
})

test_that("grid = 'both' (default) keeps major grid lines visible", {
  skip_if_not_installed("ggrastr")
  p    <- plot_scatter(.make_scatter_df(), x = "UMAP1", y = "UMAP2",
                       grid = "both")
  th   <- ggplot2::ggplot_build(p)$plot$theme
  expect_false(inherits(th$panel.grid.major.x, "element_blank"))
  expect_false(inherits(th$panel.grid.major.y, "element_blank"))
})

test_that("grid = 'none' blanks major grid lines in both directions", {
  skip_if_not_installed("ggrastr")
  p    <- plot_scatter(.make_scatter_df(), x = "UMAP1", y = "UMAP2",
                       grid = "none")
  th   <- ggplot2::ggplot_build(p)$plot$theme
  expect_s3_class(th$panel.grid.major.x, "element_blank")
  expect_s3_class(th$panel.grid.major.y, "element_blank")
})

test_that("grid = 'x' draws only x-direction major gridlines", {
  skip_if_not_installed("ggrastr")
  p    <- plot_scatter(.make_scatter_df(), x = "UMAP1", y = "UMAP2",
                       grid = "x")
  th   <- ggplot2::ggplot_build(p)$plot$theme
  expect_false(inherits(th$panel.grid.major.x, "element_blank"))
  expect_s3_class(th$panel.grid.major.y, "element_blank")
})

# ── Heatmap color scale ─────────────────────────────────────────────────────

test_that("plot_heatmap() honors color_limit and handles scale_rows = FALSE", {
  skip_if_not_installed("ComplexHeatmap")
  skip_if_not_installed("circlize")
  set.seed(1)
  mat <- matrix(rnorm(20 * 6), nrow = 20,
                dimnames = list(paste0("g", seq_len(20)), paste0("s", seq_len(6))))
  grDevices::pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE)

  expect_no_error(plot_heatmap(mat))                       # z-scores, [-3, 3]
  expect_no_error(plot_heatmap(mat, color_limit = 2))      # z-scores, [-2, 2]
  # Unscaled, all-positive data previously saturated at 3; now spans data range
  expect_no_error(plot_heatmap(abs(mat) + 5, scale_rows = FALSE))
  # Constant matrix must not crash the degenerate-range guard
  expect_no_error(plot_heatmap(matrix(4, nrow = 5, ncol = 4,
                                      dimnames = list(letters[1:5], LETTERS[1:4])),
                               scale_rows = FALSE))
})
