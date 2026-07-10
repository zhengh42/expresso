#' expresso ggplot2 themes
#'
#' @description
#' Custom ggplot2 themes for publication-quality transcriptome figures.
#'
#' - `theme_expresso()` — main theme with light dashed gridlines and open axes.
#' - `theme_expresso_void()` — blank theme for embeddings (UMAP/tSNE) and
#'   spatial plots with no axes, ticks, or grid.
#' - `theme_expresso_dark()` — dark-background variant for presentations.
#'
#' @name expresso-themes
NULL

# ---------------------------------------------------------------------------
# Default sizing / style constants (mirrors user's global variables)
# ---------------------------------------------------------------------------

#' Default text size (pt) used across expresso themes
#' @export
EXPRESSO_TEXT_SIZE <- 10

#' Default axis text size (pt)
#' @export
EXPRESSO_AXIS_TEXT_SIZE <- 8

#' Default legend text size (pt)
#' @export
EXPRESSO_LEGEND_TEXT_SIZE <- 10

#' Default text and line color
#' @export
EXPRESSO_TEXT_COLOR <- "#252525"

#' Default line width
#' @export
EXPRESSO_LINE_SIZE <- 0.1

# ---------------------------------------------------------------------------
# theme_expresso — main publication theme
# ---------------------------------------------------------------------------

#' Main expresso ggplot2 theme
#'
#' A clean, publication-ready theme with open axes (no panel border), light
#' dashed major gridlines, and compact legend styling.
#'
#' @param text_size Base text size in pt. Default `10`.
#' @param axis_text_size Axis tick label size in pt. Default `8`.
#' @param axis_title_size Axis title size in pt. Default `10`.
#' @param legend_text_size Legend text size in pt. Default `10`.
#' @param text_color Color for all text and axis lines. Default `"#252525"`.
#' @param line_size Line width for axis lines and ticks. Default `0.1`.
#' @param show_axis Logical; draw axis lines, ticks, text, and titles. Default
#'   `TRUE`. Set `FALSE` to blank them (e.g. for embeddings).
#' @param grid Which major gridlines to draw: `"both"` (default), `"x"`,
#'   `"y"`, or `"none"`.
#' @param panel_background Fill color for the data panel. Default `"white"`.
#' @param plot_background Fill color for the entire figure. Default `NA` (transparent).
#' @param legend_title Logical; show the legend title. Default `FALSE`.
#' @param legend_position Legend position. Default `"right"`.
#' @param legend_key_width,legend_key_height Legend key width/height in `"line"`
#'   units. Defaults `0.1` / `0.2`.
#' @param legend_justification Legend anchor point. Default `c(0, 0.5)`.
#' @param legend_key_spacing_x,legend_key_spacing_y Spacing between legend keys
#'   in `"line"` units. Default `0.1` each.
#' @param facet_label_face Font face for facet strip labels. Default `"plain"`.
#' @param show_facet_label Logical; show facet strip labels. Default `TRUE`.
#' @param plot_margin Plot margin, a [ggplot2::margin()] object. Default a
#'   `0.05` line margin on all sides.
#'
#' @return A `ggplot2::theme` object.
#' @export
#'
#' @examples
#' library(ggplot2)
#' ggplot(mtcars, aes(wt, mpg)) +
#'   geom_point() +
#'   theme_expresso()
theme_expresso <- function(text_size            = EXPRESSO_TEXT_SIZE,
                            axis_text_size       = EXPRESSO_AXIS_TEXT_SIZE,
                            axis_title_size      = EXPRESSO_TEXT_SIZE,
                            legend_text_size     = EXPRESSO_LEGEND_TEXT_SIZE,
                            text_color           = EXPRESSO_TEXT_COLOR,
                            line_size            = EXPRESSO_LINE_SIZE,
                            show_axis            = TRUE,
                            grid                 = c("both", "x", "y", "none"),
                            panel_background     = "white",
                            plot_background      = NA,
                            legend_title         = FALSE,
                            legend_position      = "right",
                            legend_key_width     = 0.1,
                            legend_key_height    = 0.2,
                            legend_justification = c(0, 0.5),
                            legend_key_spacing_x = 0.1,
                            legend_key_spacing_y = 0.1,
                            facet_label_face     = "plain",
                            show_facet_label     = TRUE,
                            plot_margin          = ggplot2::margin(0.05, 0.05, 0.05, 0.05, "line")) {

  grid       <- match.arg(grid)
  grid_line  <- ggplot2::element_line(color = "grey67", linewidth = 0.05, linetype = 2)
  blank      <- ggplot2::element_blank()
  grid_x     <- if (grid %in% c("both", "x")) grid_line else blank
  grid_y     <- if (grid %in% c("both", "y")) grid_line else blank

  axis_line  <- if (show_axis) ggplot2::element_line(color = text_color, linewidth = line_size) else ggplot2::element_blank()
  axis_ticks <- if (show_axis) ggplot2::element_line(color = text_color, linewidth = line_size) else ggplot2::element_blank()
  axis_text  <- if (show_axis) ggplot2::element_text(size = axis_text_size, color = text_color) else ggplot2::element_blank()
  axis_title <- if (show_axis) ggplot2::element_text(size = axis_title_size, color = text_color) else ggplot2::element_blank()
  strip_bg   <- if (show_facet_label) ggplot2::element_rect(color = NA, fill = "grey91") else ggplot2::element_blank()
  strip_text <- if (show_facet_label) ggplot2::element_text(size = text_size, face = facet_label_face, color = text_color, margin = ggplot2::margin(0.05, 0, 0.05, 0, "line")) else ggplot2::element_text(size = 0, margin = ggplot2::margin(0, 0, 0, 0, "pt"))

  ggplot2::theme_bw() +
    ggplot2::theme(
      # Text baseline
      text = ggplot2::element_text(size = text_size, color = text_color),

      # Panel / plot background
      panel.background = ggplot2::element_rect(fill = panel_background, colour = NA),
      plot.background  = ggplot2::element_rect(fill = plot_background,  colour = NA),
      panel.border       = ggplot2::element_blank(),
      panel.grid.minor   = ggplot2::element_blank(),
      panel.grid.major.x = grid_x,
      panel.grid.major.y = grid_y,

      # Axes
      axis.line  = axis_line,
      axis.ticks = axis_ticks,
      axis.text  = axis_text,
      axis.title = axis_title,

      # Legend
      legend.background     = ggplot2::element_blank(),
      legend.box.background = ggplot2::element_blank(),
      legend.box.margin     = ggplot2::margin(0, 0, 0, 0, "null"),
      legend.margin         = ggplot2::margin(0, 0, 0, 0, "null"),
      legend.title          = if (legend_title) ggplot2::element_text(size = legend_text_size, color = text_color) else ggplot2::element_blank(),
      legend.position       = legend_position,
      legend.justification  = legend_justification,
      legend.key.width      = ggplot2::unit(legend_key_width,     "line"),
      legend.key.height     = ggplot2::unit(legend_key_height,    "line"),
      legend.text           = ggplot2::element_text(
                                size   = legend_text_size,
                                margin = ggplot2::margin(0, 0, 0, 0.1, "line")),
      legend.key.spacing.x  = ggplot2::unit(legend_key_spacing_x, "line"),
      legend.key.spacing.y  = ggplot2::unit(legend_key_spacing_y, "line"),

      # Plot title / margin
      plot.title   = ggplot2::element_text(size = text_size, color = text_color,
                                           face = "plain"),
      plot.margin  = plot_margin,

      # Facet strips
      strip.background = strip_bg,
      strip.text       = strip_text
    )
}

# ---------------------------------------------------------------------------
# theme_expresso_void — blank theme for embeddings / spatial
# ---------------------------------------------------------------------------

#' Blank expresso theme with no axes, grid, or border
#'
#' Equivalent to `mythemenull`: a `theme_bw()` base stripped of all axes,
#' ticks, and gridlines. Use for UMAP, t-SNE, and spatial plots where
#' coordinate axes are not meaningful.
#'
#' @inheritParams theme_expresso
#'
#' @return A `ggplot2::theme` object.
#' @export
#'
#' @examples
#' library(ggplot2)
#' ggplot(mtcars, aes(wt, mpg, colour = factor(cyl))) +
#'   geom_point() +
#'   theme_expresso_void()
theme_expresso_void <- function(text_size      = EXPRESSO_TEXT_SIZE,
                                 text_color     = EXPRESSO_TEXT_COLOR,
                                 legend_position = "right") {
  ggplot2::theme_bw() +
    ggplot2::theme(
      text         = ggplot2::element_text(size = text_size, color = text_color),
      axis.line    = ggplot2::element_blank(),
      axis.text    = ggplot2::element_blank(),
      axis.ticks   = ggplot2::element_blank(),
      axis.title   = ggplot2::element_blank(),
      panel.border = ggplot2::element_blank(),
      panel.grid   = ggplot2::element_blank(),

      # Legend
      legend.title          = ggplot2::element_blank(),
      legend.position       = legend_position,
      legend.key.width      = ggplot2::unit(0.3, "line"),
      legend.key.height     = ggplot2::unit(0.7, "line"),
      legend.text           = ggplot2::element_text(
                                size   = text_size,
                                margin = ggplot2::margin(0, 0, 0, 0.1, "line")),
      legend.key.spacing.x  = ggplot2::unit(0.1, "line"),
      legend.key.spacing.y  = ggplot2::unit(0.1, "line"),
      legend.key.size       = ggplot2::unit(1, "lines"),

      plot.title = ggplot2::element_text(size = text_size, color = text_color,
                                         face = "plain")
    )
}

# ---------------------------------------------------------------------------
# theme_expresso_dark — dark background for presentations
# ---------------------------------------------------------------------------

#' Dark expresso theme for presentations
#'
#' A dark-background variant useful for UMAP/tSNE scatter plots and slides.
#' Inherits the same sizing defaults as `theme_expresso()`.
#'
#' @inheritParams theme_expresso
#' @param bg_color Panel and plot background color. Default `"#1a1a2e"`.
#'
#' @return A `ggplot2::theme` object.
#' @export
#'
#' @examples
#' library(ggplot2)
#' ggplot(mtcars, aes(wt, mpg, colour = factor(cyl))) +
#'   geom_point() +
#'   theme_expresso_dark()
theme_expresso_dark <- function(text_size            = EXPRESSO_TEXT_SIZE,
                                 axis_text_size       = EXPRESSO_AXIS_TEXT_SIZE,
                                 legend_text_size     = EXPRESSO_LEGEND_TEXT_SIZE,
                                 line_size            = EXPRESSO_LINE_SIZE,
                                 show_axis            = TRUE,
                                 grid                 = c("none", "both", "x", "y"),
                                 legend_title         = FALSE,
                                 legend_position      = "right",
                                 legend_key_width     = 0.1,
                                 legend_key_height    = 0.2,
                                 legend_justification = c(0, 0.5),
                                 legend_key_spacing_x = 0.1,
                                 legend_key_spacing_y = 0.1,
                                 facet_label_face     = "plain",
                                 show_facet_label     = TRUE,
                                 plot_margin          = ggplot2::margin(0.05, 0.05, 0.05, 0.05, "line"),
                                 bg_color             = "#1a1a2e") {

  grid       <- match.arg(grid)
  grid_line  <- ggplot2::element_line(color = "grey40", linewidth = 0.05, linetype = 2)
  blank      <- ggplot2::element_blank()
  grid_x     <- if (grid %in% c("both", "x")) grid_line else blank
  grid_y     <- if (grid %in% c("both", "y")) grid_line else blank

  axis_line  <- if (show_axis) ggplot2::element_line(color = "grey60", linewidth = line_size) else ggplot2::element_blank()
  axis_ticks <- if (show_axis) ggplot2::element_line(color = "grey60", linewidth = line_size) else ggplot2::element_blank()
  axis_text  <- if (show_axis) ggplot2::element_text(size = axis_text_size, color = "grey80") else ggplot2::element_blank()
  axis_title <- if (show_axis) ggplot2::element_text(size = text_size,     color = "grey90") else ggplot2::element_blank()
  strip_bg   <- if (show_facet_label) ggplot2::element_rect(fill = "#2d2d44", colour = NA) else ggplot2::element_blank()
  strip_text <- if (show_facet_label) ggplot2::element_text(size = text_size, color = "grey90", face = facet_label_face) else ggplot2::element_text(size = 0, margin = ggplot2::margin(0, 0, 0, 0, "pt"))

  ggplot2::theme_bw() +
    ggplot2::theme(
      text = ggplot2::element_text(size = text_size, color = "grey90"),

      # Panel
      panel.background = ggplot2::element_rect(fill = bg_color, colour = NA),
      plot.background  = ggplot2::element_rect(fill = bg_color, colour = NA),
      panel.border       = ggplot2::element_blank(),
      panel.grid.minor   = ggplot2::element_blank(),
      panel.grid.major.x = grid_x,
      panel.grid.major.y = grid_y,

      # Axes
      axis.line  = axis_line,
      axis.ticks = axis_ticks,
      axis.text  = axis_text,
      axis.title = axis_title,

      # Legend
      legend.background     = ggplot2::element_blank(),
      legend.box.background = ggplot2::element_blank(),
      legend.box.margin     = ggplot2::margin(0, 0, 0, 0, "null"),
      legend.margin         = ggplot2::margin(0, 0, 0, 0, "null"),
      legend.key            = ggplot2::element_blank(),
      legend.title          = if (legend_title) ggplot2::element_text(size = legend_text_size, color = "grey80") else ggplot2::element_blank(),
      legend.position       = legend_position,
      legend.justification  = legend_justification,
      legend.key.width      = ggplot2::unit(legend_key_width,     "line"),
      legend.key.height     = ggplot2::unit(legend_key_height,    "line"),
      legend.text           = ggplot2::element_text(
                                size   = legend_text_size,
                                color  = "grey80",
                                margin = ggplot2::margin(0, 0, 0, 0.1, "line")),
      legend.key.spacing.x  = ggplot2::unit(legend_key_spacing_x, "line"),
      legend.key.spacing.y  = ggplot2::unit(legend_key_spacing_y, "line"),

      # Strips
      strip.background = strip_bg,
      strip.text       = strip_text,

      plot.title  = ggplot2::element_text(size = text_size, color = "white",
                                          face = "plain"),
      plot.margin = plot_margin
    )
}
