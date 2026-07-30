#' Color palettes for transcriptome visualization
#'
#' @description
#' `expresso` ships with several curated color palettes optimized for
#' transcriptome data:
#'
#' - **categorical** / **discrete_50**: for cell types, conditions, or cluster labels
#' - **diverging_bwr2** / **diverging_bwr**: for fold-change, correlation,
#'   z-scores, or enrichment scores (blue-white-red). `diverging_bwr2` is the
#'   package default for diverging data; `diverging_bwr` is the lower-chroma
#'   ColorBrewer-derived alternative.
#' - **sequential_blue** / **sequential_red** / **ylgnbu**: for gene expression intensity
#'
#' @name expresso-colors
NULL

# ---------------------------------------------------------------------------
# Internal palette definitions
# ---------------------------------------------------------------------------

.PALETTES <- list(
  # 10-color categorical palette
  categorical = c(
    "#F8D626", "#214DC8", "#B0A4E3", "#8CC269", "#DC3023",
    "#FFA631", "#73DAFF", "#EEA2A4", "#1A5E1F", "grey67"
  ),

  # 50-color discrete palette — colors are ordered from most to least distinct,
  # so plots using n < 50 always get the most distinguishable subset.
  discrete_50 = c(
    # ── First 10: maximally distinct anchors ──────────────────────────────────
    "#E41A1C",  # vivid red
    "#377EB8",  # royal blue
    "#4DAF4A",  # vivid green
    "#FF7F00",  # orange
    "#984EA3",  # purple
    "#A65628",  # brown
    "#F781BF",  # hot pink
    "#FFFF33",  # yellow
    "#999999",  # medium grey
    "#1B9E77",  # teal-green
    # ── Next 10: strong secondary colors ─────────────────────────────────────
    "#D95F02",  # burnt orange
    "#7570B3",  # blue-purple
    "#E7298A",  # deep pink
    "#66A61E",  # olive green
    "#E6AB02",  # amber
    "#A6761D",  # dark brown
    "#666666",  # dark grey
    "#08519C",  # dark blue
    "#006D2C",  # dark green
    "#00CED1",  # turquoise
    # ── Mid-tier: Paired palette ─────────────────────────────────────────────
    "#FB9A99",  # pale red
    "#A6CEE3",  # pale blue
    "#B2DF8A",  # pale green
    "#FDBF6F",  # pale orange
    "#CAB2D6",  # pale purple
    "#FFFF99",  # pale yellow
    "#B15928",  # dark amber-brown
    "#6A3D9A",  # dark purple
    "#33A02C",  # forest green
    "#1F78B4",  # steel blue
    # ── Pastels: Set3 palette ─────────────────────────────────────────────────
    "#8DD3C7",  # seafoam
    "#BEBADA",  # lavender
    "#FB8072",  # salmon
    "#80B1D3",  # cornflower
    "#EC7014",  # deep amber
    "#B3DE69",  # lime
    "#FCCDE5",  # blush
    "#BC80BD",  # mauve
    "#CCEBC5",  # pale mint
    "#FFED6F",  # pale lemon
    # ── Additional distinct hues ──────────────────────────────────────────────
    "#FC4E2A",  # orange-red
    "#74C476",  # medium green
    "#9ECAE1",  # sky blue
    "#9E0142",  # dark magenta-red
    "#C994C7",  # medium mauve
    "#41B6C4",  # cyan
    "#FED976",  # soft yellow
    "#BDD7E7",  # pale steel blue
    "#D9D9D9",  # silver
    "#A50026"   # dark crimson
  ),

  # White-to-darkblue sequential
  sequential_blue = c(
    "#F7FBFF", "#DEEBF7", "#C6DBEF", "#9ECAE1",
    "#6BAED6", "#4292C6", "#2171B5", "#08519C", "#404b5c"
  ),

  # White-to-darkred sequential
  sequential_red = c(
    "#FFF5F0", "#FEE0D2", "#FCBBA1", "#FC9272",
    "#FB6A4A", "#EF3B2C", "#CB181D", "#A50F15", "#67000D"
  ),

  # Yellow-green-blue (YlGnBu)
  ylgnbu = c(
    "#FFFFD9", "#EDF8B1", "#C7E9B4", "#7FCDBB",
    "#41B6C4", "#1D91C0", "#225EA8", "#253494", "#081D58"
  ),

  # Blue-white-red diverging palette (ColorBrewer RdBu family).
  # Blue (negative) — white (zero) — red (positive); 13 colors.
  diverging_bwr = c(
    "#08306B", "#08519C", "#2171B5", "#4292C6", "#6BAED6", "#C6DBEF",
    "#FFFFFF",
    "#FCBBA1", "#FC9272", "#FB6A4A", "#EF3B2C", "#CB181D", "#67000D"
  ),

  # Blue-white-red diverging palette (dichromat "DarkRedtoBlue.12" family), with
  # white spliced in at the midpoint. Higher-chroma and colour-blind safer than
  # diverging_bwr; 13 colors.
  diverging_bwr2 = c(
    "#2A0BD9", "#264EFF", "#40A1FF", "#73DAFF", "#ABF8FF", "#E0FFFF",
    "#FFFFFF",
    "#FFFFBF", "#FFE099", "#FFAD73", "#F76E5E", "#D92632", "#A60021"
  )
)

# ---------------------------------------------------------------------------
# Exported functions
# ---------------------------------------------------------------------------

#' Retrieve an expresso color palette
#'
#' Returns a character vector of hex color codes for the requested palette.
#'
#' @param palette Name of the palette. One of `"categorical"`, `"discrete_50"`,
#'   `"diverging_bwr2"`, `"diverging_bwr"`, `"sequential_blue"`,
#'   `"sequential_red"`, `"ylgnbu"`. Default `"categorical"`.
#'
#'   `"discrete_50"` is a 50-color palette ordered from most to least distinct,
#'   so plots using `n < 50` always receive the most distinguishable subset.
#'
#'   `"diverging_bwr2"` and `"diverging_bwr"` are 13-color blue-white-red
#'   palettes (blue = negative, white = zero, red = positive), suitable for
#'   z-scores and enrichment scores. `"diverging_bwr2"` is the higher-chroma
#'   dichromat-derived palette used by default across the package;
#'   `"diverging_bwr"` is the softer ColorBrewer-derived alternative. The
#'   abbreviation `"diverging"` resolves to `"diverging_bwr2"`.
#' @param n Number of colors to return. Default `NULL` returns the full palette.
#'   Continuous palettes (`"diverging_bwr2"`, `"diverging_bwr"`,
#'   `"sequential_blue"`, `"sequential_red"`, `"ylgnbu"`) are always interpolated
#'   across the whole palette, so the gradient (and, for the diverging palettes,
#'   their symmetry) is preserved for any `n`. Categorical palettes (`"categorical"`,
#'   `"discrete_50"`) return the leading `n` colors when `n` is below the
#'   palette length (they are ordered most- to least-distinct), and are
#'   interpolated only when `n` exceeds it.
#' @param reverse Logical; reverse the palette order. Default `FALSE`.
#'
#' @return A character vector of `n` hex color codes.
#' @export
#'
#' @examples
#' expresso_colors("categorical", n = 8)
#' expresso_colors("discrete_50", n = 20)
#' expresso_colors("diverging_bwr2", n = 13)
expresso_colors <- function(palette = c("categorical", "discrete_50",
                                         "diverging_bwr2", "diverging_bwr",
                                         "sequential_blue", "sequential_red",
                                         "ylgnbu"),
                             n = NULL,
                             reverse = FALSE) {
  # Before diverging_bwr2 existed, match.arg() resolved the abbreviation
  # "diverging" to diverging_bwr. Two diverging palettes make that prefix
  # ambiguous, so point it at the current default instead of erroring on code
  # that predates the second palette. The exact name still wins.
  if (is.character(palette) && length(palette) == 1L &&
      startsWith(palette, "diverging") && !identical(palette, "diverging_bwr") &&
      startsWith("diverging_bwr", palette))
    palette <- "diverging_bwr2"

  palette <- match.arg(palette)

  pal <- .PALETTES[[palette]]

  if (is.null(n)) {
    n <- length(pal)
  }

  # Continuous palettes are gradients and must be interpolated across the whole
  # palette (e.g. diverging_bwr keeps its symmetric dark-blue..white..dark-red
  # range). Categorical palettes are ordered most->least distinct, so a smaller
  # n takes the leading (most distinguishable) subset.
  continuous <- palette %in% c("diverging_bwr", "diverging_bwr2",
                               "sequential_blue", "sequential_red", "ylgnbu")

  if (n == length(pal)) {
    # use the palette as-is
  } else if (continuous || n > length(pal)) {
    pal <- grDevices::colorRampPalette(pal)(n)
  } else {
    pal <- pal[seq_len(n)]
  }

  if (reverse) pal <- rev(pal)
  pal
}

#' Discrete color scale using expresso categorical palette
#'
#' A `ggplot2` color scale for discrete variables (cell types, conditions,
#' cluster labels).
#'
#' @param palette Palette name passed to [expresso_colors()].
#'   Default `"categorical"`.
#' @param reverse Logical; reverse the palette. Default `FALSE`.
#' @param ... Additional arguments passed to [ggplot2::discrete_scale()].
#'
#' @return A `ggplot2` scale object.
#' @export
#'
#' @examples
#' library(ggplot2)
#' ggplot(mtcars, aes(wt, mpg, colour = factor(cyl))) +
#'   geom_point() +
#'   scale_color_expresso()
scale_color_expresso <- function(palette = "categorical", reverse = FALSE, ...) {
  ggplot2::discrete_scale(
    aesthetics = "colour",
    palette    = function(n) expresso_colors(palette, n = n, reverse = reverse),
    ...
  )
}

#' @rdname scale_color_expresso
#' @export
scale_colour_expresso <- scale_color_expresso

#' Discrete fill scale using expresso categorical palette
#'
#' @inheritParams scale_color_expresso
#' @return A `ggplot2` scale object.
#' @export
#'
#' @examples
#' library(ggplot2)
#' ggplot(mtcars, aes(factor(cyl), fill = factor(cyl))) +
#'   geom_bar() +
#'   scale_fill_expresso()
scale_fill_expresso <- function(palette = "categorical", reverse = FALSE, ...) {
  ggplot2::discrete_scale(
    aesthetics = "fill",
    palette    = function(n) expresso_colors(palette, n = n, reverse = reverse),
    ...
  )
}

#' Continuous color scale for expression data
#'
#' A continuous `ggplot2` color scale using an expresso palette. Suitable for
#' gene expression intensity on embeddings or heatmaps.
#'
#' @param palette Palette name. Default `"sequential_blue"`. Use
#'   `"diverging_bwr2"` for fold-change data centered at zero.
#' @param reverse Logical; reverse the palette. Default `FALSE`.
#' @param ... Additional arguments passed to [ggplot2::scale_color_gradientn()].
#'
#' @return A `ggplot2` scale object.
#' @export
#'
#' @examples
#' library(ggplot2)
#' ggplot(mtcars, aes(wt, mpg, colour = mpg)) +
#'   geom_point() +
#'   scale_color_expression()
scale_color_expression <- function(palette = "sequential_blue", reverse = FALSE, ...) {
  pal <- expresso_colors(palette, n = 256, reverse = reverse)
  ggplot2::scale_color_gradientn(
    colours = pal,
    labels  = scales::label_number(accuracy = NULL),
    ...
  )
}

#' @rdname scale_color_expression
#' @export
scale_colour_expression <- scale_color_expression

#' @rdname scale_color_expression
#' @export
scale_fill_expression <- function(palette = "sequential_blue", reverse = FALSE, ...) {
  pal <- expresso_colors(palette, n = 256, reverse = reverse)
  ggplot2::scale_fill_gradientn(colours = pal, ...)
}
