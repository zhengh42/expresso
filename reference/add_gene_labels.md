# Add gene labels to the top N significant points on a plot

Annotates the most significant features (e.g., genes) on a scatter plot
using `ggrepel` if available, falling back to
[`ggplot2::geom_text()`](https://ggplot2.tidyverse.org/reference/geom_text.html).

## Usage

``` r
add_gene_labels(
  p,
  data,
  label_col,
  x_col = "log2FoldChange",
  y_col = "neg_log10_padj",
  n = 10,
  size = 3,
  color = "grey20",
  fontface = "italic"
)
```

## Arguments

- p:

  A `ggplot2` plot object.

- data:

  A data frame with at least the columns mapped to `x`, `y`, and a label
  column.

- label_col:

  Column name (string) containing gene/feature labels.

- x_col:

  Column name mapped to the x aesthetic. Default `"log2FoldChange"`.

- y_col:

  Column name mapped to the y aesthetic. Default `"neg_log10_padj"`.

- n:

  Top N features to label, ranked by `|x|` then `y`. Default `10`.

- size:

  Text size. Default `3`.

- color:

  Text color. Default `"grey20"`.

- fontface:

  Font face for the labels. Default `"italic"` (the usual convention for
  gene symbols).

## Value

The input `ggplot2` plot with labels added.

## Examples

``` r
if (FALSE) { # \dontrun{
p <- plot_volcano(de_results)
p <- add_gene_labels(p, de_results, label_col = "gene")
} # }
```
