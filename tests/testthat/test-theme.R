test_that("theme_expresso() returns a ggplot2 theme", {
  t <- theme_expresso()
  expect_s3_class(t, "theme")
})

test_that("theme_expresso() grid argument works", {
  expect_no_error(theme_expresso(grid = "x"))
  expect_no_error(theme_expresso(grid = "y"))
  expect_no_error(theme_expresso(grid = "none"))
  expect_no_error(theme_expresso(grid = "both"))
})

test_that("theme_expresso_dark() returns a ggplot2 theme", {
  t <- theme_expresso_dark()
  expect_s3_class(t, "theme")
})

test_that("expresso_colors() returns correct number of colors", {
  expect_length(expresso_colors("categorical", n = 5), 5)
  expect_length(expresso_colors("diverging",   n = 9), 9)
})

test_that("plot_volcano() works with minimal data frame", {
  set.seed(1)
  de <- data.frame(log2FoldChange = rnorm(100), padj = runif(100))
  p  <- plot_volcano(de)
  expect_s3_class(p, "ggplot")
})

test_that("plot_volcano() errors on missing columns", {
  expect_error(plot_volcano(data.frame(x = 1)), "log2FoldChange")
})

test_that("plot_ma() works with minimal data frame", {
  set.seed(2)
  de <- data.frame(baseMean = abs(rnorm(50, 500, 200)),
                   log2FoldChange = rnorm(50),
                   padj = runif(50))
  p  <- plot_ma(de)
  expect_s3_class(p, "ggplot")
})

test_that("plot_pca() works with a numeric matrix", {
  set.seed(3)
  mat <- matrix(rpois(200 * 20, 100), nrow = 200)
  colnames(mat) <- paste0("S", seq_len(20))
  p   <- plot_pca(mat)
  expect_s3_class(p, "ggplot")
})

test_that("scale_color_expresso() is a ggplot2 scale", {
  s <- scale_color_expresso()
  expect_s3_class(s, "Scale")
})

test_that("scale_fill_expresso() is a ggplot2 scale", {
  s <- scale_fill_expresso()
  expect_s3_class(s, "Scale")
})
