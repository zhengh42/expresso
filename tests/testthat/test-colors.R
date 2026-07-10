# Tests for R/colors.R

test_that("expresso_colors() returns the requested number of hex colors", {
  cols <- expresso_colors("categorical", n = 5)
  expect_length(cols, 5)
  expect_true(all(grepl("^#|^grey", cols)))
})

test_that("expresso_colors() interpolates when n exceeds palette length", {
  # categorical has 10 colors; asking for 30 must interpolate
  expect_length(expresso_colors("categorical", n = 30), 30)
})

test_that("expresso_colors() honors reverse", {
  fwd <- expresso_colors("sequential_blue", n = 4)
  rev_cols <- expresso_colors("sequential_blue", n = 4, reverse = TRUE)
  expect_equal(rev_cols, rev(fwd))
})

test_that("expresso_colors() default n returns the full palette", {
  expect_length(expresso_colors("discrete_50"), 50)
})

test_that("expresso_colors() errors on unknown palette", {
  expect_error(expresso_colors("nope"), "arg")
})

test_that("expresso_colors() diverging_bwr is centered on white", {
  cols <- expresso_colors("diverging_bwr", n = 13)
  expect_length(cols, 13)
  expect_equal(toupper(cols[7]), "#FFFFFF")
})

test_that("expresso_colors() interpolates continuous palettes without head-slicing", {
  full   <- expresso_colors("diverging_bwr")            # full 13-color palette
  twelve <- expresso_colors("diverging_bwr", n = 12)
  expect_length(twelve, 12)
  # Endpoints preserved: keeps BOTH the dark-blue and dark-red extremes
  # (head-slicing would have dropped the final dark-red color).
  expect_equal(twelve[1],  full[1])
  expect_equal(twelve[12], full[length(full)])
})

test_that("expresso_colors() categorical still head-slices to leading colors", {
  full <- expresso_colors("categorical")
  expect_equal(expresso_colors("categorical", n = 4), full[1:4])
})

test_that("scale_color_expresso() builds a ggplot2 scale without warnings", {
  expect_no_warning(sc <- scale_color_expresso())
  expect_s3_class(sc, "Scale")
})

test_that("scale_fill_expresso() builds a ggplot2 scale without warnings", {
  expect_no_warning(sc <- scale_fill_expresso())
  expect_s3_class(sc, "Scale")
})

test_that("scale_*_expression() build continuous gradient scales", {
  expect_s3_class(scale_color_expression(), "Scale")
  expect_s3_class(scale_fill_expression(), "Scale")
})

test_that("colour aliases mirror color spellings", {
  expect_identical(scale_colour_expresso, scale_color_expresso)
  expect_identical(scale_colour_expression, scale_color_expression)
})
