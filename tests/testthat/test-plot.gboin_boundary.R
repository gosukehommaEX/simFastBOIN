test_that("the bars meet at the limits and carry the boundaries", {
  skip_if_not_installed("ggplot2")
  expect_true(have_package("ggplot2"))

  bd <- gboin_boundary(0.47 / 1.5, c(0, 0.5, 1, 1.5), 12)
  p <- plot(bd, cohort_size = 3)
  expect_s3_class(p, "ggplot")
  bars <- p$data
  expect_equal(levels(bars$region), c("E", "S", "D", "DE"))
  expect_equal(unique(bars$n), c(3, 6, 9, 12))

  # Boundaries computed apart from the package, see test-gboin_boundary.R
  label <- function(region) bars$label[bars$region == region]
  expect_equal(label("E"), paste("E", c("<=1", "<=2", "<=3", "<=4")))
  expect_equal(label("D"), paste("D", c(">=2.0", ">=3.5", ">=5.5", ">=7.0")))
  expect_equal(label("DE"),
               paste("DE", c(">=3.5", ">=6.0", ">=8.0", ">=10.0")))

  for (n in c(3, 6, 9, 12)) {
    part <- bars[bars$n == n, ]
    part <- part[order(part$ymin), ]
    expect_equal(as.character(part$region), c("E", "S", "D", "DE"))
    expect_equal(part$ymin[-1], part$ymax[-4])
    expect_equal(part$ymin[1], 0)
  }
})

test_that("the bars end above the largest elimination boundary", {
  skip_if_not_installed("ggplot2")

  bd <- gboin_boundary(0.47 / 1.5, c(0, 0.5, 1, 1.5), 12)
  p <- plot(bd)
  expect_gt(max(p$data$ymax), max(bd$b_elim, na.rm = TRUE))
  expect_lt(max(p$data$ymax), 12 * 1.5)
  expect_match(p$labels$caption, "also gives DE")

  # Two patients cannot eliminate a dose, and the bars are complete.
  p <- plot(gboin_boundary(0.47 / 1.5, c(0, 0.5, 1, 1.5), 2))
  expect_equal(max(p$data$ymax), 3)
  expect_false(any(p$data$region == "DE"))
  expect_null(p$labels$caption)
})

test_that("invalid arguments are rejected and the figure can be drawn", {
  skip_if_not_installed("ggplot2")

  bd <- gboin_boundary(0.30, c(0, 1), 6)
  expect_error(plot(bd, cohort_size = 7), "multiple of")
  expect_error(plot(bd, colors = c(E = "red")), "named")
  expect_error(plot(bd, text_size = 0), "positive number")
  expect_s3_class(ggplot2::ggplot_build(plot(bd)), "ggplot_built")
})
