test_that("the averages are drawn with their intervals", {
  skip_if_not_installed("ggplot2")
  expect_true(have_package("ggplot2"))
  x <- random_small()
  g <- plot(x)
  expect_s3_class(g, "ggplot")
  expect_s3_class(ggplot2::ggplot_build(g), "ggplot_built")
  # Four positions of the MTD in four panels, and one line per panel
  expect_identical(nrow(g$data), 16L)
  expect_identical(nrow(ggplot2::layer_data(g, 1L)), 4L)
  row <- g$data[g$data$scenario == "MTD at dose 2" &
                  g$data$metric == "Correct selection (%)", ]
  expect_equal(row$value, x$oc$pct_correct[3])
  expect_equal(row$upper - row$lower,
               2 * stats::qnorm(0.975) * x$se$pct_correct[3])
  expect_match(g$labels$caption, "all 200 scenarios")

  # One group: the average itself is drawn.
  one <- sim_random_scenarios(sim_boin,
                              random_tox_scenarios(20, 4, 0.30, mtd = 2),
                              target = 0.30, n_cohort = 6, cohort_size = 3)
  g <- plot(one, metrics = "total_n_pts")
  expect_identical(as.character(g$data$scenario), "All scenarios")

  expect_error(plot(x, metrics = "x"), "must name columns")
  expect_error(plot(x, text_size = 0), "positive number")
})
