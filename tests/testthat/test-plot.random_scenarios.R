test_that("the scenarios are drawn by the level of the correct dose", {
  skip_if_not_installed("ggplot2")
  expect_true(have_package("ggplot2"))
  g <- plot(random_tox_scenarios(200, 4, 0.30), n_curves = 10)
  expect_s3_class(g, "ggplot")
  expect_s3_class(ggplot2::ggplot_build(g), "ggplot_built")
  # Ten curves of four doses in each of the four panels
  expect_identical(nrow(g$data), 160L)
  expect_identical(unique(g$data$panel), paste("MTD at dose", 1:4))
  expect_identical(nrow(ggplot2::layer_data(g, 2L)), 16L)

  x <- random_tox_resp_scenarios(20, 4, 0.30, 0.25, obd = c(1, 3))
  g <- plot(x)
  expect_identical(nrow(g$data), 160L)
  expect_identical(unique(g$data$panel), c("OBD at dose 1", "OBD at dose 3"))
  expect_s3_class(ggplot2::ggplot_build(g), "ggplot_built")
  average <- ggplot2::layer_data(g, 2L)
  expect_equal(average$y[average$PANEL == 2 & average$x == 4 &
                           average$group == min(average$group)],
               mean(x$p_true[x$obd == 3, 4]))

  expect_error(plot(x, n_curves = 0), "n_curves")
  expect_error(plot(x, text_size = "a"), "positive number")
})
