test_that("the regions are those of the decision table", {
  skip_if_not_installed("ggplot2")
  expect_true(have_package("ggplot2"))

  bd <- boin_et_boundary(target = 0.30, target_resp = 0.60)
  p <- plot(bd)
  expect_s3_class(p, "ggplot")
  expect_equal(as.character(p$data$region), c("E", "S", "D", "E/S/D"))

  # 0.14, 0.35 and 0.48 are the boundaries of Takeda et al. (2018).
  expect_equal(p$data$ymax, c(0.14, 0.35, 1, 0.35))
  expect_equal(p$data$ymin, c(0, 0, 0.35, 0.14))
  expect_equal(p$data$xmin, c(0, 0.48, 0, 0))
  expect_equal(p$data$xmax, c(0.48, 1, 1, 0.48))
  area <- (p$data$xmax - p$data$xmin) * (p$data$ymax - p$data$ymin)
  expect_equal(sum(area), 1)

  # The counts of the table fall in the region of their decision.
  tab <- boin_et_decision_table(0.30, 0.60, n = 7)
  for (k in 1:4) {
    r <- p$data[k, ]
    part <- tab[tab$decision == r$region, ]
    expect_gt(nrow(part), 0)
    expect_true(all(part$n_resp / 7 >= r$xmin & part$n_resp / 7 <= r$xmax))
    expect_true(all(part$n_tox / 7 >= r$ymin & part$n_tox / 7 <= r$ymax))
  }
})

test_that("the results of the designs with these boundaries can be drawn", {
  skip_if_not_installed("ggplot2")

  p_grade <- cbind(c(0.8, 0.1, 0.05, 0.05), c(0.5, 0.2, 0.2, 0.1))
  sim <- gboin_et_simulate(0.47 / 1.5, 0.95 / 1.5, p_grade = p_grade,
                           p_resp_grade = p_grade[4:1, ],
                           score = c(0, 0.5, 1, 1.5),
                           score_resp = c(0, 0.5, 1, 1.5), n_cohort = 2,
                           cohort_size = 3, n_trials = 2, seed = 1)
  expect_equal(plot(sim$boundary)$data$ymax[1], sim$boundary$lambda1)
})

test_that("invalid arguments are rejected and the figure can be drawn", {
  skip_if_not_installed("ggplot2")

  bd <- boin_et_boundary(target = 0.30, target_resp = 0.60)
  expect_error(plot(bd, colors = c(E = "red")), "named")
  expect_error(plot(bd, text_size = -1), "positive number")
  expect_error(plot(bd, digits = -1), "digits")
  expect_s3_class(ggplot2::ggplot_build(plot(bd, digits = 3)), "ggplot_built")
})
