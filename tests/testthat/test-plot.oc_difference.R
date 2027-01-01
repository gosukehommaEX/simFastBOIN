test_that("the differences are drawn with their intervals", {
  skip_if_not_installed("ggplot2")
  expect_true(have_package("ggplot2"))
  scen <- list(A = c(0.10, 0.25, 0.40, 0.55), B = c(0.05, 0.10, 0.20, 0.30))
  truth <- oc_scenarios(scen, target = 0.30)
  run <- function(f, seed = 1) {
    f(0.30, scen, 8, 3, n_trials = 60, seed = seed, keep_trials = TRUE,
      paired = TRUE)
  }
  boin <- run(sim_boin_multi)
  d <- oc_difference(BOIN = boin, PoP = run(sim_pop_multi), truth = truth)
  g <- plot(d)
  expect_s3_class(g, "ggplot")
  expect_identical(nrow(g$data), 4L)
  # The first scenario is at the top.
  expect_identical(levels(g$data$scenario), c("B", "A"))
  expect_identical(levels(g$data$metric),
                   c("Correct selection (%)", "Overdose selected (%)"))
  # The first design of a scenario is above the others.
  three <- oc_difference(BOIN = boin, PoP = run(sim_pop_multi),
                         Strict = run(function(...) {
                           sim_boin_multi(..., extrasafe = TRUE)
                         }), truth = truth)
  points <- ggplot2::layer_data(plot(three), 4L)
  points <- points[points$PANEL == 1, ]
  first <- three[three$metric == "pct_correct" & three$scenario == "A", ]
  expect_equal(points$x[order(-points$y)][1:2], first$difference)
  expect_identical(as.character(first$design), c("PoP", "Strict"))
  # The pale interval has the standard error of independent trials.
  row <- d[d$scenario == "A" & d$metric == "pct_correct", ]
  drawn <- g$data[g$data$scenario == "A", ][1, ]
  expect_equal(drawn$xmax - drawn$xmin,
               2 * stats::qnorm(0.975) * row$se_independent)
  expect_length(g$layers, 4L)
  expect_match(g$labels$caption, "Pale: the interval of as many independent")
  expect_s3_class(ggplot2::ggplot_build(g), "ggplot_built")

  # Independent trials have no second interval.
  d <- oc_difference(BOIN = boin, PoP = run(sim_pop_multi, 2), truth = truth)
  expect_length(plot(d, metrics = "total_n_pts")$layers, 3L)
  expect_null(plot(d, metrics = "total_n_pts")$labels$caption)

  expect_error(plot(d, metrics = "duration"), "no difference to draw")
  expect_error(plot(d, metrics = "x"), "must name columns")
  expect_error(plot(d, text_size = -1), "positive number")
  expect_error(plot.oc_difference(data.frame(a = 1)), "oc_difference")
})

test_that("differences over random scenarios are drawn", {
  skip_if_not_installed("ggplot2")
  expect_true(have_package("ggplot2"))
  d <- oc_difference(BOIN = random_small(paired = TRUE),
                     PoP = random_small(sim_pop, paired = TRUE))
  g <- plot(d)
  expect_identical(levels(g$data$scenario)[5], "All scenarios")
  expect_match(g$labels$caption, "simulated over different scenarios")
  expect_s3_class(ggplot2::ggplot_build(g), "ggplot_built")
})
