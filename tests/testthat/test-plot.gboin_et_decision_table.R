test_that("the bars meet at the limits and carry the total scores", {
  skip_if_not_installed("ggplot2")
  expect_true(have_package("ggplot2"))

  tab <- gboin_et_decision_table(target = 0.47 / 1.5, target_resp = 0.95 / 1.5,
                                 score = c(0, 0.5, 1, 1.5),
                                 score_resp = c(0, 1, 1.5), max_n = 12)
  p <- plot(tab, cohort_size = 3)
  expect_s3_class(p, "ggplot")
  bars <- p$data
  expect_equal(unique(bars$n), c(3, 6, 9, 12))
  label <- function(panel, region) {
    bars$label[grepl(panel, bars$panel) & bars$region == region]
  }
  # The regions of 0.5, 1 and 1 points on an axis of 18 points are too low for
  # a label.
  expect_equal(label("toxicity", "tox_low"),
               c("", "", "Low <= 1.5", "Low <= 2.5"))
  expect_equal(label("toxicity", "tox_high"),
               paste("High >=", c("2.0", "3.5", "5.5", "7.0")))
  expect_equal(label("toxicity", "excluded"),
               c("", "Excl. >= 6.0", "Excl. >= 8.0", "Excl. >= 10.0"))
  for (part in split(bars, list(bars$panel, bars$n), drop = TRUE)) {
    part <- part[order(part$ymin), ]
    expect_equal(part$ymin[1], 0)
    expect_equal(part$ymin[-1], part$ymax[-nrow(part)])
    expect_equal(max(part$ymax), 1.5 * part$n[1])
  }
  expect_s3_class(ggplot2::ggplot_build(p), "ggplot_built")
})

test_that("invalid arguments are rejected", {
  skip_if_not_installed("ggplot2")

  tab <- gboin_et_decision_table(target = 0.30, target_resp = 0.60,
                                 score = c(0, 1), score_resp = c(0, 1),
                                 max_n = 6)
  expect_error(plot(tab, cohort_size = 7), "multiple of")
  expect_error(plot(tab, colors = c(E = "red")), "named")
  expect_error(plot(tab, text_size = 0), "positive number")
  expect_error(plot(structure(data.frame(n = 1), class = class(tab))),
               "gboin_et_decision_table")
})
