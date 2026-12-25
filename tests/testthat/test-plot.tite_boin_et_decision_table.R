test_that("the bars show the effective numbers of patients", {
  skip_if_not_installed("ggplot2")
  expect_true(have_package("ggplot2"))

  tab <- tite_boin_et_decision_table(target = 0.30, target_resp = 0.60,
                                     max_n = 12)
  p <- plot(tab)
  expect_s3_class(p, "ggplot")
  bars <- p$data
  one <- bars[grepl("Toxicity", bars$panel) & bars$n == 1, ]
  one <- one[order(one$ymin), ]
  expect_equal(as.character(one$region), c("tox_high", "tox_middle", "tox_low"))
  # One DLT: high up to 1 / 0.35 and low from 1 / 0.14.
  expect_equal(one$ymax, c(1 / 0.35, 1 / 0.14, 12))
  expect_equal(one$ymin, c(1, 1 / 0.35, 1 / 0.14))
  expect_s3_class(ggplot2::ggplot_build(p), "ggplot_built")
})

test_that("invalid arguments are rejected", {
  skip_if_not_installed("ggplot2")

  tab <- tite_boin_et_decision_table(target = 0.30, target_resp = 0.60,
                                     max_n = 6)
  expect_error(plot(tab, colors = c(E = "red")), "named")
  expect_error(plot(tab, text_size = -1), "positive number")
})
