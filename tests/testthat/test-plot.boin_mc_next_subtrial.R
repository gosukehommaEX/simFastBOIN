mono_result <- function(tox = c(0, 0, 1, 3)) {
  boin_mc_next_subtrial(
    n_pts = cbind(c(3, 6, 12, 9), 0, 0), n_tox = cbind(tox, 0, 0),
    n_resp = cbind(c(0, 1, 6, 4), 0, 0), target = 0.30, target_resp = 0.25
  )
}

test_that("plot.boin_mc_next_subtrial draws one cell per combination", {
  skip_if_not_installed("ggplot2")
  expect_true(have_package("ggplot2"))

  p <- plot(mono_result())
  expect_s3_class(p, "ggplot")
  cells <- p$data
  expect_equal(nrow(cells), 12L)
  expect_equal(levels(cells$status),
               c("Start", "Next", "Treated", "Not treated"))
  at <- function(a, b) cells$dose_a == a & cells$dose_b == b
  expect_identical(as.character(cells$status[at(3, 1)]), "Start")
  expect_identical(as.character(cells$status[at(4, 2)]), "Next")
  expect_identical(as.character(cells$status[at(2, 0)]), "Treated")
  expect_identical(as.character(cells$status[at(1, 1)]), "Not treated")
  expect_identical(cells$label[at(3, 0)], "1 DLT\n6 resp.\nn = 12")
  expect_identical(cells$label[at(3, 2)], "2")
  # Every status has a legend key, also when absent from the figure.
  expect_true(isTRUE(p$layers[[1]]$show.legend))
})

test_that("the end of the trial is drawn and the colors can be changed", {
  skip_if_not_installed("ggplot2")

  end <- plot(mono_result(tox = c(3, 6, 12, 9)))
  expect_false(any(end$data$status %in% c("Start", "Next")))
  expect_null(end$labels$caption)
  mine <- c(Start = "black", Next = "grey50", Treated = "grey90",
            "Not treated" = "white")
  expect_s3_class(plot(mono_result(), colors = mine), "ggplot")
  expect_error(plot(mono_result(), colors = mine[1:3]), "named")
  expect_error(plot(mono_result(), text_size = 0), "positive number")
})

test_that("the figure can be rendered without error", {
  skip_if_not_installed("ggplot2")
  built <- ggplot2::ggplot_build(plot(mono_result(), text_size = 1.5))
  expect_equal(nrow(built$data[[1]]), 12L)
})
