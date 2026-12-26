iboin_figure_boundary <- function(max_n = 30) {
  iboin_boundary(target = 0.30, skeleton = c(0.10, 0.19, 0.30, 0.42, 0.54),
                 prior_ess = 3, max_n = max_n)
}

test_that("the figure holds Table 1 of Zhou et al. (2021)", {
  skip_if_not_installed("ggplot2")
  expect_true(have_package("ggplot2"))

  p <- plot(iboin_figure_boundary(), cohort_size = 3)
  expect_s3_class(p, "ggplot")
  cells <- p$data
  expect_equal(levels(cells$decision), c("E", "S", "D", "DE"))
  expect_equal(levels(cells$n_pts), as.character(seq(3, 30, by = 3)))
  expect_equal(levels(cells$panel)[1], "Dose 1 (prior DLT rate 0.10)")

  # The largest number of DLTs that escalates and the smallest that
  # de-escalates at the lowest and the highest dose, from the article.
  largest <- function(j) {
    e <- cells[cells$dose == j & cells$decision == "E", ]
    unname(vapply(split(e$n_tox, e$n), max, numeric(1)))
  }
  smallest <- function(j) {
    d <- cells[cells$dose == j & cells$decision %in% c("D", "DE"), ]
    unname(vapply(split(d$n_tox, d$n), min, numeric(1)))
  }
  expect_equal(largest(1), c(1, 1, 2, 3, 4, 4, 5, 6, 6, 7))
  expect_equal(largest(5), c(0, 0, 1, 2, 2, 3, 4, 5, 5, 6))
  expect_equal(smallest(1), c(2, 3, 4, 5, 7, 8, 9, 10, 11, 12))
  expect_equal(smallest(5), c(1, 2, 3, 4, 5, 6, 7, 8, 10, 11))
})

test_that("without prior information the cells are those of BOIN", {
  skip_if_not_installed("ggplot2")

  bd <- iboin_boundary(0.30, c(0.10, 0.30), 0, 9)
  cells <- plot(bd)$data
  ref <- boin_decision_table(0.30, 9)
  expect_identical(as.character(cells$decision),
                   unclass(ref)[cbind(cells$n_tox + 1, cells$n)])
})

test_that("the rows that only repeat the elimination are left out", {
  skip_if_not_installed("ggplot2")

  bd <- iboin_figure_boundary()
  p <- plot(bd, cohort_size = 3)
  expect_equal(max(p$data$n_tox), max(bd$b_elim, na.rm = TRUE))
  expect_match(p$labels$caption, "More than 14 DLTs also give DE.",
               fixed = TRUE)

  # Two patients cannot eliminate a dose, and nothing is left out.
  p <- plot(iboin_figure_boundary(2))
  expect_equal(max(p$data$n_tox), 2)
  expect_null(p$labels$caption)
})

test_that("dose and cohort_size select the panels and the columns", {
  skip_if_not_installed("ggplot2")

  bd <- iboin_figure_boundary(12)
  p <- plot(bd, dose = c(5, 1), cohort_size = 6)
  expect_equal(unique(p$data$dose), c(1L, 5L))
  expect_equal(levels(p$data$n_pts), c("6", "12"))
  expect_error(plot(bd, dose = 6), "not in the table")
  expect_error(plot(bd, cohort_size = 13), "multiple of")
  expect_error(plot(bd, cohort_size = 0), "at least 1")
})

test_that("invalid arguments are rejected and the figure can be drawn", {
  skip_if_not_installed("ggplot2")

  bd <- iboin_figure_boundary(6)
  expect_error(plot(bd, colors = c(E = "red")), "named")
  expect_error(plot(bd, text_size = 0), "positive number")
  p <- plot(bd)
  expect_true(isTRUE(p$layers[[1]]$show.legend))
  expect_s3_class(ggplot2::ggplot_build(p), "ggplot_built")
})

test_that("the labels of the numbers of patients are thinned out", {
  skip_if_not_installed("ggplot2")

  shown <- function(...) {
    p <- plot(iboin_figure_boundary(), ...)
    as.integer(p$scales$get_scales("x")$breaks)
  }
  # Five panels stand in three columns: 30 labels for 3 panels do not fit.
  expect_lt(length(shown()), 30L)
  expect_equal(shown(cohort_size = 3), seq(3, 30, by = 3))
  expect_lt(length(shown(text_size = 2)), length(shown()))
  # The labels kept are equally spaced.
  expect_length(unique(diff(shown())), 1L)
})
