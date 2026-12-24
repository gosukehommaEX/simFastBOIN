test_that("the figure holds the decisions of Table 2 of Takeda et al. (2018)", {
  skip_if_not_installed("ggplot2")
  expect_true(have_package("ggplot2"))

  p <- plot(boin_et_decision_table(0.30, 0.60, n = c(3, 6)))
  expect_s3_class(p, "ggplot")
  expect_equal(nrow(p$data), 4^2 + 7^2)
  expect_equal(levels(p$data$panel), c("3 patients", "6 patients"))
  expect_equal(levels(p$data$decision), c("E", "S", "D", "E/S/D"))

  # Rows are DLTs and columns responses, as transcribed from the article.
  table_3 <- rbind(
    c("E", "E", "S", "S"),
    c("E/S/D", "E/S/D", "S", "S"),
    c("D", "D", "D", "D"),
    c("D", "D", "D", "D")
  )
  three <- p$data[p$data$panel == "3 patients", ]
  expect_identical(as.character(three$decision),
                   table_3[cbind(three$n_tox + 1, three$n_resp + 1)])
})

test_that("an asterisk marks the counts of an inadmissible dose", {
  skip_if_not_installed("ggplot2")

  p <- plot(boin_et_decision_table(0.30, 0.60, n = c(3, 12)))
  cells <- p$data
  at <- function(n, y, x) {
    cells$label[cells$n == n & cells$n_tox == y & cells$n_resp == x]
  }
  # Posterior probabilities computed apart from the package (Python): three
  # DLTs of 3 and no response in 12 exclude the dose.
  expect_identical(at(3, 3, 0), "D*")
  expect_identical(at(3, 2, 0), "D")
  expect_identical(at(12, 0, 0), "E*")
  expect_identical(at(12, 2, 0), "E/S/D*")
  expect_identical(at(12, 0, 1), "E")
  expect_match(p$labels$caption, "no longer admissible")

  # No count of a single patient excludes the dose.
  one <- plot(boin_et_decision_table(0.30, 0.60, n = 1))
  expect_false(any(grepl("*", one$data$label, fixed = TRUE)))
  expect_null(one$labels$caption)
})

test_that("n selects the panels", {
  skip_if_not_installed("ggplot2")

  tab <- boin_et_decision_table(0.30, 0.60)
  expect_equal(levels(plot(tab, n = c(9, 3))$data$panel),
               c("3 patients", "9 patients"))
  expect_error(plot(tab, n = 4), "not in the table")
  expect_error(plot(tab, n = 2.5), "whole numbers")
})

test_that("every decision has a legend key, also when absent", {
  skip_if_not_installed("ggplot2")

  p <- plot(boin_et_decision_table(0.30, 0.60, n = 1))
  expect_s3_class(p$layers[[1]]$geom, "GeomTile")
  expect_true(isTRUE(p$layers[[1]]$show.legend))
})

test_that("invalid arguments are rejected and the figure can be drawn", {
  skip_if_not_installed("ggplot2")

  tab <- boin_et_decision_table(0.30, 0.60, n = c(3, 6))
  mine <- c(E = "green", S = "blue", D = "orange", "E/S/D" = "gray")
  expect_s3_class(plot(tab, colors = mine), "ggplot")
  expect_error(plot(tab, colors = mine[1:3]), "named")
  expect_error(plot(tab, text_size = 0), "positive number")
  expect_error(plot(tab[, c("n", "decision")]), "boin_et_decision_table")

  built <- ggplot2::ggplot_build(plot(tab, text_size = 1.5))
  expect_s3_class(built, "ggplot_built")
  expect_equal(nrow(built$data[[1]]), nrow(tab))
})
