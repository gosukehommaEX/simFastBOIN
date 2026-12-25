test_that("the figure holds every cell of the table", {
  skip_if_not_installed("ggplot2")
  expect_true(have_package("ggplot2"))

  tab <- pop_decision_table(0.25, 15)
  p <- plot(tab)
  expect_s3_class(p, "ggplot")
  cells <- p$data
  expect_identical(nrow(cells), sum(!is.na(tab)))
  expect_identical(levels(cells$decision), c("EE", "E", "S", "D", "DE"))
  key <- cbind(match(as.character(cells$n_tox), rownames(tab)),
               match(as.character(cells$n_pts), colnames(tab)))
  expect_identical(as.character(cells$decision), unclass(tab)[key])
  expect_s3_class(ggplot2::ggplot_build(p), "ggplot_built")
})

test_that("invalid arguments are rejected", {
  skip_if_not_installed("ggplot2")
  tab <- pop_decision_table(0.25, 6)
  expect_error(plot(tab, colors = c(E = "red")), "named")
  expect_error(plot(tab, text_size = 0), "positive number")
})
