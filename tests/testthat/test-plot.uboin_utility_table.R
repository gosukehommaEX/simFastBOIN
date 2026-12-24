test_that("the figure holds Table S4 of Zhou et al. (2019)", {
  skip_if_not_installed("ggplot2")
  expect_true(have_package("ggplot2"))

  tab <- uboin_utility_table(3, tox_upper = 0.30, resp_lower = 0.20,
                             utility = c(0, 15, 25, 100),
                             prior_resp = c(0.05, 0.05))
  p <- plot(tab, digits = 2)
  expect_s3_class(p, "ggplot")
  expect_equal(nrow(p$data), choose(3 + 3, 3))
  expect_equal(levels(p$data$panel), paste(0:3, "with both"))

  published <- zhou2019_table_s4()
  both <- published$n_resp - published$n_resp_no_tox
  cells <- p$data[p$data$label != "E", ]
  at <- match(paste(published$n_resp, published$n_tox, both, "with both"),
              paste(cells$n_resp, cells$n_tox, cells$panel))
  expect_equal(nrow(cells), nrow(published))
  # The article prints one decimal, 41.25 as 41.2.
  shown <- as.numeric(cells$label[at])
  expect_true(all(abs(shown - published$utility) <= 0.05 + 1e-9))
})

test_that("the number of patients and the panels are described", {
  skip_if_not_installed("ggplot2")

  tab <- uboin_utility_table(6, tox_upper = 0.30, resp_lower = 0.20)
  p <- plot(tab, n_both = 0:1)
  expect_equal(levels(p$data$panel), c("0 with both", "1 with both"))
  expect_match(p$labels$subtitle, "^6 patients. Panels by")
  expect_match(p$labels$caption, "toxic or futile")

  # Rows picked from the table
  part <- plot(tab[tab$admissible, ])
  expect_match(part$labels$subtitle, "^6 patients. Panels by")
  expect_null(part$labels$caption)
  expect_false("E" %in% part$data$label)

  # A table that has lost its attribute
  attr(tab, "n") <- NULL
  expect_match(plot(tab)$labels$subtitle, "^Panels by")
})

test_that("invalid arguments are rejected and the figure can be drawn", {
  skip_if_not_installed("ggplot2")

  tab <- uboin_utility_table(3, tox_upper = 0.30, resp_lower = 0.20)
  expect_error(plot(tab, n_both = 4), "not in the table")
  expect_error(plot(tab, colors = "red"), "named")
  expect_error(plot(tab, text_size = NA), "positive number")
  expect_error(plot(tab[, 1:3]), "uboin_utility_table")
  expect_error(plot(tab[0, ]), "uboin_utility_table")
  expect_s3_class(ggplot2::ggplot_build(plot(tab)), "ggplot_built")
})
