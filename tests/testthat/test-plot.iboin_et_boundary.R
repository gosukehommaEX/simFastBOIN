test_that("the cells follow the boundaries at every dose", {
  skip_if_not_installed("ggplot2")
  expect_true(have_package("ggplot2"))

  # Table 2 of Zhao, Liu and Takeda (2023) for six patients, two of them with
  # a DLT: at dose 1 the decision is E/S/D up to so many responses and S
  # beyond, and at dose 5 it is always D.
  choose_up_to <- c(joint = 2, marginal = 3)

  for (method in names(choose_up_to)) {
    p <- plot(zhao_boundary(1, max_n = 6, method = method), n = 6)
    expect_s3_class(p, "ggplot")
    cells <- p$data
    expect_equal(nrow(cells), 5 * 7^2)

    first <- cells[cells$dose == 1 & cells$n_tox == 2, ]
    expect_identical(as.character(first$decision),
                     ifelse(first$n_resp <= choose_up_to[[method]], "E/S/D",
                            "S"))
    last <- cells[cells$dose == 5 & cells$n_tox == 2, ]
    expect_true(all(last$decision == "D"))
  }
})

test_that("without prior information every dose has the BOIN-ET table", {
  skip_if_not_installed("ggplot2")

  p <- plot(zhao_boundary(1, max_n = 9, prior_ess = 0), n = c(3, 9))
  tab <- boin_et_decision_table(0.30, 0.50, n = c(3, 9), p_saf = 0.03,
                                p_tox = 0.42, p_saf_resp = 0.30)
  key <- function(d) paste(d$n, d$n_tox, d$n_resp)
  for (j in c(1, 5)) {
    part <- p$data[p$data$dose == j, ]
    expect_equal(nrow(part), nrow(tab))
    expect_identical(as.character(part$decision),
                     tab$decision[match(key(part), key(tab))])
  }
})

test_that("n and dose select the panels", {
  skip_if_not_installed("ggplot2")

  bd <- zhao_boundary(1, max_n = 9)
  p <- plot(bd)
  expect_equal(levels(p$data$row_panel), c("3 patients", "6 patients"))
  expect_equal(levels(p$data$dose_panel), paste("Dose", 1:5))
  p <- plot(bd, n = 9, dose = c(2, 4))
  expect_equal(levels(p$data$row_panel), "9 patients")
  expect_equal(levels(p$data$dose_panel), c("Dose 2", "Dose 4"))

  # Boundaries for fewer than three patients
  p <- plot(zhao_boundary(1, max_n = 2))
  expect_equal(levels(p$data$row_panel), "2 patients")

  expect_error(plot(bd, n = 10), "not in the table")
  expect_error(plot(bd, dose = 6), "not in the table")
})

test_that("invalid arguments are rejected and the figure can be drawn", {
  skip_if_not_installed("ggplot2")

  bd <- zhao_boundary(1, max_n = 3)
  expect_error(plot(bd, colors = c(E = "red")), "named")
  expect_error(plot(bd, text_size = 0), "positive number")
  expect_s3_class(ggplot2::ggplot_build(plot(bd)), "ggplot_built")
})
