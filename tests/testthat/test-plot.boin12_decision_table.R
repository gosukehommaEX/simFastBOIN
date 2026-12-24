test_that("the figure holds Table 3 of Lin et al. (2020)", {
  skip_if_not_installed("ggplot2")
  expect_true(have_package("ggplot2"))

  p <- plot(boin12_decision_table(target = 0.35, target_resp = 0.25))
  expect_s3_class(p, "ggplot")

  pub <- utils::read.csv(test_path("fixtures", "lin2020-table3.csv"),
                         colClasses = c("integer", "integer", "integer",
                                        "character"))
  pub <- pub[pub$n > 0, ]
  key <- function(d) paste(d$n, d$n_tox, d$n_resp)
  expect_equal(nrow(p$data), nrow(pub))
  expect_identical(p$data$label[match(key(pub), key(p$data))], pub$score)
  expect_identical(is.na(p$data$shade), p$data$label == "E")
  expect_equal(levels(p$data$panel), paste(c(3, 6, 9), "patients"))
  # The score of a dose without patients in the same table is 60.
  expect_match(p$labels$caption, "has the score 60.", fixed = TRUE)
  expect_match(p$labels$caption, "inadmissible")
})

test_that("the desirability can be drawn instead of the score", {
  skip_if_not_installed("ggplot2")

  p <- plot(boin12_decision_table(0.35, 0.25), n = 3, value = "desirability",
            digits = 3)
  cells <- p$data
  # Computed apart from the package (Python, numerical integration)
  expect_identical(cells$label[cells$n_tox == 0 & cells$n_resp == 0], "0.113")
  # Zhou et al. (2022), Section 2.2.4: 0.295 for a dose without patients
  expect_match(p$labels$caption, "has the desirability 0.295", fixed = TRUE)
  expect_error(plot(boin12_decision_table(0.35, 0.25), value = "x"), "arg")
})

test_that("a utility that depends on the joint outcome has more panels", {
  skip_if_not_installed("ggplot2")

  tab <- boin12_decision_table(0.35, 0.25, n = c(0, 3), psi00 = 30,
                               psi11 = 50)
  p <- plot(tab)
  expect_equal(levels(p$data$panel),
               paste0("3 patients, ", 0:3, " with both"))
  expect_equal(nrow(p$data), sum(tab$n == 3))
  expect_false(anyDuplicated(p$data[, c("n_tox", "n_resp", "panel")]) > 0)
  expect_match(p$labels$subtitle, "both a DLT and a response")
})

test_that("a table of untried doses alone can be drawn", {
  skip_if_not_installed("ggplot2")

  p <- plot(boin12_decision_table(0.35, 0.25, n = 0))
  expect_equal(nrow(p$data), 1L)
  expect_null(p$labels$caption)
})

test_that("invalid arguments are rejected and the figure can be drawn", {
  skip_if_not_installed("ggplot2")

  tab <- boin12_decision_table(0.35, 0.25, n = c(0, 3))
  expect_error(plot(tab, n = 6), "not in the table")
  expect_error(plot(tab, colors = c(low = "white")), "named")
  expect_error(plot(tab, text_size = "a"), "positive number")
  expect_error(plot(tab, digits = 0.5), "digits")
  expect_error(plot(tab[, 1:3]), "boin12_decision_table")

  mine <- c(low = "white", high = "blue", inadmissible = "gray")
  built <- ggplot2::ggplot_build(plot(tab, colors = mine))
  expect_s3_class(built, "ggplot_built")
  shown <- built$data[[1]]$fill
  expect_equal(sum(shown == "gray"), sum(!tab$admissible))
})
