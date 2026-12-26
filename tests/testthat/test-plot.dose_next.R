test_that("plot.dose_next draws one cell per dose with its status", {
  skip_if_not_installed("ggplot2")
  expect_true(have_package("ggplot2"))

  x <- bf_boin_et_next(target = 0.30, target_resp = 0.25,
                       patients = two_cohorts(), time = 100, n_doses = 5,
                       window = 30)
  p <- plot(x)
  expect_s3_class(p, "ggplot")
  expect_equal(nrow(p$data), 5L)
  expect_identical(
    as.character(p$data$fill_group),
    c("Backfill", "Current", "Not treated", "Not treated", "Not treated")
  )
  # DLTs and responses over the patients treated.
  expect_match(p$data$label[2], "^1/3\n2/3\ncurrent")
  expect_identical(p$data$label[5], "-")
  expect_match(p$labels$title, "^Wait")
  expect_match(p$labels$subtitle, "First line: DLTs / patients treated")
  expect_true(isTRUE(p$layers[[1]]$show.legend))
  # The legend has the words of the table that print() shows.
  legend <- p$scales$get_scales("fill")$get_labels(c("Not treated", "Next"))
  expect_identical(legend, c("not treated", "next"))
  expect_s3_class(ggplot2::ggplot_build(p), "ggplot_built")
})

test_that("combinations and graded scores are drawn", {
  skip_if_not_installed("ggplot2")

  n_pts <- rbind(c(3, 0, 0), 0)
  x <- waterfall_next(target = 0.30, n_pts = n_pts, n_tox = 0 * n_pts,
                      current = c(1, 1), cohort_size = 3)
  p <- plot(x)
  expect_equal(nrow(p$data), 6L)
  expect_identical(p$data$label[1], "0/3\ncurrent")
  expect_identical(p$labels$x, "Dose level of drug B")
  expect_identical(p$labels$subtitle, "DLTs / patients treated")

  x <- gboin_et_next(target = 0.3, target_resp = 0.6, current = 1,
                     n_grade = cbind(c(1, 1, 1), 0),
                     n_resp_grade = cbind(c(1, 2), 0), score = c(0, 0.5, 1),
                     score_resp = c(0, 1))
  p <- plot(x)
  expect_match(p$data$label[1], "^1.5/3\n2/3")
  expect_match(p$labels$subtitle, "Toxicity score")
})

test_that("a custom palette is accepted and invalid arguments are rejected", {
  skip_if_not_installed("ggplot2")

  n_pts <- rbind(c(3, 0, 0), 0)
  x <- waterfall_next(target = 0.30, n_pts = n_pts, n_tox = 0 * n_pts,
                      current = c(1, 1), cohort_size = 3)
  mine <- c(Next = "#4DAF4A", Current = "#377EB8", Backfill = "gold",
            Excluded = "#E41A1C", Treated = "grey80", "Not treated" = "white")
  expect_s3_class(plot(x, colors = mine), "ggplot")
  expect_error(plot(x, colors = mine[1:3]), "named")
  expect_error(plot(x, text_size = 0), "positive number")
})
