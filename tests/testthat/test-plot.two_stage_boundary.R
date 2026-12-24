two_stage_figure_boundary <- function() {
  two_stage_boundary(h0 = c(0.10, 0.15, 0.30, 0.45),
                     h1 = c(0.05, 0.45, 0.15, 0.35),
                     looks = c(18, 24, 30, 36), lambda = 0.63, gamma = 0.86,
                     eta = 1.51)
}

test_that("the figure holds Table S4 of Takeda et al. (2026)", {
  skip_if_not_installed("ggplot2")
  expect_true(have_package("ggplot2"))

  p <- plot(two_stage_figure_boundary())
  expect_s3_class(p, "ggplot")
  bars <- p$data
  expect_equal(levels(bars$panel), c("Responses", "DLTs"))

  label <- function(panel, region) {
    bars$label[bars$panel == panel & bars$region == region]
  }
  # The boundaries at 18, 24, 30 and 36 patients, from the article
  expect_equal(label("Responses", "futility"),
               paste0("Futility <=", c(3, 5, 7, 10)))
  expect_equal(label("Responses", "efficacy"),
               paste0("Efficacy >=", c(7, 9, 10, 11)))
  expect_equal(label("DLTs", "futility"),
               paste0("Futility >=", c(9, 11, 12, 14)))
  expect_equal(label("DLTs", "efficacy"),
               paste0("Efficacy <=", c(4, 7, 10, 13)))
})

test_that("the regions cover every count once and end at the last look", {
  skip_if_not_installed("ggplot2")

  bars <- plot(two_stage_figure_boundary())$data
  for (panel in levels(bars$panel)) {
    for (n in c(18, 24, 30, 36)) {
      part <- bars[bars$panel == panel & bars$n == n, ]
      counts <- unlist(Map(seq, part$from, part$to))
      expect_equal(sort(counts), 0:n)
      expect_equal("continue" %in% part$region, n < 36)
    }
  }
})

test_that("a boundary that cannot be reached has no region", {
  skip_if_not_installed("ggplot2")

  bd <- two_stage_figure_boundary()
  bd$boundary$futility_resp[1] <- -1L
  bd$boundary$futility_tox[1] <- 19L
  bars <- plot(bd)$data
  expect_false(any(bars$n == 18 & bars$region == "futility"))
  expect_equal(sum(bars$n == 24 & bars$region == "futility"), 2L)
})

test_that("invalid arguments are rejected and the figure can be drawn", {
  skip_if_not_installed("ggplot2")

  bd <- two_stage_figure_boundary()
  expect_error(plot(bd, colors = c(efficacy = "red")), "named")
  expect_error(plot(bd, text_size = 0), "positive number")
  expect_s3_class(ggplot2::ggplot_build(plot(bd)), "ggplot_built")
})

test_that("labels that would be wider than their bars become smaller", {
  skip_if_not_installed("ggplot2")

  bd <- two_stage_figure_boundary()
  expect_equal(plot(bd)$layers[[2]]$aes_params$size, 2.7 * 100 / 104)
  bd$boundary <- bd$boundary[1:3, ]
  expect_equal(plot(bd)$layers[[2]]$aes_params$size, 2.7)
  expect_equal(plot(bd, text_size = 2)$layers[[2]]$aes_params$size, 5.4)
})
