test_that("the OBD agrees with an independent program", {
  est <- c(A = "posterior_mean", B = "observed")
  for (s in c("A", "B")) {
    args <- pkboin12_args(s)
    for (design in c("PKBOIN-12", "TITE-PKBOIN-12")) {
      fx <- pkboin12_fixture(design, s)
      for (rule in c("closest", "closest_below")) {
        sel <- pkboin12_select_obd(
          n_pts = pkboin12_columns(fx, "n"),
          n_tox = pkboin12_columns(fx, "y"),
          n_resp = pkboin12_columns(fx, "x"),
          n_tox_resp = pkboin12_columns(fx, "z"),
          pk_mean = pkboin12_columns(fx, "r"), pk_target = 6000,
          target = 0.35, target_resp = 0.25,
          pk_excluded = pkboin12_columns(fx, "out") == 1,
          pk_min_rule = rule, est_method = est[[s]],
          early_stop = fx$stop %in% c("no_admissible_dose", "low_exposure")
        )
        end <- if (rule == "closest") "" else "_below"
        expect_equal(sel$obd, fx[[paste0("obd", end)]])
        expect_equal(sel$lowest_dose, fx[[paste0("low", end)]])
      }
    }
  }
})

test_that("the lowest dose follows from the mean PK values", {
  # Isotonic means 2000, 5000, 6500, 8000; the utilities increase downwards,
  # so that the lowest dose allowed is selected.
  one <- function(rule, pk = c(2000, 5000, 6500, 8000), n_tox = c(0, 0, 0, 0),
                  ...) {
    pkboin12_select_obd(
      n_pts = c(9, 9, 9, 9), n_tox = n_tox, n_resp = c(8, 7, 6, 5),
      pk_mean = pk, pk_target = 6000, target = 0.35, target_resp = 0.25,
      pk_min_rule = rule, ...
    )
  }
  expect_identical(one("closest")$obd, 3L)
  expect_identical(one("closest_below")$obd, 2L)
  # Means at the same distance: the lower dose.
  expect_identical(one("closest", c(2000, 5000, 7000, 8000))$obd, 2L)
  # No dose below the target: the lowest dose tried.
  high <- c(6500, 7000, 8000, 9000)
  expect_identical(one("closest_below", high)$obd, 1L)
  expect_identical(one("closest", high)$obd, 1L)
  # Decreasing means are pooled: 2000, then 6000 for doses 2 and 3.
  expect_identical(one("closest", c(2000, 7000, 5000, 8000))$obd, 2L)
  # An excluded dose is passed over.
  expect_identical(one("closest", pk_excluded = c(FALSE, FALSE, TRUE,
                                                  FALSE))$obd, 4L)
  # The MTD is below the lowest dose allowed and becomes the only candidate.
  sel <- one("closest", c(1000, 1500, 2000, 6000), n_tox = c(0, 3, 7, 8))
  expect_identical(sel$lowest_dose, 2L)
  expect_identical(sel$obd, 2L)
})

test_that("ties of the MTD follow the side of the target", {
  # Two doses pooled at a DLT rate of 4/18 = 0.22, not above the target: the
  # higher dose is the MTD and has the higher utility. Pooled at 7/18 = 0.39,
  # above the target: the lower dose.
  one <- function(n_tox) {
    pkboin12_select_obd(
      n_pts = c(9, 9), n_tox = n_tox, n_resp = c(4, 6),
      pk_mean = c(6000, 7000), pk_target = 6000, target = 0.35,
      target_resp = 0.25
    )$obd
  }
  expect_identical(one(c(2, 2)), 2L)
  expect_identical(one(c(4, 3)), 1L)
})

test_that("a trial can end without an OBD", {
  sel <- pkboin12_select_obd(
    n_pts = matrix(c(6, 0, 9, 3), 2, byrow = TRUE),
    n_tox = matrix(c(5, 0, 1, 0), 2, byrow = TRUE),
    n_resp = matrix(c(3, 0, 4, 1), 2, byrow = TRUE),
    pk_mean = matrix(c(6000, NA, 5000, 7000), 2, byrow = TRUE),
    pk_target = 6000, target = 0.35, target_resp = 0.25,
    early_stop = c(FALSE, TRUE)
  )
  expect_identical(sel$obd, c(NA_integer_, NA_integer_))
  expect_identical(sel$reason, c("no_admissible_dose", "early_stop"))
  expect_identical(sel$lowest_dose, c(1L, NA_integer_))
  # Posterior mean of the utility at dose 1: (0.6 x 3 + 0.4 x 1 + 1) / 8.
  expect_equal(unname(sel$utility[1L, ]), c(100 * 3.2 / 8, NA))
})

test_that("invalid data are rejected", {
  one <- function(...) {
    args <- list(n_pts = c(3, 3), n_tox = c(0, 1), n_resp = c(1, 1),
                 pk_mean = c(1, 2), pk_target = 2, target = 0.35,
                 target_resp = 0.25)
    do.call(pkboin12_select_obd, utils::modifyList(args, list(...)))
  }
  expect_error(one(pk_mean = c(1, NA)), "pk_mean")
  expect_error(one(pk_mean = 1), "pk_mean")
  expect_error(one(pk_excluded = c(TRUE, NA)), "pk_excluded")
  expect_error(one(pk_target = 0), "pk_target")
  expect_error(one(n_tox = c(4, 1)), "consistent")
  expect_error(one(early_stop = NA), "early_stop")
})
