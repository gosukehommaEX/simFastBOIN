test_that("the decisions of Table 2 of the article are reproduced", {
  # Zhao et al. (2023), Table 2: 6 patients, Scenario 1, prior ESS 5. The
  # numbers of DLTs that escalate and de-escalate and of responses that stay.
  joint <- zhao_boundary(max_n = 6)
  expect_identical(unname(joint$b_esc[c(1, 5), "6"]), c(1L, 0L))
  expect_identical(unname(joint$b_deesc[c(1, 5), "6"]), c(3L, 2L))
  expect_identical(unname(joint$b_resp[c(1, 5), "6"]), c(2L, 1L))

  marginal <- zhao_boundary(max_n = 6, method = "marginal")
  expect_identical(unname(marginal$b_esc[c(1, 5), "6"]), c(1L, 0L))
  expect_identical(unname(marginal$b_deesc[c(1, 5), "6"]), c(4L, 2L))
  expect_identical(unname(marginal$b_resp[c(1, 5), "6"]), c(3L, 0L))

  none <- zhao_boundary(max_n = 6, prior_ess = 0)
  expect_identical(unname(none$b_esc[, "6"]), rep(0L, 5))
  expect_identical(unname(none$b_deesc[, "6"]), rep(3L, 5))
  expect_identical(unname(none$b_resp[, "6"]), rep(2L, 5))
})

test_that("the boundaries agree with an independent implementation", {
  # Expected values from an implementation of the rules in Python, 3 to 30
  # patients in steps of 3
  at <- as.character(seq(3, 30, by = 3))
  joint <- zhao_boundary()
  expect_equal(unname(joint$b_esc[1, at]), c(0, 1, 1, 2, 2, 3, 3, 4, 4, 5))
  expect_equal(unname(joint$b_deesc[1, at]),
               c(2, 3, 4, 5, 6, 7, 8, 9, 10, 12))
  expect_equal(unname(joint$b_resp[1, at]),
               c(1, 2, 4, 5, 6, 7, 8, 10, 11, 12))
  expect_equal(unname(joint$b_esc[4, at]), c(0, 0, 0, 1, 1, 2, 2, 3, 3, 3))
  expect_equal(unname(joint$b_deesc[4, at]),
               c(2, 2, 3, 4, 6, 7, 8, 9, 10, 11))
  expect_equal(unname(joint$b_resp[4, at]), c(0, 1, 2, 3, 4, 5, 6, 7, 8, 10))

  marginal <- zhao_boundary(method = "marginal")
  expect_equal(unname(marginal$b_esc[2, at]), c(0, 0, 1, 1, 1, 2, 2, 2, 3, 3))
  expect_equal(unname(marginal$b_deesc[2, at]),
               c(2, 3, 4, 5, 6, 7, 9, 10, 11, 12))
  expect_equal(unname(marginal$b_resp[2, at]),
               c(1, 2, 3, 5, 6, 7, 8, 9, 11, 12))
  expect_equal(unname(marginal$b_deesc[5, at]), 1:10)
  expect_equal(
    unname(c(marginal$lambda1[1, "6"], marginal$lambda2[1, "6"],
             marginal$eta1[1, "6"], marginal$lambda1[5, "6"],
             marginal$lambda2[5, "6"], marginal$eta1[5, "6"])),
    c(0.183459, 0.540298, 0.529575, -0.004316, 0.217648, 0.161883),
    tolerance = 1e-5
  )
  expect_false(any(marginal$searched))
})

test_that("the prior probabilities average the posterior of the hypotheses", {
  # Expected values from the implementation in Python
  bd <- zhao_boundary(max_n = 3)
  expect_equal(unname(bd$prior[, , "DL1"]),
               rbind(c(0.41050335, 0.20934261), c(0.16093823, 0.08207297),
                     c(0.09082514, 0.04631770)), tolerance = 1e-7)
  expect_equal(unname(bd$prior[, , "DL5"]),
               rbind(c(0.01139078, 0.03766225), c(0.08632949, 0.28543808),
                     c(0.13449334, 0.44468605)), tolerance = 1e-7)
  expect_equal(unname(apply(bd$prior, 3L, sum)), rep(1, 5))
  expect_identical(bd$prior_obd, 3L)
})

test_that("doses without prior information have the BOIN-ET boundaries", {
  # Scenario 9: the prior OBD is dose 3, in the upper half of 5 doses
  bd <- zhao_boundary(9, robust = TRUE)
  expect_identical(bd$prior_obd, 3L)
  expect_identical(bd$prior_ess, c(5L, 5L, 5L, 0L, 0L))
  expect_identical(bd$prior_ess_input, rep(5L, 5))

  et <- boin_et_boundary(0.30, 0.50)
  full <- zhao_boundary(9)
  for (n in 1:30) {
    rate <- (0:n) / n
    expect_identical(bd$b_esc[[4, n]], sum(rate <= et$lambda1) - 1L)
    expect_identical(bd$b_deesc[[5, n]], sum(rate < et$lambda2))
    expect_identical(bd$b_resp[[4, n]], sum(rate <= et$eta1) - 1L)
  }
  expect_identical(bd$b_esc[1:3, ], full$b_esc[1:3, ])
  expect_identical(bd$b_resp[1:3, ], full$b_resp[1:3, ])
  expect_false(identical(bd$b_resp[4:5, ], full$b_resp[4:5, ]))

  # A prior OBD in the lower half, or at the highest dose, leaves the prior
  low <- iboin_et_boundary(0.30, 0.50, c(0.3, 0.4, 0.5, 0.6), rep(0.5, 4), 5,
                           3, robust = TRUE)
  expect_identical(low$prior_ess, rep(5L, 4))
  top <- iboin_et_boundary(0.30, 0.50, c(0.1, 0.2, 0.3), c(0.2, 0.3, 0.5), 5,
                           3, robust = TRUE)
  expect_identical(top$prior_ess, rep(5L, 3))
})

test_that("a zero rate is never above a boundary", {
  # With lambda1 > lambda2 the closed form is replaced by a search, which
  # de-escalates always here (Python); without a DLT the rule escalates.
  bd <- iboin_et_boundary(0.30, 0.50, c(0.5, 0.5), c(0.3, 0.4), 30, 5,
                          method = "marginal", p_saf = 0.18, p_tox = 0.32)
  expect_true(all(bd$searched))
  expect_lt(max(bd$lambda1), 0)
  expect_true(all(bd$b_esc == 0L))
  expect_true(all(bd$b_deesc == 1L))
  for (method in c("joint", "marginal")) {
    bd <- zhao_boundary(method = method)
    expect_true(all(bd$b_esc >= 0L & bd$b_esc < bd$b_deesc))
    expect_true(all(bd$b_resp >= 0L))
  }
})

test_that("iboin_et_boundary rejects invalid input", {
  expect_error(zhao_boundary(skeleton_resp = c(0.2, 0.3)), "skeleton_resp")
  expect_error(zhao_boundary(skeleton_resp = c(0, 0.2, 0.3, 0.4, 0.5)),
               "skeleton_resp")
  expect_error(zhao_boundary(skeleton = c(0.2, 0.3, 0.4, 0.5, 1)),
               "skeleton")
  expect_error(zhao_boundary(prior_ess = 2.5), "prior_ess")
  expect_error(zhao_boundary(prior_ess = c(3, 3)), "prior_ess")
  expect_error(zhao_boundary(robust = NA), "robust")
  expect_error(zhao_boundary(max_n = 0), "max_n")
  expect_error(zhao_boundary(method = "both"), "should be one of")
  expect_error(zhao_boundary(p_saf = 0.35), "p_saf < target < p_tox")
})
