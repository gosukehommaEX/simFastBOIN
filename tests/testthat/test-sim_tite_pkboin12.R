test_that("sim_tite_pkboin12 agrees with an independent program", {
  for (s in c("A", "B")) {
    fx <- pkboin12_fixture("TITE-PKBOIN-12", s)
    est <- if (s == "A") "posterior_mean" else "observed"
    oc <- do.call(sim_tite_pkboin12,
                  c(pkboin12_args(s), pkboin12_timing(s), est_method = est))
    expect_s3_class(oc, "boin12_oc")
    expect_identical(oc$design, "TITE-PKBOIN-12")
    expect_equal(unname(oc$sel_percent),
                 tabulate(fx$obd, nbins = 5L) / 60 * 100)
    expect_equal(oc$percent_no_obd, mean(is.na(fx$obd)) * 100)
    expect_equal(oc$duration, mean(fx$duration), tolerance = 1e-8)
    expect_equal(oc$total_n_pts, mean(rowSums(pkboin12_columns(fx, "n"))))
  }
})

test_that("the rule of the lowest dose reaches the selection", {
  fx <- pkboin12_fixture("TITE-PKBOIN-12", "A")
  oc <- do.call(sim_tite_pkboin12,
                c(pkboin12_args("A"), pkboin12_timing("A"),
                  pk_min_rule = "closest_below", keep_trials = TRUE))
  expect_identical(oc$obd, fx$obd_below)
  expect_identical(oc$pk_min_rule, "closest_below")
  expect_s3_class(oc$trials, "boin12_trials")
})

test_that("progress is reported on request", {
  args <- c(pkboin12_args("A", n_trials = 5), pkboin12_timing("A"))
  msgs <- capture_messages(do.call(sim_tite_pkboin12,
                                   c(args, verbose = TRUE)))
  expect_length(msgs, 2L)
})
