# Trials of the two-stage BF-BOIN-ET design, 60 for each of two settings. The
# rows with rule "article" come from a Python program written from Takeda et
# al. (2026), those with rule "bfboinet" from the function
# get.oc.backboinet_rp2() of the 'bfboinet' package, which does not report
# everything. Both were fed with R's random numbers
# (Validation/two_stage/fixture.py of the development folder).
two_stage_fixture <- function(rule, setting) {
  fx <- utils::read.csv(test_path("fixtures", "two_stage_rules.csv"),
                        stringsAsFactors = FALSE)
  fx[fx$rule == rule & fx$setting == setting, , drop = FALSE]
}

two_stage_columns <- function(fx, prefix) {
  unname(as.matrix(fx[, paste0(prefix, 1:5)]))
}

# The boundaries of Tables 1 and S4 of Takeda et al. (2026).
two_stage_limits <- function(table = "Table 1") {
  switch(
    table,
    "Table 1" = data.frame(
      n = c(24, 30, 36, 42, 48), futility_resp = c(5, 6, 8, 10, 13),
      futility_tox = c(11, 13, 15, 17, 19),
      efficacy_resp = c(10, 11, 12, 13, 14),
      efficacy_tox = c(6, 8, 11, 14, 18)
    ),
    "Table S4" = data.frame(
      n = c(18, 24, 30, 36), futility_resp = c(3, 5, 7, 10),
      futility_tox = c(9, 11, 12, 14), efficacy_resp = c(7, 9, 10, 11),
      efficacy_tox = c(4, 7, 10, 13)
    )
  )
}

# Scenarios 4 and 7 of Takeda et al. (2026).
two_stage_scenarios <- function() {
  list(
    "Scenario 4" = list(p_true = c(0.03, 0.06, 0.10, 0.30, 0.45),
                        p_resp = c(0.10, 0.20, 0.40, 0.45, 0.50)),
    "Scenario 7" = list(p_true = c(0.10, 0.15, 0.25, 0.35, 0.45),
                        p_resp = c(0.25, 0.45, 0.35, 0.30, 0.25))
  )
}

two_stage_args <- function(setting = "A", ...) {
  sc <- two_stage_scenarios()
  args <- list(target = 0.30, target_resp = 0.25, window = 1,
               accrual_rate = 3, n_trials = 60, keep_trials = TRUE,
               seed = 20261224)
  args <- c(args, switch(
    setting,
    A = c(sc[["Scenario 4"]],
          list(boundary = two_stage_limits(), backfill = "equal")),
    B = c(sc[["Scenario 7"]],
          list(boundary = two_stage_limits("Table S4"), cohort_size = 2,
               resp_window = 2, resp_cor = 0.2, accrual = "exponential",
               n_earlystop = 9))
  ))
  utils::modifyList(args, list(...))
}
