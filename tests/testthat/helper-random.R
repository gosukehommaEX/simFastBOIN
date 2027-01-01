# Four scenarios for the designs with a DLT and a response per patient.
random_list <- function() {
  list(
    "Scenario 1" = list(p_true = c(0.05, 0.12, 0.30, 0.45, 0.60),
                        p_resp = c(0.10, 0.30, 0.50, 0.52, 0.55)),
    "Scenario 2" = list(p_true = c(0.30, 0.42, 0.50, 0.60, 0.70),
                        p_resp = c(0.40, 0.45, 0.50, 0.50, 0.50)),
    "Scenario 3" = list(p_true = c(0.02, 0.05, 0.08, 0.15, 0.29),
                        p_resp = c(0.05, 0.10, 0.20, 0.40, 0.60)),
    "Scenario 4" = list(p_true = c(0.10, 0.28, 0.45, 0.55, 0.65),
                        p_resp = c(0.20, 0.55, 0.40, 0.30, 0.20))
  )
}

# The trials of all scenarios at once are those of one call per scenario with
# the same seed: trials (s - 1) m + 1, ..., s m of scenario s.
expect_same_trials <- function(f, scen, ..., truth, m = 25) {
  n_scen <- length(scen)
  x <- sim_random_scenarios(f, scen, n_trials = m, ..., truth = truth,
                            keep_trials = TRUE, seed = 7, paired = TRUE)
  for (s in seq_len(n_scen)) {
    y <- do.call(f, c(scen[[s]], list(...),
                      list(n_trials = m * n_scen, keep_trials = TRUE,
                           seed = 7, paired = TRUE)))
    i <- (s - 1) * m + seq_len(m)
    cells <- oc_trial_cells(y, "design")
    expect_identical(x$trials$selected[i], cells$selected[i])
    expect_identical(x$trials$n_pts[i, ], cells$n_pts[i, ])
    expect_identical(x$trials$duration[i], cells$duration[i])
    n_tox <- matrix(as.numeric(y$trials$n_tox), nrow = m * n_scen)
    expect_identical(x$trials$n_tox[i, ], n_tox[i, ])
  }
  invisible(x)
}

# A small result over random scenarios.
random_small <- function(design = sim_boin, ..., n_scenarios = 200,
                         seed = 1) {
  sim_random_scenarios(design, random_tox_scenarios(n_scenarios, 4, 0.30),
                       ..., target = 0.30, n_cohort = 8, cohort_size = 3,
                       seed = seed)
}

# BOIN and BOIN12 over four scenarios, two of which have no OBD.
random_part <- function(change = identity, target_resp = 0.25) {
  scen <- list(
    A = list(p_true = c(0.05, 0.12, 0.30, 0.45),
             p_resp = change(c(0.20, 0.40, 0.50, 0.50))),
    B = list(p_true = c(0.10, 0.30, 0.45, 0.60),
             p_resp = change(c(0.30, 0.50, 0.50, 0.50))),
    C = list(p_true = c(0.30, 0.45, 0.60, 0.70),
             p_resp = change(c(0.02, 0.03, 0.03, 0.03))),
    D = list(p_true = c(0.02, 0.05, 0.10, 0.30),
             p_resp = change(c(0.02, 0.03, 0.04, 0.05)))
  )
  truth <- oc_scenarios(scen, target = 0.30, target_resp = target_resp)
  run <- function(design, ...) {
    sim_random_scenarios(design, scen, ..., truth = truth, target = 0.30,
                         n_cohort = 8, cohort_size = 3, n_trials = 50,
                         paired = TRUE)
  }
  list(boin = run(sim_boin),
       boin12 = run(sim_boin12, target_resp = target_resp))
}
