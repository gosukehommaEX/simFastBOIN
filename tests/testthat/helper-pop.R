# Trials of the PoP design computed by an independent Python program without
# decision boundaries (Validation/pop of the development folder). The settings
# are those of its fixture.py.
pop_fixture <- function(setting) {
  fx <- utils::read.csv(test_path("fixtures", "pop_rules.csv"),
                        stringsAsFactors = FALSE)
  fx[fx$setting == setting, ]
}

pop_args <- function(setting, ...) {
  args <- switch(
    setting,
    A = list(target = 0.25, p_true = c(0.05, 0.10, 0.25, 0.32, 0.50),
             n_cohort = 10, cohort_size = 3),
    B = list(target = 0.20, p_true = c(0.20, 0.30, 0.45, 0.55, 0.65),
             n_cohort = 18, cohort_size = 1, titration = TRUE,
             n_elimination = 1),
    C = list(target = 0.30, p_true = c(0.02, 0.05, 0.12, 0.20, 0.30),
             n_cohort = 10, cohort_size = c(1, 2, 3), start_dose = 2,
             n_earlystop = 9, cutoff_transition = 2.2,
             cutoff_exclusion = 0.3),
    D = list(target = 0.30, p_true = c(0.10, 0.20, 0.30, 0.45, 0.60),
             n_cohort = 15, cohort_size = 2, titration = TRUE,
             n_earlystop = 8, n_earlystop_rule = "simple", paired = TRUE)
  )
  args <- c(args, list(n_trials = 40, seed = 20261226))
  more <- list(...)
  args[names(more)] <- more
  args
}
