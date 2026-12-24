# Scenarios of Zhao, Liu and Takeda (2023), Table 1: true probabilities and
# skeletons.
zhao_scenario <- function(s) {
  switch(
    as.character(s),
    "1" = list(p_true = c(0.05, 0.15, 0.30, 0.45, 0.55),
               p_resp = c(0.20, 0.35, 0.50, 0.60, 0.70),
               skeleton = c(0.06, 0.18, 0.30, 0.47, 0.52),
               skeleton_resp = c(0.22, 0.33, 0.50, 0.61, 0.72)),
    "6" = list(p_true = c(0.05, 0.10, 0.20, 0.30, 0.40),
               p_resp = c(0.05, 0.20, 0.35, 0.50, 0.40),
               skeleton = c(0.01, 0.05, 0.15, 0.20, 0.30),
               skeleton_resp = c(0.10, 0.20, 0.30, 0.40, 0.50)),
    "9" = list(p_true = c(0.05, 0.10, 0.20, 0.25, 0.30),
               p_resp = c(0.05, 0.10, 0.20, 0.35, 0.50),
               skeleton = c(0.05, 0.20, 0.30, 0.40, 0.50),
               skeleton_resp = c(0.10, 0.35, 0.50, 0.55, 0.60))
  )
}

# The design of the simulations of the article in one of its scenarios.
zhao_args <- function(s = 1, ...) {
  utils::modifyList(
    c(list(target = 0.30, target_resp = 0.50), zhao_scenario(s),
      list(prior_ess = 5, n_cohort = 10, cohort_size = 3)),
    list(...)
  )
}
zhao_trials <- function(s = 1, ...) {
  do.call(iboin_et_simulate, zhao_args(s, ...))
}
zhao_oc <- function(s = 1, ...) do.call(sim_iboin_et, zhao_args(s, ...))
zhao_boundary <- function(s = 1, max_n = 30, ...) {
  sc <- zhao_scenario(s)
  args <- utils::modifyList(
    list(target = 0.30, target_resp = 0.50, skeleton = sc$skeleton,
         skeleton_resp = sc$skeleton_resp, prior_ess = 5, max_n = max_n),
    list(...)
  )
  do.call(iboin_et_boundary, args)
}
