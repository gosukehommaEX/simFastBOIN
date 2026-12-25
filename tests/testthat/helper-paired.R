# The patients of 25 trials with seed 11 whose latent variable is below 0.3
# (DLT) or 0.4 (response), computed by an independent Python program
# (Validation/pop/fixture.py of the development folder). The first letter of
# 'events' keeps the zeros when the file is read.
paired_events <- function() {
  fx <- utils::read.csv(test_path("fixtures", "paired_events.csv"),
                        stringsAsFactors = FALSE)
  fx$events <- sub("e", "", fx$events)
  fx
}

# Events among the first n patients of every trial, of whom bf are
# backfilled, for a part of the trial.
paired_count <- function(kind, n, bf = 0 * n, part = 0) {
  fx <- paired_events()
  first <- function(backfill, size) {
    z <- fx[fx$kind == kind & fx$backfill == backfill & fx$part == part, ]
    size[is.na(size)] <- 0
    kept <- substr(z$events[order(z$trial)], 1, size)
    nchar(gsub("0", "", kept))
  }
  out <- first(0, n)
  if (any(bf > 0)) out <- out + first(1, bf)
  out
}

# A design whose DLT probability is 0.3 and whose response probability is 0.4
# at every dose, as in the fixture. Arguments the function does not have are
# dropped.
paired_flat <- function(f, ..., p_true = rep(0.3, 5)) {
  args <- list(
    target = 0.3, target_resp = 0.2, p_true = p_true,
    p_resp = p_true + 0.1, n_cohort = 12, cohort_size = 3, window = 1,
    accrual_rate = 3, resp_cor = 0, n_trials = 25, seed = 11,
    keep_trials = TRUE, paired = TRUE
  )
  more <- list(...)
  args[names(more)] <- more
  args <- args[names(args) %in% names(formals(f))]
  suppressWarnings(do.call(f, args))$trials
}

# Whether the numbers of DLTs and responses of the trials are those of the
# fixture, whatever the decisions of the design.
expect_paired <- function(trials, label) {
  total <- function(m) {
    if (is.null(m)) 0 * seq_len(25) else rowSums(matrix(m, 25))
  }
  bf <- total(trials[["n_bf"]])
  n <- total(trials$n_pts) - bf
  expect_equal(total(trials$n_tox), paired_count("tox", n, bf),
               info = label)
  if (!is.null(trials[["n_resp"]])) {
    expect_equal(total(trials$n_resp), paired_count("resp", n, bf),
                 info = label)
  }
}
