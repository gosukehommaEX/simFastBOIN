# Patients of three simulated trials of every time-to-event design and of
# gBOIN-ET and PKBOIN-12, written by a copy of the simulation engines that
# keeps the patients (Validation/next_dose of the development folder). The
# dose of every cohort is the decision after the cohort before it, and the
# dose of every backfilled patient the choice for a patient who arrives then.
next_dose_trials <- function(design) {
  fx <- utils::read.csv(test_path("fixtures", "next_dose_patients.csv"),
                        stringsAsFactors = FALSE)
  fx <- fx[fx$design == design, ]
  split(fx, fx$trial)
}

# Numbers of decisions and of backfilled patients at which 'decide', a
# function of the patients so far and the time, differs from the trials.
next_dose_differences <- function(design, decide, dims = NULL) {
  wrong <- c(decisions = 0L, backfill = 0L)
  seen <- wrong
  for (tr in next_dose_trials(design)) {
    if (!is.null(dims)) {
      tr$dose_a <- (tr$dose - 1L) %% dims[1L] + 1L
      tr$dose_b <- (tr$dose - 1L) %/% dims[1L] + 1L
    }
    escalation <- !is.na(tr$cohort)
    for (k in seq_len(max(tr$cohort, na.rm = TRUE))[-1L]) {
      row <- which(escalation & tr$cohort == k)[1L]
      past <- if (design %in% c("gBOIN-ET", "PKBOIN-12")) {
        tr[tr$cohort < k, ]
      } else {
        tr[seq_len(row - 1L), ]
      }
      found <- decide(past, tr$enter[row])$next_dose
      if (is.matrix(found)) {
        found <- found[, 1L] + dims[1L] * (found[, 2L] - 1L)
      }
      seen[1L] <- seen[1L] + 1L
      if (!tr$dose[row] %in% found) wrong[1L] <- wrong[1L] + 1L
    }
    # After the last cohort of BF-BOIN-ET backfilling goes on for a while.
    last <- max(which(escalation))
    for (row in which(!escalation & seq_along(escalation) < last)) {
      found <- decide(tr[seq_len(row - 1L), ], tr$enter[row])$backfill
      seen[2L] <- seen[2L] + 1L
      if (!identical(as.integer(found$dose), tr$dose[row])) {
        wrong[2L] <- wrong[2L] + 1L
      }
    }
  }
  list(wrong = wrong, seen = seen)
}

# The functions of the time-to-event designs with the settings of the trials.
next_dose_function <- function(design, target = NULL) {
  tte <- list(window = 30, resp_window = 45)
  et <- list(target = 0.30, target_resp = 0.25)
  graded <- list(target = 0.47 / 1.5, target_resp = 0.95 / 1.5,
                 score = c(0, 0.5, 1, 1.5), score_resp = c(0, 1, 1.5))
  b12 <- list(target = 0.35, target_resp = 0.25)
  pk <- list(pk_target = 6000, n_eli_pk = 3)
  bf <- list(target = 0.30, n_cap = 12, n_earlystop = 30)
  set <- switch(
    design,
    "BF-BOIN" = list(bf_boin_next, c(tte, bf), 5),
    "BE-BOIN" = list(be_boin_next, c(tte, bf), 5),
    "BF-BOIN-ET" = list(bf_boin_et_next, c(tte, et), 5),
    "MAB-BOIN" = list(mab_boin_next, c(tte, et), 5),
    "TITE-BOIN-ET" = list(tite_boin_et_next,
                          c(tte, list(target = 0.30, target_resp = 0.60)), 5),
    "TITE-gBOIN-ET" = list(tite_gboin_et_next, c(tte, graded), 4),
    "TITE-BOIN12" = list(tite_boin12_next, c(tte, b12), 5),
    "TITE-PKBOIN-12" = list(tite_pkboin12_next, c(tte, b12, pk), 5),
    "TITE-Comb-BOIN12" = list(tite_comb_boin12_next, c(tte, b12), c(3, 4))
  )
  if (!is.null(target)) set[[2L]]$target <- target
  function(patients, time) {
    do.call(set[[1L]], c(set[[2L]], list(patients = patients, time = time,
                                         n_doses = set[[3L]])))
  }
}

# The same for designs that decide from the counts at the combinations.
next_dose_cohort_differences <- function(design, decide) {
  fx <- utils::read.csv(test_path("fixtures", "next_dose_cohorts.csv"),
                        stringsAsFactors = FALSE)
  fx <- fx[fx$design == design, ]
  wrong <- seen <- 0L
  for (tr in split(fx, fx$trial)) {
    counts <- rep(list(matrix(0, 3, 4)), 4L)
    names(counts) <- c("n_pts", "n_tox", "n_resp", "n_tox_resp")
    for (k in seq_len(nrow(tr) - 1L)) {
      cell <- cbind(tr$dose_a[k], tr$dose_b[k])
      for (nm in names(counts)) {
        counts[[nm]][cell] <- counts[[nm]][cell] + tr[[nm]][k]
      }
      found <- decide(counts, as.vector(cell))$next_dose
      seen <- seen + 1L
      if (!any(found[, 1L] == tr$dose_a[k + 1L] &
                 found[, 2L] == tr$dose_b[k + 1L])) {
        wrong <- wrong + 1L
      }
    }
  }
  list(wrong = wrong, seen = seen)
}

# Two cohorts of a time-to-event trial.
two_cohorts <- function(...) {
  data.frame(
    dose = c(1, 1, 1, 2, 2, 2), cohort = c(1, 1, 1, 2, 2, 2),
    enter = c(0, 10, 20, 70, 80, 90), tox_time = c(NA, NA, NA, NA, 85, NA),
    resp_time = c(NA, 30, NA, 95, 100, NA), ...
  )
}

# Dose 1 without a DLT, dose 2 with 3 backfilled patients and 'n_tox2' DLTs in
# all, and the last cohort at dose 3 with 'n_tox3' DLTs.
backfilled_conflict <- function(n_tox3, n_tox2 = 3) {
  data.frame(
    dose = rep(c(1, 2, 3, 2), each = 3),
    cohort = c(rep(1:3, each = 3), NA, NA, NA),
    enter = c(0:2, 40:42, 80:85),
    tox_time = c(rep(NA, 6), ifelse(1:3 <= n_tox3, 86, NA),
                 ifelse(1:3 <= n_tox2, 87, NA)),
    resp_time = c(NA, NA, NA, 45, rep(NA, 8))
  )
}

# Doses 1 to 4 with 3, 3, 10 and 6 patients, 5 DLTs at dose 4, no response and
# the last cohort at dose 3, which 0 responses in 10 patients exclude while
# dose 4 is excluded for its DLTs.
futile_below_toxic <- function() {
  dose <- c(rep(1:4, each = 3), 3, 3, 3, 3, 4, 4, 4, 3, 3, 3)
  enter <- (seq_along(dose) - 1) * 100
  data.frame(
    dose = dose, cohort = c(rep(1:4, each = 3), 5, 5, 5, NA, 6, 6, 6, 7, 7, 7),
    enter = enter,
    tox_time = ifelse(seq_along(dose) %in% c(10, 11, 17:19), enter + 10, NA),
    resp_time = NA_real_
  )
}
