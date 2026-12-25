# The potential outcome simulation of Sweeting et al. (2025): with paired =
# TRUE the i-th patient of a trial has the same latent variables in every
# design. When every dose has the same DLT and response probability, the
# outcomes of the patients do not depend on the doses, so that the totals of
# a trial are known from the latent variables alone (helper-paired.R).

test_that("the designs for the MTD use the same patients", {
  skeleton <- c(0.1, 0.2, 0.3, 0.4, 0.5)
  expect_paired(paired_flat(sim_boin), "BOIN")
  expect_paired(paired_flat(sim_boin, titration = TRUE), "titration")
  expect_paired(paired_flat(sim_boin, stay_on_1_of_3 = TRUE), "1 of 3")
  expect_paired(paired_flat(sim_iboin, skeleton = skeleton, prior_ess = 3),
                "iBOIN")
  expect_paired(paired_flat(sim_pop), "PoP")
  expect_paired(paired_flat(sim_pop, titration = TRUE), "PoP, titration")
  expect_paired(paired_flat(sim_tite_boin), "TITE-BOIN")
  expect_paired(paired_flat(sim_bf_boin, n_cap = 12), "BF-BOIN")
  expect_paired(paired_flat(sim_be_boin, n_cap = 12), "BE-BOIN")
  # A grade above the lowest one has the probability 0.3.
  grade <- matrix(c(0.7, 0.1, 0.1, 0.1), 4, 5)
  g <- paired_flat(sim_gboin, p_grade = grade, score = c(0, 0.5, 1, 1.5))
  above <- which(dim(g$n_grade)[-1] == 4) + 1
  g$n_tox <- if (above == 2) g$n_grade[, 2:4, ] else g$n_grade[, , 2:4]
  expect_paired(g, "gBOIN")
  # Another seed gives other patients.
  other <- paired_flat(sim_boin, seed = 12)
  expect_false(all(rowSums(other$n_tox) ==
                     paired_count("tox", rowSums(other$n_pts))))
})

test_that("the designs for the OBD use the same patients", {
  skeleton <- c(0.1, 0.2, 0.3, 0.4, 0.5)
  expect_paired(paired_flat(sim_boin_et), "BOIN-ET")
  expect_paired(paired_flat(sim_iboin_et, skeleton = skeleton,
                            skeleton_resp = skeleton, prior_ess = 3),
                "iBOIN-ET")
  expect_paired(paired_flat(sim_boin12), "BOIN12")
  expect_paired(paired_flat(sim_tite_boin12), "TITE-BOIN12")
  expect_paired(paired_flat(sim_pkboin12, pk_true = rep(1, 5),
                            pk_target = 1, pk_effect = 0), "PKBOIN-12")
  expect_paired(paired_flat(sim_tite_pkboin12, pk_true = rep(1, 5),
                            pk_target = 1, pk_effect = 0), "TITE-PKBOIN-12")
  expect_paired(paired_flat(sim_uboin, tox_upper = 0.35, resp_lower = 0.2),
                "U-BOIN")
  # Without early stopping no assessment of a cohort is pending at the end.
  all_in <- function(f, ...) {
    paired_flat(f, ..., n_earlystop = 1000, cutoff_eli = 1 - 1e-6,
                cutoff_eli_resp = 1 - 1e-6)
  }
  expect_paired(all_in(sim_tite_boin_et), "TITE-BOIN-ET")
  for (f in list(sim_bf_boin_et, sim_mab_boin)) {
    x <- all_in(f)
    n <- rep(36, 25)
    expect_equal(rowSums(x$n_pts) - rowSums(x$n_bf), n)
    expect_equal(rowSums(x$n_tox) - rowSums(x$n_tox_bf),
                 paired_count("tox", n))
  }
})

test_that("the designs for two drugs use the same patients", {
  p <- matrix(0.3, 2, 3)
  expect_paired(paired_flat(sim_comb_boin, p_true = p), "combination")
  expect_paired(paired_flat(sim_comb_boin12, p_true = p), "Comb-BOIN12")
  expect_paired(paired_flat(sim_tite_comb_boin12, p_true = p),
                "TITE-Comb-BOIN12")
  # Every subtrial has its own patients.
  first <- function(x) {
    k <- x$n_subtrials == 1
    expect_true(any(k))
    n <- rowSums(x$n_pts)
    expect_equal(rowSums(x$n_tox)[k], paired_count("tox", n)[k])
  }
  first(paired_flat(sim_waterfall, p_true = p, n_cohort = NULL))
  first(paired_flat(sim_boin_etc, p_true = p, cutoff_eli = 0.8))
  x <- paired_flat(sim_boin_mc, p_true = matrix(0.3, 4, 3),
                   comb_start = "lowest")
  two <- x$n_subtrials == 2
  expect_true(any(two))
  n <- rowSums(x$n_pts[, , 1])
  bf <- rowSums(x$n_bf[, , 1])
  expect_equal(rowSums(x$n_tox[, , 1]), paired_count("tox", n - bf, bf))
})

test_that("the first stage of a two-stage design has its own patients", {
  boundary <- two_stage_boundary(
    h0 = c(0.10, 0.15, 0.30, 0.45), h1 = c(0.05, 0.45, 0.15, 0.35),
    looks = c(18, 24, 30, 36)
  )
  x <- paired_flat(sim_two_stage_bf_boin_et, boundary = boundary)
  bf <- rowSums(x$n_bf)
  expect_equal(rowSums(x$n_tox_stage1),
               paired_count("tox", rowSums(x$n_stage1) - bf, bf))
  x <- paired_flat(sim_bard)
  k <- rowSums(x$n_stage2) == 0
  expect_true(any(k))
  bf <- rowSums(x$n_bf)
  expect_equal(rowSums(x$n_tox)[k],
               paired_count("tox", rowSums(x$n_stage1) - bf, bf)[k])
})

test_that("a design that decides like another gives the same trials", {
  p <- c(0.05, 0.12, 0.30, 0.45, 0.60)
  run <- function(f, ...) {
    f(target = 0.30, p_true = p, n_cohort = 10, cohort_size = 3,
      n_trials = 200, seed = 4, keep_trials = TRUE, paired = TRUE, ...)
  }
  boin <- run(sim_boin)
  # Without prior information iBOIN is BOIN.
  iboin <- run(sim_iboin, skeleton = c(0.1, 0.2, 0.3, 0.4, 0.5),
               prior_ess = 0)
  expect_identical(iboin$trials$n_pts, boin$trials$n_pts)
  expect_identical(iboin$trials$mtd, boin$trials$mtd)
  # Without backfilling BF-BOIN is BOIN with its arrivals.
  bf <- run(sim_bf_boin, p_resp = rep(0, 5), window = 1, accrual_rate = 3,
            n_cap = 12)
  expect_equal(unname(bf$trials$n_pts), unname(boin$trials$n_pts))
})

test_that("pairing changes the random numbers but not the design", {
  p <- c(0.10, 0.25, 0.40, 0.55)
  run <- function(paired, seed) {
    sim_boin(target = 0.25, p_true = p, n_cohort = 10, cohort_size = 3,
             n_trials = 20000, seed = seed, paired = paired)
  }
  a <- run(TRUE, 1)
  b <- run(FALSE, 2)
  expect_true(a$settings$paired)
  expect_false(b$settings$paired)
  q <- (a$sel_percent + b$sel_percent) / 200
  expect_true(all(abs(a$sel_percent - b$sel_percent) <
                    4 * 100 * sqrt(2 * q * (1 - q) / 20000)))
  # The key comes from the seed, and the generator is left as it was.
  set.seed(8)
  before <- .Random.seed
  expect_identical(run(TRUE, 1)$n_pts_dose, a$n_pts_dose)
  expect_identical(.Random.seed, before)
  # Without a seed the key comes from the current state.
  set.seed(8)
  one <- run(TRUE, NULL)$n_pts_dose
  two <- run(TRUE, NULL)$n_pts_dose
  expect_false(identical(one, two))
  set.seed(8)
  expect_identical(run(TRUE, NULL)$n_pts_dose, one)
})

test_that("every simulating function has the argument at its end", {
  all <- getNamespaceExports("simFastBOIN")
  all <- all[grepl("^sim_|_simulate$", all)]
  # The 3+3 design has exact values, from oc_3p3().
  has <- vapply(all, function(f) {
    args <- formals(getExportedValue("simFastBOIN", f))
    identical(names(args)[length(args)], "paired") &&
      identical(args[["paired"]], FALSE)
  }, logical(1))
  expect_identical(all[!has], "sim_3p3")
  expect_gte(sum(has), 70L)
})
