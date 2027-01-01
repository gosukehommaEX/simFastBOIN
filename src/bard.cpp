// Rcpp glue for the second stage of the BARD design and for the selection of
// its optimal biological dose. The algorithms live in bard_core.h so that they
// can be compiled and verified outside of R as well.

#include <Rcpp.h>
#include "engine_rng.h"
#include "bard_core.h"
#include "truth_rows.h"

using namespace Rcpp;

namespace {

// The rules of the selection of the OBD.
void bard_rules(List rules, simfastboin::BardDesign& des) {
  des.utility = as<std::vector<double> >(rules["utility"]);
  des.prior_utility = as<double>(rules["prior_utility"]);
  des.margin = as<double>(rules["margin"]);
  des.cutoff_tox = as<double>(rules["cutoff_eli"]);
  des.cutoff_resp = as<double>(rules["cutoff_eli_resp"]);
  des.max_n = as<int>(rules["max_n"]);
  des.prob_toxic = as<std::vector<double> >(rules["prob_toxic"]);
  des.prob_futile = as<std::vector<double> >(rules["prob_futile"]);
}

IntegerVector bard_na_dose(int n) { return IntegerVector(n, NA_INTEGER); }

}  // namespace

// n_outcome is an array with dimensions (trial, dose, outcome); mtd holds the
// MTD of each trial, NA for none, and duration the end of the first stage.
// [[Rcpp::export]]
List bard_stage2_cpp(IntegerVector n_outcome, IntegerVector mtd,
                     NumericVector duration, List rules, List stage2,
                     double stream_seed, double paired_key) {
  simfastboin::BardDesign des;
  bard_rules(rules, des);
  const int n_trials = mtd.size();
  simfastboin::TruthRows truth(n_trials);
  des.n_doses = as<int>(stage2["n_doses"]);
  des.n2 = as<int>(stage2["n2"]);
  des.combine = as<bool>(stage2["combine"]);
  des.randomization = as<int>(stage2["randomization"]);
  des.prob_min = as<double>(stage2["prob_min"]);
  des.n_factors = as<int>(stage2["n_factors"]);
  des.balanced = as<std::vector<int> >(stage2["balanced"]);
  des.profile_cum = as<std::vector<double> >(stage2["profile_cum"]);
  truth.bind(as<NumericMatrix>(stage2["cum_resp"]), des.cum_resp);
  truth.bind(as<NumericMatrix>(stage2["cum_no_resp"]), des.cum_no_resp);
  truth.bind(as<NumericMatrix>(stage2["p_resp"]), des.p_resp);
  truth.bind(as<NumericMatrix>(stage2["p_dlt_resp"]), des.p_dlt_resp);
  truth.bind(as<NumericMatrix>(stage2["p_dlt_no_resp"]), des.p_dlt_no_resp);
  des.accrual = as<int>(stage2["accrual"]);
  des.accrual_rate = as<double>(stage2["accrual_rate"]);
  des.follow_up = as<double>(stage2["follow_up"]);

  const int n_doses = des.n_doses;
  const int n_out = simfastboin::BARD_OUTCOMES;
  IntegerMatrix n_new(n_trials, n_doses), new_tox(n_trials, n_doses),
    new_resp(n_trials, n_doses);
  IntegerVector final_outcome(n_trials * 2 * n_out);
  IntegerVector with_factor(n_trials * 2 * des.n_factors);
  IntegerVector obd_margin = bard_na_dose(n_trials);
  IntegerVector obd_utility = bard_na_dose(n_trials);
  IntegerVector n_arms(n_trials);
  NumericVector total_duration = clone(duration);

  const std::uint64_t seed64 =
    static_cast<std::uint64_t>(static_cast<std::int64_t>(stream_seed));
  simfastboin::EngineRng engine(paired_key);
  simfastboin::SideRng rng(seed64 ^ simfastboin::BARD_STREAM_KEY, engine);
  std::vector<int> stage1(n_doses * n_out);
  simfastboin::BardResult res;

  for (int t = 0; t < n_trials; ++t) {
    if (t % 1000 == 0) checkUserInterrupt();
    if (mtd[t] == NA_INTEGER) continue;
    rng.start_trial(t);
    truth.load(t);
    for (int j = 0; j < n_doses; ++j) {
      for (int h = 0; h < n_out; ++h) {
        stage1[j * n_out + h] = n_outcome[t + n_trials * (j + n_doses * h)];
      }
    }
    simfastboin::bard_stage2(des, &stage1[0], mtd[t] - 1, duration[t], rng,
                             res);
    n_arms[t] = res.n_arms;
    total_duration[t] = res.duration;
    for (int a = 0; a < res.n_arms; ++a) {
      const int j = res.arm[a].dose;
      n_new(t, j) = res.n_new[a];
      new_tox(t, j) = res.new_tox[a];
      new_resp(t, j) = res.new_resp[a];
      for (int h = 0; h < n_out; ++h) {
        final_outcome[t + n_trials * (a + 2 * h)] = res.arm[a].outcome[h];
      }
      for (int k = 0; k < des.n_factors; ++k) {
        with_factor[t + n_trials * (a + 2 * k)] = res.arm[a].with_factor[k];
      }
    }
    if (res.sel.obd_margin >= 0) {
      obd_margin[t] = res.arm[res.sel.obd_margin].dose + 1;
      obd_utility[t] = res.arm[res.sel.obd_utility].dose + 1;
    }
  }
  final_outcome.attr("dim") = IntegerVector::create(n_trials, 2, n_out);
  with_factor.attr("dim") = IntegerVector::create(n_trials, 2, des.n_factors);

  return List::create(
    _["n_new"] = n_new,
    _["new_tox"] = new_tox,
    _["new_resp"] = new_resp,
    _["n_arms"] = n_arms,
    _["outcome"] = final_outcome,
    _["with_factor"] = with_factor,
    _["obd_margin"] = obd_margin,
    _["obd_utility"] = obd_utility,
    _["duration"] = total_duration
  );
}

// Selection of the OBD in completed trials. n_outcome is an array with
// dimensions (trial, dose, outcome) with one or two doses.
// [[Rcpp::export]]
List bard_select_cpp(IntegerVector n_outcome, int n_trials, int n_arms,
                     List rules) {
  simfastboin::BardDesign des;
  bard_rules(rules, des);
  const int n_out = simfastboin::BARD_OUTCOMES;
  IntegerVector obd_margin = bard_na_dose(n_trials);
  IntegerVector obd_utility = bard_na_dose(n_trials);
  NumericMatrix prob_toxic(n_trials, n_arms), prob_futile(n_trials, n_arms),
    utility(n_trials, n_arms);
  LogicalMatrix admissible(n_trials, n_arms);
  int outcome[2][simfastboin::BARD_OUTCOMES] = {{0, 0, 0, 0}, {0, 0, 0, 0}};
  for (int t = 0; t < n_trials; ++t) {
    for (int a = 0; a < n_arms; ++a) {
      for (int h = 0; h < n_out; ++h) {
        outcome[a][h] = n_outcome[t + n_trials * (a + n_arms * h)];
      }
    }
    const simfastboin::BardSelection sel =
      simfastboin::bard_select(des, n_arms, outcome);
    if (sel.obd_margin >= 0) {
      obd_margin[t] = sel.obd_margin + 1;
      obd_utility[t] = sel.obd_utility + 1;
    }
    for (int a = 0; a < n_arms; ++a) {
      const bool treated = sel.prob_toxic[a] == sel.prob_toxic[a];
      prob_toxic(t, a) = treated ? sel.prob_toxic[a] : NA_REAL;
      prob_futile(t, a) = treated ? sel.prob_futile[a] : NA_REAL;
      utility(t, a) = treated ? sel.utility[a] : NA_REAL;
      admissible(t, a) = sel.admissible[a];
    }
  }
  return List::create(
    _["obd_margin"] = obd_margin,
    _["obd_utility"] = obd_utility,
    _["admissible"] = admissible,
    _["prob_toxic"] = prob_toxic,
    _["prob_futile"] = prob_futile,
    _["utility"] = utility
  );
}
