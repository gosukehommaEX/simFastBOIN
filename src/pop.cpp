// Rcpp glue for the posterior predictive (PoP) design, see pop_core.h.

#include <Rcpp.h>
#include "engine_rng.h"
#include "pop_core.h"
#include "truth_rows.h"

using namespace Rcpp;

// [[Rcpp::export]]
List pop_simulate_cpp(int n_trials, NumericMatrix p_true,
                      IntegerVector cohort_size, int start_dose,
                      bool titration, int n_earlystop, bool early_stop_simple,
                      IntegerVector b_esc, IntegerVector b_deesc,
                      IntegerVector b_low, IntegerVector b_elim,
                      int max_total_pts, double paired_key) {
  const int n_doses = p_true.ncol();
  std::vector<double> p;
  simfastboin::TruthRows truth(n_trials);
  truth.bind(p_true, p);
  const std::vector<int> cs(cohort_size.begin(), cohort_size.end());
  simfastboin::PopRules rules;
  rules.esc.assign(b_esc.begin(), b_esc.end());
  rules.deesc.assign(b_deesc.begin(), b_deesc.end());
  rules.low.assign(b_low.begin(), b_low.end());
  rules.elim.assign(b_elim.begin(), b_elim.end());

  IntegerMatrix n_pts(n_trials, n_doses);
  IntegerMatrix n_tox(n_trials, n_doses);
  LogicalMatrix eliminated(n_trials, n_doses);
  LogicalMatrix subtherapeutic(n_trials, n_doses);
  IntegerVector cohorts_used(n_trials);
  IntegerVector stop_code(n_trials);

  std::vector<int> nn(n_doses), yy(n_doses);
  std::vector<char> state(n_doses);
  simfastboin::EngineRng rng(paired_key);

  for (int t = 0; t < n_trials; ++t) {
    rng.start_trial(t);
    truth.load(t);
    int used = 0;
    int code = 0;
    simfastboin::pop_simulate_one(p, cs, start_dose, titration, n_earlystop,
                                  early_stop_simple, rules, max_total_pts,
                                  rng, nn, yy, state, used, code);
    for (int j = 0; j < n_doses; ++j) {
      n_pts(t, j) = nn[j];
      n_tox(t, j) = yy[j];
      eliminated(t, j) = (state[j] == simfastboin::POP_TOO_TOXIC);
      subtherapeutic(t, j) = (state[j] == simfastboin::POP_SUBTHERAPEUTIC);
    }
    cohorts_used[t] = used;
    stop_code[t] = code;
  }

  return List::create(
    _["n_pts"] = n_pts,
    _["n_tox"] = n_tox,
    _["eliminated"] = eliminated,
    _["subtherapeutic"] = subtherapeutic,
    _["cohorts_used"] = cohorts_used,
    _["stop_code"] = stop_code
  );
}
