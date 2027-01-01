// Rcpp glue for the core algorithms of the PKBOIN-12 and TITE-PKBOIN-12
// designs. The algorithms themselves live in pkboin12_core.h so that they can
// be compiled and verified outside of R as well.

#include <Rcpp.h>
#include "engine_rng.h"
#include "pkboin12_core.h"
#include "truth_rows.h"

using namespace Rcpp;

namespace {

// Upper tail Pr(Beta(a, b) > q), or with a fifth argument either tail.
struct RPbetaPk12 {
  double operator()(double q, double a, double b) const {
    return R::pbeta(q, a, b, 0, 0);
  }
  double operator()(double q, double a, double b, bool lower) const {
    return R::pbeta(q, a, b, lower ? 1 : 0, 0);
  }
};

std::vector<double> pk12_numbers(const List& x, const char* name) {
  return as<std::vector<double> >(x[name]);
}

// The BOIN12 part of the design from the list made by pkboin12_settings().
simfastboin::B12Design make_pk12_b12(const List& x) {
  simfastboin::B12Design des;
  des.p_true = pk12_numbers(x, "p_true");
  des.p_resp = pk12_numbers(x, "p_resp");
  des.cor_type = simfastboin::ET_COR_COPULA;
  des.resp_cor = as<double>(x["resp_cor"]);
  des.cohort_size = as<std::vector<int> >(x["cohort_size"]);
  des.start_dose = as<int>(x["start_dose"]);
  des.n_earlystop = as<int>(x["n_earlystop"]);
  des.early_stop_simple = as<int>(x["early_stop_simple"]);
  des.n_star = as<int>(x["n_star"]);
  des.n_explore = as<int>(x["n_explore"]);
  des.tie_random = as<int>(x["tie_random"]);
  des.stop_no_candidate = 0;
  des.explore_admissible_only = 0;
  des.lambda_e = as<double>(x["lambda_e"]);
  des.lambda_d = as<double>(x["lambda_d"]);
  des.psi00 = as<double>(x["psi00"]);
  des.psi11 = as<double>(x["psi11"]);
  des.alpha = as<double>(x["alpha"]);
  des.beta = as<double>(x["beta"]);
  des.u_benchmark = as<double>(x["u_benchmark"]);
  des.max_n = as<int>(x["max_n"]);
  des.tox_ok = as<std::vector<int> >(x["tox_ok"]);
  des.resp_ok = as<std::vector<int> >(x["resp_ok"]);
  return des;
}

simfastboin::Pk12Design make_pk12(const List& x) {
  simfastboin::Pk12Design pk;
  pk.pk_true = pk12_numbers(x, "pk_true");
  pk.cv = as<double>(x["pk_cv"]);
  pk.effect = as<double>(x["pk_effect"]);
  pk.pk_target = as<double>(x["pk_target"]);
  pk.cut = as<double>(x["pk_cut"]);
  pk.cutoff = as<double>(x["cutoff_eli_pk"]);
  pk.n_eli = as<int>(x["n_eli_pk"]);
  return pk;
}

}  // namespace

// Simulate PKBOIN-12 trials, or with a non-empty list `timing`
// TITE-PKBOIN-12 trials.
// [[Rcpp::export]]
List pkboin12_simulate_cpp(int n_trials, List design, List pk_part,
                           List timing,
                           double paired_key) {
  simfastboin::TruthRows truth(n_trials);
  simfastboin::Pk12Design pk = make_pk12(pk_part);
  truth.bind(as<NumericMatrix>(pk_part["pk_true"]), pk.pk_true);
  simfastboin::Tb12Design des;
  des.b12 = make_pk12_b12(design);
  truth.bind(as<NumericMatrix>(design["p_true"]), des.b12.p_true);
  truth.bind(as<NumericMatrix>(design["p_resp"]), des.b12.p_resp);
  des.target = as<double>(design["target"]);
  des.target_resp = as<double>(design["target_resp"]);
  des.cutoff_eli = as<double>(design["cutoff_eli"]);
  des.cutoff_eli_resp = as<double>(design["cutoff_eli_resp"]);
  des.pending = simfastboin::TB12_PENDING_CONDITIONAL;

  const bool tite = timing.size() > 0;
  simfastboin::EtTiming tm;
  if (tite) {
    des.pending = as<int>(timing["pending"]);
    tm.window = as<double>(timing["window"]);
    tm.resp_window = as<double>(timing["resp_window"]);
    tm.accrual_rate = as<double>(timing["accrual_rate"]);
    tm.arrival = as<int>(timing["arrival"]);
    tm.event_time = as<int>(timing["event_time"]);
    simfastboin::bind_timing(truth, timing, tm);
    tm.min_share = as<double>(timing["min_completed_share"]);
  }

  const int n_doses = static_cast<int>(des.b12.p_true.size());
  IntegerMatrix n_pts(n_trials, n_doses);
  IntegerMatrix n_tox(n_trials, n_doses);
  IntegerMatrix n_resp(n_trials, n_doses);
  IntegerMatrix n_tox_resp(n_trials, n_doses);
  NumericMatrix pk_mean(n_trials, n_doses);
  LogicalMatrix pk_excluded(n_trials, n_doses);
  IntegerVector cohorts_used(n_trials);
  IntegerVector stop_code(n_trials);
  NumericVector duration(tite ? n_trials : 0);

  std::vector<int> nn(n_doses), yy(n_doses), xx(n_doses), zz(n_doses);
  std::vector<simfastboin::Tb12Patient> pts;
  simfastboin::Pk12Result res;
  simfastboin::EngineRng rng(paired_key);
  RPbetaPk12 pb;

  for (int t = 0; t < n_trials; ++t) {
    rng.start_trial(t);
    truth.load(t);
    if (tite) {
      simfastboin::pk12_simulate_tite_one(des, pk, tm, rng, pb, pts, nn, yy,
                                          xx, zz, res);
      duration[t] = res.duration;
    } else {
      simfastboin::pk12_simulate_one(des.b12, pk, rng, pb, nn, yy, xx, zz,
                                     res);
    }
    for (int j = 0; j < n_doses; ++j) {
      n_pts(t, j) = nn[j];
      n_tox(t, j) = yy[j];
      n_resp(t, j) = xx[j];
      n_tox_resp(t, j) = zz[j];
      pk_mean(t, j) = nn[j] > 0 ? res.pks[j].mean : NA_REAL;
      pk_excluded(t, j) = res.pk_out[j] != 0;
    }
    cohorts_used[t] = res.cohorts_used;
    stop_code[t] = res.stop_code;
  }

  return List::create(
    _["n_pts"] = n_pts,
    _["n_tox"] = n_tox,
    _["n_resp"] = n_resp,
    _["n_tox_resp"] = n_tox_resp,
    _["pk_mean"] = pk_mean,
    _["pk_excluded"] = pk_excluded,
    _["cohorts_used"] = cohorts_used,
    _["stop_code"] = stop_code,
    _["duration"] = duration
  );
}

// [[Rcpp::export]]
List pkboin12_select_obd_cpp(IntegerMatrix n_pts, IntegerMatrix n_tox,
                             IntegerMatrix n_resp, IntegerMatrix n_tox_resp,
                             NumericMatrix pk_mean, LogicalMatrix pk_excluded,
                             LogicalVector early_stop, List design,
                             double pk_target, int min_rule, int est) {
  const int n_trials = n_pts.nrow();
  const int n_doses = n_pts.ncol();
  simfastboin::B12Design des;
  des.psi00 = as<double>(design["psi00"]);
  des.psi11 = as<double>(design["psi11"]);
  des.alpha = as<double>(design["alpha"]);
  des.beta = as<double>(design["beta"]);
  des.u_benchmark = as<double>(design["u_benchmark"]);
  des.max_n = as<int>(design["max_n"]);
  des.tox_ok = as<std::vector<int> >(design["tox_ok"]);
  des.resp_ok = as<std::vector<int> >(design["resp_ok"]);
  const double target = as<double>(design["target"]);
  RPbetaPk12 pb;

  IntegerVector obd(n_trials);
  IntegerVector lowest(n_trials);
  IntegerVector reason(n_trials);
  NumericMatrix utility(n_trials, n_doses);

  std::vector<int> nn(n_doses), yy(n_doses), xx(n_doses), zz(n_doses);
  std::vector<int> out(n_doses);
  std::vector<double> mean(n_doses), util(n_doses);

  for (int t = 0; t < n_trials; ++t) {
    for (int j = 0; j < n_doses; ++j) {
      nn[j] = n_pts(t, j);
      yy[j] = n_tox(t, j);
      xx[j] = n_resp(t, j);
      zz[j] = n_tox_resp(t, j);
      mean[j] = pk_mean(t, j);
      out[j] = pk_excluded(t, j) == TRUE ? 1 : 0;
      util[j] = NA_REAL;
    }
    int why = 0;
    int low = 0;
    const int pick = simfastboin::pk12_select_obd_one(
      &nn[0], &yy[0], &xx[0], &zz[0], &mean[0], &out[0], n_doses,
      early_stop[t] == TRUE, des, target, pk_target, min_rule, est, pb, why,
      &util[0], low);
    obd[t] = pick == 0 ? NA_INTEGER : pick;
    lowest[t] = low == 0 ? NA_INTEGER : low;
    reason[t] = why;
    for (int j = 0; j < n_doses; ++j) utility(t, j) = util[j];
  }

  return List::create(
    _["obd"] = obd,
    _["lowest_dose"] = lowest,
    _["reason"] = reason,
    _["utility"] = utility
  );
}
