// Rcpp glue for the core algorithm of the BOIN-MC design. The algorithm itself
// lives in boin_mc_core.h so that it can be compiled and verified outside of R
// as well.
//
// Trial data are three-dimensional arrays with dimensions (trial, level of
// drug A, level of drug B), stored as R stores them. The first level of drug B
// is drug A alone.

#include <Rcpp.h>
#include "engine_rng.h"
#include "boin_mc_core.h"

using namespace Rcpp;

namespace {

IntegerVector mc_dims(int n_trials, int n_rows, int n_cols) {
  return IntegerVector::create(n_trials, n_rows, n_cols);
}

// The rules of the subtrials and of the selection.
simfastboin::McDesign mc_design(List rules) {
  simfastboin::McDesign des;
  simfastboin::BfEtDesign& rule = des.rule;
  rule.target = as<double>(rules["target"]);
  rule.lambda1 = as<double>(rules["lambda1"]);
  rule.lambda2 = as<double>(rules["lambda2"]);
  rule.n_elim = as<int>(rules["n_elimination"]);
  rule.tox_ok = as<std::vector<int> >(rules["tox_ok"]);
  rule.max_n = as<int>(rules["max_n"]);
  rule.psi00 = as<double>(rules["psi00"]);
  rule.psi01 = as<double>(rules["psi01"]);
  rule.psi10 = as<double>(rules["psi10"]);
  rule.psi11 = as<double>(rules["psi11"]);
  des.resp_ok_mono = as<std::vector<int> >(rules["resp_ok_mono"]);
  des.resp_ok_comb = as<std::vector<int> >(rules["resp_ok_comb"]);
  des.cutoff_eli = as<double>(rules["cutoff_eli"]);
  des.start_lowest = as<bool>(rules["start_lowest"]);
  des.compat = as<bool>(rules["compatible"]);
  return des;
}

}  // namespace

// [[Rcpp::export]]
List boin_mc_simulate_cpp(int n_trials, List rules, List design, List timing,
                          double paired_key) {

  simfastboin::McDesign des = mc_design(rules);
  des.n_rows = as<int>(design["n_rows"]);
  des.n_cols = as<int>(design["n_cols"]);
  des.p_true = as<std::vector<double> >(design["p_true"]);
  des.p_resp = as<std::vector<double> >(design["p_resp"]);
  des.eta1_mono = as<double>(design["eta1_mono"]);
  des.eta1_comb = as<double>(design["eta1_comb"]);
  simfastboin::BfEtDesign& rule = des.rule;
  rule.resp_cor = as<double>(design["resp_cor"]);
  rule.cohort_size = as<std::vector<int> >(design["cohort_size"]);
  rule.start_dose = 1;
  rule.n_stop = as<int>(design["n_earlystop"]);
  rule.suspend = 0.0;
  rule.extension = as<double>(design["backfill_extension"]);
  rule.no_backfill = !as<bool>(design["backfill"]);
  rule.shared_resp_n = des.compat;
  rule.lower_if_toxic = !des.compat;
  rule.stop_if_futile = !des.compat;

  simfastboin::EtTiming& tm = des.tm;
  tm.window = as<double>(timing["window"]);
  tm.resp_window = as<double>(timing["resp_window"]);
  tm.accrual_rate = as<double>(timing["accrual_rate"]);
  tm.arrival = as<int>(timing["arrival"]);
  tm.event_time = as<int>(timing["event_time"]);
  tm.shape_t = as<std::vector<double> >(timing["shape_t"]);
  tm.scale_t = as<std::vector<double> >(timing["scale_t"]);
  tm.shape_e = as<std::vector<double> >(timing["shape_e"]);
  tm.scale_e = as<std::vector<double> >(timing["scale_e"]);
  tm.min_share = 0.0;

  const int n_cells = des.n_rows * des.n_cols;
  IntegerVector n_pts(n_trials * n_cells), n_bf(n_trials * n_cells),
    n_tox(n_trials * n_cells), n_resp(n_trials * n_cells);
  IntegerVector mtd(n_trials), obd(n_trials), start(n_trials), step(n_trials),
    n_subtrials(n_trials), stop_code(n_trials);
  NumericVector duration(n_trials), duration_mono(n_trials);
  simfastboin::McTrial trial;
  simfastboin::EngineRng rng(paired_key);

  for (int t = 0; t < n_trials; ++t) {
    rng.start_trial(t);
    if (t % 1000 == 0) checkUserInterrupt();
    simfastboin::mc_simulate_one(des, rng, trial);
    for (int c = 0; c < n_cells; ++c) {
      n_pts[t + n_trials * c] = trial.n[c];
      n_bf[t + n_trials * c] = trial.nb[c];
      n_tox[t + n_trials * c] = trial.y[c];
      n_resp[t + n_trials * c] = trial.x[c];
    }
    mtd[t] = trial.mtd;
    obd[t] = trial.obd;
    start[t] = trial.start;
    step[t] = trial.step;
    n_subtrials[t] = trial.n_subtrials;
    stop_code[t] = trial.stop_code;
    duration[t] = trial.duration;
    duration_mono[t] = trial.duration_mono;
  }
  const IntegerVector dims = mc_dims(n_trials, des.n_rows, des.n_cols);
  n_pts.attr("dim") = dims;
  n_bf.attr("dim") = dims;
  n_tox.attr("dim") = dims;
  n_resp.attr("dim") = dims;

  return List::create(
    _["n_pts"] = n_pts,
    _["n_bf"] = n_bf,
    _["n_tox"] = n_tox,
    _["n_resp"] = n_resp,
    _["mono_mtd"] = mtd,
    _["mono_obd"] = obd,
    _["start"] = start,
    _["step"] = step,
    _["n_subtrials"] = n_subtrials,
    _["stop_code"] = stop_code,
    _["duration"] = duration,
    _["duration_mono"] = duration_mono
  );
}

// [[Rcpp::export]]
List boin_mc_select_cpp(IntegerVector n_pts, IntegerVector n_tox,
                        IntegerVector n_resp, LogicalVector early_stop,
                        List rules) {

  const simfastboin::McDesign des = mc_design(rules);
  const IntegerVector dims = n_pts.attr("dim");
  const int n_trials = dims[0];
  const int n_rows = dims[1];
  const int n_cols = dims[2];
  const int n_cells = n_rows * n_cols;

  IntegerVector obd_a(n_trials, NA_INTEGER), obd_b(n_trials, NA_INTEGER);
  IntegerVector mtd_a(n_trials * n_cols, NA_INTEGER);
  NumericVector utility(n_trials * n_cells, NA_REAL);
  NumericVector tox_est(n_trials * n_cells);
  int not_converged = 0;
  std::vector<int> n(n_cells), y(n_cells), x(n_cells), mtdc;
  std::vector<double> iso, util(n_cells);

  for (int t = 0; t < n_trials; ++t) {
    for (int c = 0; c < n_cells; ++c) {
      n[c] = n_pts[t + n_trials * c];
      y[c] = n_tox[t + n_trials * c];
      x[c] = n_resp[t + n_trials * c];
    }
    bool converged = true;
    const int pick = simfastboin::mc_select(
      n, y, x, n_rows, n_cols, des.rule, des.resp_ok_mono, des.resp_ok_comb,
      des.compat, iso, mtdc, util, converged);
    if (!converged) ++not_converged;
    for (int c = 0; c < n_cells; ++c) {
      tox_est[t + n_trials * c] = iso[c];
      if (n[c] > 0) utility[t + n_trials * c] = util[c];
    }
    for (int b = 0; b < n_cols; ++b) {
      if (mtdc[b] > 0) mtd_a[t + n_trials * b] = mtdc[b];
    }
    if (pick >= 0 && !early_stop[t]) {
      obd_a[t] = pick % n_rows + 1;
      obd_b[t] = pick / n_rows;
    }
  }
  utility.attr("dim") = mc_dims(n_trials, n_rows, n_cols);
  tox_est.attr("dim") = mc_dims(n_trials, n_rows, n_cols);
  mtd_a.attr("dim") = IntegerVector::create(n_trials, n_cols);

  return List::create(
    _["obd_a"] = obd_a,
    _["obd_b"] = obd_b,
    _["mtd_a"] = mtd_a,
    _["tox_est"] = tox_est,
    _["utility"] = utility,
    _["not_converged"] = not_converged
  );
}

// [[Rcpp::export]]
List boin_mc_next_cpp(IntegerMatrix n_pts, IntegerMatrix n_tox,
                      IntegerMatrix n_resp, List rules) {

  simfastboin::McDesign des = mc_design(rules);
  const int n_rows = n_pts.nrow();
  const int top_b = n_pts.ncol() - 1;
  const std::vector<int> n(n_pts.begin(), n_pts.end());
  const std::vector<int> y(n_tox.begin(), n_tox.end());
  const std::vector<int> x(n_resp.begin(), n_resp.end());

  int mtd = 0, obd = 0, start = 0, step = 0, stop_code = -1;
  std::vector<int> path;
  const std::vector<int> n0(n.begin(), n.begin() + n_rows);
  const std::vector<int> y0(y.begin(), y.begin() + n_rows);
  const std::vector<int> x0(x.begin(), x.begin() + n_rows);
  if (n[0] == 0) {
    path = simfastboin::mc_path_a(1, n_rows, 0, n_rows);
  } else {
    des.rule.resp_ok = des.resp_ok_mono;
    if (!simfastboin::mc_all_excluded(n0, y0, x0, des.rule)) {
      simfastboin::mc_mono_doses(n0, y0, x0, des.rule, des.cutoff_eli, false,
                                 mtd, obd);
    }
    if (obd == 0) {
      stop_code = simfastboin::MC_STOP_NO_MONO_OBD;
    } else {
      start = simfastboin::mc_start_level(mtd, obd, des.start_lowest);
      const std::vector<int> s2 = simfastboin::mc_path_s2(start, mtd, n_rows,
                                                          top_b);
      if (n[s2[0]] == 0) {
        path = s2;
      } else {
        std::vector<int> n2, y2, x2;
        for (std::size_t k = 0; k < s2.size(); ++k) {
          n2.push_back(n[s2[k]]);
          y2.push_back(y[s2[k]]);
          x2.push_back(x[s2[k]]);
        }
        des.rule.resp_ok = des.resp_ok_comb;
        if (simfastboin::mc_all_excluded(n2, y2, x2, des.rule)) {
          stop_code = simfastboin::MC_STOP_COMB_EXCLUDED;
        } else {
          path = simfastboin::mc_next_path(n, y, start, mtd, n_rows, top_b,
                                           des.rule.lambda1, false, step);
          if (path.empty()) stop_code = simfastboin::MC_STOP_COMPLETED;
        }
      }
    }
  }

  IntegerMatrix cells(path.size(), 2);
  for (std::size_t k = 0; k < path.size(); ++k) {
    cells(k, 0) = path[k] % n_rows + 1;
    cells(k, 1) = path[k] / n_rows;
  }
  return List::create(
    _["path"] = cells,
    _["mono_mtd"] = mtd,
    _["mono_obd"] = obd,
    _["start"] = start,
    _["step"] = step,
    _["stop_code"] = stop_code
  );
}
