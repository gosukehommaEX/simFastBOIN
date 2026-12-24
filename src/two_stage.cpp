// Rcpp glue for the seamless two-stage design with backfill and joint
// monitoring and for its stopping boundaries. The algorithms themselves live
// in two_stage_core.h and bop2_fe_core.h so that they can be compiled and
// verified outside of R as well.

#include <Rcpp.h>
#include "two_stage_core.h"

using namespace Rcpp;

namespace {

// Draws one uniform variate from R's random number stream.
struct RUnifTs {
  double operator()() { return unif_rand(); }
};

// The posterior probabilities at the looks, one list entry per look.
simfastboin::BopPosterior make_posterior(IntegerVector looks, List resp,
                                         List tox) {
  simfastboin::BopPosterior post;
  post.looks.assign(looks.begin(), looks.end());
  for (int k = 0; k < looks.size(); ++k) {
    post.resp.push_back(as<std::vector<double> >(resp[k]));
    post.tox.push_back(as<std::vector<double> >(tox[k]));
  }
  return post;
}

NumericVector oc_vector(const simfastboin::BopOc& oc) {
  return NumericVector::create(
    _["reject"] = oc.reject, _["early_futility"] = oc.early_fut,
    _["early_efficacy"] = oc.early_eff, _["mean_n"] = oc.mean_n);
}

}  // namespace

// [[Rcpp::export]]
List bop2_fe_search_cpp(IntegerVector looks,
                        List post_resp,
                        List post_tox,
                        NumericVector h0,
                        NumericVector h1,
                        double type1,
                        NumericVector lambda,
                        NumericVector gamma,
                        NumericVector eta) {
  const simfastboin::BopPosterior post = make_posterior(looks, post_resp,
                                                        post_tox);
  double best_lambda = 0.0, best_gamma = 0.0, best_eta = 0.0;
  const bool found = simfastboin::bop_search(
    post, as<std::vector<double> >(h0), as<std::vector<double> >(h1), type1,
    as<std::vector<double> >(lambda), as<std::vector<double> >(gamma),
    as<std::vector<double> >(eta), best_lambda, best_gamma, best_eta);
  if (!found) return List::create(_["found"] = false);
  const simfastboin::BopBounds b = simfastboin::bop_bounds(
    post, best_lambda, best_gamma, best_eta);
  return List::create(
    _["found"] = true,
    _["lambda"] = best_lambda,
    _["gamma"] = best_gamma,
    _["eta"] = best_eta,
    _["fut_resp"] = b.fut_resp,
    _["fut_tox"] = b.fut_tox,
    _["eff_resp"] = b.eff_resp,
    _["eff_tox"] = b.eff_tox
  );
}

// [[Rcpp::export]]
NumericVector bop2_fe_oc_cpp(IntegerVector looks,
                             IntegerVector fut_resp,
                             IntegerVector fut_tox,
                             IntegerVector eff_resp,
                             IntegerVector eff_tox,
                             NumericVector theta) {
  simfastboin::BopBounds b;
  b.fut_resp.assign(fut_resp.begin(), fut_resp.end());
  b.fut_tox.assign(fut_tox.begin(), fut_tox.end());
  b.eff_resp.assign(eff_resp.begin(), eff_resp.end());
  b.eff_tox.assign(eff_tox.begin(), eff_tox.end());
  const std::vector<int> n(looks.begin(), looks.end());
  return oc_vector(simfastboin::bop_oc(
    b, n, simfastboin::bop_increments(n, as<std::vector<double> >(theta))));
}

// [[Rcpp::export]]
List two_stage_simulate_cpp(int n_trials, List design, List timing) {

  simfastboin::TwoStageDesign des;
  simfastboin::BfEtDesign& bf = des.bf;
  bf.p_true = as<std::vector<double> >(design["p_true"]);
  bf.p_resp = as<std::vector<double> >(design["p_resp"]);
  bf.resp_cor = as<double>(design["resp_cor"]);
  bf.start_dose = as<int>(design["start_dose"]);
  bf.lambda1 = as<double>(design["lambda1"]);
  bf.lambda2 = as<double>(design["lambda2"]);
  bf.eta1 = as<double>(design["eta1"]);
  bf.n_elim = as<int>(design["n_elimination"]);
  bf.n_stop = as<int>(design["n_earlystop"]);
  bf.suspend = 0.0;
  bf.extension = as<double>(design["backfill_extension"]);
  bf.tox_ok = as<std::vector<int> >(design["tox_ok"]);
  bf.max_n = as<int>(design["max_n"]);
  bf.target = as<double>(design["target"]);
  bf.psi00 = as<double>(design["psi00"]);
  bf.psi01 = as<double>(design["psi01"]);
  bf.psi10 = as<double>(design["psi10"]);
  bf.psi11 = as<double>(design["psi11"]);
  des.cohort_size = as<int>(design["cohort_size"]);
  des.n_esc = as<int>(design["n_escalation"]);
  des.equal_backfill = as<bool>(design["equal_backfill"]);
  des.n_candidates = as<int>(design["n_candidates"]);
  des.looks = as<std::vector<int> >(design["looks"]);
  des.bounds.fut_resp = as<std::vector<int> >(design["fut_resp"]);
  des.bounds.fut_tox = as<std::vector<int> >(design["fut_tox"]);
  des.bounds.eff_resp = as<std::vector<int> >(design["eff_resp"]);
  des.bounds.eff_tox = as<std::vector<int> >(design["eff_tox"]);
  des.compat = as<bool>(design["compatible"]);

  simfastboin::EtTiming tm;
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

  const int n_doses = static_cast<int>(bf.p_true.size());
  const int n_mat = 10;
  const char* const names[] = {"n_stage1", "n_bf", "n_stage2", "n_tox_stage1",
                               "n_resp_stage1", "n_tox", "n_resp", "candidate",
                               "futility_look", "efficacy_look"};
  std::vector<IntegerMatrix> mat;
  for (int m = 0; m < n_mat; ++m) {
    mat.push_back(IntegerMatrix(n_trials, n_doses));
  }
  IntegerVector mtd1(n_trials), od(n_trials), claim(n_trials),
    esc_stop(n_trials), outcome(n_trials), looks_used(n_trials);
  NumericVector duration1(n_trials), duration(n_trials);

  RUnifTs rng;
  simfastboin::TwoStageTrial tr;
  for (int i = 0; i < n_trials; ++i) {
    simfastboin::simulate_two_stage_one(des, tm, rng, tr);
    const std::vector<int>* const from[] = {
      &tr.n1, &tr.nb, &tr.n2, &tr.y1, &tr.x1, &tr.yy, &tr.xx, &tr.candidate,
      &tr.fut, &tr.eff};
    for (int m = 0; m < n_mat; ++m) {
      for (int j = 0; j < n_doses; ++j) mat[m](i, j) = (*from[m])[j];
    }
    mtd1[i] = tr.mtd1;
    od[i] = tr.od;
    claim[i] = tr.claim;
    esc_stop[i] = tr.esc_stop;
    outcome[i] = tr.outcome;
    looks_used[i] = tr.looks_used;
    duration1[i] = tr.duration1;
    duration[i] = tr.duration;
  }

  List out = List::create(
    _["mtd_stage1"] = mtd1,
    _["od"] = od,
    _["claim"] = claim,
    _["esc_stop"] = esc_stop,
    _["outcome"] = outcome,
    _["looks_used"] = looks_used,
    _["duration_stage1"] = duration1,
    _["duration"] = duration
  );
  for (int m = 0; m < n_mat; ++m) out[names[m]] = mat[m];
  return out;
}
