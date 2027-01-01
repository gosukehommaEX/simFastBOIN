// Rcpp glue for the generation of random scenarios, which lives in
// random_scenarios_core.h so that it can be compiled and verified outside of
// R as well.

#include <Rcpp.h>
#include "random_scenarios_core.h"

using namespace Rcpp;

namespace {

struct RUnif {
  double operator()() { return unif_rand(); }
};

struct RNorm {
  double operator()() { return norm_rand(); }
};

double r_pnorm(double z) { return R::pnorm(z, 0.0, 1.0, 1, 0); }
double r_qnorm(double p) { return R::qnorm(p, 0.0, 1.0, 1, 0); }

void no_scenario(int position) {
  stop("no scenario with the wanted dose at level %d was found; loosen the "
       "conditions on the scenarios", position);
}

}  // namespace

// [[Rcpp::export]]
NumericMatrix random_tox_uniform_cpp(IntegerVector mtd, int n_doses,
                                     double target, double max_distance,
                                     NumericVector step_range,
                                     double max_draws) {
  const int n = mtd.size();
  NumericMatrix out(n, n_doses);
  std::vector<double> p(n_doses);
  simfastboin::UniformSetting set;
  set.max_distance = max_distance;
  set.has_steps = step_range.size() == 2;
  set.min_step = set.has_steps ? step_range[0] : 0.0;
  set.max_step = set.has_steps ? step_range[1] : 1.0;
  set.max_draws = max_draws;
  RUnif unif;
  for (int s = 0; s < n; ++s) {
    if (s % 1000 == 0) checkUserInterrupt();
    if (!simfastboin::tox_uniform(p, mtd[s] - 1, target, set, unif)) {
      no_scenario(mtd[s]);
    }
    for (int j = 0; j < n_doses; ++j) out(s, j) = p[j];
  }
  return out;
}

// [[Rcpp::export]]
NumericMatrix random_tox_probit_cpp(IntegerVector mtd, int n_doses,
                                    double target, double sigma0, double mu1,
                                    double sigma1, double mu2,
                                    double sigma2) {
  const int n = mtd.size();
  NumericMatrix out(n, n_doses);
  std::vector<double> p(n_doses);
  simfastboin::ProbitSetting set;
  set.sigma0 = sigma0;
  set.mu1 = mu1;
  set.sigma1 = sigma1;
  set.mu2 = mu2;
  set.sigma2 = sigma2;
  RNorm norm;
  for (int s = 0; s < n; ++s) {
    if (s % 1000 == 0) checkUserInterrupt();
    simfastboin::tox_probit(p, mtd[s] - 1, target, set, norm, r_pnorm,
                            r_qnorm);
    for (int j = 0; j < n_doses; ++j) out(s, j) = p[j];
  }
  return out;
}

// [[Rcpp::export]]
List random_tox_resp_cpp(IntegerVector obd, int n_doses, double target,
                         double tox_limit, double resp_limit, double psi00,
                         double psi11, double plateau, double max_draws) {
  const int n = obd.size();
  NumericMatrix p_true(n, n_doses), p_resp(n, n_doses);
  IntegerVector mtd(n);
  std::vector<double> p(n_doses), q(n_doses);
  simfastboin::ToxRespSetting set;
  set.target = target;
  set.tox_limit = tox_limit;
  set.resp_limit = resp_limit;
  set.psi00 = psi00;
  set.psi11 = psi11;
  set.plateau = plateau;
  RUnif unif;
  for (int s = 0; s < n; ++s) {
    if (s % 1000 == 0) checkUserInterrupt();
    int at = 0;
    if (!simfastboin::tox_resp_scenario(p, q, obd[s] - 1, set, max_draws, unif,
                                        at)) {
      no_scenario(obd[s]);
    }
    for (int j = 0; j < n_doses; ++j) {
      p_true(s, j) = p[j];
      p_resp(s, j) = q[j];
    }
    mtd[s] = at + 1;
  }
  return List::create(_["p_true"] = p_true, _["p_resp"] = p_resp,
                      _["mtd"] = mtd);
}
