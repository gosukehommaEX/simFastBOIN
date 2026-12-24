#ifndef SIMFASTBOIN_BOP2_FE_CORE_H
#define SIMFASTBOIN_BOP2_FE_CORE_H

// Futility and efficacy stopping boundaries for a binary response and a DLT
// monitored together (the joint efficacy and toxicity endpoint of BOP2-FE, Xu
// et al., 2025), as used in Stage 2 of the two-stage design of Takeda et al.
// (2026). Plain C++, so that it can be verified outside of R as well.
//
// After n of at most N patients the dose is stopped for futility when
//   Pr(response rate > phi1 | data) < C_F(n) or
//   Pr(DLT rate < phi2 | data) < C_F(n),
// and for efficacy when both probabilities are at least C_E(n), where
//   C_F(n) = lambda (n / N)^gamma and C_E(n) = 1 - (1 - lambda) (n / N)^eta.
//
// The type I error rate and the power are computed exactly, by following the
// joint distribution of the numbers of responses and DLTs from look to look.
// A trial that rejects the null hypothesis with some lambda, gamma and eta
// also rejects it with a smaller lambda, a larger gamma or a smaller eta. The
// search uses this order: for each lambda, the smallest eta that keeps the
// type I error rate can only grow with gamma, so that one pass over both
// grids finds the most powerful combination.

#include <vector>
#include <cmath>
#include <map>

namespace simfastboin {

// Boundaries in numbers of patients, one entry per look: stop for futility
// with resp <= fut_resp or dlt >= fut_tox, for efficacy with resp >= eff_resp
// and dlt <= eff_tox. A boundary that cannot be reached is -1 or n + 1.
struct BopBounds {
  std::vector<int> fut_resp, fut_tox, eff_resp, eff_tox;
};

// Posterior probabilities at the looks: resp[k][y] = Pr(response rate > phi1)
// after y responses, tox[k][y] = Pr(DLT rate < phi2) after y DLTs.
struct BopPosterior {
  std::vector<int> looks;                   // numbers of patients
  std::vector<std::vector<double> > resp;
  std::vector<std::vector<double> > tox;
};

// Exact operating characteristics of a set of boundaries.
struct BopOc {
  double reject;       // probability of claiming efficacy
  double early_fut;    // probability of a futility stop before the last look
  double early_eff;    // probability of an efficacy stop before the last look
  double mean_n;       // expected number of patients
};

inline BopBounds bop_bounds(const BopPosterior& post, double lambda,
                            double gamma, double eta) {
  const std::size_t k_looks = post.looks.size();
  const double n_max = post.looks[k_looks - 1];
  BopBounds b;
  for (std::size_t k = 0; k < k_looks; ++k) {
    const int n = post.looks[k];
    const double share = n / n_max;
    const double cf = lambda * std::pow(share, gamma);
    const double ce = 1.0 - (1.0 - lambda) * std::pow(share, eta);
    int f1 = -1, f2 = n + 1, e1 = n + 1, e2 = -1;
    for (int y = 0; y <= n; ++y) {
      if (post.resp[k][y] < cf) f1 = y;
      if (post.tox[k][y] < cf && f2 > n) f2 = y;
      if (post.resp[k][y] >= ce && e1 > n) e1 = y;
      if (post.tox[k][y] >= ce) e2 = y;
    }
    b.fut_resp.push_back(f1);
    b.fut_tox.push_back(f2);
    b.eff_resp.push_back(e1);
    b.eff_tox.push_back(e2);
  }
  return b;
}

// Joint distribution of the numbers of responses and DLTs among m patients;
// theta holds the probabilities of (response, DLT), (response, no DLT), (no
// response, DLT) and (neither). Entry [r * (m + 1) + y].
inline std::vector<double> bop_increment(int m,
                                         const std::vector<double>& theta) {
  std::vector<double> p(1, 1.0);
  for (int i = 0; i < m; ++i) {
    const int w = i + 1;
    std::vector<double> q((w + 1) * (w + 1), 0.0);
    for (int r = 0; r < w; ++r) {
      for (int y = 0; y < w; ++y) {
        const double v = p[r * w + y];
        q[(r + 1) * (w + 1) + y + 1] += v * theta[0];
        q[(r + 1) * (w + 1) + y] += v * theta[1];
        q[r * (w + 1) + y + 1] += v * theta[2];
        q[r * (w + 1) + y] += v * theta[3];
      }
    }
    p.swap(q);
  }
  return p;
}

inline std::vector<std::vector<double> > bop_increments(
    const std::vector<int>& looks, const std::vector<double>& theta) {
  std::vector<std::vector<double> > inc;
  int before = 0;
  for (std::size_t k = 0; k < looks.size(); ++k) {
    inc.push_back(bop_increment(looks[k] - before, theta));
    before = looks[k];
  }
  return inc;
}

inline BopOc bop_oc(const BopBounds& b, const std::vector<int>& looks,
                    const std::vector<std::vector<double> >& inc) {
  const int k_looks = static_cast<int>(looks.size());
  BopOc oc = {0.0, 0.0, 0.0, 0.0};
  std::vector<double> p(1, 1.0);
  int n = 0;
  for (int k = 0; k < k_looks; ++k) {
    const int m = looks[k] - n;
    const int w_old = n + 1;
    const int w = looks[k] + 1;
    std::vector<double> q(w * w, 0.0);
    for (int r = 0; r < w_old; ++r) {
      for (int y = 0; y < w_old; ++y) {
        const double v = p[r * w_old + y];
        if (v == 0.0) continue;
        for (int a = 0; a <= m; ++a) {
          const double* from = &inc[k][a * (m + 1)];
          double* to = &q[(r + a) * w + y];
          for (int c = 0; c <= m; ++c) to[c] += v * from[c];
        }
      }
    }
    n = looks[k];
    const bool last = (k == k_looks - 1);
    for (int r = 0; r < w; ++r) {
      for (int y = 0; y < w; ++y) {
        double& v = q[r * w + y];
        if (v == 0.0) continue;
        const bool fut = (r <= b.fut_resp[k] || y >= b.fut_tox[k]);
        const bool eff = !fut && r >= b.eff_resp[k] && y <= b.eff_tox[k];
        if (eff) oc.reject += v;
        if (!last && fut) oc.early_fut += v;
        if (!last && eff) oc.early_eff += v;
        if (last || fut || eff) {
          oc.mean_n += v * n;
          v = 0.0;
        }
      }
    }
    p.swap(q);
  }
  return oc;
}

// Search the grids, each in ascending order, for the combination with the
// highest power among those whose type I error rate is at most type1. Returns
// false when there is none. Among combinations with the same power the first
// is kept, lambda varying slowest and eta fastest.
inline bool bop_search(const BopPosterior& post, const std::vector<double>& h0,
                       const std::vector<double>& h1, double type1,
                       const std::vector<double>& lambda,
                       const std::vector<double>& gamma,
                       const std::vector<double>& eta, double& best_lambda,
                       double& best_gamma, double& best_eta) {
  const std::vector<std::vector<double> > inc0 = bop_increments(post.looks, h0);
  const std::vector<std::vector<double> > inc1 = bop_increments(post.looks, h1);
  std::map<std::vector<int>, double> alpha, power;
  double best = -1.0;
  for (std::size_t i = 0; i < lambda.size(); ++i) {
    std::size_t k = 0;
    for (std::size_t j = 0; j < gamma.size(); ++j) {
      BopBounds b;
      std::vector<int> key;
      for (; k < eta.size(); ++k) {
        b = bop_bounds(post, lambda[i], gamma[j], eta[k]);
        key = b.fut_resp;
        key.insert(key.end(), b.fut_tox.begin(), b.fut_tox.end());
        key.insert(key.end(), b.eff_resp.begin(), b.eff_resp.end());
        key.insert(key.end(), b.eff_tox.begin(), b.eff_tox.end());
        if (alpha.find(key) == alpha.end()) {
          alpha[key] = bop_oc(b, post.looks, inc0).reject;
        }
        if (alpha[key] <= type1) break;
      }
      if (k == eta.size()) break;
      if (power.find(key) == power.end()) {
        power[key] = bop_oc(b, post.looks, inc1).reject;
      }
      if (power[key] > best + 1e-12) {
        best = power[key];
        best_lambda = lambda[i];
        best_gamma = gamma[j];
        best_eta = eta[k];
      }
    }
  }
  return best >= 0.0;
}

}  // namespace simfastboin

#endif  // SIMFASTBOIN_BOP2_FE_CORE_H
