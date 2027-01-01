// Generation of random dose-toxicity and dose-response scenarios. Written
// with uniform and normal variates from the caller, so that it can be
// compiled and verified outside of R.

#ifndef SIMFASTBOIN_RANDOM_SCENARIOS_CORE_H
#define SIMFASTBOIN_RANDOM_SCENARIOS_CORE_H

#include <algorithm>
#include <cmath>
#include <functional>
#include <vector>

namespace simfastboin {

// Uniform DLT probabilities on (0, upper) in ascending order, given that the
// dose mtd (0-based) is the one closest to the target. This is the
// distribution of the articles, which draw ascending uniform variates until
// the MTD is the wanted one. With the distance d of the MTD from the target,
// the lower doses are uniform on (0, target - d) and the higher ones on
// (target + d, upper), and d has a density proportional to
// (target - d)^(doses below) * (upper - target - d)^(doses above), the same on
// both sides of the target. The largest value of d is max_distance.
template <class Unif>
inline void uniform_given_mtd(std::vector<double>& p, int mtd, double target,
                              double upper, double max_distance, Unif& unif) {
  const int n_below = mtd;
  const int n_above = static_cast<int>(p.size()) - 1 - mtd;
  const double room = upper - target;
  double range_low = target, range_high = room;  // MTD below or above target
  if (n_above > 0) range_low = std::min(range_low, room);
  if (n_below > 0) range_high = std::min(range_high, target);
  const double range =
    std::min(std::max(range_low, range_high), max_distance);
  double d;
  bool above;
  do {
    above = unif() < 0.5;
    d = range * unif();
  } while (d >= (above ? range_high : range_low) ||
           unif() >= std::pow(1.0 - d / target, n_below) *
             std::pow(1.0 - d / room, n_above));
  for (int j = 0; j < mtd; ++j) p[j] = (target - d) * unif();
  std::sort(p.begin(), p.begin() + mtd);
  p[mtd] = above ? target + d : target - d;
  for (std::size_t j = mtd + 1; j < p.size(); ++j) {
    p[j] = target + d + (room - d) * unif();
  }
  std::sort(p.begin() + mtd + 1, p.end());
}

// Whether the MTD differs from the doses next to it by more than min_step and
// less than max_step.
inline bool steps_within(const std::vector<double>& p, int mtd,
                         double min_step, double max_step) {
  const int last = static_cast<int>(p.size()) - 1;
  if (mtd > 0) {
    const double step = p[mtd] - p[mtd - 1];
    if (!(step > min_step && step < max_step)) return false;
  }
  if (mtd < last) {
    const double step = p[mtd + 1] - p[mtd];
    if (!(step > min_step && step < max_step)) return false;
  }
  return true;
}

// The pseudo-uniform algorithm of Clertant and O'Quigley (2017) for a given
// MTD (0-based): an upper bound B = target + (1 - target) M with M from
// Beta(max(J - mtd, 0.5), 1), mtd counted from 1, then uniform variates on
// (0, B) for which the MTD is the dose closest to the target, and not farther
// from it than max_distance. With has_steps the scenario starts again with a
// new bound until the steps next to the MTD are within the limits as well.
// Returns false when max_draws starts are not enough.
struct UniformSetting {
  double max_distance;
  bool has_steps;
  double min_step, max_step;
  double max_draws;
};

template <class Unif>
inline bool tox_uniform(std::vector<double>& p, int mtd, double target,
                        const UniformSetting& set, Unif& unif) {
  const int n_above = static_cast<int>(p.size()) - 1 - mtd;
  const double shape = std::max(static_cast<double>(n_above), 0.5);
  for (double draw = 0.0; draw < set.max_draws; draw += 1.0) {
    const double upper =
      target + (1.0 - target) * std::pow(unif(), 1.0 / shape);
    if (!set.has_steps) {
      uniform_given_mtd(p, mtd, target, upper, set.max_distance, unif);
      return true;
    }
    uniform_given_mtd(p, mtd, target, upper, 1.0, unif);
    if (std::fabs(p[mtd] - target) <= set.max_distance &&
        steps_within(p, mtd, set.min_step, set.max_step)) {
      return true;
    }
  }
  return false;
}

// The algorithm of Paoletti and colleagues (2004) as given by Liu and Yuan
// (2015), on the probit scale. z_target is the normal quantile of the target;
// mu and sigma are those of the errors below (1) and above (2) the MTD, and
// sigma0 is that of the MTD itself. pnorm() and qnorm() come from the caller.
struct ProbitSetting {
  double sigma0, mu1, sigma1, mu2, sigma2;
};

template <class Norm, class Cdf, class Quantile>
inline void tox_probit(std::vector<double>& p, int mtd, double target,
                       const ProbitSetting& set, Norm& norm, Cdf cdf,
                       Quantile quantile) {
  const int n_doses = static_cast<int>(p.size());
  const double z_target = quantile(target);
  const double z = z_target + set.sigma0 * norm();
  p[mtd] = cdf(z);
  // The mirror image of the MTD on the other side of the target.
  const double mirror = quantile(2.0 * target - p[mtd]);
  double at = z > z_target ? mirror : z;
  for (int j = mtd - 1; j >= 0; --j) {
    const double e = set.mu1 + set.sigma1 * norm();
    at -= e * e;
    p[j] = cdf(at);
  }
  at = z < z_target ? mirror : z;
  for (int j = mtd + 1; j < n_doses; ++j) {
    const double e = set.mu2 + set.sigma2 * norm();
    at += e * e;
    p[j] = cdf(at);
  }
}

// Settings of the toxicity and response scenarios.
struct ToxRespSetting {
  double target;        // target DLT probability
  double tox_limit;     // the OBD has a DLT probability below this limit
  double resp_limit;    // and a response probability above resp_limit + 0.05
  double psi00, psi11;  // scores of the utility; the others are 100 and 0
  double plateau;       // probability of a plateau of the response curve
};

// Utility of a dose with DLT probability p and response probability q when
// the two outcomes are independent.
inline double scenario_utility(double p, double q, const ToxRespSetting& set) {
  return 100.0 * q * (1.0 - p) + set.psi11 * q * p +
    set.psi00 * (1.0 - q) * (1.0 - p);
}

// One set of curves of Section 3.3 of Takeda and colleagues (2025), steps 2
// and 3, for an OBD (0-based). Returns the MTD (0-based).
template <class Unif>
inline int draw_tox_resp(std::vector<double>& p, std::vector<double>& q,
                         int obd, const ToxRespSetting& set, Unif& unif) {
  const int n_doses = static_cast<int>(p.size());
  const int n_from = n_doses - obd;
  const int mtd = obd + std::min(static_cast<int>(unif() * n_from),
                                 n_from - 1);
  double upper;
  if (mtd < n_doses - 1) {
    double largest = 0.0;
    for (int k = 0; k < n_doses - 1 - mtd; ++k) {
      largest = std::max(largest,
                         set.target + (1.0 - set.target) * unif());
    }
    upper = std::max(set.target + 0.1, largest);
  } else {
    // Beta(0.5, 1) variate
    const double u = unif();
    upper = set.target + (1.0 - set.target) * u * u;
  }
  uniform_given_mtd(p, mtd, set.target, upper, 1.0, unif);

  const double upper_resp =
    set.resp_limit + 0.1 + (1.0 - set.resp_limit - 0.1) * unif();
  if (unif() < set.plateau) {
    for (int j = 0; j <= obd; ++j) q[j] = upper_resp * unif();
    std::sort(q.begin(), q.begin() + obd + 1);
    for (int j = obd + 1; j < n_doses; ++j) q[j] = q[obd];
  } else {
    const int best = obd + std::min(static_cast<int>(unif() * n_from),
                                    n_from - 1);
    double largest = 0.0;
    for (int j = 0; j < n_doses; ++j) {
      largest = std::max(largest, upper_resp * unif());
    }
    for (int j = 0; j < n_doses; ++j) {
      q[j] = j == best ? largest : largest * unif();
    }
    std::sort(q.begin(), q.begin() + best);
    std::sort(q.begin() + best + 1, q.end(), std::greater<double>());
  }
  return mtd;
}

// Draws curves until the OBD has the highest utility of all doses, a DLT
// probability below tox_limit and a response probability above
// resp_limit + 0.05 (step 5). Returns false when max_draws is not enough.
template <class Unif>
inline bool tox_resp_scenario(std::vector<double>& p, std::vector<double>& q,
                              int obd, const ToxRespSetting& set,
                              double max_draws, Unif& unif, int& mtd) {
  const int n_doses = static_cast<int>(p.size());
  for (double draw = 0.0; draw < max_draws; draw += 1.0) {
    mtd = draw_tox_resp(p, q, obd, set, unif);
    if (!(p[obd] < set.tox_limit) || !(q[obd] > set.resp_limit + 0.05)) {
      continue;
    }
    const double at_obd = scenario_utility(p[obd], q[obd], set);
    bool highest = true;
    for (int j = 0; j < n_doses && highest; ++j) {
      // Doses with equal utilities differ by rounding errors at most.
      if (j != obd &&
          scenario_utility(p[j], q[j], set) >= at_obd - 1e-10) {
        highest = false;
      }
    }
    if (highest) return true;
  }
  return false;
}

}  // namespace simfastboin

#endif  // SIMFASTBOIN_RANDOM_SCENARIOS_CORE_H
