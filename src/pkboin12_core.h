#ifndef SIMFASTBOIN_PKBOIN12_CORE_H
#define SIMFASTBOIN_PKBOIN12_CORE_H

// Core algorithms of the PKBOIN-12 and TITE-PKBOIN-12 designs (Sun and Tu,
// 2025), written in plain C++ like boin12_core.h so that they can be verified
// outside of R as well.
//
// The designs add a continuous pharmacokinetic (PK) outcome, such as the AUC,
// to BOIN12 and TITE-BOIN12. A higher mean PK value is taken as a higher
// exposure. With m[d] the mean PK value observed at dose d and cut the cutoff
// between an adequate and an inadequate exposure:
//   - PK exclusion: when the current dose d has at least n_eli patients and
//     Pr(true mean < pk_target | data) > cutoff, the lowest dose below d that
//     is not excluded yet is excluded for the rest of the trial; at the
//     highest dose the trial stops instead. The posterior is that of a normal
//     mean restricted to positive values with a flat prior and the sample
//     variance in the place of the true one, the limit of the prior of the
//     article for a large prior variance;
//   - next dose: the rules of b12_next_dose() with ties and no admissible
//     candidate handled in the same way, except that with m[d] > cut the
//     candidates start at the lowest dose with m > cut when this is below
//     d - 1. With phat >= lambda_d the next dose is then the most desirable
//     admissible dose below d from there on;
//   - selection of the OBD: among the doses from the one whose PK value is
//     closest to pk_target, after isotonic regression, up to the MTD.
// The PK value of a patient is known at the next decision, also in
// TITE-PKBOIN-12, whose DLTs and responses are handled as in
// tite_boin12_core.h except for the exclusion of a dose, which uses
// Beta(1 + n pi, 1 + n (1 - pi)) with pi the estimate from the pending data
// and n all the patients treated at the dose.
//
// Simulated patients: the PK value r of a patient at dose d has a normal
// distribution with mean pk_true[d] and coefficient of variation cv,
// restricted to positive values, and the patient has the DLT probability
// p_true[d] (1 + effect (r - pk_true[d]) / pk_true[d]), limited to (0, 1),
// and a response probability of the same form. Each patient draws three
// uniform variates, for the PK value, the DLT and the response.

#include <vector>
#include <cmath>
#include <limits>
#include <algorithm>
#include "tite_boin12_core.h"

namespace simfastboin {

// Stop code of the PK exclusion at the highest dose, after those of B12Stop.
const int PK12_STOP_LOW_EXPOSURE = 4;

// Doses among which the lower limit of the final selection is looked for.
enum Pk12MinRule {
  PK12_CLOSEST = 0,        // the dose closest to the target
  PK12_CLOSEST_BELOW = 1   // the closest of the doses below the target
};

// The PK part of the design.
struct Pk12Design {
  std::vector<double> pk_true;   // true mean per dose
  double cv;                     // coefficient of variation of a patient
  double effect;                 // effect of the PK value on DLT and response
  double pk_target;
  double cut;
  double cutoff;                 // cutoff of the exclusion rule
  int n_eli;                     // patients needed by the exclusion rule
};

// Number, mean and sum of squared deviations of the PK values at a dose.
struct Pk12Sum {
  int n;
  double mean;
  double ss;
  Pk12Sum() : n(0), mean(0.0), ss(0.0) {}
  void add(double r) {
    ++n;
    const double gap = r - mean;
    mean += gap / n;
    ss += gap * (r - mean);
  }
};

// PK value of a patient at dose d (0-based) from the uniform variate u.
inline double pk12_value(const Pk12Design& pk, int d, double u) {
  if (pk.cv <= 0.0) return pk.pk_true[d];
  const double low = std_normal_cdf(-1.0 / pk.cv);
  const double z = std_normal_quantile(low + u * (1.0 - low));
  return pk.pk_true[d] * (1.0 + pk.cv * z);
}

// Probability of a patient with the PK value r at a dose with probability p.
inline double pk12_probability(const Pk12Design& pk, int d, double r,
                               double p) {
  const double q = p * (1.0 + pk.effect * (r - pk.pk_true[d]) / pk.pk_true[d]);
  return std::min(1.0, std::max(0.0, q));
}

// Pr(true mean < pk_target | data), see above.
inline double pk12_prob_low(const Pk12Sum& s, double pk_target) {
  const double sd = std::sqrt(s.ss / (s.n - 1.0) / s.n);
  if (!(sd > 0.0)) return s.mean < pk_target ? 1.0 : 0.0;
  const double at_zero = std_normal_cdf(-s.mean / sd);
  return (std_normal_cdf((pk_target - s.mean) / sd) - at_zero) /
    (1.0 - at_zero);
}

// Whether the mean PK value of the patients at a dose is above the cutoff. The
// relative allowance keeps rounding error out of the comparison when every
// patient has the value of the cutoff.
inline bool pk12_adequate(const Pk12Sum& s, double cut) {
  return s.n > 0 && s.mean > cut * (1.0 + 1e-10);
}

// Apply the PK exclusion rule at the current dose d (0-based): update
// pk_out, the doses excluded for their PK values so far, and adm, the
// admissible doses. Returns false when the trial stops.
inline bool pk12_exclude(int d, const std::vector<Pk12Sum>& pks,
                         const Pk12Design& pk, std::vector<char>& pk_out,
                         std::vector<char>& adm) {
  const int n_doses = static_cast<int>(adm.size());
  if (pks[d].n < pk.n_eli || !(pk12_prob_low(pks[d], pk.pk_target) >
                               pk.cutoff)) {
    return true;
  }
  if (d == n_doses - 1) return false;
  for (int j = 0; j < d; ++j) {
    if (adm[j]) {
      adm[j] = 0;
      pk_out[j] = 1;
      break;
    }
  }
  return true;
}

// Next dose (1-based) from the current dose cur, or 0 when no dose is
// admissible. desir(j) is the desirability of dose j (0-based).
template <class Desir, class Rng>
inline int pk12_next_dose(int cur, const std::vector<int>& nn, double phat,
                          const Desir& desir, const std::vector<char>& adm,
                          const std::vector<Pk12Sum>& pks,
                          const Pk12Design& pk, const B12Design& des,
                          Rng& rng, std::vector<int>& tied) {
  const int n_doses = static_cast<int>(nn.size());
  const int d = cur - 1;

  if (nn[d] >= des.n_explore && phat < des.lambda_d && d + 1 < n_doses &&
      nn[d + 1] == 0 && adm[d + 1]) {
    return cur + 1;
  }

  // Lowest candidate: d - 1, or the lowest dose with an adequate exposure.
  int low = d - 1;
  if (pk12_adequate(pks[d], pk.cut)) {
    for (int j = 0; j < d - 1; ++j) {
      if (pk12_adequate(pks[j], pk.cut)) {
        low = j;
        break;
      }
    }
  }
  const bool lower = phat >= des.lambda_d;
  const bool pair = phat > des.lambda_e && nn[d] >= des.n_star;
  const int top = lower ? d - 1 : (pair ? d : d + 1);

  tied.clear();
  double best_value = -1.0;
  for (int j = std::max(low, 0); j <= std::min(top, n_doses - 1); ++j) {
    if (!adm[j]) continue;
    const double value = desir(j);
    if (value > best_value) {
      best_value = value;
      tied.assign(1, j);
    } else if (value == best_value) {
      tied.push_back(j);
    }
  }
  if (!tied.empty()) {
    return b12_break_tie(tied.data(), static_cast<int>(tied.size()), des,
                         rng) + 1;
  }

  if (lower) {
    for (int j = low - 1; j >= 0; --j) {
      if (adm[j]) return j + 1;
    }
    if (adm[d]) return cur;
  }
  for (int k = 1; k < n_doses; ++k) {
    if (d - k >= 0 && adm[d - k]) return d - k + 1;
    if (d + k < n_doses && adm[d + k]) return d + k + 1;
  }
  return 0;
}

// Results of one trial besides the counts.
struct Pk12Result {
  std::vector<Pk12Sum> pks;
  std::vector<char> pk_out;
  int cohorts_used;
  int stop_code;
  double duration;
};

// Simulate a single PKBOIN-12 trial, with every DLT and response observed
// before the next decision. With tie_random, a decision between tied doses
// draws one more variate after those of the cohort.
template <class Rng, class Pb>
inline void pk12_simulate_one(const B12Design& des, const Pk12Design& pk,
                              Rng& rng, const Pb& pb, std::vector<int>& nn,
                              std::vector<int>& yy, std::vector<int>& xx,
                              std::vector<int>& zz, Pk12Result& res) {
  const int n_doses = static_cast<int>(des.p_true.size());
  std::fill(nn.begin(), nn.end(), 0);
  std::fill(yy.begin(), yy.end(), 0);
  std::fill(xx.begin(), xx.end(), 0);
  std::fill(zz.begin(), zz.end(), 0);
  res.pks.assign(n_doses, Pk12Sum());
  res.pk_out.assign(n_doses, 0);
  res.cohorts_used = 0;
  res.stop_code = B12_STOP_MAX_COHORTS;
  res.duration = 0.0;
  std::vector<char> adm(n_doses);
  std::vector<int> tied;

  auto desir = [&](int j) {
    return b12_desirability(nn[j], b12_quasi_events(nn[j], yy[j], xx[j], zz[j],
                                                    des.psi00, des.psi11),
                            des, pb);
  };

  int cur = des.start_dose;
  for (std::size_t i = 0; i < des.cohort_size.size(); ++i) {
    ++res.cohorts_used;
    const int d = cur - 1;
    for (int k = 0; k < des.cohort_size[i]; ++k) {
      const double r = pk12_value(pk, d, rng(DRAW_PK));
      const double u = rng(DRAW_TOX);
      const double v = rng(DRAW_RESP);
      const bool dlt = u < pk12_probability(pk, d, r, des.p_true[d]);
      const bool resp = response_variate(u, v, des.resp_cor) <
        pk12_probability(pk, d, r, des.p_resp[d]);
      res.pks[d].add(r);
      nn[d] += 1;
      if (dlt) yy[d] += 1;
      if (resp) xx[d] += 1;
      if (dlt && resp) zz[d] += 1;
    }

    et_admissible_set(nn, yy, xx, des.tox_ok, des.resp_ok, des.max_n, false,
                      adm);
    for (int j = 0; j < n_doses; ++j) if (res.pk_out[j]) adm[j] = 0;
    if (!pk12_exclude(d, res.pks, pk, res.pk_out, adm)) {
      res.stop_code = PK12_STOP_LOW_EXPOSURE;
      return;
    }
    const int nxt = pk12_next_dose(cur, nn,
                                   static_cast<double>(yy[d]) / nn[d], desir,
                                   adm, res.pks, pk, des, rng, tied);
    if (nxt == 0) {
      res.stop_code = B12_STOP_NO_ADMISSIBLE;
      return;
    }
    if (des.n_earlystop > 0 && nn[d] >= des.n_earlystop &&
        (des.early_stop_simple || nxt == cur)) {
      res.stop_code = B12_STOP_N_EARLYSTOP;
      return;
    }
    cur = nxt;
  }
}

// Draw a patient of a TITE-PKBOIN-12 trial arriving at time t at dose d
// (0-based). Given that the DLT or the response occurs, its time has the
// distribution of the dose.
template <class Rng>
inline Tb12Patient pk12_new_patient(const B12Design& des,
                                    const Pk12Design& pk, const EtTiming& tm,
                                    int d, double t, Rng& rng, double& r) {
  r = pk12_value(pk, d, rng(DRAW_PK));
  const double u = rng(DRAW_TOX);
  const double v = rng(DRAW_RESP);
  const double p = pk12_probability(pk, d, r, des.p_true[d]);
  const double q = pk12_probability(pk, d, r, des.p_resp[d]);
  const double w = response_variate(u, v, des.resp_cor);
  Tb12Patient pt;
  pt.dose = d;
  pt.enter = t;
  pt.dlt = u < p ? 1 : 0;
  pt.resp = w < q ? 1 : 0;
  double tt = tm.window;
  if (pt.dlt) {
    tt = std::min(et_event_time((u / p) * des.p_true[d], des.p_true[d],
                                tm.shape_t[d], tm.scale_t[d], tm.window,
                                tm.event_time), tm.window);
  }
  double te = tm.resp_window;
  if (pt.resp) {
    te = std::min(et_event_time((w / q) * des.p_resp[d], des.p_resp[d],
                                tm.shape_e[d], tm.scale_e[d], tm.resp_window,
                                tm.event_time), tm.resp_window);
  }
  pt.end_tox = t + tt;
  pt.end_resp = t + te;
  return pt;
}

// Admissibility of every dose by its DLTs and responses in a TITE-PKBOIN-12
// trial.
template <class Pb>
inline void pk12_admissible_tite(const std::vector<Tb12Interim>& est,
                                 const Tb12Design& des, const Pb& pb,
                                 std::vector<char>& adm, int* toxic = NULL) {
  bool tox_out = false;
  if (toxic != NULL) *toxic = static_cast<int>(est.size()) + 1;
  for (std::size_t j = 0; j < est.size(); ++j) {
    const Tb12Interim& e = est[j];
    // Without a pending outcome n pi is the number of events, and is taken as
    // such so that no rounding error moves the decision.
    const double y = e.s_t > 0.0 ? e.n * e.pi_t : e.ev_t;
    const double x = e.s_e > 0.0 ? e.n * e.pi_e : e.ev_e;
    if (!(pb(des.target, 1.0 + y, 1.0 + e.n - y, false) < des.cutoff_eli)) {
      if (!tox_out && toxic != NULL) *toxic = static_cast<int>(j) + 1;
      tox_out = true;
    }
    const bool r_ok = pb(des.target_resp, 1.0 + x, 1.0 + e.n - x, true) <
      des.cutoff_eli_resp;
    adm[j] = (!tox_out && r_ok) ? 1 : 0;
  }
}

// Simulate a single TITE-PKBOIN-12 trial. The arrivals, the waiting for the
// share min_share of the patients at the current dose and the interim
// estimates are those of tb12_simulate_one(), and so is the order of the
// variates, with three instead of two for each patient.
template <class Rng, class Pb>
inline void pk12_simulate_tite_one(const Tb12Design& des, const Pk12Design& pk,
                                   const EtTiming& tm, Rng& rng, const Pb& pb,
                                   std::vector<Tb12Patient>& pts,
                                   std::vector<int>& nn, std::vector<int>& yy,
                                   std::vector<int>& xx, std::vector<int>& zz,
                                   Pk12Result& res) {
  const B12Design& b = des.b12;
  const int n_doses = static_cast<int>(b.p_true.size());
  const int n_cohorts = static_cast<int>(b.cohort_size.size());
  std::fill(nn.begin(), nn.end(), 0);
  pts.clear();
  res.pks.assign(n_doses, Pk12Sum());
  res.pk_out.assign(n_doses, 0);
  res.cohorts_used = 0;
  res.stop_code = B12_STOP_MAX_COHORTS;
  std::vector<Tb12Interim> est(n_doses);
  std::vector<char> adm(n_doses);
  std::vector<int> tied;

  auto desir = [&](int j) { return tb12_desirability(est[j], b, pb); };

  double t_dec = 0.0;
  int cur = b.start_dose;
  bool wait_all = true;

  for (int i = 0; i < n_cohorts; ++i) {
    ++res.cohorts_used;
    const int m = b.cohort_size[i];
    const int d = cur - 1;
    const bool last = i == n_cohorts - 1;

    std::vector<double> enter(m);
    enter[0] = t_dec;
    for (int k = 1; k < m; ++k) enter[k] = enter[k - 1] + et_gap(tm, rng);
    if (!last) t_dec = enter[m - 1] + et_gap(tm, rng);
    for (int k = 0; k < m; ++k) {
      double r = 0.0;
      pts.push_back(pk12_new_patient(b, pk, tm, d, enter[k], rng, r));
      res.pks[d].add(r);
    }
    nn[d] += m;
    if (last) t_dec = std::max(enter[m - 1], tb12_all_done(pts));

    for (;;) {
      int done = 0;
      double next = std::numeric_limits<double>::infinity();
      for (std::size_t q = 0; q < pts.size(); ++q) {
        const Tb12Patient& p = pts[q];
        if (p.dose != d) continue;
        if (p.end_tox <= t_dec && p.end_resp <= t_dec) ++done;
        if (p.end_tox > t_dec && p.end_tox < next) next = p.end_tox;
        if (p.end_resp > t_dec && p.end_resp < next) next = p.end_resp;
      }
      if (static_cast<double>(done) / nn[d] >= tm.min_share) break;
      t_dec = next;
    }

    for (int j = 0; j < n_doses; ++j) {
      tb12_interim(pts, j, t_dec, tm, b, des.pending, est[j]);
    }
    pk12_admissible_tite(est, des, pb, adm);
    for (int j = 0; j < n_doses; ++j) if (res.pk_out[j]) adm[j] = 0;
    if (!pk12_exclude(d, res.pks, pk, res.pk_out, adm)) {
      res.stop_code = PK12_STOP_LOW_EXPOSURE;
      wait_all = false;
      break;
    }
    const int nxt = pk12_next_dose(cur, nn, est[d].pi_t, desir, adm, res.pks,
                                   pk, b, rng, tied);
    if (nxt == 0) {
      res.stop_code = B12_STOP_NO_ADMISSIBLE;
      wait_all = false;
      break;
    }
    if (b.n_earlystop > 0 && nn[d] >= b.n_earlystop &&
        (b.early_stop_simple || nxt == cur)) {
      res.stop_code = B12_STOP_N_EARLYSTOP;
      break;
    }
    cur = nxt;
  }

  res.duration = wait_all ? std::max(t_dec, tb12_all_done(pts)) : t_dec;
  std::fill(yy.begin(), yy.end(), 0);
  std::fill(xx.begin(), xx.end(), 0);
  std::fill(zz.begin(), zz.end(), 0);
  for (std::size_t i = 0; i < pts.size(); ++i) {
    const Tb12Patient& p = pts[i];
    if (p.dlt) yy[p.dose] += 1;
    if (p.resp) xx[p.dose] += 1;
    if (p.dlt && p.resp) zz[p.dose] += 1;
  }
}

// Isotonic regression of v with the weights w (pool adjacent violators).
inline void pk12_pava(std::vector<double>& v, const std::vector<double>& w) {
  std::vector<double> value, weight;
  std::vector<int> count;
  for (std::size_t i = 0; i < v.size(); ++i) {
    value.push_back(v[i]);
    weight.push_back(w[i]);
    count.push_back(1);
    while (value.size() > 1 && value[value.size() - 2] > value.back()) {
      const std::size_t b = value.size() - 1;
      const double total = weight[b - 1] + weight[b];
      value[b - 1] = (value[b - 1] * weight[b - 1] + value[b] * weight[b]) /
        total;
      weight[b - 1] = total;
      count[b - 1] += count[b];
      value.pop_back();
      weight.pop_back();
      count.pop_back();
    }
  }
  std::size_t pos = 0;
  for (std::size_t b = 0; b < value.size(); ++b) {
    for (int k = 0; k < count[b]; ++k) v[pos++] = value[b];
  }
}

// Lowest dose (0-based) of the final selection: the dose tried whose mean PK
// value, after isotonic regression with the numbers of patients as weights,
// is closest to the target, ties (within 1e-10 of the target) to the lower
// dose. Under PK12_CLOSEST_BELOW only the doses below the target count, and
// the lowest dose tried is taken when there is none.
inline int pk12_lowest_dose(const int* n, const double* pk_mean, int n_doses,
                            double pk_target, int min_rule) {
  std::vector<int> tried;
  std::vector<double> value, weight;
  for (int j = 0; j < n_doses; ++j) {
    if (n[j] == 0) continue;
    tried.push_back(j);
    value.push_back(pk_mean[j]);
    weight.push_back(n[j]);
  }
  pk12_pava(value, weight);
  int low = tried[0];
  double best_gap = std::numeric_limits<double>::infinity();
  for (std::size_t k = 0; k < tried.size(); ++k) {
    if (min_rule == PK12_CLOSEST_BELOW && !(value[k] < pk_target)) continue;
    const double gap = std::fabs(value[k] - pk_target) / pk_target;
    if (gap < best_gap - 1e-10) {
      best_gap = gap;
      low = tried[k];
    }
  }
  return low;
}

// Select the OBD of one trial from its final data, as b12_select_obd_one()
// but among the doses from pk12_lowest_dose() up to the MTD that pk_out does
// not exclude. When the lowest dose is above the MTD, the MTD is the only
// candidate. The MTD is the dose whose isotonic DLT rate is closest to the
// target; among doses with the same rate it is the highest when the rate is
// not above the target and the lowest otherwise, as in BOIN. low receives the
// lowest dose (1-based).
template <class Pb>
inline int pk12_select_obd_one(const int* n, const int* y, const int* x,
                               const int* z, const double* pk_mean,
                               const int* pk_out, int n_doses, bool early_stop,
                               const B12Design& des, double target,
                               double pk_target, int min_rule, int est,
                               const Pb& pb, int& reason, double* util,
                               int& low) {
  low = 0;
  if (early_stop) {
    reason = ET_OBD_EARLY_STOP;
    return 0;
  }
  std::vector<int> nn(n, n + n_doses), yy(y, y + n_doses), xx(x, x + n_doses);
  std::vector<char> adm(n_doses);
  et_admissible_set(nn, yy, xx, des.tox_ok, des.resp_ok, des.max_n, false,
                    adm);

  std::vector<int> tried;
  std::vector<double> rate;
  for (int j = 0; j < n_doses; ++j) {
    if (n[j] > 0) {
      tried.push_back(j);
      rate.push_back(static_cast<double>(y[j]) / n[j]);
    }
  }
  pava_equal(rate);
  int mtd = tried[0];
  double best_gap = std::fabs(rate[0] - target);
  for (std::size_t k = 1; k < tried.size(); ++k) {
    const double gap = std::fabs(rate[k] - target);
    const bool tie = std::fabs(gap - best_gap) <= 1e-10;
    if (tie ? rate[k] <= target + 1e-10 : gap < best_gap) mtd = tried[k];
    if (gap < best_gap) best_gap = gap;
  }
  const int lowest = std::min(pk12_lowest_dose(n, pk_mean, n_doses, pk_target,
                                               min_rule), mtd);
  low = lowest + 1;

  int obd = -1;
  double best = 0.0;
  for (std::size_t k = 0; k < tried.size(); ++k) {
    const int j = tried[k];
    const double q = b12_quasi_events(n[j], y[j], x[j], z[j], des.psi00,
                                      des.psi11);
    double value;
    if (est == B12_EST_OBSERVED) {
      value = q / n[j];
    } else if (est == B12_EST_TAIL) {
      value = b12_desirability(n[j], q, des, pb);
    } else {
      value = (q + des.alpha) / (n[j] + des.alpha + des.beta);
    }
    util[j] = 100.0 * value;
    if (j < lowest || j > mtd || !adm[j] || pk_out[j]) continue;
    if (obd < 0 || value > best + 1e-12) {
      obd = j;
      best = value;
    }
  }
  if (obd < 0) {
    reason = ET_OBD_NO_ADMISSIBLE;
    return 0;
  }
  reason = ET_OBD_SELECTED;
  return obd + 1;
}

}  // namespace simfastboin

#endif  // SIMFASTBOIN_PKBOIN12_CORE_H
