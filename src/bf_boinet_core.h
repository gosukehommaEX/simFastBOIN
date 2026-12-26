#ifndef SIMFASTBOIN_BF_BOINET_CORE_H
#define SIMFASTBOIN_BF_BOINET_CORE_H

// Core algorithm of the BF-BOIN-ET design (Takeda et al., 2025), written in
// plain C++ like boinet_core.h so that it can be verified outside of R as
// well. The rules follow get.oc.backboinet() of the bfboinet package (version
// 1.1.0):
//   - a cohort is treated at the current dose; the next cohort starts with
//     the first patient who arrives after the DLT outcomes of the cohort are
//     known (all patients followed for the DLT window or all DLTs observed),
//     or, with a suspension rule, after enough of them are known; after the
//     last cohort, backfilling continues for a further period;
//   - the patients arriving in between are backfilled, one by one, to the
//     dose with the highest utility among the backfill doses that have fewer
//     than n_stop patients, the DLT rates being made monotone first;
//   - the decision uses the time-to-event DLT rate at the current dose with
//     the boundaries of BOIN, a stay being kept after 1 DLT in 3 patients; the
//     backfill doses are those from the lowest dose with a response rate of
//     at least eta1 up to the current dose (escalation), the dose below it
//     (stay) or two below it (de-escalation), among the admissible doses;
//   - once a dose has n_elim patients it is excluded, with every higher dose,
//     by its DLT data, or alone by its response data, for the rest of the
//     trial;
//   - the OBD is the admissible dose up to the estimated MTD with the highest
//     utility, from the data at the last decision.

#include <vector>
#include <cmath>
#include <limits>
#include <algorithm>
#include "tite_boinet_core.h"

namespace simfastboin {

// Stop codes returned by simulate_bf_et_one().
enum BfEtStop {
  BF_STOP_NO_ADMISSIBLE = 0,     // every dose is excluded (an early stop)
  BF_STOP_LOWEST_EXCLUDED = 1,   // de-escalation from an excluded lowest dose
  BF_STOP_TOP_EXCLUDED = 2,      // escalation from an excluded highest dose
  BF_STOP_NO_LOWER = 3,          // no admissible dose at or below the target
  BF_STOP_N_EARLYSTOP = 4,       // n_stop patients at the current dose
  BF_STOP_MAX_COHORTS = 5,       // all cohorts were enrolled
  BF_STOP_NO_HIGHER = 6          // no admissible dose above a current dose
                                 // excluded by its response data
};

// The settings of a BF-BOIN-ET trial that do not change from trial to trial.
struct BfEtDesign {
  std::vector<double> p_true;
  std::vector<double> p_resp;
  double resp_cor;
  std::vector<int> cohort_size;
  int start_dose;                // 1-based
  double lambda1;
  double lambda2;
  double eta1;
  int n_elim;                    // patients needed before a dose is excluded
  int n_stop;                    // patients at a dose that end the trial
  double suspend;                // share of pending DLT outcomes allowed
  double extension;              // backfilling after the last cohort
  std::vector<int> tox_ok;       // tables as in boinet_core.h
  std::vector<int> resp_ok;
  int max_n;
  double target;                 // target DLT probability (OBD selection)
  double psi00, psi01, psi10, psi11;  // scores of the utility
  // The two switches below are used by the subtrials of BOIN-MC only.
  bool no_backfill;              // the patients arriving between two cohorts
                                 // are not enrolled
  bool shared_resp_n;            // the response rates behind the choice of a
                                 // backfill dose divide by the effective
                                 // number of patients of the highest tried
                                 // dose at the last decision (the code of
                                 // Takeda and Kojima, 2026)
  // The switches below turn the design into MAB-BOIN (Kojima and Takeda,
  // 2026); see mab_choose().
  bool stay_one_in_three;        // stay after 1 DLT in 3 patients
  int bandit;                    // MabAlgorithm, or -1 for the utility
  bool interim_range;            // the backfill doses follow the DLT rate of
                                 // the current dose at every arrival
  bool require_response;         // backfilling waits for a response at one of
                                 // the backfill doses
  // What follows an escalation without an admissible higher dose when the
  // current dose itself is excluded.
  bool lower_if_toxic;           // excluded by DLT data: the highest
                                 // admissible lower dose is next; otherwise
                                 // the next cohort stays
  bool stop_if_futile;           // excluded by its response data alone: the
                                 // trial ends; otherwise the next cohort stays
  BfEtDesign() : no_backfill(false), shared_resp_n(false),
                 stay_one_in_three(true), bandit(-1), interim_range(false),
                 require_response(false), lower_if_toxic(true),
                 stop_if_futile(false) {}
};

// Utility of a dose with response rate pe and DLT rate pt, rounded to ten
// decimals (et_round10() of boinet_core.h), so that doses with the same
// utility as fractions tie on every platform, in the choice of the backfill
// dose and in the selection of the OBD.
inline double bf_utility(double pe, double pt, const BfEtDesign& des) {
  return et_round10(des.psi01 * (1.0 - pe) * pt +
                    des.psi00 * (1.0 - pe) * (1.0 - pt) +
                    des.psi11 * pe * pt + des.psi10 * pe * (1.0 - pt));
}

// Sample quantile of type 7 (the default of R) of x at probability prob.
inline double quantile_type7(std::vector<double> x, double prob) {
  std::sort(x.begin(), x.end());
  const int n = static_cast<int>(x.size());
  const double h = (n - 1) * prob;
  const int lo = static_cast<int>(std::floor(h));
  if (lo >= n - 1) return x[n - 1];
  return x[lo] + (h - lo) * (x[lo + 1] - x[lo]);
}

// Effective number of patients for the response rate of dose j at time t, the
// denominator of et_tite_rates().
inline double bf_effective_resp_n(const std::vector<EtPatient>& pts, int j,
                                  double t, const EtTiming& tm) {
  int done = 0;
  double followed = 0.0;
  for (std::size_t i = 0; i < pts.size(); ++i) {
    if (pts[i].dose != j) continue;
    if (pts[i].end_resp <= t) ++done; else followed += t - pts[i].enter;
  }
  return static_cast<double>(done) + followed / tm.resp_window;
}

// OBD among the evaluated doses (0-based positions) from the isotonic DLT
// estimates probt, the response estimates probe and the admissibility cand,
// as obd.select() inside get.oc.backboinet(); -1 when none.
inline int bf_obd_choose(const std::vector<double>& probt,
                         const std::vector<double>& probe,
                         const std::vector<char>& cand, const BfEtDesign& des) {
  const int k_doses = static_cast<int>(probt.size());
  double mdif = 0.0;
  bool first = true;
  for (int k = 0; k < k_doses; ++k) {
    if (!cand[k]) continue;
    const double dist = std::fabs(probt[k] - des.target);
    if (first || dist < mdif) {
      mdif = dist;
      first = false;
    }
  }
  if (first) return -1;
  int mtd = 0;
  for (int k = 0; k < k_doses; ++k) {
    if (std::fabs(probt[k] - des.target) == mdif) mtd = k;
  }
  double best = 0.0;
  first = true;
  for (int k = 0; k <= mtd; ++k) {
    if (!cand[k]) continue;
    const double u = bf_utility(probe[k], probt[k], des);
    if (first || u > best) {
      best = u;
      first = false;
    }
  }
  if (first) return -1;
  for (int k = 0; k <= mtd; ++k) {
    if (cand[k] && bf_utility(probe[k], probt[k], des) == best) return k;
  }
  return -1;
}

// Decision category of a DLT rate t at a dose with n patients and y DLTs.
inline int bf_et_category(const BfEtDesign& des, double t, int n, int y) {
  if (t <= des.lambda1) return CAT_ESCALATE;
  if (t > des.lambda2 && !(des.stay_one_in_three && y == 1 && n == 3)) {
    return CAT_DEESCALATE;
  }
  return CAT_STAY;
}

// The doses among bdose (0-based) that take a backfill patient: those with
// patients, fewer than n_stop of them.
inline std::vector<int> bf_et_open(const BfEtDesign& des,
                                   const std::vector<int>& bdose,
                                   const std::vector<int>& nn) {
  std::vector<int> open;
  for (std::size_t b = 0; b < bdose.size(); ++b) {
    const int j = bdose[b];
    if (nn[j] != 0 && nn[j] < des.n_stop) open.push_back(j);
  }
  return open;
}

// The open dose with the highest utility, the DLT rates being made monotone
// first; ties go to the higher dose. util receives the utility of every open
// dose.
inline int bf_et_choose(const BfEtDesign& des, const std::vector<int>& open,
                        const std::vector<double>& pt,
                        const std::vector<double>& pe,
                        std::vector<double>& util) {
  std::vector<double> est(open.size());
  for (std::size_t k = 0; k < open.size(); ++k) est[k] = pt[open[k]];
  pava_equal(est);
  util.resize(open.size());
  double best = 0.0;
  int s = -1;
  for (std::size_t k = 0; k < open.size(); ++k) {
    util[k] = bf_utility(pe[open[k]], est[k], des);
    if (s < 0 || util[k] >= best) {
      best = util[k];
      s = open[k];
    }
  }
  return s;
}

// Algorithms of MAB-BOIN that choose the backfill dose.
enum MabAlgorithm {
  MAB_GREEDY = 0,      // posterior mean of the response rate
  MAB_UCB = 1,         // upper confidence bound
  MAB_THOMPSON = 2     // one draw from the posterior of the response rate
};

// What mab_choose() found: the highest safe dose (1-based, 0 for none), the
// candidate doses (0-based) with their responses x, effective numbers of
// patients n and values of the algorithm.
struct MabChoice {
  int top;
  bool waiting;                  // no response yet, with require_response
  std::vector<int> cand;
  std::vector<double> x;
  std::vector<double> n;
  std::vector<double> value;
};

// One draw from the Beta(a, b) distribution with a >= 1 and b >= 1, by
// inversion when one of them is 1 and by algorithm BB of Cheng (1978)
// otherwise. rng() must return one uniform variate on (0, 1) per call.
template <class Rng>
inline double beta_draw(double a, double b, Rng& rng) {
  if (a <= 1.0) return 1.0 - std::pow(rng(DRAW_BANDIT), 1.0 / b);
  if (b <= 1.0) return std::pow(rng(DRAW_BANDIT), 1.0 / a);
  const double lo = std::min(a, b);
  const double hi = std::max(a, b);
  const double sum = lo + hi;
  const double scale = std::sqrt((sum - 2.0) / (2.0 * lo * hi - sum));
  const double shift = lo + 1.0 / scale;
  double w = 0.0;
  for (;;) {
    const double u1 = rng(DRAW_BANDIT);
    const double u2 = rng(DRAW_BANDIT);
    const double v = scale * std::log(u1 / (1.0 - u1));
    w = lo * std::exp(v);
    const double z = u1 * u1 * u2;
    const double r = shift * v - std::log(4.0);
    const double s = lo + r - w;
    if (s + 1.0 + std::log(5.0) >= 5.0 * z) break;
    const double log_z = std::log(z);
    if (s >= log_z) break;
    if (r + sum * std::log(sum / (hi + w)) >= log_z) break;
  }
  return a == lo ? w / (hi + w) : hi / (hi + w);
}

// Backfill dose (0-based) of MAB-BOIN for a patient who arrives at time t
// while the last cohort was treated at dose cur (1-based), or -1 when no
// dose is open. nn, xx and pt are the patients, the responses observed and
// the time-to-event DLT rates at time t, and adm marks the doses not
// excluded.
//
// The safe doses go from the lowest dose to the dose below cur or, with
// interim_range, to cur, to the dose below it or to two doses below it when
// the DLT rate of cur calls for an escalation, a stay or a de-escalation.
// The candidates are the safe doses with patients, fewer than n_stop of them,
// that are not excluded. The dose with the highest value of the algorithm is
// chosen, the values being rounded to ten decimals (et_round10()) and ties
// going to the higher dose:
//   MAB_GREEDY    (x + 1) / (n + 2)
//   MAB_UCB       (x + 1) / (n + 2) + sqrt(log(N) / (2 n))
//   MAB_THOMPSON  a draw from Beta(x + 1, n - x + 1)
// with x the responses, n the effective number of patients for the response
// and N its sum over the candidates (log(N) is taken as 0 for N < 1). A
// single candidate is chosen without a draw.
template <class Rng>
inline int mab_choose(const BfEtDesign& des, const EtTiming& tm,
                      const std::vector<EtPatient>& pts, double t, int cur,
                      const std::vector<int>& nn, const std::vector<int>& xx,
                      const std::vector<double>& pt,
                      const std::vector<char>& adm, Rng& rng,
                      MabChoice& out) {
  out.top = cur - 1;
  if (des.interim_range) {
    const int category = bf_et_category(des, pt[cur - 1], nn[cur - 1], 0);
    if (category == CAT_ESCALATE) out.top = cur;
    if (category == CAT_DEESCALATE) out.top = std::max(cur - 2, 0);
  }
  out.waiting = false;
  out.cand.clear();
  out.x.clear();
  out.n.clear();
  out.value.clear();
  if (des.require_response) {
    out.waiting = true;
    for (std::size_t i = 0; i < pts.size(); ++i) {
      if (pts[i].dose < out.top && pts[i].resp && pts[i].end_resp <= t) {
        out.waiting = false;
        break;
      }
    }
    if (out.waiting) return -1;
  }
  double total = 0.0;
  for (int j = 0; j < out.top; ++j) {
    if (nn[j] == 0 || nn[j] >= des.n_stop || !adm[j]) continue;
    out.cand.push_back(j);
    out.x.push_back(xx[j]);
    out.n.push_back(bf_effective_resp_n(pts, j, t, tm));
    total += out.n.back();
  }
  const double log_total = total > 1.0 ? std::log(total) : 0.0;
  int s = -1;
  double best = 0.0;
  for (std::size_t k = 0; k < out.cand.size(); ++k) {
    const double x = out.x[k];
    const double n = out.n[k];
    double value = (x + 1.0) / (n + 2.0);
    if (des.bandit == MAB_UCB && log_total > 0.0) {
      value += std::sqrt(log_total / (2.0 * n));
    } else if (des.bandit == MAB_THOMPSON && out.cand.size() > 1) {
      value = beta_draw(x + 1.0, n - x + 1.0, rng);
    }
    out.value.push_back(value);
    if (std::isfinite(value)) value = et_round10(value);
    if (s < 0 || value >= best) {
      best = value;
      s = out.cand[k];
    }
  }
  return s;
}

// Decision after a cohort at dose cur (1-based), from the patients nn, the
// DLTs yy and responses xx observed and the time-to-event rates pt and pe of
// every dose. last tells whether every cohort has been enrolled. elim_tox and
// elim_eff are the exclusions, which are kept for the rest of the trial; adm
// receives the doses not excluded, bdose the backfill doses (0-based) and cur
// the dose of the next cohort. Returns false, with stop_code set, when the
// trial ends.
inline bool bf_et_decide(const BfEtDesign& des, const std::vector<int>& nn,
                         const std::vector<int>& yy,
                         const std::vector<int>& xx,
                         const std::vector<double>& pt,
                         const std::vector<double>& pe, bool last,
                         std::vector<char>& elim_tox,
                         std::vector<char>& elim_eff, std::vector<char>& adm,
                         std::vector<int>& bdose, int& cur, int& stop_code) {
  const int n_doses = static_cast<int>(nn.size());
  const int w = des.max_n + 1;
  const int d = cur - 1;
  const double t = pt[d];
  const int category = bf_et_category(des, t, nn[d], yy[d]);
  int nxt = cur;
  int top = cur - 1;             // highest backfill dose, 1-based
  if (category == CAT_ESCALATE) {
    nxt = cur + 1;
    top = cur;
  } else if (category == CAT_DEESCALATE) {
    nxt = cur - 1;
    top = cur - 2;
  }
  int jmin = 0;
  for (int j = 0; j < n_doses; ++j) {
    if (pe[j] >= des.eta1) {
      jmin = j + 1;
      break;
    }
  }

  // Exclusion, kept for the rest of the trial.
  for (int j = 0; j < n_doses; ++j) {
    if (nn[j] >= des.n_elim && des.tox_ok[nn[j] * w + yy[j]] != 1) {
      for (int k = j; k < n_doses; ++k) elim_tox[k] = 1;
      break;
    }
  }
  for (int j = 0; j < n_doses; ++j) {
    if (nn[j] >= des.n_elim && des.resp_ok[nn[j] * w + xx[j]] != 1) {
      elim_eff[j] = 1;
    }
  }
  bool any_adm = false;
  for (int j = 0; j < n_doses; ++j) {
    adm[j] = (elim_tox[j] == 0 && elim_eff[j] == 0) ? 1 : 0;
    if (adm[j]) any_adm = true;
  }

  if (!any_adm) {
    stop_code = BF_STOP_NO_ADMISSIBLE;
    return false;
  }
  if (last) {
    stop_code = BF_STOP_MAX_COHORTS;
    return false;
  }
  if (nn[d] >= des.n_stop &&
      ((t > des.lambda1 && t <= des.lambda2) ||
       (cur == 1 && t >= des.lambda2) ||
       ((cur == n_doses || !adm[cur]) && t <= des.lambda1))) {
    stop_code = BF_STOP_N_EARLYSTOP;
    return false;
  }
  if (nxt == 0) {
    if (!adm[0]) {
      stop_code = BF_STOP_LOWEST_EXCLUDED;
      return false;
    }
    cur = 1;
  } else if (nxt == n_doses + 1) {
    if (!adm[n_doses - 1]) {
      stop_code = BF_STOP_TOP_EXCLUDED;
      return false;
    }
    cur = n_doses;
  } else if (adm[nxt - 1]) {
    cur = nxt;
  } else if (cur < nxt) {
    int higher = 0;
    for (int j = nxt; j <= n_doses; ++j) {
      if (adm[j - 1]) {
        higher = j;
        break;
      }
    }
    if (higher > 0) {
      cur = higher;
    } else if (elim_tox[d] && des.lower_if_toxic) {
      int lower = d;
      while (lower >= 1 && !adm[lower - 1]) --lower;
      if (lower == 0) {
        stop_code = BF_STOP_NO_LOWER;
        return false;
      }
      cur = lower;
      top = lower - 1;
    } else if (elim_eff[d] && des.stop_if_futile) {
      stop_code = BF_STOP_NO_HIGHER;
      return false;
    }
  } else {
    int lower = 0;
    for (int j = nxt; j >= 1; --j) {
      if (adm[j - 1]) {
        lower = j;
        break;
      }
    }
    if (lower == 0) {
      stop_code = BF_STOP_NO_LOWER;
      return false;
    }
    cur = lower;
  }
  bdose.clear();
  if (jmin >= 1) {
    for (int j = jmin; j <= top; ++j) {
      if (adm[j - 1]) bdose.push_back(j - 1);
    }
  }
  return true;
}

// Enroll and treat the patients of a single BF-BOIN-ET trial.
//
// nn, nb, yy and xx receive the patients, the backfilled patients, and the
// DLTs and responses observed at the last decision at every dose; yb and xb
// the DLTs and responses among the backfilled patients. pts receives the
// patients and n_esc the number of them in the escalation cohorts. early_stop
// is the early stop of the reference, when every dose is excluded. duration is
// the time at which the last patient finishes both assessments.
//
// For every cohort, rng() is called for the times between the arrivals of its
// patients, twice for each of its patients in arrival order, then for the
// arrivals until the next cohort, then twice for each backfilled patient.
template <class Rng>
inline void bf_et_treat(const BfEtDesign& des, const EtTiming& tm, Rng& rng,
                        std::vector<EtPatient>& pts, std::vector<int>& nn,
                        std::vector<int>& nb, std::vector<int>& yy,
                        std::vector<int>& xx, std::vector<int>& yb,
                        std::vector<int>& xb, int& n_esc, int& cohorts_used,
                        int& stop_code, bool& early_stop, double& duration) {
  const int n_doses = static_cast<int>(des.p_true.size());
  const int n_cohorts = static_cast<int>(des.cohort_size.size());
  std::fill(nn.begin(), nn.end(), 0);
  std::fill(nb.begin(), nb.end(), 0);
  std::fill(yy.begin(), yy.end(), 0);
  std::fill(xx.begin(), xx.end(), 0);
  std::fill(yb.begin(), yb.end(), 0);
  std::fill(xb.begin(), xb.end(), 0);
  std::vector<double> pt(n_doses, 0.0), pe(n_doses, 0.0);
  std::vector<char> elim_tox(n_doses, 0), elim_eff(n_doses, 0), adm(n_doses, 1);
  std::vector<int> bdose;        // backfill doses (0-based), ascending
  std::vector<double> util;
  MabChoice mab;
  BackfillDraws<Rng> bf_rng(rng);  // the outcomes of the backfilled patients
  double resp_n = 1.0;           // used with shared_resp_n only
  pts.clear();

  int n_esc_max = 0;
  for (int i = 0; i < n_cohorts; ++i) n_esc_max += des.cohort_size[i];
  n_esc = 0;
  double t_curr = 0.0;
  int cur = des.start_dose;
  cohorts_used = 0;
  stop_code = BF_STOP_MAX_COHORTS;
  early_stop = false;

  for (int i = 0; i < n_cohorts; ++i) {
    ++cohorts_used;
    const int m = des.cohort_size[i];
    const int d = cur - 1;

    // The dose-escalation cohort.
    std::vector<double> enter(m);
    enter[0] = t_curr;
    for (int k = 1; k < m; ++k) enter[k] = enter[k - 1] + et_gap(tm, rng);
    double max_finish = -std::numeric_limits<double>::infinity();
    double max_onset = -std::numeric_limits<double>::infinity();
    for (int k = 0; k < m; ++k) {
      EtPatient p = et_new_patient(d, enter[k], des.p_true, des.p_resp,
                                   des.resp_cor, tm, rng);
      max_finish = std::max(max_finish, p.enter + tm.window);
      max_onset = std::max(max_onset, p.enter + p.t_tox);
      pts.push_back(p);
    }
    double q50 = std::numeric_limits<double>::infinity();
    if (des.suspend != 0.0) {
      std::vector<double> endt;
      for (std::size_t q = 0; q < pts.size(); ++q) {
        if (pts[q].dose == d) endt.push_back(pts[q].end_tox);
      }
      const double qv = quantile_type7(endt, 1.0 - des.suspend);
      q50 = -std::numeric_limits<double>::infinity();
      for (std::size_t q = 0; q < endt.size(); ++q) {
        if (endt[q] <= qv && endt[q] > q50) q50 = endt[q];
      }
    }
    nn[d] += m;
    n_esc += m;

    // Arrivals until the next cohort.
    t_curr = -std::numeric_limits<double>::infinity();
    for (std::size_t q = 0; q < pts.size(); ++q) {
      t_curr = std::max(t_curr, pts[q].enter);
    }
    double bench = std::min(max_finish, max_onset);
    if (des.suspend != 0.0) bench = std::min(bench, q50);
    if (i == n_cohorts - 1) bench += des.extension;
    std::vector<double> queue;
    do {
      t_curr += et_gap(tm, rng);
      queue.push_back(t_curr);
    } while (bench > t_curr);
    queue.pop_back();

    // Backfilling.
    if (des.bandit >= 0) {
      for (std::size_t qi = 0; qi < queue.size(); ++qi) {
        const double tq = queue[qi];
        et_tite_rates(pts, tq, tm, nn, yy, xx, pt, pe);
        const int s = mab_choose(des, tm, pts, tq, cur, nn, xx, pt, adm, rng,
                                 mab);
        if (s < 0) continue;
        EtPatient p = et_new_patient(s, tq, des.p_true, des.p_resp,
                                     des.resp_cor, tm, bf_rng);
        p.backfill = 1;
        pts.push_back(p);
        nn[s] += 1;
        nb[s] += 1;
      }
    } else if (!des.no_backfill && cur != 1 && !bdose.empty()) {
      for (std::size_t qi = 0; qi < queue.size(); ++qi) {
        const double tq = queue[qi];
        const std::vector<int> eva = bf_et_open(des, bdose, nn);
        if (eva.empty()) break;
        if (qi != 0) {
          et_tite_rates(pts, tq, tm, nn, yy, xx, pt, pe);
          if (des.shared_resp_n) {
            for (int j = 0; j < n_doses; ++j) {
              if (nn[j] > 0) pe[j] = xx[j] / resp_n;
            }
          }
        }
        const int s = bf_et_choose(des, eva, pt, pe, util);
        EtPatient p = et_new_patient(s, tq, des.p_true, des.p_resp,
                                     des.resp_cor, tm, bf_rng);
        p.backfill = 1;
        pts.push_back(p);
        nn[s] += 1;
        nb[s] += 1;
      }
    }

    // Decision for the next cohort.
    et_tite_rates(pts, t_curr, tm, nn, yy, xx, pt, pe);
    if (des.shared_resp_n) {
      int top_tried = 0;
      for (int j = 0; j < n_doses; ++j) {
        if (nn[j] > 0) top_tried = j;
      }
      resp_n = bf_effective_resp_n(pts, top_tried, t_curr, tm);
    }
    std::fill(yb.begin(), yb.end(), 0);
    std::fill(xb.begin(), xb.end(), 0);
    for (std::size_t q = 0; q < pts.size(); ++q) {
      const EtPatient& p = pts[q];
      if (!p.backfill) continue;
      if (p.end_tox <= t_curr && p.dlt) yb[p.dose] += 1;
      if (p.end_resp <= t_curr && p.resp) xb[p.dose] += 1;
    }
    if (!bf_et_decide(des, nn, yy, xx, pt, pe, n_esc == n_esc_max, elim_tox,
                      elim_eff, adm, bdose, cur, stop_code)) {
      early_stop = stop_code == BF_STOP_NO_ADMISSIBLE;
      break;
    }
  }

  duration = -std::numeric_limits<double>::infinity();
  for (std::size_t q = 0; q < pts.size(); ++q) {
    duration = std::max(duration, std::max(pts[q].end_tox, pts[q].end_resp));
  }
}

// What bf_et_next() found.
struct BfEtNext {
  bool waiting;                  // the last cohort is still assessed
  bool window_open;              // it is not, but the window of its last
                                 // patient has not ended
  double window_end;             // end of that window
  bool stop;
  int stop_code;                 // BfEtStop, when the trial stops
  int next;                      // 1-based, when a cohort can start
  int backfill;                  // 0-based, or -1; while waiting or with an
                                 // open window only
  std::vector<int> n, y, x;      // patients, DLTs and responses observed
  std::vector<double> pt, pe;    // time-to-event rates
  std::vector<char> elim_tox, elim_eff, adm;
  std::vector<int> open;         // doses open for backfilling (0-based)
  std::vector<double> value;     // their utilities or values
  MabChoice mab;
};

// Choice of the backfill dose for bf_et_next(), with the exclusions, the
// backfill doses bdose and the rates of the last decision; first_arrival tells
// that no patient has been backfilled since the last cohort.
template <class Rng>
inline void bf_et_next_backfill(const BfEtDesign& des, const EtTiming& tm,
                                const std::vector<EtPatient>& now, double t,
                                int cur, bool first_arrival,
                                const std::vector<int>& bdose, Rng& rng,
                                BfEtNext& out) {
  std::vector<double> pt(out.pt), pe(out.pe);
  if (des.bandit >= 0 || !first_arrival) {
    et_tite_rates(now, t, tm, out.n, out.y, out.x, pt, pe);
  }
  if (des.bandit >= 0) {
    out.backfill = mab_choose(des, tm, now, t, cur, out.n, out.x, pt, out.adm,
                              rng, out.mab);
    out.open = out.mab.cand;
    out.value = out.mab.value;
    return;
  }
  if (cur == 1) return;
  out.open = bf_et_open(des, bdose, out.n);
  if (!out.open.empty()) {
    out.backfill = bf_et_choose(des, out.open, pt, pe, out.value);
  }
}

// Decision at time t in a trial with the patients pts, in the order of their
// arrival; cohort holds the cohort of each patient, 1, 2, ..., or 0 for a
// backfilled patient. The earlier decisions, taken at the arrival of the
// first patient of every cohort, are taken again, because the exclusions and
// the backfill doses depend on them.
//
// The last cohort is assessed until none of its DLT assessments is pending or,
// with suspend, until the number of DLT assessments completed at its dose
// reaches the quantile of bf_et_treat(). Until then the choice of the
// backfill dose for a patient arriving at time t is that of bf_et_treat(): in
// BF-BOIN-ET the first patient after a cohort is assigned from the rates of
// the last decision. When a DLT ends the last assessment early and not every
// patient of the cohort had one, bf_et_treat() goes on backfilling until the
// window of the last patient ends; window_open tells so, and both the decision
// and the backfill dose are given.
template <class Rng>
inline void bf_et_next(const BfEtDesign& des, const EtTiming& tm,
                       const std::vector<EtPatient>& pts,
                       const std::vector<int>& cohort, double t, int n_doses,
                       Rng& rng, BfEtNext& out) {
  out.n.assign(n_doses, 0);
  out.y.assign(n_doses, 0);
  out.x.assign(n_doses, 0);
  out.pt.assign(n_doses, 0.0);
  out.pe.assign(n_doses, 0.0);
  out.elim_tox.assign(n_doses, 0);
  out.elim_eff.assign(n_doses, 0);
  out.adm.assign(n_doses, 1);
  out.open.clear();
  out.value.clear();
  out.stop = false;
  out.stop_code = BF_STOP_MAX_COHORTS;
  out.next = 0;
  out.backfill = -1;

  out.mab.top = 0;
  out.mab.waiting = false;

  std::vector<EtPatient> now;
  std::vector<int> bdose;
  int cur = 0;                   // dose of the last cohort, 1-based
  int last = 0;                  // its number
  bool first_arrival = true;     // no backfilled patient since that cohort
  for (std::size_t k = 0; k < pts.size(); ++k) {
    if (cohort[k] > last) {
      if (last > 0) {
        et_tite_rates(now, pts[k].enter, tm, out.n, out.y, out.x, out.pt,
                      out.pe);
        int nxt = cur;
        if (!bf_et_decide(des, out.n, out.y, out.x, out.pt, out.pe, false,
                          out.elim_tox, out.elim_eff, out.adm, bdose, nxt,
                          out.stop_code)) {
          bdose.clear();
        }
      }
      last = cohort[k];
    }
    if (cohort[k] > 0) {
      cur = pts[k].dose + 1;
      first_arrival = true;
    } else {
      first_arrival = false;
    }
    now.push_back(pts[k]);
    out.n[pts[k].dose] += 1;
  }

  const int d = cur - 1;
  int done = 0;
  bool all_dlt = true;
  out.waiting = false;
  out.window_end = -std::numeric_limits<double>::infinity();
  for (std::size_t k = 0; k < now.size(); ++k) {
    if (now[k].dose == d && now[k].end_tox <= t) ++done;
    if (cohort[k] != last) continue;
    if (now[k].end_tox > t) out.waiting = true;
    if (!now[k].dlt) all_dlt = false;
    out.window_end = std::max(out.window_end, now[k].enter + tm.window);
  }
  out.window_open = !out.waiting && !all_dlt && out.window_end > t;
  if (des.suspend != 0.0) {
    const double h = (out.n[d] - 1) * (1.0 - des.suspend);
    if (done >= static_cast<int>(std::floor(h)) + 1) {
      out.waiting = false;
      out.window_open = false;
    }
  }

  if (out.waiting || out.window_open) {
    bf_et_next_backfill(des, tm, now, t, cur, first_arrival, bdose, rng, out);
  }
  et_tite_rates(now, t, tm, out.n, out.y, out.x, out.pt, out.pe);
  if (out.waiting) return;
  out.next = cur;
  out.stop = !bf_et_decide(des, out.n, out.y, out.x, out.pt, out.pe, false,
                           out.elim_tox, out.elim_eff, out.adm, bdose,
                           out.next, out.stop_code);
}

// Simulate a single BF-BOIN-ET trial with bf_et_treat() and select its OBD
// from the data at the last decision. obd is 1-based, or 0 when none is
// selected.
template <class Rng>
inline void simulate_bf_et_one(const BfEtDesign& des, const EtTiming& tm,
                               Rng& rng, std::vector<int>& nn,
                               std::vector<int>& nb, std::vector<int>& yy,
                               std::vector<int>& xx, std::vector<int>& yb,
                               std::vector<int>& xb, int& cohorts_used,
                               int& stop_code, bool& early_stop, int& obd,
                               double& duration) {
  const int n_doses = static_cast<int>(des.p_true.size());
  const int w = des.max_n + 1;
  int n_esc_max = 0;
  for (std::size_t i = 0; i < des.cohort_size.size(); ++i) {
    n_esc_max += des.cohort_size[i];
  }
  std::vector<EtPatient> pts;
  int n_esc = 0;
  bf_et_treat(des, tm, rng, pts, nn, nb, yy, xx, yb, xb, n_esc, cohorts_used,
              stop_code, early_stop, duration);

  obd = 0;
  if (static_cast<int>(pts.size()) < n_esc_max && early_stop) return;
  std::vector<int> eva;
  for (int j = 0; j < n_doses; ++j) {
    if (nn[j] != 0) eva.push_back(j);
  }
  const int k_doses = static_cast<int>(eva.size());
  std::vector<char> cand(k_doses);
  bool any_cand = false;
  for (int k = 0; k < k_doses; ++k) {
    const int j = eva[k];
    cand[k] = (des.tox_ok[nn[j] * w + yy[j]] == 1 &&
               des.resp_ok[nn[j] * w + xx[j]] == 1) ? 1 : 0;
    if (cand[k]) any_cand = true;
  }
  if (k_doses == 1) {
    if (cand[0]) obd = eva[0] + 1;
    return;
  }
  if (!any_cand) return;
  std::vector<double> probt(k_doses), probe(k_doses);
  for (int k = 0; k < k_doses; ++k) {
    const int j = eva[k];
    probt[k] = static_cast<double>(yy[j]) / static_cast<double>(nn[j]);
    probe[k] = static_cast<double>(xx[j]) / static_cast<double>(nn[j]);
  }
  pava_equal(probt);
  const int k = bf_obd_choose(probt, probe, cand, des);
  if (k >= 0) obd = eva[k] + 1;
}

}  // namespace simfastboin

#endif  // SIMFASTBOIN_BF_BOINET_CORE_H
