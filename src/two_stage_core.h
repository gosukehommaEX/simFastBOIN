#ifndef SIMFASTBOIN_TWO_STAGE_CORE_H
#define SIMFASTBOIN_TWO_STAGE_CORE_H

// Core algorithm of the seamless two-stage phase I/II design with backfill
// and joint monitoring (Takeda et al., 2026), written in plain C++
// like bf_boinet_core.h so that it can be verified outside of R as well.
//
// Stage 1 escalates and backfills like BF-BOIN-ET, but excludes doses by their
// DLT data only. A cohort takes at most the patients missing to n_stop at its
// dose. The escalation ends after n_esc patients in the escalation cohorts,
// or when no more patients can be given the dose of the next cohort.
//
// Stage 2 treats the MTD and the doses below it with the highest utility up
// to the next look, waits for all outcomes, and applies the boundaries of
// bop2_fe_core.h to the data of both stages. A dose that crosses a futility
// boundary takes no more patients. The trial ends early when every dose has
// done so, or when a dose crosses the efficacy boundary and has the highest
// utility. After the last look the optimal dose (OD) is the dose of Stage 2
// with the highest utility.
//
// With compat, the rules are those of get.oc.backboinet_rp2() of the
// bfboinet package, which produced the tables of the article.

#include <vector>
#include <cmath>
#include <limits>
#include <algorithm>
#include "bf_boinet_core.h"
#include "bop2_fe_core.h"
#include "select_core.h"

namespace simfastboin {

// Reasons for the end of the escalation.
enum TsEscStop {
  TS_ESC_NO_ADMISSIBLE = 0,      // every dose is excluded
  TS_ESC_N_ESC = 1,              // n_esc patients in the escalation cohorts
  TS_ESC_N_STOP = 2,             // no room at the dose of the next cohort
  TS_ESC_TOP_EXCLUDED = 3        // escalation from an excluded highest dose
                                 // (compat only)
};

// Outcome of Stage 2.
enum TsOutcome {
  TS_NO_STAGE2 = 0,              // no candidate dose
  TS_FUTILITY = 1,               // every candidate stopped for futility
  TS_EFFICACY = 2,               // a dose stopped the trial for efficacy
  TS_COMPLETE = 3                // the last look was reached
};

struct TwoStageDesign {
  BfEtDesign bf;                 // rules shared with BF-BOIN-ET; its suspend,
                                 // resp_ok and cohort_size are not used
  int cohort_size;
  int n_esc;
  bool equal_backfill;           // backfill doses with equal probability
                                 // instead of the one with highest utility
  int n_candidates;              // doses taken to Stage 2
  std::vector<int> looks;
  BopBounds bounds;
  bool compat;                   // rules of the bfboinet package
};

// The result of a trial, with one entry per dose.
struct TwoStageTrial {
  std::vector<int> n1, nb, n2;   // patients in Stage 1, backfilled patients
                                 // among them, and patients in Stage 2
  std::vector<int> y1, x1;       // DLTs and responses in Stage 1
  std::vector<int> yy, xx;       // and in both stages
  std::vector<int> candidate;    // 1 for the doses taken to Stage 2
  std::vector<int> fut, eff;     // look at which a dose crossed the futility
                                 // and the efficacy boundary, or 0
  int mtd1;                      // MTD after Stage 1 (1-based), or 0
  int od;                        // OD (1-based), or 0
  int claim;                     // 1 when efficacy is claimed for the OD
  int esc_stop;
  int outcome;
  int looks_used;
  double duration1, duration;
};

// Numbers of DLTs and responses once every outcome is known.
inline void ts_final_counts(const std::vector<EtPatient>& pts,
                            std::vector<int>& yy, std::vector<int>& xx) {
  std::fill(yy.begin(), yy.end(), 0);
  std::fill(xx.begin(), xx.end(), 0);
  for (std::size_t i = 0; i < pts.size(); ++i) {
    yy[pts[i].dose] += pts[i].dlt;
    xx[pts[i].dose] += pts[i].resp;
  }
}

// Utilities of the doses in set (0-based, ascending) from the observed rates,
// the DLT rates being made monotone over these doses.
inline std::vector<double> ts_utilities(const std::vector<int>& set,
                                        const std::vector<int>& n,
                                        const std::vector<int>& yy,
                                        const std::vector<int>& xx,
                                        const BfEtDesign& des) {
  std::vector<double> t(set.size()), u(set.size());
  for (std::size_t k = 0; k < set.size(); ++k) {
    const int j = set[k];
    t[k] = (n[j] > 0) ? static_cast<double>(yy[j]) / n[j] : 0.0;
  }
  pava_equal(t);
  for (std::size_t k = 0; k < set.size(); ++k) {
    const int j = set[k];
    const double e = (n[j] > 0) ? static_cast<double>(xx[j]) / n[j] : 0.0;
    u[k] = bf_utility(e, t[k], des);
  }
  return u;
}

// Time at which the last outcome of the patients is known.
inline double ts_last_end(const std::vector<EtPatient>& pts) {
  double t = 0.0;
  for (std::size_t i = 0; i < pts.size(); ++i) {
    t = std::max(t, std::max(pts[i].end_tox, pts[i].end_resp));
  }
  return t;
}

// Dose (0-based) for the patient to be backfilled, or -1 when there is none.
// The rates pt and pe are those at the time of the choice.
template <class Rng>
inline int ts_backfill_dose(const TwoStageDesign& des,
                            const std::vector<int>& bdose,
                            const std::vector<int>& nn,
                            const std::vector<double>& pt,
                            const std::vector<double>& pe, Rng& rng) {
  std::vector<int> open;
  for (std::size_t b = 0; b < bdose.size(); ++b) {
    const int j = bdose[b];
    if (nn[j] != 0 && nn[j] < des.bf.n_stop) open.push_back(j);
  }
  if (open.empty()) return -1;
  const int k_open = static_cast<int>(open.size());
  if (des.equal_backfill) {
    if (des.compat && k_open == 1) {
      // sample(j, 1) of R draws from 1, ..., j
      const int j = static_cast<int>(rng() * (open[0] + 1));
      const int s = std::min(j, open[0]);
      return (nn[s] < des.bf.n_stop) ? s : -1;
    }
    if (k_open == 1) return open[0];
    return open[std::min(static_cast<int>(rng() * k_open), k_open - 1)];
  }
  std::vector<double> t(k_open);
  for (int k = 0; k < k_open; ++k) t[k] = pt[open[k]];
  pava_equal(t);
  int s = 0;
  double best = 0.0;
  for (int k = 0; k < k_open; ++k) {
    const double u = bf_utility(pe[open[k]], t[k], des.bf);
    if (k == 0 || u > best) {
      best = u;
      s = open[k];
    }
  }
  return s;
}

// Simulate a trial.
//
// For every cohort of Stage 1, rng() is called for the times between the
// arrivals of its patients, twice for each of its patients in arrival order,
// then for the arrivals until the next cohort, then for each backfilled
// patient once for the dose (equal_backfill with several doses to choose
// from) and twice for the outcomes. In Stage 2, it is called for every
// patient but the first of a look for the time since the previous arrival,
// then once for the dose while several doses miss patients, then twice for
// the outcomes; with compat, for the times between the arrivals of the
// patients of a dose, then twice for each of them, dose by dose.
template <class Rng>
inline void simulate_two_stage_one(const TwoStageDesign& des,
                                   const EtTiming& tm, Rng& rng,
                                   TwoStageTrial& out) {
  const BfEtDesign& bf = des.bf;
  const int n_doses = static_cast<int>(bf.p_true.size());
  const int w = bf.max_n + 1;
  std::vector<int>* const counts[] = {&out.n1, &out.nb, &out.n2, &out.y1,
                                      &out.x1, &out.yy, &out.xx,
                                      &out.candidate, &out.fut, &out.eff};
  for (int k = 0; k < 10; ++k) counts[k]->assign(n_doses, 0);
  std::vector<int>& nn = out.n1;
  std::vector<int> yy(n_doses, 0), xx(n_doses, 0);
  std::vector<double> pt(n_doses, 0.0), pe(n_doses, 0.0);
  std::vector<char> elim(n_doses, 0);
  std::vector<int> bdose;        // backfill doses (0-based), ascending
  std::vector<EtPatient> pts;

  // Stage 1.
  int n_esc = 0;
  double t_curr = 0.0;
  int cur = bf.start_dose;
  for (;;) {
    const int d = cur - 1;
    int m = std::min(des.cohort_size, bf.n_stop - nn[d]);
    if (!des.compat) m = std::min(m, des.n_esc - n_esc);

    // The escalation cohort.
    std::vector<double> enter(m);
    enter[0] = t_curr;
    for (int k = 1; k < m; ++k) enter[k] = enter[k - 1] + et_gap(tm, rng);
    double known = 0.0;          // when the DLT outcomes are known
    double max_onset = 0.0;
    for (int k = 0; k < m; ++k) {
      const EtPatient p = et_new_patient(d, enter[k], bf.p_true, bf.p_resp,
                                         bf.resp_cor, tm, rng);
      known = std::max(known, p.enter + tm.window);
      max_onset = std::max(max_onset, p.enter + p.t_tox);
      pts.push_back(p);
    }
    known = std::min(known, max_onset);
    nn[d] += m;
    n_esc += m;

    // Arrivals until the next cohort, and backfilling.
    t_curr = enter[m - 1];
    std::vector<double> queue;
    do {
      t_curr += et_gap(tm, rng);
      queue.push_back(t_curr);
    } while (known > t_curr);
    queue.pop_back();
    if (cur != 1) {
      for (std::size_t q = 0; q < queue.size(); ++q) {
        if (q != 0 || !des.compat) {
          et_tite_rates(pts, queue[q], tm, nn, yy, xx, pt, pe);
        }
        const int s = ts_backfill_dose(des, bdose, nn, pt, pe, rng);
        if (s < 0) continue;
        pts.push_back(et_new_patient(s, queue[q], bf.p_true, bf.p_resp,
                                     bf.resp_cor, tm, rng));
        nn[s] += 1;
        out.nb[s] += 1;
      }
    }

    // Decision.
    et_tite_rates(pts, t_curr, tm, nn, yy, xx, pt, pe);
    const double t = pt[d];
    int nxt = cur - 1;
    int top = cur - 2;           // highest backfill dose, 1-based
    if (t <= bf.lambda1) {
      nxt = cur + 1;
      top = cur;
    } else if (t <= bf.lambda2 || (yy[d] == 1 && nn[d] == 3)) {
      nxt = cur;
      top = cur - 1;
    }
    for (int j = 0; j < n_doses; ++j) {
      if (nn[j] >= bf.n_elim && bf.tox_ok[nn[j] * w + yy[j]] != 1) {
        for (int k = j; k < n_doses; ++k) elim[k] = 1;
        break;
      }
    }
    bdose.clear();
    int jmin = 0;
    while (jmin < n_doses && pe[jmin] < bf.eta1) ++jmin;
    for (int j = jmin; j < top; ++j) {
      if (elim[j] == 0) bdose.push_back(j);
    }

    if (elim[0] == 1) {
      out.esc_stop = TS_ESC_NO_ADMISSIBLE;
      break;
    }
    if (des.compat ? n_esc == des.n_esc : n_esc >= des.n_esc) {
      out.esc_stop = TS_ESC_N_ESC;
      break;
    }
    // Next dose. An exclusion always extends to the higher doses.
    if (des.compat && nxt > cur) {
      if (cur == n_doses && elim[cur - 1] == 1) {
        out.esc_stop = TS_ESC_TOP_EXCLUDED;
        break;
      }
      if (cur == n_doses || elim[nxt - 1] == 1) nxt = cur;
    } else {
      nxt = std::max(1, std::min(nxt, n_doses));
      while (elim[nxt - 1] == 1) --nxt;
    }
    cur = nxt;
    if (nn[cur - 1] >= bf.n_stop) {
      out.esc_stop = TS_ESC_N_STOP;
      break;
    }
  }

  // Backfilling after the end of the escalation.
  if (bf.extension > 0.0 && out.esc_stop != TS_ESC_NO_ADMISSIBLE) {
    const double t_end = t_curr + bf.extension;
    while (t_curr <= t_end) {
      et_tite_rates(pts, t_curr, tm, nn, yy, xx, pt, pe);
      const int s = ts_backfill_dose(des, bdose, nn, pt, pe, rng);
      if (s < 0) break;
      pts.push_back(et_new_patient(s, t_curr, bf.p_true, bf.p_resp,
                                   bf.resp_cor, tm, rng));
      nn[s] += 1;
      out.nb[s] += 1;
      t_curr += et_gap(tm, rng);
    }
  }

  // End of Stage 1: the MTD and the other candidate doses.
  t_curr = ts_last_end(pts);
  out.duration1 = t_curr;
  out.duration = t_curr;
  out.od = 0;
  out.claim = 0;
  out.outcome = TS_NO_STAGE2;
  out.looks_used = 0;
  out.mtd1 = 0;
  ts_final_counts(pts, out.y1, out.x1);
  out.yy = out.y1;
  out.xx = out.x1;
  if (!des.compat) {
    yy = out.y1;
    xx = out.x1;
  }
  std::fill(elim.begin(), elim.end(), 0);
  for (int j = 0; j < n_doses; ++j) {
    if (nn[j] >= bf.n_elim && bf.tox_ok[nn[j] * w + yy[j]] != 1) {
      for (int k = j; k < n_doses; ++k) elim[k] = 1;
      break;
    }
  }
  if (elim[0] == 1) {
    out.esc_stop = TS_ESC_NO_ADMISSIBLE;
    return;
  }
  const std::vector<double> est_y(yy.begin(), yy.end());
  const std::vector<double> est_n(nn.begin(), nn.end());
  int reason = 0;
  out.mtd1 = select_mtd_estimate(&elim[0], &nn[0], &est_y[0], &est_n[0],
                                 n_doses, bf.target, 1, reason);
  std::vector<int> tried, lower;
  for (int j = 0; j < n_doses; ++j) {
    if (nn[j] == 0) continue;
    if (j < out.mtd1 - 1) lower.push_back(j);
    if (j < out.mtd1 - 1 || !des.compat) tried.push_back(j);
  }
  out.candidate[out.mtd1 - 1] = 1;
  if (!lower.empty()) {
    const std::vector<double> u = ts_utilities(tried, nn, yy, xx, bf);
    std::vector<char> taken(lower.size(), 0);
    for (int c = 1; c < des.n_candidates; ++c) {
      int s = -1;
      for (std::size_t k = 0; k < lower.size(); ++k) {
        const int j = lower[k];
        if (taken[k] || (des.compat && bf.tox_ok[nn[j] * w + yy[j]] != 1)) {
          continue;
        }
        if (s < 0 || u[k] >= u[s]) s = static_cast<int>(k);
      }
      if (s < 0) break;
      taken[s] = 1;
      out.candidate[lower[s]] = 1;
    }
  }

  // Stage 2.
  std::vector<int> cand, active, every;
  for (int j = 0; j < n_doses; ++j) {
    every.push_back(j);
    if (out.candidate[j]) cand.push_back(j);
  }
  active = cand;
  std::vector<int> total(nn);
  const int k_looks = static_cast<int>(des.looks.size());
  for (int k = 0; k < k_looks; ++k) {
    ++out.looks_used;
    const int n_act = static_cast<int>(active.size());
    if (des.compat) {
      for (int a = 0; a < n_act; ++a) {
        const int j = active[a];
        const int m = des.looks[k] - total[j];
        std::vector<double> enter(m);
        enter[0] = t_curr;
        for (int i = 1; i < m; ++i) enter[i] = enter[i - 1] + et_gap(tm, rng);
        for (int i = 0; i < m; ++i) {
          pts.push_back(et_new_patient(j, enter[i], bf.p_true, bf.p_resp,
                                       bf.resp_cor, tm, rng));
        }
        t_curr = enter[m - 1];
        total[j] += m;
        out.n2[j] += m;
      }
    } else {
      bool first = true;
      for (;;) {
        int missing = 0, k_open = 0, s = -1;
        for (int a = 0; a < n_act; ++a) {
          const int room = des.looks[k] - total[active[a]];
          if (room > 0) {
            missing += room;
            ++k_open;
            s = active[a];
          }
        }
        if (missing == 0) break;
        if (!first) t_curr += et_gap(tm, rng);
        first = false;
        if (k_open > 1) {
          // Every order of the missing patients is equally likely.
          double v = rng() * missing;
          for (int a = 0; a < n_act; ++a) {
            const int room = std::max(0, des.looks[k] - total[active[a]]);
            if (room > 0 && v < room) {
              s = active[a];
              break;
            }
            v -= room;
          }
        }
        pts.push_back(et_new_patient(s, t_curr, bf.p_true, bf.p_resp,
                                     bf.resp_cor, tm, rng));
        total[s] += 1;
        out.n2[s] += 1;
      }
    }
    t_curr = ts_last_end(pts);
    ts_final_counts(pts, out.yy, out.xx);

    const bool last = (k == k_looks - 1);
    const std::vector<int>& over = des.compat ? every : cand;
    const std::vector<double> u = ts_utilities(over, total, out.yy, out.xx, bf);
    std::vector<double> ua(n_act);
    for (int a = 0; a < n_act; ++a) {
      for (std::size_t c = 0; c < over.size(); ++c) {
        if (over[c] == active[a]) ua[a] = u[c];
      }
    }
    int winner = -1;
    std::vector<int> left;
    for (int a = 0; a < n_act; ++a) {
      const int j = active[a];
      if (out.xx[j] <= des.bounds.fut_resp[k] ||
          out.yy[j] >= des.bounds.fut_tox[k]) {
        out.fut[j] = k + 1;
      } else {
        left.push_back(j);
      }
      if (out.xx[j] >= des.bounds.eff_resp[k] &&
          out.yy[j] <= des.bounds.eff_tox[k]) {
        bool best = true;
        for (int b = 0; b < n_act; ++b) {
          if (b == a) continue;
          if (ua[b] > ua[a] || (!des.compat && ua[b] == ua[a])) best = false;
        }
        if (last || best) out.eff[j] = k + 1;
        if (!last && best && winner < 0) winner = j;
      }
    }
    if (last) {
      out.outcome = TS_COMPLETE;
      break;
    }
    if (winner >= 0) {
      out.outcome = TS_EFFICACY;
      out.od = winner + 1;
      out.claim = 1;
      break;
    }
    if (left.empty()) {
      out.outcome = TS_FUTILITY;
      break;
    }
    active = left;
  }
  out.duration = t_curr;

  if (out.outcome == TS_COMPLETE) {
    const std::vector<double> u = ts_utilities(cand, total, out.yy, out.xx, bf);
    std::size_t s = 0;
    for (std::size_t c = 1; c < cand.size(); ++c) {
      if (u[c] > u[s]) s = c;
    }
    out.od = cand[s] + 1;
    out.claim = (out.eff[cand[s]] > 0) ? 1 : 0;
  }
}

}  // namespace simfastboin

#endif  // SIMFASTBOIN_TWO_STAGE_CORE_H
