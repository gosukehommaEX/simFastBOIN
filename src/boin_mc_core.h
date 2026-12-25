#ifndef SIMFASTBOIN_BOIN_MC_CORE_H
#define SIMFASTBOIN_BOIN_MC_CORE_H

// Core algorithm of the BOIN-MC design (Takeda and Kojima, 2026), which finds
// the optimal dose of a drug A alone and together with a drug B in one trial,
// written in plain C++ like bf_boinet_core.h so that it can be verified
// outside of R as well.
//
// The dose matrix has J levels of drug A (rows a) and K = M + 1 levels of
// drug B (columns b); column 0 is drug A alone. The combination (a, b),
// 0-based, is element c = a + J * b. The matrix is searched in subtrials, each
// a path along which the DLT probability increases, run with the
// dose-finding and backfilling rules of BF-BOIN-ET (bf_et_treat()):
//   - S1: (1, 0), ..., (J, 0), which gives the MTD and the OBD of drug A alone;
//   - S2: (s, 1), ..., (s, M), (s + 1, M), ..., (MTD, M), where s is the OBD
//     when it is below the MTD, OBD - 1 when it is the MTD and not the lowest
//     dose, and 1 otherwise (or always, with start_lowest);
//   - when the DLT rate at (s, 1) is at most lambda1 (Step 3): for b = M - 1,
//     ..., 1 with a DLT rate of at most lambda1 at (s, b), the subtrial
//     (s + 1, b), ..., (MTD, b);
//   - otherwise (Step 3'): the subtrial (a, 1), ..., (a, M) for a = s - 1, and
//     then one level lower as long as the DLT rate at (a, 1) is above lambda1.
// No data are shared between the subtrials. The optimal combination is chosen
// at the end from the data of all of them (mc_select()).
//
// With compat, the rules are those of the program of the authors
// (github.com/masahikoji/BOIN-MC); see mc_simulate_one() and mc_select().

#include <vector>
#include <cmath>
#include <algorithm>
#include "bf_boinet_core.h"
#include "boin_etc_core.h"

namespace simfastboin {

// Why the subtrials end.
enum McStop {
  MC_STOP_NO_MONO_OBD = 0,       // no OBD of drug A alone
  MC_STOP_COMB_EXCLUDED = 1,     // every combination of S2 was excluded
  MC_STOP_COMPLETED = 2          // every subtrial was run
};

// The direction taken after S2.
enum McStep {
  MC_STEP_NONE = 0,              // no combination was tried
  MC_STEP_HIGHER = 1,            // Step 3
  MC_STEP_LOWER = 2              // Step 3'
};

// Reasons returned by mc_select().
enum McObdReason {
  MC_OBD_SELECTED = 0,
  MC_OBD_NO_ADMISSIBLE = 1
};

struct McDesign {
  int n_rows;                    // J
  int n_cols;                    // K
  std::vector<double> p_true;    // column-major
  std::vector<double> p_resp;
  EtTiming tm;                   // Weibull parameters of every combination
  BfEtDesign rule;               // rules of a subtrial; p_true, p_resp, eta1
                                 // and resp_ok are filled for each subtrial
  double eta1_mono, eta1_comb;   // boundary of the response rate
  std::vector<int> resp_ok_mono, resp_ok_comb;
  double cutoff_eli;             // compat only
  bool start_lowest;             // S2 starts at (1, 1)
  bool compat;
};

// The result of a trial, with one entry per combination where a vector.
struct McTrial {
  std::vector<int> n, nb, y, x;
  int mtd, obd;                  // of drug A alone (1-based), or 0
  int start;                     // s (1-based), or 0
  int step;                      // McStep
  int n_subtrials;
  int stop_code;
  double duration, duration_mono;
};

// Doses of a path up to the first one whose DLT data are not acceptable, which
// excludes itself and every higher dose.
inline int mc_n_tolerable(const std::vector<int>& n, const std::vector<int>& y,
                          const BfEtDesign& des, int n_min) {
  const int w = des.max_n + 1;
  for (std::size_t j = 0; j < n.size(); ++j) {
    if (n[j] >= n_min && n[j] > 0 && des.tox_ok[n[j] * w + y[j]] != 1) {
      return static_cast<int>(j);
    }
  }
  return static_cast<int>(n.size());
}

// MTD and OBD (1-based, 0 when there is none) of the doses of drug A alone
// from their data. Without compat, the MTD is the tried dose that is not
// excluded by the DLT data with the isotonic DLT rate closest to the target
// (ties to the higher dose), and the OBD the dose up to it, with acceptable
// DLT and response data, of the highest utility (ties to the lower dose). With
// compat, the MTD is the one of BOIN::select.mtd().
inline void mc_mono_doses(const std::vector<int>& n, const std::vector<int>& y,
                          const std::vector<int>& x, const BfEtDesign& des,
                          double cutoff_eli, bool compat, int& mtd, int& obd) {
  const int w = des.max_n + 1;
  mtd = 0;
  obd = 0;
  std::vector<int> eva;
  for (std::size_t j = 0; j < n.size(); ++j) {
    if (n[j] > 0) eva.push_back(static_cast<int>(j));
  }
  const int k_doses = static_cast<int>(eva.size());
  if (k_doses == 0) return;
  std::vector<double> pt(k_doses), pe(k_doses);
  std::vector<char> cand(k_doses);
  bool any = false;
  for (int k = 0; k < k_doses; ++k) {
    const int j = eva[k];
    pt[k] = static_cast<double>(y[j]) / n[j];
    pe[k] = static_cast<double>(x[j]) / n[j];
    cand[k] = (des.tox_ok[n[j] * w + y[j]] == 1 &&
               des.resp_ok[n[j] * w + x[j]] == 1) ? 1 : 0;
    if (cand[k]) any = true;
  }
  pava_equal(pt);

  if (compat) {
    if (!any) return;
    if (k_doses == 1) {
      mtd = obd = eva[0] + 1;
      return;
    }
    int reason = 0;
    mtd = select_mtd_one(&n[0], &y[0], static_cast<int>(n.size()), des.target,
                         cutoff_eli, false, 0.05, false, 1.0, 1, reason);
    if (mtd == 0) return;
    for (int k = 0; k < k_doses; ++k) {
      if (eva[k] + 1 > mtd) cand[k] = 0;
    }
    const int k = bf_obd_choose(pt, pe, cand, des);
    if (k >= 0) obd = eva[k] + 1;
    return;
  }

  const int tolerable = mc_n_tolerable(n, y, des, 1);
  double best = 0.0;
  for (int k = 0; k < k_doses && eva[k] < tolerable; ++k) {
    const double dist = et_round10(std::fabs(pt[k] - des.target));
    if (mtd == 0 || dist <= best) {
      best = dist;
      mtd = eva[k] + 1;
    }
  }
  double best_u = 0.0;
  for (int k = 0; k < k_doses && eva[k] < mtd; ++k) {
    if (!cand[k]) continue;
    const double u = bf_utility(pe[k], pt[k], des);
    if (obd == 0 || u > best_u) {
      best_u = u;
      obd = eva[k] + 1;
    }
  }
}

// Whether the data of a finished subtrial exclude all of its combinations: a
// combination with at least n_elim patients is excluded with every higher one
// by its DLT data, or alone by its response data.
inline bool mc_all_excluded(const std::vector<int>& n,
                            const std::vector<int>& y,
                            const std::vector<int>& x, const BfEtDesign& des) {
  const int w = des.max_n + 1;
  const int tolerable = mc_n_tolerable(n, y, des, des.n_elim);
  for (int j = 0; j < tolerable; ++j) {
    if (n[j] < des.n_elim || des.resp_ok[n[j] * w + x[j]] == 1) return false;
  }
  return true;
}

// Level of drug A (1-based) at which S2 starts.
inline int mc_start_level(int mtd, int obd, bool start_lowest) {
  if (start_lowest) return 1;
  if (obd < mtd) return obd;
  return std::max(obd - 1, 1);
}

// Combinations (column-major) of S2, and of the subtrials along drug A at
// level b and along drug B at level a (1-based levels; b = 0 is drug A alone).
inline std::vector<int> mc_path_s2(int start, int mtd, int J, int M) {
  std::vector<int> out;
  for (int b = 1; b <= M; ++b) out.push_back(start - 1 + J * b);
  for (int a = start + 1; a <= mtd; ++a) out.push_back(a - 1 + J * M);
  return out;
}

inline std::vector<int> mc_path_a(int from, int to, int b, int J) {
  std::vector<int> out;
  for (int a = from; a <= to; ++a) out.push_back(a - 1 + J * b);
  return out;
}

inline std::vector<int> mc_path_b(int a, int M, int J) {
  std::vector<int> out;
  for (int b = 1; b <= M; ++b) out.push_back(a - 1 + J * b);
  return out;
}

// Whether the DLT rate at level a of drug A and b of drug B (1-based) is at
// most lambda1; false when the combination has no patients.
inline bool mc_low_rate(const std::vector<int>& n, const std::vector<int>& y,
                        int a, int b, int J, double lambda1) {
  const int c = a - 1 + J * b;
  return n[c] > 0 && static_cast<double>(y[c]) / n[c] <= lambda1;
}

// The next subtrial after S2 from the data of the finished ones: the first of
// the sequence whose lowest combination has no patients. Empty when all have
// been run. step tells the direction.
//
// With break_early the subtrials of Step 3 stop at the first level of drug B
// with a DLT rate above lambda1 (the program of the authors), instead of
// leaving out this level only.
inline std::vector<int> mc_next_path(const std::vector<int>& n,
                                     const std::vector<int>& y, int start,
                                     int mtd, int J, int M, double lambda1,
                                     bool break_early, int& step) {
  if (mc_low_rate(n, y, start, 1, J, lambda1)) {
    step = MC_STEP_HIGHER;
    if (start < mtd) {
      for (int b = M - 1; b >= 1; --b) {
        if (!mc_low_rate(n, y, start, b, J, lambda1)) {
          if (break_early) break;
          continue;
        }
        if (n[start + J * b] == 0) return mc_path_a(start + 1, mtd, b, J);
      }
    }
    return std::vector<int>();
  }
  step = MC_STEP_LOWER;
  for (int a = start - 1; a >= 1; --a) {
    if (n[a - 1 + J] == 0) return mc_path_b(a, M, J);
    if (mc_low_rate(n, y, a, 1, J, lambda1)) break;
  }
  return std::vector<int>();
}

// Run a subtrial along the combinations of path and add its data to trial.
// Without compat the outcomes are the final ones, known when the last patient
// has finished both assessments; with compat those known at the last
// decision. stopped tells whether every combination was excluded (with
// compat, also when the rule of BOIN excludes the lowest one).
template <class Rng>
inline void mc_run_subtrial(const McDesign& des, const std::vector<int>& path,
                            bool mono, Rng& rng, McTrial& trial,
                            std::vector<int>& n, std::vector<int>& y,
                            std::vector<int>& x, bool& stopped) {
  const int m = static_cast<int>(path.size());
  BfEtDesign rule = des.rule;
  EtTiming tm = des.tm;
  rule.p_true.resize(m);
  rule.p_resp.resize(m);
  tm.shape_t.resize(m);
  tm.scale_t.resize(m);
  tm.shape_e.resize(m);
  tm.scale_e.resize(m);
  for (int k = 0; k < m; ++k) {
    const int c = path[k];
    rule.p_true[k] = des.p_true[c];
    rule.p_resp[k] = des.p_resp[c];
    tm.shape_t[k] = des.tm.shape_t[c];
    tm.scale_t[k] = des.tm.scale_t[c];
    tm.shape_e[k] = des.tm.shape_e[c];
    tm.scale_e[k] = des.tm.scale_e[c];
  }
  rule.eta1 = mono ? des.eta1_mono : des.eta1_comb;
  rule.resp_ok = mono ? des.resp_ok_mono : des.resp_ok_comb;

  std::vector<EtPatient> pts;
  std::vector<int> nb(m), yb(m), xb(m);
  n.assign(m, 0);
  y.assign(m, 0);
  x.assign(m, 0);
  int n_esc = 0, cohorts = 0, stop_code = 0;
  rng.start_part(trial.n_subtrials);
  double duration = 0.0;
  bf_et_treat(rule, tm, rng, pts, n, nb, y, x, yb, xb, n_esc, cohorts,
              stop_code, stopped, duration);
  if (des.compat) {
    int n_esc_max = 0;
    for (std::size_t i = 0; i < rule.cohort_size.size(); ++i) {
      n_esc_max += rule.cohort_size[i];
    }
    // An early stop at the last cohort is not one for the program.
    if (stopped && n_esc >= n_esc_max) stopped = false;
  } else {
    std::fill(y.begin(), y.end(), 0);
    std::fill(x.begin(), x.end(), 0);
    for (std::size_t i = 0; i < pts.size(); ++i) {
      y[pts[i].dose] += pts[i].dlt;
      x[pts[i].dose] += pts[i].resp;
    }
  }
  // A combination that appears twice (compat) keeps its last data.
  for (int k = 0; k < m; ++k) {
    trial.n[path[k]] = n[k];
    trial.nb[path[k]] = nb[k];
    trial.y[path[k]] = y[k];
    trial.x[path[k]] = x[k];
  }
  trial.n_subtrials += 1;
  trial.duration += duration;
}

// Simulate a single BOIN-MC trial.
//
// For every subtrial, rng() is called as in bf_et_treat(). duration is the sum
// of the durations of the subtrials, each lasting until its last patient has
// finished both assessments.
//
// With compat: the outcomes of a subtrial are those known at its last
// decision; the MTD of drug A alone is the one of BOIN::select.mtd(); when it
// is the lowest dose, the highest combination of S2 is entered twice, and only
// the data of the second entry are kept; after S2 the trial ends also when the
// data exclude its lowest combination by the rule of BOIN; Step 3 stops at the
// first level of drug B with a DLT rate above lambda1; and the rates behind the
// backfilling use shared_resp_n (bf_boinet_core.h).
template <class Rng>
inline void mc_simulate_one(const McDesign& des, Rng& rng, McTrial& trial) {
  const int J = des.n_rows;
  const int M = des.n_cols - 1;
  const double lambda1 = des.rule.lambda1;
  const int size = J * des.n_cols;
  trial.n.assign(size, 0);
  trial.nb.assign(size, 0);
  trial.y.assign(size, 0);
  trial.x.assign(size, 0);
  trial.mtd = trial.obd = trial.start = 0;
  trial.step = MC_STEP_NONE;
  trial.n_subtrials = 0;
  trial.duration = 0.0;
  std::vector<int> n, y, x;
  bool stopped = false;

  mc_run_subtrial(des, mc_path_a(1, J, 0, J), true, rng, trial, n, y, x,
                  stopped);
  trial.duration_mono = trial.duration;
  if (!stopped) {
    BfEtDesign rule = des.rule;
    rule.resp_ok = des.resp_ok_mono;
    mc_mono_doses(n, y, x, rule, des.cutoff_eli, des.compat, trial.mtd,
                  trial.obd);
  }
  if (trial.obd == 0) {
    trial.stop_code = MC_STOP_NO_MONO_OBD;
    return;
  }

  trial.start = mc_start_level(trial.mtd, trial.obd, des.start_lowest);
  std::vector<int> path = mc_path_s2(trial.start, trial.mtd, J, M);
  if (des.compat && trial.start == trial.mtd) path.push_back(path.back());
  mc_run_subtrial(des, path, false, rng, trial, n, y, x, stopped);
  if (des.compat && !stopped) {
    int tried = 0;
    bool any = false;
    const int w = des.rule.max_n + 1;
    for (std::size_t k = 0; k < n.size(); ++k) {
      if (n[k] == 0) continue;
      ++tried;
      if (des.rule.tox_ok[n[k] * w + y[k]] == 1 &&
          des.resp_ok_comb[n[k] * w + x[k]] == 1) any = true;
    }
    if (tried > 1 && any) {
      int reason = 0;
      const int mtd = select_mtd_one(&n[0], &y[0], static_cast<int>(n.size()),
                                     des.rule.target, des.cutoff_eli, false,
                                     0.05, false, 1.0, 1, reason);
      stopped = mtd == 0;
    }
  }
  if (stopped) {
    trial.stop_code = MC_STOP_COMB_EXCLUDED;
    return;
  }

  trial.stop_code = MC_STOP_COMPLETED;
  for (;;) {
    path = mc_next_path(trial.n, trial.y, trial.start, trial.mtd, J, M,
                        lambda1, des.compat, trial.step);
    if (path.empty()) return;
    mc_run_subtrial(des, path, false, rng, trial, n, y, x, stopped);
  }
}

// Select the optimal combination from the data of all subtrials. Returns its
// index (column-major, 0-based) or -1; iso receives the isotonic DLT rates,
// mtdc the level of drug A (1-based) of the MTD at every level of drug B and
// util the utilities of the tried combinations.
//
// The rates (y + 0.05) / (n + 0.1) of all combinations, tried or not, are made
// monotone along both drugs. At every level of drug B the MTD is the
// combination whose rate is closest to the target (ties to the higher dose).
// The candidates are the tried combinations up to it whose own data meet the
// DLT and the response criteria, and the one with the highest utility is
// selected; ties go to the lowest sum of the two levels, then to the lowest
// level of drug B.
//
// With compat: before the isotonic regression, the untried combinations below
// the lowest tried level of drug A take the rate of the latter, and a
// combination with unacceptable DLT data gets 0.999, together with every
// combination with at least its level of both drugs; the MTD at a level of
// drug B is chosen among the tried combinations; the response data exclude no
// combination, neither do the DLT data in another way; and ties go to the
// highest level of drug B, then of drug A.
inline int mc_select(const std::vector<int>& n, const std::vector<int>& y,
                     const std::vector<int>& x, int J, int K,
                     const BfEtDesign& rule,
                     const std::vector<int>& resp_ok_mono,
                     const std::vector<int>& resp_ok_comb, bool compat,
                     std::vector<double>& iso, std::vector<int>& mtdc,
                     std::vector<double>& util, bool& converged) {
  const int size = J * K;
  const int w = rule.max_n + 1;
  iso.resize(size);
  mtdc.assign(K, 0);
  for (int c = 0; c < size; ++c) iso[c] = (y[c] + 0.05) / (n[c] + 0.1);
  if (compat) {
    // The program recognizes an untried combination by a rate of 0.5, which a
    // tried one with DLTs in half of its patients also has.
    for (int b = 0; b < K; ++b) {
      int first = 0;
      while (first < J && std::fabs(iso[first + J * b] - 0.5) < 1e-12) ++first;
      if (first == J) continue;
      for (int a = 0; a < first; ++a) iso[a + J * b] = iso[first + J * b];
    }
    std::vector<char> toxic(size, 0);
    for (int b = 0; b < K; ++b) {
      for (int a = 0; a < J; ++a) {
        const int c = a + J * b;
        if (n[c] > 0 && rule.tox_ok[n[c] * w + y[c]] != 1) toxic[c] = 1;
        if (a > 0 && toxic[c - 1]) toxic[c] = 1;
        if (b > 0 && toxic[c - J]) toxic[c] = 1;
        if (toxic[c]) iso[c] = 0.999;
      }
    }
  }
  converged = etc_biviso_fit(J, K, &iso[0]);

  for (int b = 0; b < K; ++b) {
    double best = -1.0;
    for (int a = 0; a < J; ++a) {
      const int c = a + J * b;
      if (compat && n[c] == 0) continue;
      const double d = std::fabs(iso[c] - rule.target);
      if (best < 0.0 || d < best) best = d;
    }
    if (best < 0.0) continue;
    for (int a = 0; a < J; ++a) {
      const int c = a + J * b;
      if (compat && n[c] == 0) continue;
      if (std::fabs(iso[c] - rule.target) <= best + ETC_MTD_TOL) {
        mtdc[b] = a + 1;
      }
    }
  }

  int obd = -1;
  double best = 0.0;
  for (int b = 0; b < K; ++b) {
    const std::vector<int>& resp_ok = (b == 0) ? resp_ok_mono : resp_ok_comb;
    for (int a = 0; a < J; ++a) {
      const int c = a + J * b;
      if (n[c] == 0) continue;
      util[c] = bf_utility(static_cast<double>(x[c]) / n[c], iso[c], rule);
      if (a + 1 > mtdc[b]) continue;
      if (!compat && (rule.tox_ok[n[c] * w + y[c]] != 1 ||
                      resp_ok[n[c] * w + x[c]] != 1)) continue;
      const double diff = (obd < 0) ? 1.0 : util[c] - best;
      bool better = diff > ETC_UTIL_TOL;
      if (!better && diff >= -ETC_UTIL_TOL) {
        better = compat || (a + b < obd % J + obd / J);
      }
      if (better) {
        obd = c;
        best = util[c];
      }
    }
  }
  return obd;
}

}  // namespace simfastboin

#endif  // SIMFASTBOIN_BOIN_MC_CORE_H
