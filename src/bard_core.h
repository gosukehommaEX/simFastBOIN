#ifndef SIMFASTBOIN_BARD_CORE_H
#define SIMFASTBOIN_BARD_CORE_H

// Core algorithm of the second stage of the BARD design (Zhao et al., 2025),
// written in plain C++ like boin_core.h so that it can be verified outside of
// R. The first stage is a BF-BOIN trial, simulated by backfill_core.h; this
// file starts from its data at the MTD and at the dose one level lower.
//
// New patients are assigned to the two doses by minimization given the
// patients of the first stage: the assignment of a patient aims at equal
// numbers of patients at both doses within each level of the prognostic
// factors that the patient has. The optimal biological dose (OBD) is then
// selected from the patients of both stages.
//
// The prognostic factors are binary and independent of each other, and they
// act on the response only. A patient's profile is the number whose k-th
// binary digit is the k-th factor. Because the first stage does not depend on
// the factors, the profile of a patient of the first stage is drawn here, from
// its distribution given the dose and the response of the patient.
//
// Random numbers come from a generator of their own. A trial draws, in this
// order: the profiles of the patients of the first stage, the lower dose first
// and at each dose the patients with a response first; then for each new
// patient the time since the previous arrival (unless arrivals are fixed), the
// profile, the dose (unless there is one dose only), the response and the DLT.

#include <vector>
#include <cstdint>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <algorithm>
#include "tite_core.h"

namespace simfastboin {

// The generator of the second stage is seeded with the seed of the arrivals
// of the first, combined with this key by exclusive or.
const std::uint64_t BARD_STREAM_KEY = 0xA0761D6478BD642FULL;

enum BardRandomization { BARD_MINIMIZATION = 0, BARD_SIMPLE = 1 };

// Outcomes in the order of the utility: (no response, DLT), (no response, no
// DLT), (response, DLT) and (response, no DLT).
const int BARD_OUTCOMES = 4;

// The settings of the second stage and of the selection of the OBD.
struct BardDesign {
  int n_doses;
  int n2;                             // patients at both doses in the end, even
  bool combine;                       // count the patients of the first stage
  int randomization;                  // BardRandomization
  double prob_min;                    // probability of the dose that minimizes
  int n_factors;
  std::vector<int> balanced;          // factors that enter the minimization
  std::vector<double> profile_cum;    // cumulative probabilities of a profile
  std::vector<double> cum_resp;       // the same given a response, by dose
  std::vector<double> cum_no_resp;    // the same given no response, by dose
  std::vector<double> p_resp;         // response probability, dose by profile
  std::vector<double> p_dlt_resp;     // DLT probability given a response
  std::vector<double> p_dlt_no_resp;  // DLT probability given no response
  int accrual;
  double accrual_rate;
  double follow_up;                   // follow-up of the last patient
  // Selection of the OBD
  std::vector<double> utility;
  double prior_utility;
  double margin;
  double cutoff_tox;
  double cutoff_resp;
  int max_n;
  std::vector<double> prob_toxic;     // Pr(DLT rate > limit), (max_n + 1)^2
  std::vector<double> prob_futile;    // Pr(response rate < limit)
};

// The data at one dose.
struct BardArm {
  int dose;                           // index of the dose, from 0
  int outcome[BARD_OUTCOMES];
  std::vector<int> with_factor;       // patients who have each factor
  int n() const {
    return outcome[0] + outcome[1] + outcome[2] + outcome[3];
  }
  int n_tox() const { return outcome[0] + outcome[2]; }
  int n_resp() const { return outcome[2] + outcome[3]; }
};

inline int bard_outcome(bool resp, bool dlt) {
  return (resp ? 2 : 0) + (dlt ? 0 : 1);
}

// First index whose cumulative probability exceeds u, among m from begin.
inline int bard_profile(const double* cum, int m, double u) {
  int k = 0;
  while (k < m - 1 && u >= cum[k]) ++k;
  return k;
}

// Add one patient to a dose.
inline void bard_add(BardArm& arm, int profile, int outcome) {
  ++arm.outcome[outcome];
  for (std::size_t k = 0; k < arm.with_factor.size(); ++k) {
    if ((profile >> k) & 1) ++arm.with_factor[k];
  }
}

// Sum over the balanced factors of the absolute difference between the two
// doses in the number of patients who share the level of the new patient, once
// the patient has been assigned to the lower dose (shift 1) or to the higher
// dose (shift -1).
inline int bard_imbalance(const BardDesign& des, const BardArm& low,
                          const BardArm& high, int profile, int shift) {
  int sum = 0;
  for (std::size_t i = 0; i < des.balanced.size(); ++i) {
    const int k = des.balanced[i];
    int diff = low.with_factor[k] - high.with_factor[k];
    if (((profile >> k) & 1) == 0) diff = low.n() - high.n() - diff;
    sum += std::abs(diff + shift);
  }
  return sum;
}

// Posterior mean utility of a dose with a symmetric Dirichlet prior.
inline double bard_utility(const BardDesign& des, const int* outcome) {
  double sum = 0.0;
  double total = 0.0;
  for (int h = 0; h < BARD_OUTCOMES; ++h) {
    sum += des.utility[h] * (outcome[h] + des.prior_utility);
    total += outcome[h] + des.prior_utility;
  }
  return sum / total;
}

struct BardSelection {
  int obd_margin;                     // 0 low, 1 high, -1 none
  int obd_utility;
  bool admissible[2];
  double prob_toxic[2];               // after the isotonic adjustment
  double prob_futile[2];
  double utility[2];
};

// Select the OBD from the outcomes at one or two doses, the lower dose first.
// A dose without patients is not admissible. With two doses and a posterior
// probability of excessive toxicity that is higher at the lower dose, both
// probabilities are replaced by their mean weighted by the patients.
inline BardSelection bard_select(const BardDesign& des, int n_arms,
                                 const int outcome[2][BARD_OUTCOMES]) {
  BardSelection sel;
  int n[2] = {0, 0};
  double rate[2] = {0.0, 0.0};
  const int stride = des.max_n + 1;
  for (int a = 0; a < 2; ++a) {
    sel.admissible[a] = false;
    sel.prob_toxic[a] = std::numeric_limits<double>::quiet_NaN();
    sel.prob_futile[a] = std::numeric_limits<double>::quiet_NaN();
    sel.utility[a] = std::numeric_limits<double>::quiet_NaN();
    if (a >= n_arms) continue;
    const int* o = outcome[a];
    n[a] = o[0] + o[1] + o[2] + o[3];
    if (n[a] == 0) continue;
    const int x = o[2] + o[3];
    rate[a] = static_cast<double>(x) / n[a];
    sel.prob_toxic[a] = des.prob_toxic[n[a] * stride + o[0] + o[2]];
    sel.prob_futile[a] = des.prob_futile[n[a] * stride + x];
    sel.utility[a] = bard_utility(des, o);
  }
  if (n[0] > 0 && n[1] > 0 && sel.prob_toxic[0] > sel.prob_toxic[1]) {
    const double pooled =
      (n[0] * sel.prob_toxic[0] + n[1] * sel.prob_toxic[1]) / (n[0] + n[1]);
    sel.prob_toxic[0] = pooled;
    sel.prob_toxic[1] = pooled;
  }
  for (int a = 0; a < 2; ++a) {
    sel.admissible[a] = n[a] > 0 && sel.prob_toxic[a] <= des.cutoff_tox &&
      sel.prob_futile[a] <= des.cutoff_resp;
  }

  if (sel.admissible[0] && sel.admissible[1]) {
    // The tolerance keeps a difference equal to the margin from being decided
    // by the rounding of the rates.
    sel.obd_margin = (rate[1] - rate[0] <= des.margin + 1e-9) ? 0 : 1;
    sel.obd_utility = (sel.utility[1] > sel.utility[0] + 1e-9) ? 1 : 0;
  } else {
    sel.obd_margin = sel.admissible[0] ? 0 : (sel.admissible[1] ? 1 : -1);
    sel.obd_utility = sel.obd_margin;
  }
  return sel;
}

// The result of the second stage of one trial.
struct BardResult {
  int n_arms;
  BardArm arm[2];                     // data that enter the selection
  int n_new[2];                       // new patients at each dose
  int new_tox[2];
  int new_resp[2];
  double duration;                    // of both stages
  BardSelection sel;
};

// Run the second stage of one trial. stage1 holds the outcomes of the first
// stage, dose by outcome, mtd is the index of the MTD, from 0, and duration1
// the duration of the first stage. When the MTD is the lowest dose the second
// stage has this dose alone, up to half of n2 patients.
template <class Rng>
void bard_stage2(const BardDesign& des, const int* stage1, int mtd,
                 double duration1, Rng& rng, BardResult& res) {
  const int n_profiles = static_cast<int>(des.profile_cum.size());
  res.n_arms = (mtd == 0) ? 1 : 2;
  for (int a = 0; a < 2; ++a) {
    BardArm& arm = res.arm[a];
    arm.dose = (res.n_arms == 1) ? 0 : mtd - 1 + a;
    for (int h = 0; h < BARD_OUTCOMES; ++h) arm.outcome[h] = 0;
    arm.with_factor.assign(des.n_factors, 0);
    res.n_new[a] = res.new_tox[a] = res.new_resp[a] = 0;
  }

  rng.start_part(1);
  if (des.combine) {
    for (int a = 0; a < res.n_arms; ++a) {
      BardArm& arm = res.arm[a];
      const int* o = stage1 + arm.dose * BARD_OUTCOMES;
      const double* cum[2] = {&des.cum_resp[arm.dose * n_profiles],
                              &des.cum_no_resp[arm.dose * n_profiles]};
      for (int part = 0; part < 2; ++part) {
        // The patients with a response first, those with a DLT first.
        const int first = (part == 0) ? 2 : 0;
        for (int h = first; h < first + 2; ++h) {
          for (int i = 0; i < o[h]; ++i) {
            bard_add(arm, bard_profile(cum[part], n_profiles,
                                       rng(DRAW_COVARIATE)), h);
          }
        }
      }
    }
  }

  const int per_arm = des.n2 / 2;
  int remaining[2] = {0, 0};
  int n_enroll;
  if (res.n_arms == 1) {
    n_enroll = std::max(0, per_arm - res.arm[0].n());
    remaining[0] = n_enroll;
  } else {
    n_enroll = std::max(0, des.n2 - res.arm[0].n() - res.arm[1].n());
    remaining[0] = std::min(n_enroll, std::max(0, per_arm - res.arm[0].n()));
    remaining[1] = n_enroll - remaining[0];
  }

  rng.start_part(2);
  double t = duration1;
  for (int i = 0; i < n_enroll; ++i) {
    t += arrival_gap(des.accrual, des.accrual_rate, rng);
    const int profile = bard_profile(&des.profile_cum[0], n_profiles,
                                     rng(DRAW_COVARIATE));
    int a = 0;
    if (res.n_arms == 2) {
      double p_low;
      if (des.randomization == BARD_SIMPLE) {
        p_low = static_cast<double>(remaining[0]) /
          (remaining[0] + remaining[1]);
      } else {
        const BardArm& low = res.arm[0];
        const BardArm& high = res.arm[1];
        const int g_low = bard_imbalance(des, low, high, profile, 1);
        const int g_high = bard_imbalance(des, low, high, profile, -1);
        p_low = (g_low < g_high) ? des.prob_min :
          (g_low > g_high) ? 1.0 - des.prob_min : 0.5;
      }
      a = (rng(DRAW_ALLOCATION) < p_low) ? 0 : 1;
      --remaining[a];
    }
    const int dose = res.arm[a].dose;
    const bool resp = rng(DRAW_RESP) < des.p_resp[dose * n_profiles + profile];
    const bool dlt = rng(DRAW_TOX) < (resp ? des.p_dlt_resp[dose] :
                                      des.p_dlt_no_resp[dose]);
    bard_add(res.arm[a], profile, bard_outcome(resp, dlt));
    ++res.n_new[a];
    if (dlt) ++res.new_tox[a];
    if (resp) ++res.new_resp[a];
  }
  res.duration = (n_enroll > 0) ? t + des.follow_up : duration1;

  int outcome[2][BARD_OUTCOMES];
  for (int a = 0; a < 2; ++a) {
    for (int h = 0; h < BARD_OUTCOMES; ++h) {
      outcome[a][h] = res.arm[a].outcome[h];
    }
  }
  res.sel = bard_select(des, res.n_arms, outcome);
}

}  // namespace simfastboin

#endif  // SIMFASTBOIN_BARD_CORE_H
