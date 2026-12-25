#ifndef SIMFASTBOIN_POP_CORE_H
#define SIMFASTBOIN_POP_CORE_H

// Core algorithm of the posterior predictive (PoP) design of Fu, Zhou and Lee
// (2025), written in plain C++ like boin_core.h.

#include <vector>
#include <algorithm>
#include "draws.h"

namespace simfastboin {

// Stop codes returned by pop_simulate_one().
enum PopStop {
  POP_STOP_ALL_EXCLUDED = 0,
  POP_STOP_N_EARLYSTOP = 1,
  POP_STOP_MAX_SAMPLE_SIZE = 2
};

// State of a dose.
enum PopDose {
  POP_OPEN = 0,
  POP_TOO_TOXIC = 1,       // excluded with every higher dose
  POP_SUBTHERAPEUTIC = 2   // excluded with every lower dose
};

// Decision boundaries, indexed by the number of patients minus one. The
// caller encodes a missing boundary by a value that no count of DLTs reaches:
// -1 in esc and low, the number of patients plus one in deesc and elim.
struct PopRules {
  std::vector<int> esc;    // escalate when y <= esc
  std::vector<int> deesc;  // de-escalate when y >= deesc
  std::vector<int> low;    // exclude this dose and below when y <= low
  std::vector<int> elim;   // exclude this dose and above when y >= elim
};

// Next dose (0-based) after y DLTs among n patients at dose d. The dose does
// not change when the dose above or below it is excluded or does not exist.
inline int pop_next_dose(int d, int n, int y, const PopRules& rules,
                         const std::vector<char>& state) {
  const int n_doses = static_cast<int>(state.size());
  if (y <= rules.esc[n - 1]) {
    return (d < n_doses - 1 && state[d + 1] == POP_OPEN) ? d + 1 : d;
  }
  if (y >= rules.deesc[n - 1]) {
    return (d > 0 && state[d - 1] == POP_OPEN) ? d - 1 : d;
  }
  return d;
}

// Simulate a single PoP trial.
//
// rng(DRAW_TOX) must return one uniform variate on (0, 1) per call; one is
// drawn per patient, in enrollment order. With titration, one patient is
// treated per dose until the first DLT, which is followed by the decision for
// one patient, or until the highest dose has been reached; full cohorts
// follow. The doses are excluded after the full cohorts only. The last cohort
// is cut short by the maximum sample size. n_earlystop is 0 when the trial
// does not stop for the number of patients at a dose. cohorts_used counts the
// full cohorts.
template <class Rng>
inline void pop_simulate_one(const std::vector<double>& p_true,
                             const std::vector<int>& cohort_size,
                             int start_dose, bool titration, int n_earlystop,
                             bool early_stop_simple, const PopRules& rules,
                             int max_total_pts, Rng& rng,
                             std::vector<int>& n, std::vector<int>& y,
                             std::vector<char>& state, int& cohorts_used,
                             int& stop_code) {
  const int n_doses = static_cast<int>(p_true.size());
  const int n_cohort = static_cast<int>(cohort_size.size());
  std::fill(n.begin(), n.end(), 0);
  std::fill(y.begin(), y.end(), 0);
  std::fill(state.begin(), state.end(), static_cast<char>(POP_OPEN));
  cohorts_used = 0;
  stop_code = POP_STOP_MAX_SAMPLE_SIZE;

  int d = start_dose - 1;
  int total = 0;

  if (titration) {
    while (total < max_total_pts) {
      const bool dlt = rng(DRAW_TOX) < p_true[d];
      n[d] = 1;
      ++total;
      if (dlt) {
        y[d] = 1;
        d = pop_next_dose(d, 1, 1, rules, state);
        break;
      }
      if (d == n_doses - 1) break;
      ++d;
    }
  }

  for (int i = 0; i < n_cohort && total < max_total_pts; ++i) {
    ++cohorts_used;
    const int cs = std::min(cohort_size[i], max_total_pts - total);
    for (int k = 0; k < cs; ++k) {
      if (rng(DRAW_TOX) < p_true[d]) ++y[d];
    }
    n[d] += cs;
    total += cs;

    const int at = n[d] - 1;
    if (y[d] <= rules.low[at]) {
      for (int j = 0; j <= d; ++j) state[j] = POP_SUBTHERAPEUTIC;
    } else if (y[d] >= rules.elim[at]) {
      for (int j = d; j < n_doses; ++j) state[j] = POP_TOO_TOXIC;
    }
    if (std::find(state.begin(), state.end(), static_cast<char>(POP_OPEN)) ==
        state.end()) {
      stop_code = POP_STOP_ALL_EXCLUDED;
      return;
    }

    const int next = pop_next_dose(d, n[d], y[d], rules, state);
    if (n_earlystop > 0 && n[d] >= n_earlystop &&
        (early_stop_simple || next == d)) {
      stop_code = POP_STOP_N_EARLYSTOP;
      return;
    }
    d = next;
  }
}

}  // namespace simfastboin

#endif  // SIMFASTBOIN_POP_CORE_H
