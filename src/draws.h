#ifndef SIMFASTBOIN_DRAWS_H
#define SIMFASTBOIN_DRAWS_H

// Kinds of uniform variates that a simulated trial uses, and a generator that
// gives every trial, kind and patient a variate of its own.
//
// The engines ask for a variate with rng(kind). The random number stream of R
// ignores the kind, so the variates are used in the order of the calls. With
// PairedDraws the variate depends only on the seed, the trial, the part of the
// trial, the kind and the number of variates of this kind drawn before in this
// part. The i-th patient then has the same latent variables whatever the
// design, which is the potential outcome simulation of Sweeting et al. (2025).
// The patients of a backfill have kinds of their own (BackfillDraws), so that
// they do not shift the patients of the dose escalation.

#include <cstdint>
#include <algorithm>

namespace simfastboin {

enum DrawKind {
  DRAW_TOX = 0,         // DLT, or the grade of toxicity given by one variate
  DRAW_RESP = 1,        // response
  DRAW_GRADE_TOX = 2,   // grade of toxicity, given an event
  DRAW_GRADE_RESP = 3,  // grade of response, given an event
  DRAW_PK = 4,          // pharmacokinetic outcome
  DRAW_COVARIATE = 5,   // prognostic factors
  DRAW_ARRIVAL = 6,     // time between two arrivals
  DRAW_TIE = 7,         // choice between tied or equally likely doses
  DRAW_ALLOCATION = 8,  // randomization of a patient to a dose
  DRAW_BANDIT = 9,      // posterior draws of a bandit algorithm
  N_DRAW_KINDS = 10
};

// Counter-based uniform variates on (0, 1).
class PairedDraws {
 public:
  explicit PairedDraws(std::uint64_t seed) : seed_(mix(seed + kGolden)) {
    start_trial(0);
  }

  void start_trial(int t) {
    trial_ = mix(seed_ + kTrial * (static_cast<std::uint64_t>(t) + 1));
    start_part(0);
  }

  // Parts of a trial whose patients are matched separately: the subtrials of a
  // drug combination and the second stage of a two-stage design.
  void start_part(int part) {
    part_ = mix(trial_ + kPart * static_cast<std::uint64_t>(part));
    std::fill(next_, next_ + 2 * N_DRAW_KINDS, 0);
  }

  double operator()(int kind) {
    const std::uint64_t stream =
      mix(part_ + kKind * (static_cast<std::uint64_t>(kind) + 1));
    const std::uint64_t z = mix(stream + kGolden * (++next_[kind]));
    return (static_cast<double>(z >> 11) + 0.5) * (1.0 / 9007199254740992.0);
  }

  // Return the last n variates of a kind, which were drawn but not used.
  void give_back(int kind, int n) {
    next_[kind] -= static_cast<std::uint64_t>(n);
  }

  bool paired() const { return true; }

 private:
  static const std::uint64_t kGolden = 0x9e3779b97f4a7c15ULL;
  static const std::uint64_t kTrial = 0xd1342543de82ef95ULL;
  static const std::uint64_t kPart = 0xaf251af3b0f025b5ULL;
  static const std::uint64_t kKind = 0x2545f4914f6cdd1dULL;

  std::uint64_t seed_, trial_, part_;
  std::uint64_t next_[2 * N_DRAW_KINDS];

  // Output function of splitmix64 (Steele, Lea and Flood, 2014).
  static std::uint64_t mix(std::uint64_t z) {
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
  }
};

// Kind of the variate of a patient who is backfilled.
inline int backfill_kind(int kind) { return N_DRAW_KINDS + kind; }

// Hands the variates of the patients who are backfilled to a function that
// draws those of any patient.
template <class Rng>
class BackfillDraws {
 public:
  explicit BackfillDraws(Rng& rng) : rng_(rng) {}
  double operator()(int kind) { return rng_(backfill_kind(kind)); }

 private:
  Rng& rng_;
};

}  // namespace simfastboin

#endif  // SIMFASTBOIN_DRAWS_H
