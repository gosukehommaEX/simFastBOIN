#ifndef SIMFASTBOIN_ENGINE_RNG_H
#define SIMFASTBOIN_ENGINE_RNG_H

// The random numbers of the Rcpp glue: the stream of R, or the variates of
// PairedDraws when the trials of several designs are to be compared on the
// same simulated patients.

#include <Rcpp.h>
#include <cstdint>
#include "draws.h"
#include "tite_core.h"

namespace simfastboin {

// paired_key is the seed of PairedDraws; a negative value asks for the stream
// of R, on which start_trial(), start_part() and give_back() have no effect.
class EngineRng {
 public:
  explicit EngineRng(double paired_key)
    : paired_(paired_key >= 0.0),
      draws_(paired_ ? static_cast<std::uint64_t>(paired_key) : 0) {}

  double operator()(int kind) { return paired_ ? draws_(kind) : unif_rand(); }
  void start_trial(int t) { if (paired_) draws_.start_trial(t); }
  void start_part(int part) { if (paired_) draws_.start_part(part); }
  void give_back(int kind, int n) { if (paired_) draws_.give_back(kind, n); }
  bool paired() const { return paired_; }

 private:
  bool paired_;
  PairedDraws draws_;
};

// A second stream next to EngineRng, seeded by itself. When the trials are
// paired it hands the call on to the EngineRng.
class SideRng {
 public:
  SideRng(std::uint64_t seed, EngineRng& engine)
    : own_(seed), engine_(engine) {}

  double operator()(int kind) {
    return engine_.paired() ? engine_(kind) : own_(kind);
  }
  void start_trial(int t) { engine_.start_trial(t); }
  void start_part(int part) { engine_.start_part(part); }
  void give_back(int kind, int n) { engine_.give_back(kind, n); }
  bool paired() const { return engine_.paired(); }

 private:
  Xoshiro256 own_;
  EngineRng& engine_;
};

}  // namespace simfastboin

#endif  // SIMFASTBOIN_ENGINE_RNG_H
