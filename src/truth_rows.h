// True values that differ between the trials of one call.
//
// A simulation over many scenarios gives the engine one row of true values
// per scenario (the DLT and response probabilities and what follows from
// them), and the same number of consecutive trials for each row. The rules of
// a design do not depend on the true values, so only these vectors are
// refilled when a new scenario starts. With a single row, the usual case, all
// trials have the same true values.

#ifndef SIMFASTBOIN_TRUTH_ROWS_H
#define SIMFASTBOIN_TRUTH_ROWS_H

#include <Rcpp.h>
#include <cstddef>
#include <vector>

namespace simfastboin {

class TruthRows {
 public:
  explicit TruthRows(int n_trials)
    : n_trials_(n_trials), n_rows_(0), per_row_(n_trials), current_(0) {}

  // Fill the vector 'to' from the rows of 'from', now with the first row.
  // 'to' must stay where it is as long as load() is called.
  void bind(const Rcpp::NumericMatrix& from, std::vector<double>& to) {
    if (from.nrow() < 1 || (n_rows_ > 0 && from.nrow() != n_rows_) ||
        n_trials_ % from.nrow() != 0) {
      Rcpp::stop("the true values do not fit the number of trials");
    }
    n_rows_ = from.nrow();
    per_row_ = n_trials_ / n_rows_;
    from_.push_back(from);
    to_.push_back(&to);
    to.resize(from.ncol());
    copy(from_.size() - 1, 0);
  }

  // Set the true values of trial t (0-based). Returns true when they are
  // those of another scenario than before the call.
  bool load(int t) {
    if (n_rows_ < 2) return false;
    const int row = t / per_row_;
    if (row == current_) return false;
    for (std::size_t k = 0; k < from_.size(); ++k) copy(k, row);
    current_ = row;
    return true;
  }

 private:
  void copy(std::size_t k, int row) {
    std::vector<double>& to = *to_[k];
    for (std::size_t j = 0; j < to.size(); ++j) {
      to[j] = from_[k](row, static_cast<int>(j));
    }
  }

  int n_trials_;
  int n_rows_;
  int per_row_;
  int current_;
  std::vector<Rcpp::NumericMatrix> from_;
  std::vector<std::vector<double>*> to_;
};

// The first row of true values as a vector.
inline Rcpp::NumericVector first_row(const Rcpp::NumericMatrix& x) {
  Rcpp::NumericVector out(x.ncol());
  for (int j = 0; j < x.ncol(); ++j) out[j] = x(0, j);
  return out;
}

// The shapes and scales of the event times depend on the true probabilities.
template <class Timing>
inline void bind_timing(TruthRows& truth, const Rcpp::NumericMatrix& shape_t,
                        const Rcpp::NumericMatrix& scale_t,
                        const Rcpp::NumericMatrix& shape_e,
                        const Rcpp::NumericMatrix& scale_e, Timing& tm) {
  truth.bind(shape_t, tm.shape_t);
  truth.bind(scale_t, tm.scale_t);
  truth.bind(shape_e, tm.shape_e);
  truth.bind(scale_e, tm.scale_e);
}

template <class Timing>
inline void bind_timing(TruthRows& truth, const Rcpp::List& timing,
                        Timing& tm) {
  bind_timing(truth, Rcpp::as<Rcpp::NumericMatrix>(timing["shape_t"]),
              Rcpp::as<Rcpp::NumericMatrix>(timing["scale_t"]),
              Rcpp::as<Rcpp::NumericMatrix>(timing["shape_e"]),
              Rcpp::as<Rcpp::NumericMatrix>(timing["scale_e"]), tm);
}

}  // namespace simfastboin

#endif  // SIMFASTBOIN_TRUTH_ROWS_H
