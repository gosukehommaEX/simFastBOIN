// Rcpp glue for the functions that give the dose of the next cohort from the
// data of a running trial. The rules are those of the simulations: every
// function calls the decision step of the engine of its design.
//
// A trial with times is described by one value per patient, in the order of
// arrival: dose (0-based; column-major for two drugs), cohort (1, 2, ..., or
// 0 for a backfilled patient), enter, and the ends of the two assessments,
// end_tox and end_resp, which are the times of the events when dlt or resp is
// 1. Ties that the design breaks at random are found by taking the decision
// with N_TIE_VARIATES fixed variates.

#include <Rcpp.h>
#include <cmath>
#include "bf_boinet_core.h"
#include "two_stage_core.h"
#include "backfill_core.h"
#include "tite_gboinet_core.h"
#include "pkboin12_core.h"
#include "tite_comb_boin12_core.h"
#include "waterfall_core.h"
#include "boin_etc_core.h"

using namespace Rcpp;

namespace {

// These variates give every one of up to 12 tied doses.
const int N_TIE_VARIATES = 12;

struct FixedUnif {
  double value;
  explicit FixedUnif(int i) : value((i + 0.5) / N_TIE_VARIATES) {}
  double operator()(int) { return value; }
};

struct RUnifNext {
  double operator()(int) { return unif_rand(); }
};

struct RPbetaNext {
  double operator()(double q, double a, double b, bool lower) const {
    return R::pbeta(q, a, b, lower ? 1 : 0, 0);
  }
};

template <class T>
T item(const List& x, const char* name) {
  return as<T>(x[name]);
}

std::vector<int> integers(const List& x, const char* name) {
  return as<std::vector<int> >(x[name]);
}

std::vector<double> numbers(const List& x, const char* name) {
  return as<std::vector<double> >(x[name]);
}

LogicalVector flags(const std::vector<char>& x) {
  LogicalVector out(x.size());
  for (std::size_t i = 0; i < x.size(); ++i) out[i] = x[i] != 0;
  return out;
}

simfastboin::EtTiming windows(const List& design) {
  simfastboin::EtTiming tm;
  tm.window = item<double>(design, "window");
  tm.resp_window = item<double>(design, "resp_window");
  return tm;
}

std::vector<simfastboin::Tb12Patient> b12_patients(const List& patients) {
  const std::vector<int> dose = integers(patients, "dose");
  const std::vector<int> dlt = integers(patients, "dlt");
  const std::vector<int> resp = integers(patients, "resp");
  const std::vector<double> enter = numbers(patients, "enter");
  const std::vector<double> end_tox = numbers(patients, "end_tox");
  const std::vector<double> end_resp = numbers(patients, "end_resp");
  std::vector<simfastboin::Tb12Patient> pts(dose.size());
  for (std::size_t i = 0; i < dose.size(); ++i) {
    pts[i].dose = dose[i];
    pts[i].enter = enter[i];
    pts[i].end_tox = end_tox[i];
    pts[i].end_resp = end_resp[i];
    pts[i].dlt = dlt[i] != 0 ? 1 : 0;
    pts[i].resp = resp[i] != 0 ? 1 : 0;
  }
  return pts;
}

std::vector<simfastboin::EtPatient> et_patients(
    const List& patients, const std::vector<int>& cohort) {
  const std::vector<simfastboin::Tb12Patient> given = b12_patients(patients);
  std::vector<simfastboin::EtPatient> pts(given.size());
  for (std::size_t i = 0; i < given.size(); ++i) {
    pts[i].dose = given[i].dose;
    pts[i].enter = given[i].enter;
    pts[i].end_tox = given[i].end_tox;
    pts[i].end_resp = given[i].end_resp;
    pts[i].t_tox = given[i].end_tox - given[i].enter;
    pts[i].t_resp = given[i].end_resp - given[i].enter;
    pts[i].dlt = given[i].dlt;
    pts[i].resp = given[i].resp;
    pts[i].backfill = cohort[i] == 0 ? 1 : 0;
  }
  return pts;
}

// The rules of BF-BOIN-ET that its two-stage extension shares.
void bf_et_rules(const List& design, simfastboin::BfEtDesign& des) {
  des.lambda1 = item<double>(design, "lambda1");
  des.lambda2 = item<double>(design, "lambda2");
  des.eta1 = item<double>(design, "eta1");
  des.n_elim = item<int>(design, "n_elimination");
  des.n_stop = item<int>(design, "n_earlystop");
  des.extension = 0.0;
  des.tox_ok = integers(design, "tox_ok");
  des.max_n = item<int>(design, "max_n");
  des.target = item<double>(design, "target");
  des.psi00 = item<double>(design, "psi00");
  des.psi01 = item<double>(design, "psi01");
  des.psi10 = item<double>(design, "psi10");
  des.psi11 = item<double>(design, "psi11");
}

// The BOIN12 part of a design.
void b12_rules(const List& design, simfastboin::B12Design& b) {
  b.n_earlystop = item<int>(design, "n_earlystop");
  b.early_stop_simple = item<int>(design, "early_stop_simple");
  b.n_star = item<int>(design, "n_star");
  b.n_explore = item<int>(design, "n_explore");
  b.tie_random = item<int>(design, "tie_random");
  b.stop_no_candidate = item<int>(design, "stop_no_candidate");
  b.explore_admissible_only = item<int>(design, "explore_admissible_only");
  b.lambda_e = item<double>(design, "lambda_e");
  b.lambda_d = item<double>(design, "lambda_d");
  b.psi00 = item<double>(design, "psi00");
  b.psi11 = item<double>(design, "psi11");
  b.alpha = item<double>(design, "alpha");
  b.beta = item<double>(design, "beta");
  b.u_benchmark = item<double>(design, "u_benchmark");
}

// Interim quantities of every dose, as columns of the result of a function.
List b12_interim_list(const std::vector<simfastboin::Tb12Interim>& est,
                      const std::vector<double>& desir,
                      const std::vector<char>& adm) {
  const int m = static_cast<int>(est.size());
  IntegerVector n(m), y(m), x(m);
  NumericVector pi_t(m), pi_e(m), value(m);
  for (int j = 0; j < m; ++j) {
    n[j] = est[j].n;
    y[j] = static_cast<int>(est[j].ev_t);
    x[j] = static_cast<int>(est[j].ev_e);
    pi_t[j] = est[j].n > 0 ? est[j].pi_t : NA_REAL;
    pi_e[j] = est[j].n > 0 ? est[j].pi_e : NA_REAL;
    value[j] = desir[j];
  }
  return List::create(_["n"] = n, _["y"] = y, _["x"] = x, _["pt"] = pi_t,
                      _["pe"] = pi_e, _["desirability"] = value,
                      _["admissible"] = flags(adm));
}

}  // namespace

// Next dose of BF-BOIN-ET (bandit = -1) and MAB-BOIN.
// [[Rcpp::export]]
List bf_boin_et_next_cpp(List design, List patients, double time,
                         int n_doses) {
  simfastboin::BfEtDesign des;
  bf_et_rules(design, des);
  des.suspend = item<double>(design, "suspend");
  des.resp_ok = integers(design, "resp_ok");
  des.bandit = item<int>(design, "bandit");
  des.stay_one_in_three = des.bandit < 0;
  des.stop_if_futile = des.bandit >= 0;
  des.interim_range = item<bool>(design, "interim_range");
  des.require_response = item<bool>(design, "require_response");
  const simfastboin::EtTiming tm = windows(design);

  const std::vector<int> cohort = integers(patients, "cohort");
  const std::vector<simfastboin::EtPatient> pts = et_patients(patients,
                                                              cohort);
  RUnifNext rng;
  simfastboin::BfEtNext out;
  simfastboin::bf_et_next(des, tm, pts, cohort, time, n_doses, rng, out);
  return List::create(
    _["waiting"] = out.waiting, _["window_open"] = out.window_open,
    _["window_end"] = out.window_end, _["stop"] = out.stop,
    _["stop_code"] = out.stop_code, _["next"] = out.next, _["n"] = out.n,
    _["y"] = out.y, _["x"] = out.x, _["pt"] = out.pt, _["pe"] = out.pe,
    _["excluded_tox"] = flags(out.elim_tox),
    _["excluded_resp"] = flags(out.elim_eff),
    _["backfill"] = out.backfill, _["open"] = out.open,
    _["value"] = out.value, _["safe_top"] = out.mab.top,
    _["no_response_yet"] = out.mab.waiting
  );
}

// Next dose in Stage 1 of the two-stage design with backfill, or with
// stage1_ended the doses of Stage 2.
// [[Rcpp::export]]
List two_stage_next_cpp(List design, List patients, double time, int n_doses,
                        bool stage1_ended) {
  simfastboin::TwoStageDesign des;
  bf_et_rules(design, des.bf);
  des.n_esc = item<int>(design, "n_escalation");
  des.equal_backfill = item<bool>(design, "equal_backfill");
  des.n_candidates = item<int>(design, "n_candidates");
  des.compat = false;
  const std::vector<int> cohort = integers(patients, "cohort");
  RUnifNext rng;
  simfastboin::TsNext out;
  simfastboin::ts_next(des, windows(design), et_patients(patients, cohort),
                       cohort, time, n_doses, stage1_ended, rng, out);
  return List::create(
    _["waiting"] = out.waiting, _["window_open"] = out.window_open,
    _["window_end"] = out.window_end, _["stop"] = out.stop,
    _["stop_code"] = out.esc_stop, _["next"] = out.next,
    _["n_esc"] = out.n_esc, _["n"] = out.n, _["y"] = out.y, _["x"] = out.x,
    _["pt"] = out.pt, _["pe"] = out.pe, _["excluded"] = flags(out.elim),
    _["backfill"] = out.backfill, _["open"] = out.open,
    _["value"] = out.value, _["mtd"] = out.mtd1,
    _["candidate"] = out.candidate
  );
}

// Next dose of BF-BOIN (imputation = false) and BE-BOIN.
// [[Rcpp::export]]
List backfill_next_cpp(List design, List patients, double time, int n_doses) {
  simfastboin::BackfillDesign des;
  des.estimate = item<bool>(design, "imputation") ?
    simfastboin::BACKFILL_IMPUTATION : simfastboin::BACKFILL_OBSERVED;
  des.p_true.assign(n_doses, 0.0);
  des.n_earlystop = item<int>(design, "n_earlystop");
  des.early_stop_simple = item<bool>(design, "early_stop_simple");
  des.extrasafe = item<bool>(design, "extrasafe");
  des.target = item<double>(design, "target");
  des.cutoff_eli = item<double>(design, "cutoff_eli");
  des.offset = item<double>(design, "offset");
  des.b_esc = integers(design, "b_esc");
  des.b_deesc = integers(design, "b_deesc");
  des.b_elim = integers(design, "b_elim");
  des.lambda_e = item<double>(design, "lambda_e");
  des.lambda_d = item<double>(design, "lambda_d");
  des.max_pending_ratio = item<double>(design, "max_pending_ratio");
  des.min_completed = item<int>(design, "min_completed");
  des.min_follow_up = item<double>(design, "min_follow_up");
  des.window = item<double>(design, "window");
  des.n_cap = item<int>(design, "n_cap");
  des.backfill_dose = item<int>(design, "backfill_dose");
  des.conflict_dose = item<int>(design, "conflict_dose");

  const std::vector<int> dlt = integers(patients, "dlt");
  const std::vector<int> resp = integers(patients, "resp");
  std::vector<double> t_resp = numbers(patients, "end_resp");
  for (std::size_t i = 0; i < resp.size(); ++i) {
    if (resp[i] == 0) t_resp[i] = R_PosInf;
  }
  simfastboin::BackfillTrial trial(des);
  std::vector<char> eliminated(n_doses, 0);
  int decision = -1, next = 0, stop_code = -1, backfill = -1;
  const bool going = trial.next_dose(
    integers(patients, "dose"), integers(patients, "cohort"),
    numbers(patients, "enter"), numbers(patients, "end_tox"),
    std::vector<char>(dlt.begin(), dlt.end()), t_resp, time, eliminated,
    decision, next, stop_code, backfill
  );
  const simfastboin::DoseData& data = trial.data();
  NumericVector rate(n_doses, NA_REAL);
  for (int j = 0; j < n_doses; ++j) {
    const int n = des.estimate == simfastboin::BACKFILL_IMPUTATION ?
      data.n[j] : data.n_done[j];
    if (n > 0) rate[j] = trial.estimate(j);
  }
  return List::create(
    _["waiting"] = going && decision == simfastboin::TITE_SUSPEND,
    _["stop"] = !going, _["stop_code"] = stop_code, _["decision"] = decision,
    _["next"] = next + 1, _["n"] = data.n, _["n_done"] = data.n_done, _["y"] = data.y,
    _["pending"] = data.pending, _["stft"] = data.stft, _["rate"] = rate,
    _["eliminated"] = flags(eliminated), _["backfill"] = backfill
  );
}

// Next dose of TITE-gBOIN-ET, and with the scores 0 and 1 of TITE-BOIN-ET;
// with every assessment completed, of gBOIN-ET. dlt and resp hold the
// categories, 0 without an event.
// [[Rcpp::export]]
List gboin_et_next_cpp(List design, List patients, double time, int n_doses,
                       int current) {
  simfastboin::GetDesign des;
  des.score_tox = numbers(design, "score");
  des.score_resp = numbers(design, "score_resp");
  des.max_tox = *std::max_element(des.score_tox.begin(), des.score_tox.end());
  des.max_resp = *std::max_element(des.score_resp.begin(),
                                   des.score_resp.end());
  des.n_stop = item<int>(design, "n_earlystop");
  des.lambda1 = item<double>(design, "lambda1");
  des.lambda2 = item<double>(design, "lambda2");
  des.eta1 = item<double>(design, "eta1");
  des.p_eli = item<double>(design, "p_eli");
  des.p_eli_resp = item<double>(design, "p_eli_resp");
  des.cut_tox = 1.0 - item<double>(design, "cutoff_eli");
  des.cut_resp = 1.0 - item<double>(design, "cutoff_eli_resp");
  des.compat = item<bool>(design, "boinet_compatible") ? 1 : 0;
  const double min_share = item<double>(design, "min_completed_share");
  const simfastboin::EtTiming tm = windows(design);

  const std::vector<int> dose = integers(patients, "dose");
  const std::vector<int> cat_tox = integers(patients, "dlt");
  const std::vector<int> cat_resp = integers(patients, "resp");
  const std::vector<double> enter = numbers(patients, "enter");
  const std::vector<double> end_tox = numbers(patients, "end_tox");
  const std::vector<double> end_resp = numbers(patients, "end_resp");
  std::vector<simfastboin::TgetPatient> pts(dose.size());
  std::vector<int> nn(n_doses, 0);
  int done = 0;
  for (std::size_t i = 0; i < dose.size(); ++i) {
    pts[i].dose = dose[i];
    pts[i].enter = enter[i];
    pts[i].end_tox = end_tox[i];
    pts[i].end_resp = end_resp[i];
    pts[i].cat_tox = cat_tox[i];
    pts[i].cat_resp = cat_resp[i];
    nn[dose[i]] += 1;
    if (dose[i] == current - 1 && end_tox[i] <= time && end_resp[i] <= time) {
      ++done;
    }
  }
  const bool waiting =
    static_cast<double>(done) / nn[current - 1] < min_share;

  std::vector<int> count_tox(n_doses * des.score_tox.size(), 0);
  std::vector<int> count_resp(n_doses * des.score_resp.size(), 0);
  std::vector<double> rt(n_doses, 0.0), re(n_doses, 0.0);
  std::vector<double> pt(n_doses, 0.0), pe(n_doses, 0.0);
  std::vector<char> t_ok(n_doses), e_ok(n_doses), adm(n_doses);
  int toxic = 0;
  simfastboin::tget_rates(pts, time, tm, des, nn, count_tox, count_resp, rt,
                          re, pt, pe);
  for (int j = 0; j < n_doses; ++j) {
    t_ok[j] = simfastboin::get_tox_ok(rt[j] / des.max_tox, nn[j], des.p_eli,
                                      des.cut_tox) ? 1 : 0;
    e_ok[j] = simfastboin::get_resp_ok(re[j] / des.max_resp, nn[j],
                                       des.p_eli_resp, des.cut_resp) ? 1 : 0;
  }
  const bool any_adm = simfastboin::get_admissible_set(t_ok, e_ok,
                                                       des.compat != 0, adm,
                                                       &toxic);
  bool reached = false;
  for (int j = 0; j < n_doses; ++j) {
    if (nn[j] >= des.n_stop) reached = true;
  }

  int stop_code = -1;
  IntegerVector rule(N_TIE_VARIATES), next(N_TIE_VARIATES, NA_INTEGER);
  for (int i = 0; i < N_TIE_VARIATES; ++i) {
    FixedUnif rng(i);
    rule[i] = simfastboin::et_next_dose_rates(
      current, nn, pt, pe, des.lambda1, des.lambda2, des.eta1, rng);
    if (!any_adm) {
      stop_code = simfastboin::ET_STOP_NO_ADMISSIBLE;
    } else if (reached) {
      stop_code = simfastboin::ET_STOP_N_EARLYSTOP;
    } else {
      int cur = current;
      if (simfastboin::et_move(cur, rule[i], adm, toxic, des.compat != 0,
                               stop_code)) {
        next[i] = cur;
      }
    }
  }
  return List::create(
    _["waiting"] = waiting, _["stop_code"] = stop_code, _["rule"] = rule,
    _["next"] = next, _["n"] = nn, _["done"] = done, _["rt"] = rt,
    _["re"] = re, _["pt"] = pt, _["pe"] = pe, _["admissible"] = flags(adm),
    _["tox_ok"] = flags(t_ok), _["resp_ok"] = flags(e_ok)
  );
}

// Next dose of TITE-BOIN12 and, with a non-empty list pk_part, of
// TITE-PKBOIN-12; with every assessment completed, of PKBOIN-12.
// [[Rcpp::export]]
List tite_boin12_next_cpp(List design, List patients, double time,
                          int n_doses, List pk_part) {
  simfastboin::Tb12Design des;
  b12_rules(design, des.b12);
  des.target = item<double>(design, "target");
  des.target_resp = item<double>(design, "target_resp");
  des.cutoff_eli = item<double>(design, "cutoff_eli");
  des.cutoff_eli_resp = item<double>(design, "cutoff_eli_resp");
  des.pending = item<int>(design, "pending");
  const double min_share = item<double>(design, "min_completed_share");
  const simfastboin::EtTiming tm = windows(design);
  const bool with_pk = pk_part.size() > 0;
  simfastboin::Pk12Design pk;
  std::vector<double> pk_value;
  if (with_pk) {
    pk.pk_target = item<double>(pk_part, "pk_target");
    pk.cut = item<double>(pk_part, "pk_cut");
    pk.cutoff = item<double>(pk_part, "cutoff_eli_pk");
    pk.n_eli = item<int>(pk_part, "n_eli_pk");
    pk_value = numbers(patients, "pk");
  }
  const RPbetaNext pb;

  const std::vector<simfastboin::Tb12Patient> pts = b12_patients(patients);
  const std::vector<int> cohort = integers(patients, "cohort");
  std::vector<simfastboin::Tb12Patient> now;
  std::vector<int> nn(n_doses, 0);
  std::vector<simfastboin::Tb12Interim> est(n_doses);
  std::vector<double> desir(n_doses);
  std::vector<char> adm(n_doses), pk_out(n_doses, 0);
  std::vector<simfastboin::Pk12Sum> pks(n_doses);
  int cur = 0, toxic = 0;
  bool low_exposure = false;

  // Interim quantities and admissible doses at time t.
  auto assess = [&](double t) {
    for (int j = 0; j < n_doses; ++j) {
      simfastboin::tb12_interim(now, j, t, tm, des.b12, des.pending, est[j]);
      desir[j] = simfastboin::tb12_desirability(est[j], des.b12, pb);
    }
    if (!with_pk) {
      return simfastboin::tb12_admissible_set(est, des, pb, adm, &toxic);
    }
    simfastboin::pk12_admissible_tite(est, des, pb, adm, &toxic);
    for (int j = 0; j < n_doses; ++j) if (pk_out[j]) adm[j] = 0;
    low_exposure = !simfastboin::pk12_exclude(cur - 1, pks, pk, pk_out, adm);
    return true;
  };

  // The exclusions for low PK values are kept, so that the decisions after
  // the earlier cohorts are taken again.
  for (std::size_t k = 0; k < pts.size(); ++k) {
    if (with_pk && k > 0 && cohort[k] != cohort[k - 1]) assess(pts[k].enter);
    cur = pts[k].dose + 1;
    now.push_back(pts[k]);
    nn[cur - 1] += 1;
    if (with_pk) pks[cur - 1].add(pk_value[k]);
  }
  const int d = cur - 1;
  int done = 0;
  for (std::size_t k = 0; k < now.size(); ++k) {
    if (now[k].dose == d && now[k].end_tox <= time &&
        now[k].end_resp <= time) {
      ++done;
    }
  }
  const bool waiting = static_cast<double>(done) / nn[d] < min_share;
  const std::vector<char> pk_before(pk_out);
  const bool any_adm = assess(time);
  if (waiting) pk_out = pk_before;

  auto value = [&](int j) { return desir[j]; };
  std::vector<int> tied;
  int stop_code = -1;
  IntegerVector next(N_TIE_VARIATES, NA_INTEGER);
  for (int i = 0; i < N_TIE_VARIATES; ++i) {
    FixedUnif rng(i);
    int nxt = 0;
    if (low_exposure) {
      stop_code = simfastboin::PK12_STOP_LOW_EXPOSURE;
      break;
    }
    if (any_adm) {
      nxt = with_pk ?
        simfastboin::pk12_next_dose(cur, nn, est[d].pi_t, value, adm, pks, pk,
                                    des.b12, rng, tied) :
        simfastboin::tb12_next_dose(cur, nn, est[d].pi_t, desir, adm, des.b12,
                                    rng);
    }
    if (nxt == 0) {
      stop_code = simfastboin::B12_STOP_NO_ADMISSIBLE;
      break;
    }
    if (nxt == simfastboin::B12_NEXT_STOP) {
      stop_code = simfastboin::B12_STOP_NO_CANDIDATE;
      break;
    }
    if (des.b12.n_earlystop > 0 && nn[d] >= des.b12.n_earlystop &&
        (des.b12.early_stop_simple || nxt == cur)) {
      stop_code = simfastboin::B12_STOP_N_EARLYSTOP;
      continue;
    }
    next[i] = nxt;
  }
  List out = List::create(
    _["waiting"] = waiting, _["stop_code"] = stop_code, _["next"] = next,
    _["current"] = cur, _["done"] = done, _["toxic"] = toxic,
    _["data"] = b12_interim_list(est, desir, adm)
  );
  if (with_pk) {
    NumericVector mean(n_doses, NA_REAL), prob_low(n_doses, NA_REAL);
    for (int j = 0; j < n_doses; ++j) {
      if (pks[j].n > 0) mean[j] = pks[j].mean;
      if (pks[j].n > 1) {
        prob_low[j] = simfastboin::pk12_prob_low(pks[j], pk.pk_target);
      }
    }
    out["pk_mean"] = mean;
    out["pk_prob_low"] = prob_low;
    out["pk_excluded"] = flags(pk_out);
  }
  return out;
}

// Next combination of TITE-Comb-BOIN12; with every assessment completed, of
// Comb-BOIN12. current is 0-based.
// [[Rcpp::export]]
List comb_boin12_next_cpp(List design, List patients, double time, int n_rows,
                          int n_cols, int current) {
  simfastboin::Tcb12Design des;
  simfastboin::B12Design& b = des.cb.b12;
  b12_rules(design, b);
  des.cb.n_rows = n_rows;
  des.cb.n_cols = n_cols;
  des.cb.start_row = 0;
  des.cb.start_col = 0;
  des.cb.both_weight = b.psi00 + b.psi11 - 100.0;
  if (std::fabs(des.cb.both_weight) < 1e-9) des.cb.both_weight = 0.0;
  des.target = item<double>(design, "target");
  des.target_resp = item<double>(design, "target_resp");
  des.cutoff_eli = item<double>(design, "cutoff_eli");
  des.cutoff_lowest = item<double>(design, "cutoff_lowest");
  des.cutoff_eli_resp = item<double>(design, "cutoff_eli_resp");
  des.pending = item<int>(design, "pending");
  des.pending_use = item<int>(design, "pending_use");
  const double min_share = item<double>(design, "min_completed_share");
  const simfastboin::EtTiming tm = windows(design);
  const RPbetaNext pb;

  const int n_cells = n_rows * n_cols;
  const std::vector<simfastboin::Tb12Patient> pts = b12_patients(patients);
  std::vector<int> nn(n_cells, 0);
  int done = 0;
  for (std::size_t k = 0; k < pts.size(); ++k) {
    nn[pts[k].dose] += 1;
    if (pts[k].dose == current && pts[k].end_tox <= time &&
        pts[k].end_resp <= time) {
      ++done;
    }
  }
  std::vector<simfastboin::Tb12Interim> est(n_cells);
  std::vector<double> desir(n_cells);
  std::vector<char> adm(n_cells);
  for (int c = 0; c < n_cells; ++c) {
    simfastboin::tb12_interim(pts, c, time, tm, b, des.pending, est[c]);
    desir[c] = simfastboin::tb12_desirability(est[c], b, pb);
  }
  const bool any_adm = simfastboin::tcb12_admissible_set(est, des, pb,
                                                         &adm[0]);
  const double phat =
    des.pending_use == simfastboin::TCB12_PENDING_ALL ? est[current].pi_t :
    est[current].ev_t / nn[current];
  auto value = [&](int c) { return desir[c]; };
  int stop_code = -1;
  IntegerVector next(N_TIE_VARIATES, NA_INTEGER);
  for (int i = 0; i < N_TIE_VARIATES; ++i) {
    if (!any_adm) {
      stop_code = simfastboin::B12_STOP_NO_ADMISSIBLE;
      break;
    }
    FixedUnif rng(i);
    const int nxt = simfastboin::cb12_decide(current, &nn[0], phat, &adm[0],
                                             value, des.cb, rng);
    if (nxt == simfastboin::CB12_NEXT_STOP) {
      stop_code = simfastboin::B12_STOP_NO_CANDIDATE;
      break;
    }
    if (b.n_earlystop > 0 && nn[current] >= b.n_earlystop &&
        (b.early_stop_simple || nxt == current)) {
      stop_code = simfastboin::B12_STOP_N_EARLYSTOP;
      continue;
    }
    next[i] = nxt + 1;
  }
  return List::create(
    _["waiting"] = static_cast<double>(done) / nn[current] < min_share,
    _["stop_code"] = stop_code, _["next"] = next, _["done"] = done,
    _["phat"] = phat, _["data"] = b12_interim_list(est, desir, adm)
  );
}

// Next combination of the waterfall design. current is 0-based.
// [[Rcpp::export]]
List waterfall_next_cpp(List design, std::vector<int> n_pts,
                        std::vector<int> n_tox, int n_rows, int n_cols,
                        int current) {
  simfastboin::WaterfallDesign des;
  des.n_rows = n_rows;
  des.n_cols = n_cols;
  des.n_cohort = integers(design, "n_cohort");
  des.cohort_size = item<int>(design, "cohort_size");
  des.n_earlystop = item<int>(design, "n_earlystop");
  des.titration = false;
  des.extrasafe = item<bool>(design, "extrasafe");
  des.bound_mtd = item<bool>(design, "bound_mtd");
  des.boin_compatible = false;
  des.target = item<double>(design, "target");
  des.cutoff_eli = item<double>(design, "cutoff_eli");
  des.offset = item<double>(design, "offset");
  des.lambda_d = item<double>(design, "lambda_d");
  des.b_esc = integers(design, "b_esc");
  des.b_deesc = integers(design, "b_deesc");
  des.b_elim = integers(design, "b_elim");
  simfastboin::WaterfallNext out;
  simfastboin::waterfall_next(des, n_pts, n_tox, current, out);
  return List::create(
    _["stop_code"] = out.stop_code, _["next"] = out.next + 1,
    _["candidate"] = out.candidate + 1,
    _["subtrial_ended"] = out.subtrial_ended,
    _["row_after_first"] = out.row_after_first,
    _["eliminated"] = flags(out.eliminated)
  );
}

// Next combination of the BOIN-ETC design. current is 0-based.
// [[Rcpp::export]]
List boin_etc_next_cpp(List design, std::vector<int> n_pts,
                       std::vector<int> n_tox, std::vector<int> n_resp,
                       int n_rows, int n_cols, int current) {
  simfastboin::EtcDesign des;
  des.n_rows = n_rows;
  des.n_cols = n_cols;
  des.subtrials = item<int>(design, "subtrials");
  des.start_rule = item<int>(design, "start_rule");
  des.rule4 = item<int>(design, "rule4");
  des.n_stop = item<int>(design, "n_earlystop");
  des.max_n = item<int>(design, "max_n");
  des.dec = integers(design, "dec");
  des.tox_ok = integers(design, "tox_ok");
  IntegerVector next(N_TIE_VARIATES), local(N_TIE_VARIATES);
  IntegerVector stop_code(N_TIE_VARIATES);
  LogicalVector ended(N_TIE_VARIATES);
  simfastboin::EtcNext out;
  for (int i = 0; i < N_TIE_VARIATES; ++i) {
    FixedUnif rng(i);
    simfastboin::etc_next(des, n_pts, n_tox, n_resp, current, rng, out);
    next[i] = out.next + 1;
    local[i] = out.local + 1;
    stop_code[i] = out.stop_code;
    ended[i] = out.subtrial_ended;
  }
  return List::create(
    _["stop_code"] = stop_code, _["next"] = next, _["local"] = local,
    _["subtrial_ended"] = ended, _["code"] = out.code,
    _["excluded"] = flags(out.excluded)
  );
}
