# Optimal dose finding with the BOIN-ET family

## Why the optimal biological dose

For chemotherapy the most effective dose is usually taken to be the most
toxic one that is still acceptable, the maximum tolerated dose (MTD).
For targeted and immune therapies the response may level off, or even
fall, below the MTD, and the aim is then the optimal biological dose
(OBD), which weighs the response against the toxicity. The BOIN-ET
design of Takeda, Taguri and Morita (2018) decides the next dose from
both the DLT rate and the response rate at the current dose, and selects
the OBD at the end of the trial.

The package provides ten designs of this family:

- **BOIN-ET** (Takeda et al., 2018), in which every cohort is assessed
  before the next one is dosed:
  [`sim_boin_et()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_et.md)
  and
  [`sim_boin_et_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_et_multi.md);
- **TITE-BOIN-ET** (Takeda, Morita and Taguri, 2020), which doses new
  patients while earlier ones are still assessed:
  [`sim_tite_boin_et()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_boin_et.md)
  and
  [`sim_tite_boin_et_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_boin_et_multi.md);
- **BF-BOIN-ET** (Takeda, Zhu and Hirakawa, 2025), which treats at lower
  doses the patients who arrive while a cohort is assessed:
  [`sim_bf_boin_et()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bf_boin_et.md)
  and
  [`sim_bf_boin_et_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bf_boin_et_multi.md);
- **MAB-BOIN** (Kojima and Takeda, 2026), which chooses the dose of
  these patients with a multi-armed bandit algorithm:
  [`sim_mab_boin()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_mab_boin.md)
  and
  [`sim_mab_boin_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_mab_boin_multi.md);
- **BOIN-ETC** (Kakizume, Takeda, Taguri and Morita, 2024), for two
  drugs given together, which runs BOIN-ET in subtrials of the dose
  matrix:
  [`sim_boin_etc()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_etc.md)
  and
  [`sim_boin_etc_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_etc_multi.md);
- **BOIN-MC** (Takeda and Kojima, 2026), which finds the optimal dose of
  a drug alone and then together with a second drug, by BF-BOIN-ET in
  subtrials of the dose matrix:
  [`sim_boin_mc()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_mc.md)
  and
  [`sim_boin_mc_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_mc_multi.md);
- **gBOIN-ET** (Takeda, Morita and Taguri, 2022), for toxicity and
  efficacy outcomes graded in categories that carry scores:
  [`sim_gboin_et()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_gboin_et.md)
  and
  [`sim_gboin_et_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_gboin_et_multi.md);
- **TITE-gBOIN-ET** (Takeda, Yamaguchi, Taguri and Morita, 2023), its
  time-to-event version:
  [`sim_tite_gboin_et()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_gboin_et.md)
  and
  [`sim_tite_gboin_et_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_gboin_et_multi.md);
- **iBOIN-ET** (Zhao, Liu and Takeda, 2023), which brings prior
  information on both probabilities into the boundaries:
  [`sim_iboin_et()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_iboin_et.md)
  and
  [`sim_iboin_et_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_iboin_et_multi.md);
- a **seamless two-stage design** (Takeda, Zhu, Yimer and Hirakawa,
  2026), which starts as BF-BOIN-ET and compares two doses in a second
  stage:
  [`sim_two_stage_bf_boin_et()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_two_stage_bf_boin_et.md)
  and
  [`sim_two_stage_bf_boin_et_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_two_stage_bf_boin_et_multi.md).

The rules follow the R packages of the authors, ‘boinet’ (Yamaguchi,
Takeda and Maruo, 2025) for BOIN-ET, TITE-BOIN-ET, gBOIN-ET and
TITE-gBOIN-ET and ‘bfboinet’ for BF-BOIN-ET, with the changes described
below, and the article for MAB-BOIN, BOIN-ETC, BOIN-MC, iBOIN-ET and the
two-stage design, with the rules of the code of the authors as options
for the last ones but iBOIN-ET. The trials and the selection of the OBD
run in C++.

For a running trial, every design has a decision table or a function
that returns the next dose;
[`vignette("simFastBOIN-next-dose")`](https://gosukehommaex.github.io/simFastBOIN/dev/articles/simFastBOIN-next-dose.md)
lists them.

## The boundaries and the decision table

The DLT rate at the current dose is compared with two boundaries,
`lambda1` and `lambda2`, and the response rate with one, `eta1`. They
minimize the probability of an incorrect decision, as found by the grid
search of
[`boinet::gridoptim()`](https://rdrr.io/pkg/boinet/man/gridoptim.html).

``` r

bd <- boin_et_boundary(target = 0.30, target_resp = 0.60)
bd
#> BOIN-ET boundaries
#>   target DLT rate      : 0.3
#>   target response rate : 0.6
#>   p_saf / p_tox        : 0.03 / 0.42
#>   p_saf_resp           : 0.36
#> 
#>   lambda1 (escalate)   : 0.14
#>   lambda2 (de-escalate): 0.35
#>   eta1 (response)      : 0.48
#>   probability of an incorrect decision: 0.04703
```

With a target DLT rate of 0.30, a target response rate of 0.60 and the
design parameters of Takeda et al. (2018), the boundaries are 0.14 for
`lambda1`, 0.35 for `lambda2` and 0.48 for `eta1`, the values of the
article. The decision at the current dose is then

- **E**, escalate, when the DLT rate is at most `lambda1` and the
  response rate at most `eta1`;
- **S**, stay, when the DLT rate is below `lambda2` and the response
  rate above `eta1`;
- **D**, de-escalate, when the DLT rate is at least `lambda2`;
- **E/S/D** otherwise, which moves to the dose with the highest observed
  response rate among the current dose and its neighbors, or escalates
  when the next higher dose has not been tried.

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws these
four regions:

``` r

plot(bd)
```

![](simFastBOIN-boin-et_files/figure-html/boundary-plot-1.png)

The decision table gives the decision for the counts of a number of
patients:

``` r

decisions <- boin_et_decision_table(target = 0.30, target_resp = 0.60,
                                    n = c(3, 6))
decisions
#> BOIN-ET decision table
#>   lambda1 = 0.14, lambda2 = 0.35, eta1 = 0.48
#> 
#> 3 patients
#>     Responses
#> DLTs 0     1     2  3 
#>    0 E     E     S  S 
#>    1 E/S/D E/S/D S  S 
#>    2 D     D     D  D 
#>    3 D*    D*    D* D*
#> 
#> 6 patients
#>     Responses
#> DLTs 0     1     2     3  4  5  6 
#>    0 E     E     E     S  S  S  S 
#>    1 E/S/D E/S/D E/S/D S  S  S  S 
#>    2 E/S/D E/S/D E/S/D S  S  S  S 
#>    3 D     D     D     D  D  D  D 
#>    4 D*    D*    D*    D* D* D* D*
#>    5 D*    D*    D*    D* D* D* D*
#>    6 D*    D*    D*    D* D* D* D*
#> 
#> E = escalate, S = stay, D = de-escalate, E/S/D = choose among the current and neighboring doses;
#> * = the dose is no longer admissible
```

``` r

plot(decisions)
```

![](simFastBOIN-boin-et_files/figure-html/decision-plot-1.png)

These are the decisions of Table 2 of Takeda et al. (2018). A star marks
the counts that make a dose inadmissible: by default, as in ‘boinet’, a
dose is excluded when the posterior probability that its DLT rate
exceeds `target` is above `cutoff_eli = 0.95`, or when the posterior
probability that its response rate is below `p_saf_resp` is above
`cutoff_eli_resp = 0.99`. `p_eli` and `p_eli_resp` change the two rates;
the simulations of the article exclude a dose when the posterior
probability that its DLT rate is below 0.40 is less than 0.10, or that
its response rate is above 0.20 is less than 0.10 (`p_eli = 0.40`,
`p_eli_resp = 0.20`, `cutoff_eli = 0.90` and `cutoff_eli_resp = 0.90`).

## Operating characteristics for one scenario

Scenario 1 of Takeda et al. (2018) has six doses, twelve cohorts of
three patients and a trial that starts at the lowest dose.

``` r

p_true <- c(0.05, 0.15, 0.25, 0.30, 0.35, 0.40)
p_resp <- c(0.05, 0.35, 0.55, 0.65, 0.75, 0.70)

oc <- sim_boin_et(target = 0.30, target_resp = 0.60, p_true = p_true,
                  p_resp = p_resp, n_cohort = 12, cohort_size = 3,
                  n_trials = 2000, seed = 123)
oc
#> BOIN-ET operating characteristics
#>   target DLT rate      : 0.3
#>   target response rate : 0.6
#>   trials               : 2000
#>   cohorts              : 12 of size 3
#>   max sample size      : 36
#>   lambda1 / lambda2    : 0.14 / 0.35
#>   eta1                 : 0.48
#>   OBD selection        : max_resp with observed response rates
#> 
#>                        DL1  DL2  DL3  DL4  DL5  DL6 Total / No OBD
#> True DLT rate (%)      5.0 15.0 25.0 30.0 35.0 40.0               
#> True response rate (%) 5.0 35.0 55.0 65.0 75.0 70.0               
#> OBD selected (%)       1.5 16.1 47.1 26.7  7.0  0.5            1.1
#> Patients treated       3.5  8.9 14.3  7.1  1.8  0.2           35.8
#> Patients with DLT      0.2  1.3  3.6  2.2  0.6  0.1            8.0
#> Patients with response 0.2  3.1  7.9  4.7  1.4  0.1           17.3
#> 
#> Trials stopped early: 1.1%
```

The output gives the percentage of trials selecting each dose as the
OBD, the average numbers of patients, DLTs and responses at each dose,
and the percentage of trials stopped early. Here dose 3 is selected most
often, in 47 percent of the trials, and 1.1 percent of the trials select
no OBD.

Several scenarios are run with
[`sim_boin_et_multi()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_et_multi.md).
In scenario 7 of the article the response rate peaks at dose 2 while the
DLT rate goes on rising.

``` r

scenarios <- list(
  list(name = "Scenario 1", p_true = p_true, p_resp = p_resp),
  list(name = "Scenario 7", p_true = c(0.05, 0.15, 0.25, 0.35, 0.45, 0.55),
       p_resp = c(0.30, 0.70, 0.60, 0.50, 0.40, 0.30))
)
sim_boin_et_multi(target = 0.30, target_resp = 0.60, scenarios = scenarios,
                  n_cohort = 12, cohort_size = 3, n_trials = 1000,
                  seed = 123)
#> BOIN-ET operating characteristics across 2 scenarios
#>   target DLT rate      : 0.3
#>   target response rate : 0.6
#>   trials each          : 1000
#>   max sample size      : 36
#>   OBD selection        : max_resp with observed response rates
#> 
#>    Scenario                   Item  DL1  DL2  DL3  DL4  DL5  DL6 Total / No OBD
#>  Scenario 1      True DLT rate (%)  5.0 15.0 25.0 30.0 35.0 40.0               
#>             True response rate (%)  5.0 35.0 55.0 65.0 75.0 70.0               
#>                   OBD selected (%)  1.7 17.0 47.4 26.5  6.1  0.3            1.0
#>                   Patients treated  3.5  9.1 14.4  7.0  1.7  0.2           35.9
#>                  Patients with DLT  0.2  1.4  3.6  2.2  0.6  0.1            8.0
#>             Patients with response  0.2  3.1  7.9  4.6  1.2  0.1           17.3
#>  Scenario 7      True DLT rate (%)  5.0 15.0 25.0 35.0 45.0 55.0               
#>             True response rate (%) 30.0 70.0 60.0 50.0 40.0 30.0               
#>                   OBD selected (%)  3.0 80.8 12.1  3.3  0.7  0.0            0.1
#>                   Patients treated  5.6 25.5  3.4  1.1  0.4  0.1           36.0
#>                  Patients with DLT  0.3  3.9  0.8  0.4  0.1  0.1            5.6
#>             Patients with response  1.7 17.8  2.1  0.6  0.1  0.0           22.3
```

## Selecting the OBD

At the end of a trial the DLT rates of the doses tried are made monotone
by isotonic regression, and the response rates are estimated with one of
three estimators (`est_method`): the observed rates (the default), the
model-averaged unimodal isotonic regression of Lin and Yin (2017)
(`"multi_iso"`), or the fractional polynomial logistic regression of
Takeda et al. (2018) (`"fp_logistic"`, which needs the ‘mfp’ package).
The OBD is then chosen among the admissible doses with one of four rules
(`obd_method`): the highest estimated response rate up to the estimated
MTD (`"max_resp"`, the default), or the highest value of one of the
three utilities compared by Yamaguchi et al. (2024)
(`"utility_weighted"`, `"utility_truncated_linear"` and
`"utility_scoring"`).

[`boin_et_select_obd()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_et_select_obd.md)
selects the OBD from the final data of trials, so the same simulated
trials can be judged under every rule.

``` r

oc_kept <- sim_boin_et(target = 0.30, target_resp = 0.60, p_true = p_true,
                       p_resp = p_resp, n_cohort = 12, cohort_size = 3,
                       n_trials = 2000, keep_trials = TRUE, seed = 123)
tr <- oc_kept$trials

select_percent <- function(est_method, obd_method) {
  obd <- boin_et_select_obd(n_pts = tr$n_pts, n_tox = tr$n_tox,
                            n_resp = tr$n_resp, target = 0.30,
                            target_resp = 0.60, est_method = est_method,
                            obd_method = obd_method,
                            early_stop = tr$early_stop)$obd
  as.numeric(table(factor(obd, levels = 1:6))) / length(obd) * 100
}

rules <- c("max_resp", "utility_weighted", "utility_truncated_linear",
           "utility_scoring")
selection <- rbind(
  t(sapply(rules, function(m) select_percent("observed", m))),
  "max_resp, multi_iso" = select_percent("multi_iso", "max_resp")
)
colnames(selection) <- paste0("DL", 1:6)
round(selection, 1)
#>                          DL1  DL2  DL3  DL4  DL5 DL6
#> max_resp                 1.5 16.1 47.1 26.7  7.0 0.5
#> utility_weighted         1.5 16.4 44.0 28.5  7.6 0.8
#> utility_truncated_linear 5.9 34.3 39.1 15.7  3.3 0.4
#> utility_scoring          2.1 16.8 39.4 29.6 10.1 1.0
#> max_resp, multi_iso      0.2 14.4 48.9 27.7  7.0 0.5

all.equal(unname(selection["max_resp", ]), unname(oc_kept$sel_percent))
#> [1] TRUE
```

The first row is the selection of
[`sim_boin_et()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_et.md),
which calls
[`boin_et_select_obd()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_et_select_obd.md)
with the same defaults. The fractional polynomial is fitted once for
every distinct set of final data and takes longer:

``` r

sim_boin_et(target = 0.30, target_resp = 0.60, p_true = p_true,
            p_resp = p_resp, n_cohort = 12, cohort_size = 3,
            n_trials = 2000, est_method = "fp_logistic", seed = 123)
```

## Dose moves that differ from ‘boinet’

After each cohort the admissibility of every dose is derived again from
its data, and the trial stops early when no dose is admissible, or when
the dose should be lowered and no admissible dose is found at or below
the intended one. When the intended dose is not admissible, a stay or a
de-escalation moves to the highest admissible dose below it, and an
escalation to the lowest admissible dose above it. When there is none,
the next cohort stays at the current dose, or goes to the highest
admissible dose below it when the DLT data exclude the current dose.

Three rules differ from those of ‘boinet’ 1.6.0. Takeda et al. (2018) do
not allow dose skipping during escalation, so a dose excluded by its DLT
data also excludes every higher dose, as in the later BF-BOIN-ET design
and the ‘bfboinet’ package, and an escalation from the highest dose ends
the trial when that dose is excluded. In ‘boinet’, an escalation can
skip a dose excluded by its DLT data and reach an untried higher dose,
an escalation from the highest dose stays there even when it is
excluded, and so does the next cohort at any other dose that the DLT
data exclude when no higher dose is admissible.
`boinet_compatible = TRUE` applies these rules of ‘boinet’ in every
BOIN-ET and TITE-BOIN-ET function, and its boundaries, which carry the
rounding errors of the grid that it searches; the default rounds them,
so that an observed rate equal to a boundary counts as equal.

``` r

skip_design <- list(target = 0.30, target_resp = 0.60,
                    p_true = c(0.10, 0.20, 0.45, 0.50, 0.55),
                    p_resp = c(0.10, 0.20, 0.30, 0.50, 0.60),
                    n_cohort = 12, cohort_size = 3, n_trials = 2000,
                    seed = 123)
oc_default <- do.call(sim_boin_et, skip_design)
oc_boinet <- do.call(sim_boin_et,
                     c(skip_design, list(boinet_compatible = TRUE)))
round(rbind(default = oc_default$n_pts_dose,
            boinet = oc_boinet$n_pts_dose), 2)
#>          DL1   DL2  DL3  DL4  DL5
#> default 5.20 14.65 9.73 4.77 1.13
#> boinet  4.84 11.57 9.47 6.89 3.05
```

Doses 4 and 5, with DLT probabilities of 0.50 and 0.55, receive 5.9
patients per trial on average under the default rules and 9.9 under
those of ‘boinet’, which let an escalation from dose 2 skip dose 3 once
it is excluded.

## TITE-BOIN-ET

When the DLT and the response take long to assess compared with the time
between arrivals, TITE-BOIN-ET doses new patients while earlier ones are
still assessed. A patient still under assessment counts in the DLT and
response rates of a dose by the fraction of the window followed so far
(Takeda et al., 2020), and the decision rule of BOIN-ET is applied to
these rates. The admissibility of the doses counts such a patient as a
patient without the event, as in ‘boinet’.

The first patient of a cohort arrives at the time of the previous
decision, and the next decision is due when the next patient arrives.
While fewer than a share `min_completed_share` of the patients at the
current dose have finished both assessments, the decision waits for the
next assessment to end. The default, 0.5, is the rule of
[`boinet::tite.boinet()`](https://rdrr.io/pkg/boinet/man/tite.boinet.html).
The simulations of Takeda et al. (2020) did not wait
(`min_completed_share = 0`), and the article recommends such a rule when
the accrual is fast. By default the times to DLT and to response are
Weibull, with `late_fraction` and `resp_late_fraction` of the events in
the second half of each window, and they are linked by a Gaussian copula
with correlation `resp_cor`.

The setting of Takeda et al. (2020) is a DLT window of 28 days, a
response window of 56 days and one patient every 14 days; the unit of
time is the day.

``` r

tite_design <- list(target = 0.30, target_resp = 0.60, p_true = p_true,
                    p_resp = p_resp, n_cohort = 12, cohort_size = 3,
                    window = 28, resp_window = 56, accrual_rate = 1 / 14,
                    n_trials = 1000, seed = 123)
oc_tite <- do.call(sim_tite_boin_et, tite_design)
oc_tite
#> TITE-BOIN-ET operating characteristics
#>   target DLT rate      : 0.3
#>   target response rate : 0.6
#>   trials               : 1000
#>   cohorts              : 12 of size 3
#>   max sample size      : 36
#>   lambda1 / lambda2    : 0.14 / 0.35
#>   eta1                 : 0.48
#>   OBD selection        : max_resp with observed response rates
#> 
#>                        DL1  DL2  DL3  DL4  DL5  DL6 Total / No OBD
#> True DLT rate (%)      5.0 15.0 25.0 30.0 35.0 40.0               
#> True response rate (%) 5.0 35.0 55.0 65.0 75.0 70.0               
#> OBD selected (%)       1.1 18.0 44.8 26.9  6.1  0.4            2.7
#> Patients treated       4.0  9.3 13.5  6.9  1.8  0.2           35.6
#> Patients with DLT      0.2  1.5  3.4  2.1  0.7  0.1            7.9
#> Patients with response 0.2  3.2  7.4  4.5  1.4  0.2           16.9
#> 
#> Trials stopped early: 2.7%
#> Average trial duration: 616.5

oc_tite_0 <- do.call(sim_tite_boin_et,
                     c(tite_design, list(min_completed_share = 0)))
round(rbind(
  "wait for half" = c(oc_tite$sel_percent, weeks = oc_tite$duration / 7),
  "no wait" = c(oc_tite_0$sel_percent, weeks = oc_tite_0$duration / 7)
), 1)
#>               DL1  DL2  DL3  DL4 DL5 DL6 weeks
#> wait for half 1.1 18.0 44.8 26.9 6.1 0.4  88.1
#> no wait       0.9 20.7 45.6 23.0 7.2 0.3  77.1
```

The trials last 88 weeks on average with the default rule and 77 weeks
without waiting. The duration runs from the arrival of the first patient
to the last decision, which is the end of both assessments of every
patient when all cohorts are enrolled. The durations reported by Takeda
et al. (2020) correspond to counting also the interval between arrivals
before the first patient.

[`tite_boin_et_decision_table()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin_et_decision_table.md)
tabulates the decisions by the effective number of patients, and
[`tite_boin_et_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin_et_next.md)
returns the next dose from the entry and event times of the patients.

## BF-BOIN-ET

In BF-BOIN-ET a cohort is treated at the current dose, and the next
cohort starts with the first patient who arrives once the DLT window of
its last patient has ended or all its patients have had a DLT. The
patients who arrive in between are backfilled one by one, when the
current dose is not the lowest, to the lower dose with the highest
utility among those with a promising response rate. The utility is
defined by the scores `psi00`, `psi_dlt_no_resp`, `psi_resp_no_dlt` and
`psi11` of a patient without DLT or response, with a DLT only, with a
response only and with both. The dose escalation uses the DLT rate at
the current dose with the boundaries of BOIN, and stays after 1 DLT in 3
patients. A dose with `n_elimination` patients or more is excluded for
good when its DLT or response data are poor, a dose excluded by its DLT
data taking every higher dose with it. This is checked at each decision,
and a patient whose assessment is pending then counts as one without the
event. The OBD is the admissible dose up to the estimated MTD with the
highest utility. The rules are those of
[`bfboinet::get.oc.backboinet()`](https://rdrr.io/pkg/bfboinet/man/get.oc.backboinet.html),
except for a current dose that the DLT data exclude while the rule calls
for an escalation and no higher dose is admissible: the next cohort then
goes to the highest admissible dose below it, where ‘bfboinet’ stays.

The example of ‘bfboinet’ has five doses, ten cohorts of three, windows
of one month and three patients a month; the unit of time is the month.

``` r

bf_design <- list(target = 0.30, target_resp = 0.25,
                  p_true = c(0.03, 0.05, 0.20, 0.22, 0.45),
                  p_resp = c(0.05, 0.10, 0.50, 0.68, 0.70),
                  n_cohort = 10, cohort_size = 3, window = 1,
                  accrual_rate = 3, n_trials = 1000, seed = 123)
oc_bf <- do.call(sim_bf_boin_et, bf_design)
oc_bf
#> BF-BOIN-ET operating characteristics
#>   target DLT rate      : 0.3
#>   target response rate : 0.25
#>   trials               : 1000
#>   cohorts              : 10 of size 3
#>   patients per dose    : 12 at most with backfill
#>   lambda1 / lambda2    : 0.2365 / 0.3585
#>   eta1                 : 0.1968
#> 
#>                        DL1  DL2  DL3  DL4  DL5 Total / No OBD
#> True DLT rate (%)      3.0  5.0 20.0 22.0 45.0               
#> True response rate (%) 5.0 10.0 50.0 68.0 70.0               
#> OBD selected (%)       2.2  3.5 41.0 47.8  5.4            0.1
#> Patients treated       4.1  5.9 11.3  9.7  5.2           36.1
#> Patients backfilled    0.7  1.3  4.5  2.7  0.2            9.4
#> Patients with DLT      0.1  0.3  2.3  2.1  2.4            7.2
#> Patients with response 0.2  0.6  5.6  6.6  3.7           16.6
#> 
#> Trials stopped early: 0%
#> Average trial duration: 16.8
```

With `suspend = 0.33` the next cohort may start while a third of the
patients at the current dose are still assessed for DLT, which is the
BF-BOIN-ET-A design of Takeda et al. (2025); the default, `suspend = 0`,
is their BF-BOIN-ET-C design.

``` r

oc_bf_a <- do.call(sim_bf_boin_et, c(bf_design, list(suspend = 0.33)))
round(rbind(
  "BF-BOIN-ET-C" = c(oc_bf$sel_percent, patients = oc_bf$total_n_pts,
                     backfilled = oc_bf$total_n_bf,
                     months = oc_bf$duration),
  "BF-BOIN-ET-A" = c(oc_bf_a$sel_percent, patients = oc_bf_a$total_n_pts,
                     backfilled = oc_bf_a$total_n_bf,
                     months = oc_bf_a$duration)
), 1)
#>              DL1 DL2  DL3  DL4 DL5 patients backfilled months
#> BF-BOIN-ET-C 2.2 3.5 41.0 47.8 5.4     36.1        9.4   16.8
#> BF-BOIN-ET-A 3.2 3.6 40.8 45.5 6.1     33.6        6.1   13.3
```

The patients include the backfilled ones. The trials last 16.8 months on
average under BF-BOIN-ET-C and 13.3 months under BF-BOIN-ET-A.

In a running trial,
[`bf_boin_et_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/bf_boin_et_next.md)
returns the next dose, or the dose at which a patient who arrives in the
meantime is backfilled, from the times of the patients so far; see
[`vignette("simFastBOIN-next-dose")`](https://gosukehommaex.github.io/simFastBOIN/dev/articles/simFastBOIN-next-dose.md).

## MAB-BOIN

MAB-BOIN (Kojima and Takeda, 2026) treats the choice of the backfill
dose as a multi-armed bandit problem: every safe dose is an arm, and a
response is the reward. The dose escalation is that of BOIN. A patient
who arrives while a cohort is under assessment is backfilled at the safe
dose with the highest value of an index, computed from the $`x_j`$
responses among the $`n_j`$ patients at dose $`j`$, a pending patient
counting by the fraction of the window followed:

- `algorithm = "epsilon_greedy"` takes the posterior mean of the
  response rate, $`(x_j + 1) / (n_j + 2)`$. The article gives this
  algorithm no random exploration in spite of its name.
- `algorithm = "ucb"` adds $`\sqrt{\log(N) / (2 n_j)}`$, with $`N`$ the
  sum of the $`n_j`$, which favors doses with few patients.
- `algorithm = "thompson"` draws from the posterior distribution
  $`Beta(x_j + 1, n_j - x_j + 1)`$ of every safe dose.

The highest safe dose depends on the DLT rate at the current dose when
the patient arrives: the current dose itself if the rate calls for an
escalation, the dose below it for a stay and the dose two levels below
it for a de-escalation. Patients can therefore be backfilled at the
current dose, also in the first cohort, which BF-BOIN-ET does not do.
The trial stops when the rule calls for an escalation, no higher dose is
admissible and the response data exclude the current dose, where
BF-BOIN-ET goes on at that dose. Scenario 2 of the article has six
doses, windows of 30 and 45 days and one patient every ten days.

``` r

mab_design <- list(target = 0.30, target_resp = 0.25,
                   p_true = c(0.05, 0.10, 0.15, 0.20, 0.25, 0.30),
                   p_resp = c(0.05, 0.25, 0.50, 0.45, 0.40, 0.35),
                   n_cohort = 12, cohort_size = 3, window = 30,
                   resp_window = 45, accrual_rate = 1 / 10, n_trials = 1000,
                   seed = 123)
algorithms <- c("epsilon-greedy" = "epsilon_greedy", "UCB" = "ucb",
                "Thompson" = "thompson")
oc_mab <- lapply(algorithms, function(a) {
  do.call(sim_mab_boin, c(mab_design, list(algorithm = a)))
})
oc_mab$UCB
#> MAB-BOIN operating characteristics
#>   target DLT rate      : 0.3
#>   target response rate : 0.25
#>   trials               : 1000
#>   cohorts              : 12 of size 3
#>   patients per dose    : 12 at most with backfill
#>   lambda1 / lambda2    : 0.2365 / 0.3585
#>   backfill dose        : upper confidence bound, safe doses from the interim DLT rate
#> 
#>                        DL1  DL2  DL3  DL4  DL5  DL6 Total / No OBD
#> True DLT rate (%)      5.0 10.0 15.0 20.0 25.0 30.0               
#> True response rate (%) 5.0 25.0 50.0 45.0 40.0 35.0               
#> OBD selected (%)       1.4 12.6 59.7 19.4  5.4  0.7            0.8
#> Patients treated       9.1 10.4 11.4  9.9  7.0  4.2           52.1
#> Patients backfilled    5.4  5.8  5.7  3.6  1.7  0.6           22.7
#> Patients with DLT      0.4  1.0  1.6  1.9  1.8  1.3            8.0
#> Patients with response 0.4  2.6  5.7  4.4  2.7  1.4           17.2
#> 
#> Trials stopped early: 0.2%
#> Average trial duration: 574.3
```

The next table compares the three algorithms with BF-BOIN-ET in the same
setting. The columns `DL1` to `DL6` give the percentage of trials that
select the dose.

``` r

oc_same <- c(oc_mab, list("BF-BOIN-ET" = do.call(sim_bf_boin_et, mab_design)))
round(t(vapply(oc_same, function(oc) {
  c(oc$sel_percent, patients = oc$total_n_pts, backfilled = oc$total_n_bf,
    days = oc$duration)
}, numeric(9))), 1)
#>                DL1  DL2  DL3  DL4 DL5 DL6 patients backfilled  days
#> epsilon-greedy 1.5 14.0 56.0 20.0 6.2 1.4     52.0       22.5 576.1
#> UCB            1.4 12.6 59.7 19.4 5.4 0.7     52.1       22.7 574.3
#> Thompson       1.2 13.6 58.4 18.9 6.2 1.0     52.5       22.5 585.2
#> BF-BOIN-ET     2.0 10.8 57.1 22.9 6.0 0.8     45.0       14.9 588.5
```

The three algorithms select the doses about equally often, as in the
article. MAB-BOIN backfills more patients than BF-BOIN-ET here, on
average 23 with UCB against 15, because it also uses the lowest dose,
the current dose and doses without a response so far.

The published tables do not follow this rule for the safe doses,
although the worked example of the supporting information does. They are
reproduced when every dose below the current one is safe, when
backfilling waits for a first response at one of them and when it goes
on for 100 days after the last cohort, as in the ‘bfboinet’ package:
`safe_range = "below"`, `require_response = TRUE` and
`backfill_extension = 100`. The defaults follow the text of the article.
The fourth algorithm of the article, Thompson sampling from a logistic
model of the response rate, is not available, because neither the
article nor its supporting information gives the parameters of the prior
distribution or the method of sampling.
[`mab_boin_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/mab_boin_next.md)
returns the next dose and the backfill dose in a running trial, with the
index of every dose;
[`vignette("simFastBOIN-next-dose")`](https://gosukehommaex.github.io/simFastBOIN/dev/articles/simFastBOIN-next-dose.md)
follows the worked example of the article with it.

## BOIN-ETC

When two drugs are given together, the doses form a matrix, with the `L`
levels of drug A in the rows and the `M` levels of drug B in the
columns. BOIN-ETC (Kakizume et al., 2024) divides the matrix into
subtrials along which the DLT rate increases and runs the rules of
BOIN-ET in each of them, from its lowest combination. A subtrial ends
when the combination chosen for the next cohort already has
`n_earlystop` patients (6 by default, `n_stop` of the article), and that
combination is the candidate of the subtrial. The first subtrial goes up
drug A at the lowest level of drug B and then along the highest level of
drug A, `A1B1, A2B1, ..., ALB1, ALB2, ..., ALBM`. The three versions
then differ (`subtrials`):

- **BOIN-ETC1** (`"etc1"`, the default) and **BOIN-ETC2** (`"etc2"`) run
  one subtrial per level of drug A, from level `L - 1` down to level 1,
  over levels 2 to `M` of drug B; when the candidate of the first
  subtrial is at level `l` of drug A and level 1 of drug B, they start
  at level `l - 1` of drug A. BOIN-ETC2 starts every subtrial at level 2
  of drug B. BOIN-ETC1 starts it next to the candidate of the previous
  subtrial, and the article and its code differ there: the text and the
  figures start one level of drug B lower, diagonally below the
  candidate (`etc1_start = "diagonal"`, the default), and the code of
  the authors at the same level of drug B, directly below it
  (`etc1_start = "below"`), in both cases at level 2 or above.
- **BOIN-ETC3** (`"etc3"`) runs L-shaped subtrials: the subtrial `j`
  goes up level `j + 1` of drug B to level `L - j` of drug A and then
  along that level of drug A to level `M` of drug B.

The names follow the figures, the tables and the code of the article;
the text of its Section 2.2 describes BOIN-ETC2 and BOIN-ETC3 the other
way round. A combination is excluded when the posterior probability that
its DLT rate exceeds `target` is above `cutoff_eli = 0.95`, and with it
the higher combinations of its subtrial; the subtrial ends when its
lowest combination is excluded, and the trial ends when that combination
is A1B1. In the code of the authors, the choice among the neighboring
combinations when the decision of BOIN-ET is E/S/D moves one combination
down when the combination below the current one is untreated;
`rule4 = "authors_code"` applies this rule, and `rule4 = "paper"`, the
default, the rule of the text. Only `etc1_start = "below"` with
`rule4 = "authors_code"` reproduces the allocation published for
BOIN-ETC1.

At the end of the trial the DLT rates are made monotone along both drugs
by bivariate isotonic regression, the MTD combination of every level of
drug A bounds the candidates of that level, and the optimal dose
combination (ODC) is the treated, not excluded candidate with the
highest posterior mean of the utility of BOIN12, with the scores `psi00`
and `psi11` (40 and 60 by default).
[`boin_etc_select_obd()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_etc_select_obd.md)
applies this selection to completed trials. When candidates tie,
`odc_tie = "lowest"` (the default) selects the lowest one, and
`odc_tie = "all"` counts every tied candidate, as the percentages of the
article do.

Scenario 1 of the article has two levels of drug A, three of drug B, a
target DLT rate of 0.30, a target response rate of 0.60 and at most 24
patients.

``` r

p_true_ab <- matrix(c(0.05, 0.10, 0.10, 0.30, 0.30, 0.50), nrow = 2)
p_resp_ab <- matrix(c(0.10, 0.25, 0.25, 0.60, 0.60, 0.65), nrow = 2)

oc_etc <- sim_boin_etc(target = 0.30, target_resp = 0.60, p_true = p_true_ab,
                       p_resp = p_resp_ab, n_cohort = 8, cohort_size = 3,
                       n_trials = 2000, seed = 123)
oc_etc
#> BOIN-ETC1 operating characteristics
#>   target DLT rate      : 0.3
#>   target response rate : 0.6
#>   dose levels          : 2 of drug A, 3 of drug B
#>   trials               : 2000
#>   cohorts              : 8 of size 3
#>   max sample size      : 24
#>   subtrial end (n_stop): 6
#>   lambda1/lambda2/eta1 : 0.14 / 0.35 / 0.48
#>   start of a row       : diagonal
#>   rule 4               : paper
#>   utility scores       : 100, 40, 60, 0; ties lowest
#> 
#>                    Item Drug A   B1   B2   B3
#>       True DLT rate (%)     A1  5.0 10.0 30.0
#>                             A2 10.0 30.0 50.0
#>  True response rate (%)     A1 10.0 25.0 60.0
#>                             A2 25.0 60.0 65.0
#>        OBD selected (%)     A1  3.4 11.3 31.3
#>                             A2 13.7 36.4  3.9
#>        Patients treated     A1  3.2  4.2  4.5
#>                             A2  4.3  4.9  1.3
#>       Patients with DLT     A1  0.2  0.4  1.3
#>                             A2  0.4  1.5  0.6
#>  Patients with response     A1  0.3  1.0  2.7
#>                             A2  1.1  3.0  0.8
#> 
#> No OBD selected                      : 0%
#> Trials stopped early                 : 0%
#> Average number of patients           : 22.3
#> Average number of subtrials          : 2
#> 
#> True OBD (highest true utility)      : A2B2, A1B3
#>   Selected as the OBD                : 67.8%
#>   Patients treated there             : 42.1%
#> Combinations above the target DLT    : 1 of 6
#>   Selected as the OBD                : 3.9%
#>   Patients treated there             : 5.7%
```

The true ODCs, the combinations with the highest utility among those
with a DLT rate at most 0.30, are A2B2, A1B3. The three versions, and
BOIN-ETC1 with the rules of the code of the authors, compare as follows,
with tied ODCs counted as in the article:

``` r

etc_versions <- list(
  "BOIN-ETC1" = list(subtrials = "etc1"),
  "BOIN-ETC1, code" = list(subtrials = "etc1", etc1_start = "below",
                           rule4 = "authors_code"),
  "BOIN-ETC2" = list(subtrials = "etc2"),
  "BOIN-ETC3" = list(subtrials = "etc3")
)
etc_runs <- lapply(etc_versions, function(v) {
  do.call(sim_boin_etc,
          c(list(target = 0.30, target_resp = 0.60, p_true = p_true_ab,
                 p_resp = p_resp_ab, n_cohort = 8, cohort_size = 3,
                 n_trials = 2000, odc_tie = "all", seed = 123), v))
})
round(t(sapply(etc_runs, function(o) {
  c("ODC selected (%)" = o$pct_true_obd_selected,
    "Patients at ODC (%)" = o$pct_patients_true_obd,
    "Patients" = o$total_n_pts, "Subtrials" = o$mean_subtrials)
})), 1)
#>                 ODC selected (%) Patients at ODC (%) Patients Subtrials
#> BOIN-ETC1                   73.4                42.1     22.3         2
#> BOIN-ETC1, code             75.1                42.7     22.3         2
#> BOIN-ETC2                   73.4                42.1     22.3         2
#> BOIN-ETC3                   73.4                42.1     22.3         2
```

In a running trial,
[`boin_etc_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_etc_next.md)
returns the combination for the next cohort, within a subtrial or at the
start of the next one.

## BOIN-MC

BOIN-ETC starts with both drugs. When drug A is new, its optimal dose
alone is of interest as well, and BOIN-MC (Takeda and Kojima, 2026)
looks for both in one trial. The matrix has a column B0 for drug A
alone, and BF-BOIN-ET runs along subtrials of it, each with its own
cohorts and backfilling:

1.  **Drug A alone**, from A1. The subtrial gives the MTD and the OBD of
    drug A alone.
2.  **Both drugs**, from the OBD of drug A alone, or from the level
    below it when the OBD is the MTD, up through the levels of drug B
    and then, at the highest level of drug B, through those of drug A up
    to the MTD of drug A alone.
3.  **The rest of the matrix.** When the DLT rate of the first
    combination is at most `lambda1`, the subtrials go on to higher
    levels of drug A at the lower levels of drug B. Otherwise they go on
    to lower levels of drug A.

At the end the data of all subtrials give one matrix of isotonic DLT
rates. The OBD is the combination, or the dose of drug A alone, with the
highest utility up to the MTD combination of its level of drug B.

In Scenario 1 of the article drug A has five levels and drug B two. The
matrices of the true probabilities have B0 as their first column:

``` r

p_true_mc <- cbind(B0 = c(0.01, 0.04, 0.11, 0.15, 0.30),
                   B1 = c(0.05, 0.10, 0.15, 0.30, 0.45),
                   B2 = c(0.07, 0.13, 0.30, 0.45, 0.55))
p_resp_mc <- cbind(B0 = c(0.10, 0.20, 0.30, 0.40, 0.60),
                   B1 = c(0.20, 0.30, 0.40, 0.60, 0.65),
                   B2 = c(0.30, 0.40, 0.60, 0.65, 0.70))

mc_design <- list(target = 0.30, target_resp = 0.25, p_true = p_true_mc,
                  p_resp = p_resp_mc, n_cohort = 10, cohort_size = 3,
                  window = 1, resp_window = 2, accrual_rate = 2,
                  n_trials = 1000, seed = 123)
oc_mc <- do.call(sim_boin_mc, mc_design)
oc_mc
#> BOIN-MC operating characteristics
#>   target DLT rate      : 0.3
#>   target response rate : 0.25
#>   dose levels          : 5 of drug A, 2 of drug B (B0 is drug A alone)
#>   trials               : 1000
#>   cohorts per subtrial : 10 of size 3
#>   lambda1/lambda2      : 0.2365 / 0.3585
#>   eta1                 : 0.1968
#>   windows              : 1 (DLT), 2 (response); accrual 2 per unit of time
#>   combination starts at: the OBD of drug A alone, or below it
#> 
#>                    Item Drug A   B0   B1   B2
#>       True DLT rate (%)     A1  1.0  5.0  7.0
#>                             A2  4.0 10.0 13.0
#>                             A3 11.0 15.0 30.0
#>                             A4 15.0 30.0 45.0
#>                             A5 30.0 45.0 55.0
#>  True response rate (%)     A1 10.0 20.0 30.0
#>                             A2 20.0 30.0 40.0
#>                             A3 30.0 40.0 60.0
#>                             A4 40.0 60.0 65.0
#>                             A5 60.0 65.0 70.0
#>        OBD selected (%)     A1  0.0  0.2  0.9
#>                             A2  2.8  1.2  2.5
#>                             A3  8.5  4.2 12.2
#>                             A4 18.5 15.3  3.8
#>                             A5 27.5  2.3  0.1
#>        Patients treated     A1  4.4  0.4  0.5
#>                             A2  6.3  2.2  3.2
#>                             A3  8.3  8.3  8.2
#>                             A4  9.5 10.4  5.1
#>                             A5  9.5  2.1  0.8
#>       Patients with DLT     A1  0.0  0.0  0.0
#>                             A2  0.3  0.2  0.4
#>                             A3  0.9  1.3  2.5
#>                             A4  1.4  3.1  2.2
#>                             A5  2.8  0.9  0.5
#>  Patients with response     A1  0.4  0.1  0.2
#>                             A2  1.3  0.6  1.3
#>                             A3  2.4  3.3  5.0
#>                             A4  3.8  6.2  3.2
#>                             A5  5.6  1.4  0.6
#> 
#> No OBD selected                      : 0%
#> Trials with a combination            : 100%
#> Average number of patients           : 79.1
#>   of which backfilled                : 17.4
#> Average number of subtrials          : 3.02
#> Average duration                     : 50.9
#>   with drug A alone                  : 22.9
#> 
#> True OBD (highest true utility)      : A5B0, A4B1, A3B2
#>   Selected as the OBD                : 55%
#>   Patients treated there             : 35.6%
#> Combinations above the target DLT    : 3 of 15
#>   Selected as the OBD                : 6.2%
#>   Patients treated there             : 10.1%
```

`backfill = FALSE` gives the version of the article without backfilling,
BOIN-MC-2, which treats fewer patients:

``` r

oc_mc2 <- do.call(sim_boin_mc, c(mc_design, list(backfill = FALSE)))
round(sapply(list("BOIN-MC-1" = oc_mc, "BOIN-MC-2" = oc_mc2), function(o) {
  c("OBD selected (%)" = o$pct_true_obd_selected,
    "Patients at OBD (%)" = o$pct_patients_true_obd,
    "Patients" = o$total_n_pts, "Subtrials" = o$mean_subtrials,
    "Duration" = o$duration)
}), 1)
#>                     BOIN-MC-1 BOIN-MC-2
#> OBD selected (%)         55.0      41.5
#> Patients at OBD (%)      35.6      41.3
#> Patients                 79.1      63.8
#> Subtrials                 3.0       3.0
#> Duration                 50.9      50.9
```

In a running trial,
[`boin_mc_next_subtrial()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_mc_next_subtrial.md)
gives the combinations of the next subtrial from the data so far. Here
drug A alone has been studied at four levels. Its MTD is A4 and its OBD
is A3, where the combination starts:

``` r

n_pts <- cbind(B0 = c(3, 6, 12, 9), B1 = 0, B2 = 0)
n_tox <- cbind(B0 = c(0, 0, 1, 3), B1 = 0, B2 = 0)
n_resp <- cbind(B0 = c(0, 1, 6, 4), B1 = 0, B2 = 0)
next_subtrial <- boin_mc_next_subtrial(n_pts, n_tox, n_resp, target = 0.30,
                                       target_resp = 0.25)
next_subtrial
#> Next subtrial (step 2): from A3B1 to A4B2
#>   combinations         : A3B1 -> A3B2 -> A4B2
#>   drug A alone         : MTD A4, OBD A3
#> 
#> DLTs / responses / patients (B0 is drug A alone)
#>        B0 B1 B2
#> A1  0/0/3  -  -
#> A2  0/1/6  -  -
#> A3 1/6/12  -  -
#> A4  3/4/9  -  -
```

``` r

plot(next_subtrial)
```

![](simFastBOIN-boin-et_files/figure-html/mc-plot-1.png)

Within a subtrial,
[`bf_boin_et_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/bf_boin_et_next.md)
gives the next combination and that of a backfilled patient, with the
combinations of the subtrial as the doses.

The program of the authors departs from the text of the article in the
rules listed in the help of
[`sim_boin_mc()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_mc.md).
The function follows the text, and `boinmc_compatible = TRUE` follows
the program. One of these rules concerns the selection at the end:
before the isotonic regression, the program gives the untried
combinations below the first one tried at a level of drug B the DLT rate
of that one, where the text leaves them the rate of 0.5 of a combination
without data.

## gBOIN-ET

gBOIN-ET (Takeda, Morita and Taguri, 2022) is BOIN-ET for graded
outcomes, as gBOIN is BOIN for toxicity grades
([`vignette("simFastBOIN-introduction")`](https://gosukehommaex.github.io/simFastBOIN/dev/articles/simFastBOIN-introduction.md)).
Every category of the toxicity and of the efficacy carries a score, here
the equivalent toxicity score of the article (0 for grades 0 and 1, 0.5,
1 and 1.5 for grades 2, 3 and 4) and its equivalent efficacy score (0
for stable or progressive disease, 1 for a partial and 1.5 for a
complete response). The scores are divided by their maximum, and the
mean scores of the patients at the current dose take the place of the
DLT and response rates in the rules of BOIN-ET; the admissibility of a
dose uses the posterior distributions of the mean scores given their
totals. The targets are on the same scale, 0.47 / 1.5 and 0.95 / 1.5 for
an equivalent toxicity score of 0.47 and an equivalent efficacy score of
0.95.

The true probabilities form two matrices, with one row per category and
one column per dose. Scenario 1 of the article has six doses and 30
patients in cohorts of three; the efficacy is given by the probabilities
of a complete and of a partial response.

``` r

p_grade <- rbind(
  "Grade 0-1" = c(0.83, 0.75, 0.62, 0.51, 0.34, 0.19),
  "Grade 2" = c(0.12, 0.15, 0.18, 0.19, 0.16, 0.11),
  "Grade 3" = c(0.04, 0.07, 0.11, 0.14, 0.15, 0.11),
  "Grade 4" = c(0.01, 0.03, 0.09, 0.16, 0.35, 0.59)
)
cr <- c(0.05, 0.10, 0.15, 0.50, 0.55, 0.60)
pr <- c(0.05, 0.20, 0.35, 0.20, 0.20, 0.20)
p_resp_grade <- rbind("SD or PD" = 1 - cr - pr, PR = pr, CR = cr)

g_design <- list(target = 0.47 / 1.5, target_resp = 0.95 / 1.5,
                 p_grade = p_grade, p_resp_grade = p_resp_grade,
                 score = c(0, 0.5, 1, 1.5), score_resp = c(0, 1, 1.5),
                 n_cohort = 10, cohort_size = 3, n_trials = 2000,
                 seed = 123)
oc_g <- do.call(sim_gboin_et, g_design)
oc_g
#> gBOIN-ET operating characteristics
#>   target toxicity score: 0.3133333
#>   target efficacy score: 0.6333333
#>   trials               : 2000
#>   cohorts              : 10 of size 3
#>   max sample size      : 30
#>   lambda1 / lambda2    : 0.1413 / 0.3733
#>   eta1                 : 0.5
#>   OBD selection        : max_resp with observed efficacy scores
#> 
#>                         DL1  DL2  DL3  DL4  DL5  DL6 Total / No OBD
#> True toxicity score (%) 7.7 12.7 22.3 31.7 50.3 70.0               
#> True efficacy score (%) 8.3 23.3 38.3 63.3 68.3 73.3               
#> OBD selected (%)        1.8  8.7 29.3 56.3  3.6  0.0            0.2
#> Patients treated        3.4  5.1  9.0 10.9  1.4  0.1           30.0
#> Toxicity score          0.3  0.6  2.0  3.5  0.7  0.1            7.1
#> Efficacy score          0.3  1.2  3.4  6.9  1.0  0.1           12.8
#> 
#> Trials stopped early: 0.2%
```

The boundaries for these targets, 0.14, 0.37 and 0.5, are those printed
in the article, and the figure of the BOIN-ET boundaries applies to the
mean normalized scores in the same way
(`plot(boin_et_boundary(target = 0.47 / 1.5, target_resp = 0.95 / 1.5))`).
The article selects the optimal dose from the efficacy scores estimated
by a linear fractional polynomial (`est_method = "fp_linear"`), and its
program does so among the doses with at least six patients
(`min_obd_sample = 6`). A dose is excluded for its efficacy by the rule
of ‘boinet’ by default (`p_eli_resp = 0.6 * target_resp`,
`cutoff_eli_resp = 0.99`); Section 2.2 of the article excludes it when
the posterior probability that its mean efficacy score is below half the
target exceeds 0.50, which is `p_eli_resp = target_resp / 2` with
`cutoff_eli_resp = 0.50` (see
[`?gboin_et_simulate`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/gboin_et_simulate.md)).
With the selection of the article and the default exclusion, the same
trials give

``` r

oc_g_article <- do.call(sim_gboin_et,
                        c(g_design, list(est_method = "fp_linear",
                                         min_obd_sample = 6)))
round(rbind(
  default = c(oc_g$sel_percent, "No OBD" = oc_g$percent_no_obd),
  "article selection" = c(oc_g_article$sel_percent,
                          "No OBD" = oc_g_article$percent_no_obd)
), 1)
#>                   DL1 DL2  DL3  DL4 DL5 DL6 No OBD
#> default           1.8 8.7 29.3 56.3 3.6   0    0.2
#> article selection 0.6 4.2 33.4 57.5 3.5   0    0.8
```

The SAS program of the authors does not draw the categories from the
probabilities that the article tabulates: it draws one Bernoulli variate
for every category and takes the highest category that comes up, so that
the lower categories are rarer than tabulated. The results above are
therefore not those of Table 1 of the article;
`inst/reproduce/reproduce_Takeda2022.R` simulates the probabilities that
the program draws. The toxicity and the efficacy of a patient are linked
as in BOIN-ET, by a Gaussian copula with correlation `resp_cor`, and
with two categories scored 0 and 1 for both outcomes the trials are
those of
[`sim_boin_et()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_et.md)
for the same seed.

For the protocol,
[`gboin_et_decision_table()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/gboin_et_decision_table.md)
tabulates the limits of the total scores by the number of patients at
the dose, and
[`gboin_et_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/gboin_et_next.md)
returns the next dose from the total scores of every dose.

## TITE-gBOIN-ET

TITE-gBOIN-ET (Takeda, Yamaguchi, Taguri and Morita, 2023) applies the
rules of gBOIN-ET at the decision times of TITE-BOIN-ET: the next cohort
is enrolled while earlier patients are still assessed, and the mean
score of a dose divides the scores observed so far by the effective
number of patients, in which a patient still under assessment counts by
the fraction of the window followed so far. The decision waits while
fewer than `min_completed_share` of the patients at the current dose
have finished both assessments, and the admissibility counts a patient
still under assessment as a patient without an event. These are the
rules of
[`boinet::tite.gboinet()`](https://rdrr.io/pkg/boinet/man/tite.gboinet.html),
with the changes from ‘boinet’ described above.

Scenario 3 of the article has the toxicity of the example above and four
efficacy categories, progressive disease, stable disease, partial and
complete response, scored 0, 0.25, 1 and 3, with a target efficacy score
of 1.75. The trials have 36 patients in cohorts of three, a toxicity
window of 30 days, an efficacy window of 60 days and one patient every
10 days on average; the unit of time is the day.

``` r

p_resp_grade_4 <- rbind(
  PD = c(0.60, 0.50, 0.30, 0.15, 0.10, 0.05),
  SD = c(0.30, 0.20, 0.20, 0.15, 0.15, 0.15),
  PR = c(0.05, 0.20, 0.35, 0.20, 0.20, 0.20),
  CR = c(0.05, 0.10, 0.15, 0.50, 0.55, 0.60)
)
tg_design <- list(target = 0.47 / 1.5, target_resp = 1.75 / 3,
                  p_grade = p_grade, p_resp_grade = p_resp_grade_4,
                  score = c(0, 0.5, 1, 1.5), score_resp = c(0, 0.25, 1, 3),
                  n_cohort = 12, cohort_size = 3, window = 30,
                  resp_window = 60, accrual_rate = 1 / 10, n_trials = 1000,
                  seed = 123)
oc_tg <- do.call(sim_tite_gboin_et, tg_design)
oc_tg
#> TITE-gBOIN-ET operating characteristics
#>   target toxicity score: 0.3133333
#>   target efficacy score: 0.5833333
#>   trials               : 1000
#>   cohorts              : 12 of size 3
#>   max sample size      : 36
#>   lambda1 / lambda2    : 0.1413 / 0.3733
#>   eta1                 : 0.46
#>   OBD selection        : max_resp with observed efficacy scores
#> 
#>                         DL1  DL2  DL3  DL4  DL5  DL6 Total / No OBD
#> True toxicity score (%) 7.7 12.7 22.3 31.7 50.3 70.0               
#> True efficacy score (%) 9.2 18.3 28.3 57.9 62.9 67.9               
#> OBD selected (%)        4.2  7.3 22.3 60.8  5.0  0.2            0.2
#> Patients treated        3.5  5.6  9.2 14.2  3.2  0.3           36.0
#> Toxicity score          0.3  0.7  2.1  4.5  1.6  0.2            9.4
#> Efficacy score          0.3  1.0  2.6  8.2  2.0  0.2           14.4
#> 
#> Trials stopped early: 0.2%
#> Average trial duration: 518.2

oc_tg_wait <- do.call(sim_tite_gboin_et,
                      c(tg_design, list(min_completed_share = 1)))
round(rbind(
  "wait for half" = c(oc_tg$sel_percent, weeks = oc_tg$duration / 7),
  "wait for all" = c(oc_tg_wait$sel_percent,
                     weeks = oc_tg_wait$duration / 7)
), 1)
#>               DL1 DL2  DL3  DL4 DL5 DL6 weeks
#> wait for half 4.2 7.3 22.3 60.8 5.0 0.2  74.0
#> wait for all  3.3 8.0 21.3 63.7 3.5 0.1 117.5
```

The trials last 74 weeks on average when the decision waits for half of
the patients at the current dose, the default of the article and of
‘boinet’, and 118 weeks when it waits for all of them. The article
excludes a dose for its efficacy with a cutoff of 0.95
(`cutoff_eli_resp = 0.95`); the default, 0.99, is that of the other
functions of the family and of ‘boinet’. The R program of the supporting
information of the article differs from these rules in two points, which
`inst/reproduce/reproduce_Takeda2023.R` describes: when one dose has the
highest mean efficacy score among the current dose and its neighbors, it
can move to any lower dose at random, and it excludes doses with the
effective numbers of patients.
[`tite_boin_et_decision_table()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin_et_decision_table.md)
with the scores of the categories and
[`tite_gboin_et_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_gboin_et_next.md)
serve a running trial.

## iBOIN-ET

Doses are often studied with some knowledge of their toxicity and
activity, from an earlier trial of the drug or from a related
population. The iBOIN-ET design of Zhao, Liu and Takeda (2023) brings it
into BOIN-ET as iBOIN does for BOIN: a skeleton of prior DLT
probabilities (`skeleton`), one of prior response probabilities
(`skeleton_resp`) and a prior effective sample size (`prior_ess`), the
number of patients that this information is worth at each dose. The
boundaries then depend on the dose and on the number of patients treated
there. There are two versions: the boundaries of J-iBOIN-ET
(`method = "joint"`, the default) minimize the joint probability of an
incorrect decision, and those of M-iBOIN-ET (`method = "marginal"`)
minimize it for the toxicity and the efficacy separately. With
`robust = TRUE` the doses above the prior OBD get no prior information
when the prior OBD is in the upper half of the doses.

[`iboin_et_boundary()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/iboin_et_boundary.md)
tabulates the boundaries, here for Scenario 1 of the article with a
prior worth 5 patients:

``` r

skeleton <- c(0.06, 0.18, 0.30, 0.47, 0.52)
skeleton_resp <- c(0.22, 0.33, 0.50, 0.61, 0.72)
bd_prior <- iboin_et_boundary(target = 0.30, target_resp = 0.50,
                              skeleton = skeleton,
                              skeleton_resp = skeleton_resp, prior_ess = 5,
                              max_n = 30)
print(bd_prior, cohort_size = 6)
#> J-iBOIN-ET decision boundaries
#>   target DLT rate      : 0.3
#>   target response rate : 0.5
#>   p_saf / p_tox        : 0.03 / 0.42
#>   p_saf_resp           : 0.3
#>   prior OBD            : DL3
#>   robust prior         : no
#> 
#> Prior information:
#>     Skeleton (DLT) Skeleton (response) Prior ESS Pr(p_saf) Pr(target) Pr(p_tox)
#> DL1           0.06                0.22         5     0.620      0.243     0.137
#> DL2           0.18                0.33         5     0.368      0.356     0.277
#> DL3           0.30                0.50         5     0.202      0.401     0.398
#> DL4           0.47                0.61         5     0.071      0.387     0.542
#> DL5           0.52                0.72         5     0.049      0.372     0.579
#>     Pr(target_resp)
#> DL1           0.338
#> DL2           0.437
#> DL3           0.590
#> DL4           0.683
#> DL5           0.768
#> 
#> Number of patients treated at the current dose (columns):
#>                                6 12 18 24 30
#> DL1 escalate if # of DLT <=    1  2  3  4  5
#> DL1 de-escalate if # of DLT >= 3  5  7  9 12
#> DL1 stay if # of responses >   2  5  7 10 12
#> DL2 escalate if # of DLT <=    0  1  2  3  4
#> DL2 de-escalate if # of DLT >= 3  5  7  9 11
#> DL2 stay if # of responses >   2  4  7  9 11
#> DL3 escalate if # of DLT <=    0  1  2  3  4
#> DL3 de-escalate if # of DLT >= 3  5  7  9 11
#> DL3 stay if # of responses >   1  3  6  8 10
#> DL4 escalate if # of DLT <=    0  1  2  3  3
#> DL4 de-escalate if # of DLT >= 2  4  7  9 11
#> DL4 stay if # of responses >   1  3  5  7 10
#> DL5 escalate if # of DLT <=    0  0  1  2  3
#> DL5 de-escalate if # of DLT >= 2  4  7  9 11
#> DL5 stay if # of responses >   1  3  5  7  9
```

After six patients the design de-escalates from the lowest dose with 3
DLTs and from the highest dose with 2.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
decisions at every dose, here for six patients:

``` r

plot(bd_prior, n = 6)
```

![](simFastBOIN-boin-et_files/figure-html/prior-plot-1.png)

The trials run as BOIN-ET trials with these boundaries, and the OBD is
selected in the same way:

``` r

oc_i <- sim_iboin_et(target = 0.30, target_resp = 0.50,
                     p_true = c(0.05, 0.15, 0.30, 0.45, 0.55),
                     p_resp = c(0.20, 0.35, 0.50, 0.60, 0.70),
                     skeleton = skeleton, skeleton_resp = skeleton_resp,
                     prior_ess = 5, n_cohort = 10, cohort_size = 3,
                     cutoff_eli_resp = 0.99, n_trials = 1000, seed = 123)
oc_i
#> J-iBOIN-ET operating characteristics
#>   target DLT rate      : 0.3
#>   target response rate : 0.5
#>   trials               : 1000
#>   cohorts              : 10 of size 3
#>   max sample size      : 30
#>   boundaries           : by dose and number of patients
#>   prior ESS            : 5, 5, 5, 5, 5
#>   OBD selection        : max_resp with observed response rates
#> 
#>                         DL1  DL2  DL3  DL4 DL5 Total / No OBD
#> True DLT rate (%)       5.0 15.0 30.0 45.0  55               
#> True response rate (%) 20.0 35.0 50.0 60.0  70               
#> OBD selected (%)        5.0 35.3 44.8  3.6   0           11.3
#> Patients treated        4.4 11.9 11.9  1.0   0           29.2
#> Patients with DLT       0.2  1.8  3.7  0.5   0            6.2
#> Patients with response  0.9  4.2  6.0  0.6   0           11.7
#> 
#> Trials stopped early: 6%
```

The article excludes a dose when the posterior probability that its
response probability exceeds the target is below 0.10, which are the
defaults (`p_eli_resp = target_resp` and `cutoff_eli_resp = 0.90`). As
the target response probability is the one the design aims at, not the
lowest acceptable one, this rule excludes many low doses early in the
trial. In the example the cutoff is 0.99 instead; `p_eli_resp` gives a
lower probability to compare with.

## A seamless two-stage design with backfill

A dose-finding trial treats few patients at each dose, which is seldom
enough to choose between two doses for the later development. The design
of Takeda, Zhu, Yimer and Hirakawa (2026) goes on, in the same trial,
with a second stage that treats more patients at two doses. Stage 1
finds them with the dose escalation and the backfilling of BF-BOIN-ET:
the estimated MTD, and the dose below it with the highest utility. In
stage 2 new patients are randomized to the two doses, and both outcomes
are monitored at a few looks. A dose stops for futility when it has too
few responses or too many DLTs. The trial stops for efficacy when a dose
has enough responses and few enough DLTs and the higher utility of the
two. Otherwise the dose with the higher utility at the last look is the
OBD.

The boundaries of the looks are those of the BOP2-FE design (Xu,
Hashimoto, Yimer and Takeda, 2025).
[`two_stage_boundary()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/two_stage_boundary.md)
takes the probabilities of the four outcomes of a patient, (response and
DLT, response only, DLT only, neither), under a null hypothesis `h0` of
a dose not worth developing and under an alternative `h1`. It searches
the parameters `lambda`, `gamma` and `eta` of the cutoffs of the
posterior probabilities that give the highest power under a limit on the
type I error rate. Both are computed exactly, not by simulation. The
hypotheses of the article have response rates of 0.25 and 0.50 and DLT
rates of 0.40 and 0.20:

``` r

limits <- two_stage_boundary(h0 = c(0.10, 0.15, 0.30, 0.45),
                             h1 = c(0.05, 0.45, 0.15, 0.35),
                             looks = c(24, 30, 36, 42, 48),
                             type1_error = 0.10)
limits
#> Futility and efficacy boundaries of Stage 2
#>   response / DLT rate, null        : 0.25 / 0.4
#>   response / DLT rate, alternative : 0.5 / 0.2
#>   lambda / gamma / eta             : 0.62 / 1 / 2.36
#>   type I error rate / power        : 0.098 / 0.989
#>   expected patients, null / alt.   : 29.6 / 26.5
#> 
#> Number of patients at the dose (columns):
#>                               24 30 36 42 48
#> futility if # of responses <=  5  6  8 10 13
#>   or # of DLTs >=             11 13 15 17 19
#> efficacy if # of responses >= 10 11 12 13 14
#>   and # of DLTs <=             6  9 11 14 18
```

``` r

plot(limits)
```

![](simFastBOIN-boin-et_files/figure-html/stage2-plot-1.png)

A look counts the patients of both stages at a dose. The trials are then
simulated for Scenario 4 of the article, with a unit of time of one
month:

``` r

two <- sim_two_stage_bf_boin_et(target = 0.30, target_resp = 0.25,
                                p_true = c(0.03, 0.06, 0.10, 0.30, 0.45),
                                p_resp = c(0.10, 0.20, 0.40, 0.45, 0.50),
                                boundary = limits, window = 1,
                                accrual_rate = 3, n_trials = 1000, seed = 123)
two
#> Two-stage BF-BOIN-ET operating characteristics
#>   target DLT rate      : 0.3
#>   target response rate : 0.25
#>   trials               : 1000
#>   Stage 1              : 36 patients in cohorts of 3, 12 per dose with backfill
#>   backfill dose        : highest utility
#>   Stage 2              : 2 doses, looks at 24/30/36/42/48 patients
#>   lambda1 / lambda2    : 0.2365 / 0.3585
#>   eta1                 : 0.1968
#> 
#>                                DL1  DL2  DL3  DL4  DL5 Total / No OBD
#> True DLT rate (%)              3.0  6.0 10.0 30.0 45.0               
#> True response rate (%)        10.0 20.0 40.0 45.0 50.0               
#> OBD selected (%)               0.0  2.5 60.4 30.5  2.3            4.3
#> OBD with efficacy claimed (%)  0.0  2.1 60.2 30.0  2.1               
#> Patients treated               6.3 11.4 22.3 21.8  7.9           69.7
#> Patients in Stage 1            4.9  6.7 10.3 10.1  4.9           37.0
#> Patients backfilled            1.6  3.0  5.0  2.0  0.2           11.8
#> Patients in Stage 2            1.4  4.6 12.0 11.7  3.0           32.7
#> Patients with DLT              0.2  0.7  2.2  6.3  3.5           12.9
#> Patients with response         0.7  2.3  9.0  9.7  3.9           25.6
#> 
#> Trials without Stage 2                : 0%
#> Trials stopped for futility           : 4.3%
#> Trials stopped for efficacy           : 91.7%
#> Average duration (Stage 1 + Stage 2)  : 28 (16 + 12)
```

Dose 3 is the OBD in 60.4 percent of the trials, which treat 69.7
patients on average, 32.7 of them in stage 2. `backfill = "utility"`,
the default, treats a backfilled patient at the dose with the highest
utility, the Proposed-U design of the article, and `backfill = "equal"`
at one of the doses open for backfilling with equal probability, the
Proposed-E design.

The article was written with the function `get.oc.backboinet_rp2()` of
the ‘bfboinet’ package, which departs from the text of the article in a
few rules, listed in the help of
[`sim_two_stage_bf_boin_et()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_two_stage_bf_boin_et.md).
The function follows the text except for four rules, also listed there,
and `bfboinet_compatible = TRUE` follows the package.

[`two_stage_bf_boin_et_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/two_stage_bf_boin_et_next.md)
returns the next dose and the backfill dose of a running trial in stage
1 and, once the escalation has ended, the two doses of stage 2.

## How the implementation is checked

The scripts in `inst/reproduce/` and `inst/validation/` compare the
package with the articles and with the packages and the code of the
authors, and write the tables of judgments in their `results/` folders,
which are summarized here. A simulated cell passes when it lies within
four standard errors of the difference between the two simulations plus
the rounding of the published value.

- **Takeda et al. (2018).** 68 of the 68 entries of the boundaries and
  of the decisions of Table 2 agree exactly. Of the 156 cells of Table
  3, 152 pass and 4 fail. Table 3 prints a response rate of 0.55 at the
  lowest dose of scenario 11, where Figure 2 of the article shows 0.05;
  the published results agree with 0.05, which the judged cells use, and
  with 0.55, 10 of the 13 cells of the scenario would fail.
- **Takeda et al. (2020).** Table 2 prints the same rate of 0.55 and
  Figure 2 the same 0.05, which the judged cells use as well; with 0.55,
  17 of the 27 cells of scenario 11 would fail. Of the 324 cells of
  Table 2, 312 pass. The BOIN-ET rows fail in 3 cells, which also fail
  for Table 3 of the 2018 article. Of the 9 cells of TITE-BOIN-ET that
  fail, 6 are early terminations, durations and allocations in scenarios
  8, 9, 10 and 12, which agree better with an exclusion of doses that
  uses only the patients whose outcomes are known; the article does not
  say which patients this rule uses, and the package keeps the rule of
  ‘boinet’. The remaining 3 are not explained. The durations are
  compared after adding the mean interval between arrivals before the
  first patient.
- **Takeda et al. (2025).** 336 of the 336 cells of Tables 1 and 2 pass,
  with and without the suspension rule. Tables 3 and S8 are averages
  over random scenarios, and only 9 of their 108 cells pass; see
  [`vignette("simFastBOIN-random-scenarios")`](https://gosukehommaex.github.io/simFastBOIN/dev/articles/simFastBOIN-random-scenarios.md).
- **‘boinet’.** The operating characteristics of
  [`sim_boin_et()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_boin_et.md)
  and
  [`sim_tite_boin_et()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_boin_et.md)
  with `boinet_compatible = TRUE` are compared with those of
  [`boinet::boinet()`](https://rdrr.io/pkg/boinet/man/boinet.html) and
  [`boinet::tite.boinet()`](https://rdrr.io/pkg/boinet/man/tite.boinet.html):
  312 of 312 cells pass for BOIN-ET and 196 of 196 for TITE-BOIN-ET. The
  packages draw their random numbers differently, so they agree in
  distribution, not trial by trial. The tests also compare the
  boundaries with
  [`boinet::gridoptim()`](https://rdrr.io/pkg/boinet/man/gridoptim.html)
  and the OBD of simulated trials with
  [`boinet::obd.select()`](https://rdrr.io/pkg/boinet/man/obd.select.html):
  the same dose is selected in every trial, except that doses whose
  utilities are equal as fractions tie here, where rounding error
  decides between them in ‘boinet’.
- **‘bfboinet’.** 85 of the 85 cells comparing
  [`sim_bf_boin_et()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_bf_boin_et.md)
  with
  [`bfboinet::get.oc.backboinet()`](https://rdrr.io/pkg/bfboinet/man/get.oc.backboinet.html)
  pass.
- **Kojima and Takeda (2026).** With the rules of ‘bfboinet’ for the
  backfill doses, 720 of the 720 cells of Tables S3 to S6 for the three
  algorithms pass: the selection, the numbers of patients, their shares
  at the OBD and above the maximum tolerated dose, and the durations in
  six scenarios and four settings. With the rule of the text of the
  article, the default, 131 of the 720 cells differ by more than the
  tolerance. The worked example of the supporting information is part of
  the tests.
- **Kakizume et al. (2024).** With `etc1_start = "below"` and
  `rule4 = "authors_code"` for BOIN-ETC1, 1168 of the 1176 values of the
  allocation (the mean numbers of patients at every combination of
  Supplementary Tables S4 and S5, and %nODC and \#N of Table 3 and
  Supplementary Tables S1 and S6 to S9) pass, and the 8 others are
  misprints that disagree with the other tables of the article. The 996
  values of the selection (%ODC and Supplementary Tables S2 and S3) are
  listed for information, because the code of the authors estimates the
  DLT rates with
  [`Iso::biviso()`](https://rdrr.io/pkg/Iso/man/biviso.html), whose
  convergence errors decide between the combinations that tie for the
  MTD combination of a level of drug A in the exact isotonic regression
  of the package; 982 of them lie within the tolerance.
- **The code of the authors.** `inst/validation/compare-with-BOINETC.R`
  runs the R code of the authors. With the random numbers of R after
  `set.seed(1234)` it gives 1657 of the 1692 published values of the
  allocation and the selection of Scenarios 1 to 5 and 7 to 9 to the
  printed digits, and the 35 others are misprints. On the same trials,
  [`boin_etc_select_obd()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_etc_select_obd.md)
  selects other combinations than the code in 4.6 percent of the trials
  on average, because combinations tie for the MTD combination of a
  level of drug A in the exact isotonic regression or because the code
  selects an untreated or excluded combination; no trial differs for
  another reason.
- **Takeda et al. (2022).** 12 of the 12 boundaries printed in the
  article for gBOIN-ET and BOIN-ET are reproduced to the printed digits.
  The cells of Table 1 are simulated with the probabilities that the SAS
  program of the authors draws, the printed boundaries, the linear
  fractional polynomial, `min_obd_sample = 6`, independent outcomes and
  `boinet_compatible = TRUE`, the rules closest to that program: 119 of
  the 130 cells pass, 4 are explained by rules of the program that the
  package does not have, which a transcription of the program in Python
  reproduces, and 7 fail, 6 of them numbers of patients, for a reason
  that was not found.
- **Takeda et al. (2023).** 3 of the 3 boundaries printed in the article
  are reproduced. The R program of its supporting information, written
  again in C++ with the random numbers of R, reproduces the summaries
  that the supporting information holds for the program exactly. It
  differs from the article and from ‘boinet’ in the two points described
  above. With the rules of ‘boinet’, the printed boundaries, independent
  outcomes and the efficacy cutoff of the article, 273 of the 570 cells
  of Table 1 and of Tables S2 to S6 pass and the 297 others are
  explained by these two points: against the program without them, 570
  of the 570 cells pass.
- **‘boinet’ for gBOIN-ET and TITE-gBOIN-ET.** With
  `boinet_compatible = TRUE`, 156 of the 156 values comparing
  [`sim_gboin_et()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_gboin_et.md)
  with
  [`boinet::gboinet()`](https://rdrr.io/pkg/boinet/man/gboinet.html) and
  168 of the 168 comparing
  [`sim_tite_gboin_et()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/sim_tite_gboin_et.md)
  with
  [`boinet::tite.gboinet()`](https://rdrr.io/pkg/boinet/man/tite.gboinet.html)
  pass, in 6 and 6 scenarios of the two articles, under the four
  selection rules.
- **Zhao, Liu and Takeda (2023).** The 210 decisions of Table 2 for
  BOIN-ET, J-iBOIN-ET and M-iBOIN-ET with six patients are all
  reproduced. The published simulations of Table 3 do not agree with the
  exclusion rules of the article, under which about 30 to 80 percent of
  the trials select no dose, against 0 to 3 percent in most of the
  table, so the cells are judged without exclusions: 528 of the 550
  cells pass and 0 fail. The 22 others agree with a rule that ends the
  trial only when the lowest dose is too toxic. The article does not
  describe this rule, which was inferred from the published values.
- **Takeda et al. (2026).** 35 of the 36 boundaries of Tables 1 and S4
  are found by the exact search. The other one differs by one DLT,
  because the program of the authors searches by simulation. With
  `bfboinet_compatible = TRUE` and the published boundaries, 3,192 of
  the 3,192 simulated cells of Tables 2 and 3 and of Tables S2, S3 and
  S5 to S16 pass. The trials with `bfboinet_compatible = TRUE` also
  agree, trial by trial, with
  [`bfboinet::get.oc.backboinet_rp2()`](https://rdrr.io/pkg/bfboinet/man/get.oc.backboinet_rp2.html)
  fed with the same random numbers.
- **Takeda and Kojima (2026).** With `boinmc_compatible = TRUE` and the
  settings of the program of the authors, 1,077 of the 1,088 cells of 38
  supplementary tables pass. The 11 others are explained: 6 by
  combinations with equal isotonic estimates, which the program does not
  recognize as tied, and 5 by the seeds of the program, which end in a
  cycle, so that some published cells rest on few different trials.
- **Separate implementations.** The trials of the ten designs agree
  exactly, trial by trial, with implementations written in Python, from
  the R code of ‘boinet’ and ‘bfboinet’ and, for MAB-BOIN, BOIN-ETC,
  BOIN-MC, gBOIN-ET, TITE-gBOIN-ET, iBOIN-ET and the two-stage design,
  from the rules described above, and fed with the same random numbers;
  so do the selections of BOIN-ETC and BOIN-MC. With two categories
  scored 0 and 1, the trials of gBOIN-ET and TITE-gBOIN-ET are those of
  BOIN-ET and TITE-BOIN-ET, and without prior information the trials of
  iBOIN-ET are those of BOIN-ET.

## References

Takeda, K., Taguri, M. and Morita, S. (2018). BOIN-ET: Bayesian optimal
interval design for dose finding based on both efficacy and toxicity
outcomes. *Pharmaceutical Statistics*, 17(4), 383-395.

Takeda, K., Morita, S. and Taguri, M. (2020). TITE-BOIN-ET:
Time-to-event Bayesian optimal interval design to accelerate
dose-finding based on both efficacy and toxicity outcomes.
*Pharmaceutical Statistics*, 19(3), 335-349.

Takeda, K., Morita, S. and Taguri, M. (2022). gBOIN-ET: The generalized
Bayesian optimal interval design for optimal dose-finding accounting for
ordinal graded efficacy and toxicity in early clinical trials.
*Biometrical Journal*, 64(7), 1178-1191.

Takeda, K., Yamaguchi, Y., Taguri, M. and Morita, S. (2023).
TITE-gBOIN-ET: Time-to-event generalized Bayesian optimal interval
design to accelerate dose-finding accounting for ordinal graded efficacy
and toxicity outcomes. *Biometrical Journal*, 65(7), 2200265.

Takeda, K., Zhu, J. and Hirakawa, A. (2025). BF-BOIN-ET: A backfill
Bayesian optimal interval design using efficacy and toxicity outcomes
for dose optimization. *Pharmaceutical Statistics*, 24(2), e2470.

Kojima, M. and Takeda, K. (2026). Multi-armed bandits backfill Bayesian
optimal interval design. *Journal of Biopharmaceutical Statistics*,
36(6), 1699-1712. <doi:10.1080/10543406.2025.2602463>.

Takeda, K., Zhu, J., Yimer, B. B. and Hirakawa, A. (2026). A seamless
two-stage phase I/II trial design with backfill and joint monitoring for
dose optimization. *Pharmaceutical Statistics*, 25, e70092.

Xu, X., Hashimoto, A., Yimer, B. B. and Takeda, K. (2026). BOP2-FE:
Bayesian optimal phase II design with futility and efficacy stopping
boundaries. *Journal of Biopharmaceutical Statistics*, 36(5), 1100-1117.

Zhao, Y., Liu, R. and Takeda, K. (2023). Incorporating historical
information to improve dose optimization design with toxicity and
efficacy endpoints: iBOIN-ET. *Pharmaceutical Statistics*, 22(3),
440-460.

Yamaguchi, Y., Takeda, K. and Maruo, K. (2025). boinet: An R package for
Bayesian optimal interval design for dose finding based on both efficacy
and toxicity outcomes. *The R Journal*, 17(2), 15-34.

Yamaguchi, Y., Takeda, K., Yoshida, S. and Maruo, K. (2024). Optimal
biological dose selection in dose-finding trials with model-assisted
designs based on efficacy and toxicity: a simulation study. *Journal of
Biopharmaceutical Statistics*, 34(3), 379-393.

Kakizume, T., Takeda, K., Taguri, M. and Morita, S. (2024). BOIN-ETC: A
Bayesian optimal interval design considering efficacy and toxicity to
identify the optimal dose combinations. *Statistical Methods in Medical
Research*, 33(4), 716-727.

Takeda, K. and Kojima, M. (2026). A seamless dose-optimization design
for monotherapy and combination therapy. *Statistical Methods in Medical
Research*, 35(12), 2597-2614. <doi:10.1177/09622802261488216>.

Lin, R. and Yin, G. (2017). STEIN: A simple toxicity and efficacy
interval design for seamless phase I/II clinical trials. *Statistics in
Medicine*, 36(26), 4106-4120.
