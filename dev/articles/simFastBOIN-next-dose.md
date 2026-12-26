# The next dose of a trial: decision tables and functions

The simulation functions of the package tell how a design performs. This
vignette is about the trial itself: which dose the next cohort receives,
given the patients so far. Every design has a table of its decisions, a
function that takes the data of the trial and returns the next dose with
the reason, or both.

## A table or a function

A decision table can be printed in a protocol. It exists where the
decision depends on a few numbers at the current dose, such as the
numbers of patients and of dose-limiting toxicities (DLTs). Some designs
need more than that. A drug-combination design compares neighboring
combinations, a design with backfilling needs to know when every patient
entered, and BOIN12 with late outcomes weighs the follow-up of every
pending patient. For them the package has functions whose names end in
`_next()`.

| Design | Table or boundaries | Function for the next dose |
|----|----|----|
| BOIN | [`boin_decision_table()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_decision_table.md), [`boin_boundary()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_boundary.md) |  |
| iBOIN | [`iboin_boundary()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/iboin_boundary.md) |  |
| gBOIN | [`gboin_boundary()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/gboin_boundary.md) |  |
| PoP | [`pop_decision_table()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/pop_decision_table.md), [`pop_boundary()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/pop_boundary.md) |  |
| TITE-BOIN | [`tite_boin_decision_table()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin_decision_table.md) |  |
| BF-BOIN |  | [`bf_boin_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/bf_boin_next.md) |
| BE-BOIN |  | [`be_boin_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/be_boin_next.md) |
| BARD |  | [`bf_boin_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/bf_boin_next.md) in the first stage, [`bard_randomize()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/bard_randomize.md) in the second |
| BOIN drug combination, BOIN-CS, BOIN-CE |  | [`comb_boin_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/comb_boin_next.md) |
| Waterfall |  | [`waterfall_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/waterfall_next.md) |
| BOIN-ET | [`boin_et_decision_table()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_et_decision_table.md), [`boin_et_boundary()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_et_boundary.md) |  |
| iBOIN-ET | [`iboin_et_boundary()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/iboin_et_boundary.md) |  |
| gBOIN-ET | [`gboin_et_decision_table()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/gboin_et_decision_table.md) | [`gboin_et_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/gboin_et_next.md) |
| TITE-BOIN-ET | [`tite_boin_et_decision_table()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin_et_decision_table.md) | [`tite_boin_et_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin_et_next.md) |
| TITE-gBOIN-ET | [`tite_boin_et_decision_table()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin_et_decision_table.md) with the scores | [`tite_gboin_et_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_gboin_et_next.md) |
| BF-BOIN-ET |  | [`bf_boin_et_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/bf_boin_et_next.md) |
| MAB-BOIN |  | [`mab_boin_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/mab_boin_next.md) |
| Two-stage BF-BOIN-ET | [`two_stage_boundary()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/two_stage_boundary.md) for the second stage | [`two_stage_bf_boin_et_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/two_stage_bf_boin_et_next.md) in the first stage, also for the doses of the second |
| BOIN12 | [`boin12_decision_table()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin12_decision_table.md) |  |
| TITE-BOIN12 |  | [`tite_boin12_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin12_next.md) |
| PKBOIN-12 |  | [`pkboin12_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/pkboin12_next.md) |
| TITE-PKBOIN-12 |  | [`tite_pkboin12_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_pkboin12_next.md) |
| U-BOIN | [`uboin_utility_table()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/uboin_utility_table.md) |  |
| Comb-BOIN12 |  | [`comb_boin12_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/comb_boin12_next.md) |
| TITE-Comb-BOIN12 |  | [`tite_comb_boin12_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_comb_boin12_next.md) |
| BOIN-ETC |  | [`boin_etc_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_etc_next.md) |
| BOIN-MC |  | [`boin_mc_next_subtrial()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_mc_next_subtrial.md) for the next subtrial, [`bf_boin_et_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/bf_boin_et_next.md) along the combinations of a subtrial |
| 3+3 | [`decision_table_3p3()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/decision_table_3p3.md) |  |

All of them can be printed, and all but
[`boin_boundary()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/boin_boundary.md),
[`pop_boundary()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/pop_boundary.md)
and
[`bard_randomize()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/bard_randomize.md)
have a [`plot()`](https://rdrr.io/r/graphics/plot.default.html) method.
The functions take the arguments of the simulation function of the
design, apply the same rules and were compared with the simulated trials
decision by decision (see the last section). Two of them know the
planned size of the trial,
[`waterfall_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/waterfall_next.md)
from `n_cohort` and
[`two_stage_bf_boin_et_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/two_stage_bf_boin_et_next.md)
from `n_escalation`. The others do not, so the trial ends after the last
cohort whatever the function returns; the selection of the dose is then
left to the `*_select_*()` functions.

## A table with total scores

The gBOIN-ET design decides from the total toxicity and efficacy scores
of the patients at the current dose.
[`gboin_et_decision_table()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/gboin_et_decision_table.md)
gives the limits of the total scores for every number of patients.

``` r

get_table <- gboin_et_decision_table(
  target = 0.47 / 1.5, target_resp = 0.95 / 1.5,
  score = c(0, 0.5, 1, 1.5), score_resp = c(0, 1, 1.5), max_n = 18
)
print(get_table, cohort_size = 3)
#> gBOIN-ET decision table
#>   toxicity scores : 0.0, 0.5, 1.0, 1.5
#>   efficacy scores : 0.0, 1.0, 1.5
#>   lambda1 = 0.1413, lambda2 = 0.3733, eta1 = 0.5 (normalized mean scores)
#> 
#> Number of patients treated at the current dose (columns):
#>                                   3   6   9   12   15   18
#> Low toxicity if total score <=  0.5 1.0 1.5  2.5  3.0  3.5
#> High toxicity if total score >= 2.0 3.5 5.5  7.0  8.5 10.5
#> Excluded for toxicity if >=     3.5 6.0 8.0 10.0 11.5 13.5
#> High efficacy if total score >= 2.5 5.0 7.0  9.5 11.5 14.0
#> Excluded for efficacy if <=      NA  NA 0.0  1.0  2.0  3.0
#> 
#> High toxicity: de-escalate. Toxicity not high, efficacy high: stay.
#> Toxicity low, efficacy not high: escalate. Otherwise: the next higher
#> dose if it has not been tried, or else the dose with the highest efficacy
#> among the current dose and its neighbors.
```

``` r

plot(get_table, cohort_size = 3)
```

![](simFastBOIN-next-dose_files/figure-html/get-table-1.png)

## A table for pending patients

In TITE-BOIN-ET the denominators of the DLT and response rates are
effective numbers of patients: a patient still under assessment counts
by the fraction of the window followed so far. The decision for a number
of DLTs then changes at a certain effective sample size (ESS), which
[`tite_boin_et_decision_table()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin_et_decision_table.md)
tabulates.

``` r

tet_table <- tite_boin_et_decision_table(target = 0.30, target_resp = 0.60,
                                         max_n = 9)
tet_table
#> TITE-BOIN-ET decision table, up to 9 patients at a dose
#>   lambda1 = 0.14, lambda2 = 0.35, eta1 = 0.48
#> 
#> Toxicity
#>  DLTs Low toxicity High toxicity Excluded
#>     0       always             -        -
#>     1  ESS >= 7.15   ESS <= 2.85        -
#>     2            -   ESS <= 5.71   n <= 2
#>     3            -   ESS <= 8.57   n <= 4
#>     4            -        always   n <= 6
#>     5            -        always   n <= 9
#> 
#> Efficacy
#>  Responses High efficacy Excluded
#>          0             -        -
#>          1    ESS < 2.08        -
#>          2    ESS < 4.16        -
#>          3    ESS < 6.25        -
#>          4    ESS < 8.33        -
#>          5        always        -
#> 
#> High toxicity: de-escalate. Toxicity not high, efficacy high: stay.
#> Toxicity low, efficacy not high: escalate. Otherwise: the next higher
#> dose if it has not been tried, or else the dose with the highest efficacy
#> among the current dose and its neighbors.
#> ESS = patients with a completed assessment plus the follow-up of the pending
#> patients divided by the window; n = patients treated
```

``` r

plot(tet_table)
```

![](simFastBOIN-next-dose_files/figure-html/tet-table-1.png)

The efficacy has a window of its own, so that the two effective sample
sizes of a dose differ. With the scores of the categories in `score` and
`score_resp` the table is that of TITE-gBOIN-ET.

## Entry and event times

The functions of the designs with time take a data frame with one row
per patient: the dose, the number of the cohort (`NA` for a backfilled
patient), the time of entry and the times of the DLT and of the
response, `NA` when none has been observed.
[`tite_boin_et_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin_et_next.md)
computes the effective sample sizes from it.

``` r

patients <- data.frame(
  dose      = c(1, 1, 1, 2, 2, 2),
  cohort    = c(1, 1, 1, 2, 2, 2),
  enter     = c(0, 10, 20, 70, 80, 90),
  tox_time  = c(NA, NA, NA, NA, 85, NA),
  resp_time = c(NA, 30, NA, 95, 100, NA)
)
tet <- tite_boin_et_next(target = 0.30, target_resp = 0.60,
                         patients = patients, time = 105, n_doses = 5,
                         window = 30, resp_window = 45)
tet
#> TITE-BOIN-ET design: dose for the next cohort
#>   target DLT rate      : 0.3
#>   target response rate : 0.6
#>   DLT rate             : low at most 0.140, high at least 0.350
#>   response rate        : above 0.480 for a stay
#>   time                 : 105
#> 
#> Decision: de-escalate to dose 1
#>   The DLT rate at dose 2 is 0.400, at least lambda2 = 0.350, and the response
#>   rate is 0.857, above eta1 = 0.480: the rule calls for a de-escalation.
#> 
#>  Dose Patients Pending DLTs Resp. DLT rate Resp. rate      Status
#>     1        3       0    0     1    0.000      0.333        next
#>     2        3       1    1     2    0.400      0.857     current
#>     3        0       0    0     0        -          - not treated
#>     4        0       0    0     0        -          - not treated
#>     5        0       0    0     0        -          - not treated
```

On day 105 the last patient has been followed for 15 of 30 days, which
gives 2.5 effective patients for the DLT and one DLT. The rate of 0.40
is above the de-escalation boundary, as the row for one DLT of the table
says.

The result is a list. `next_dose` holds the dose, `decision` the kind of
decision, `reason` the sentence that is printed and `doses` the data and
the estimates of every dose.

## Backfilling

While the last cohort is under assessment, a design with backfilling
waits with the escalation and treats the patients who arrive at lower
doses. The functions then return the dose for a patient who arrives at
`time`. The supporting information of Kojima and Takeda (2026) follows
one trial of their MAB-BOIN design with six doses, windows of 30 and 45
days for the DLT and the response and one patient every ten days. These
are its patients before day 251.

``` r

trial <- data.frame(
  dose   = c(1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 3, 3, 3, 2, 2, 3, 3, 3),
  cohort = c(1, 1, 1, NA, NA, 2, 2, 2, NA, NA, 3, 3, 3, NA, NA, 4, 4, 4),
  enter  = c(1, 11, 31, 41, 51, 61, 81, 91, 101, 116, 131, 141, 151, 171,
             176, 201, 221, 241)
)
dlt <- trial$enter == 151
resp <- trial$enter %in% c(41, 81, 101, 131, 171, 201, 221)
trial$tox_time <- ifelse(dlt, trial$enter, NA)
trial$resp_time <- ifelse(resp, trial$enter, NA)

mab <- mab_boin_next(target = 0.30, target_resp = 0.25, patients = trial,
                     time = 251, n_doses = 6, window = 30, resp_window = 45,
                     algorithm = "ucb")
mab
#> MAB-BOIN design: dose for the next cohort
#>   target DLT rate : 0.3
#>   DLT rate        : escalate at most 0.236, de-escalate above 0.359
#>   algorithm       : ucb
#>   time            : 251
#> 
#> Decision: wait before treating the next cohort
#>   1 of the 3 patients of the last cohort at dose 3 is still under assessment
#>   for DLTs.
#> 
#> Backfill: a patient who arrives now is treated at dose 3
#>   The DLT rate at dose 3 is 0.188, at most lambda1 = 0.236, so the safe range
#>   is doses 1, 2 and 3. Of the candidates, doses 1, 2 and 3, dose 3 has the
#>   highest upper confidence bound.
#> 
#>  Dose Patients Pending DLTs Resp. DLT rate Resp. rate Value            Status
#>     1        5       0    0     1    0.000      0.200 0.819           treated
#>     2        7       0    0     3    0.000      0.429 0.895           treated
#>     3        6       1    1     3    0.188      0.574 1.076 current, backfill
#>     4        0       0    0     0        -          -     -       not treated
#>     5        0       0    0     0        -          -     -       not treated
#>     6        0       0    0     0        -          -     -       not treated
```

The values of the three doses, 0.819, 0.895, 1.076, are those printed in
the supporting information, where the patient is backfilled at dose 3 as
well.

``` r

plot(mab)
```

![](simFastBOIN-next-dose_files/figure-html/mab-next-1.png)

Once the last window has ended the same call gives the dose of the next
cohort.

``` r

later <- mab_boin_next(target = 0.30, target_resp = 0.25, patients = trial,
                       time = 275, n_doses = 6, window = 30, resp_window = 45,
                       algorithm = "ucb")
later$next_dose
#> [1] 4
later$reason
#> [1] "The DLT rate at dose 3 is 0.167, at most lambda1 = 0.236: the rule calls for an escalation."
```

## Two drugs

The designs for two drugs take matrices of counts, with the levels of
drug A in the rows, and the combination of the last cohort. In the
waterfall design the function also tells when a subtrial ends and where
the next one starts.

``` r

n_pts <- rbind(c(3, 0, 0, 0),
               c(3, 0, 0, 0),
               c(12, 6, 0, 0))
n_tox <- rbind(c(0, 0, 0, 0),
               c(0, 0, 0, 0),
               c(3, 3, 0, 0))
wf <- waterfall_next(target = 0.30, n_pts = n_pts, n_tox = n_tox,
                     current = c(3, 2), cohort_size = 3)
wf
#> Waterfall design: dose for the next cohort
#>   target DLT rate : 0.3
#>   DLT rate        : escalate at most 0.236, de-escalate above 0.359
#> 
#> Decision: start the next subtrial at A2B2
#>   The DLT rate at A3B2 is 0.500, above lambda_d = 0.359: the rule calls for a
#>   de-escalation along the current subtrial.
#>   The current subtrial ends with the candidate MTD A3B1.
#> 
#>  Dose Patients DLTs DLT rate  Status
#>  A1B1        3    0    0.000 treated
#>  A2B1        3    0    0.000 treated
#>  A3B1       12    3    0.250 treated
#>  A2B2        0    0        -    next
#>  A3B2        6    3    0.500 current
```

``` r

plot(wf)
```

![](simFastBOIN-next-dose_files/figure-html/wf-next-1.png)

[`vignette("simFastBOIN-combination")`](https://gosukehommaex.github.io/simFastBOIN/dev/articles/simFastBOIN-combination.md)
shows
[`comb_boin_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/comb_boin_next.md),
and
[`vignette("simFastBOIN-boin-et")`](https://gosukehommaex.github.io/simFastBOIN/dev/articles/simFastBOIN-boin-et.md)
the next subtrial of BOIN-MC.

## Ties

Some designs choose at random between doses that tie. The functions then
return all of them in `next_dose`, with `tie = TRUE`, and leave the draw
to the user. The Thompson sampling of
[`mab_boin_next()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/mab_boin_next.md)
is itself a random draw;
[`set.seed()`](https://rdrr.io/r/base/Random.html) beforehand documents
the assignment.

## How the functions are checked

The functions run the C++ code of the simulation engines. To check the
way from the data of a trial to that code, a copy of the engines
recorded the patients of simulated trials, and the functions were asked
for every decision and for the dose of every backfilled patient of these
trials, in several settings per design. One answer differed: a dose had
been eliminated when a patient arrived who was not enrolled, which the
data of the patients do not show. With another target DLT rate the
comparison found many differences, so it does notice wrong decisions.
The tests of the package repeat it for three trials of every design.
[`gboin_et_decision_table()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/gboin_et_decision_table.md)
and
[`tite_boin_et_decision_table()`](https://gosukehommaex.github.io/simFastBOIN/dev/reference/tite_boin_et_decision_table.md)
were compared with the functions in the same way, and the first with a
separate calculation in Python.

## Reference

Kojima, M. and Takeda, K. (2026). Multi-armed bandits backfill Bayesian
optimal interval design. *Journal of Biopharmaceutical Statistics*,
36(6), 1699-1712. <doi:10.1080/10543406.2025.2602463>.
