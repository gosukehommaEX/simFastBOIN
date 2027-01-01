## Submission

This is version 2.4.0 of simFastBOIN, an update of version 2.3.0 currently on
CRAN. It adds ten designs from eight articles:

* the PoP design (Fu, Zhou and Lee, 2025), which decides from a predictive
  Bayes factor;
* BOIN-CS and BOIN-CE (Chen et al., 2026), which run the drug-combination
  design on selected combinations;
* iBOIN-ET (Zhao, Liu and Takeda, 2023), which brings prior information into
  BOIN-ET;
* PKBOIN-12 and TITE-PKBOIN-12 (Sun and Tu, 2025), which add pharmacokinetic
  outcomes to BOIN12 and TITE-BOIN12;
* the seamless two-stage design of Takeda et al. (2026), which compares two
  doses in a second stage after BF-BOIN-ET;
* BOIN-MC (Takeda and Kojima, 2026), which finds the optimal dose of a drug
  alone and then together with a second drug;
* BARD (Zhao et al., 2025), which compares two doses in a second stage after
  BF-BOIN;
* MAB-BOIN (Kojima and Takeda, 2026), which chooses the backfill dose by a
  multi-armed bandit algorithm.

Every design now has a decision table or a function that returns the next dose
of a running trial, with a figure, and a new vignette describes them. Designs
can also be simulated on the same patients, and over many scenarios generated
at random in one call, which another new vignette shows.

No function has been removed. Existing functions keep their results for the
same seed, except for a few corrected rules of the designs with backfilling
and of the BOIN-ET family, which change the results of some of the trials
(NEWS.md, "Corrected rules").

The new engines are compiled code in src/ (bard.cpp, boin_mc.cpp,
next_dose.cpp, pkboin12.cpp, pop.cpp, random_scenarios.cpp and two_stage.cpp,
with their headers),
written in standard C++ with Rcpp as before. There are no new dependencies.
The DESCRIPTION cites the new articles by DOI.

As in the previous versions, the tests check the published tables and
compare the engines trial by trial with fixtures computed by separate
implementations, and the scripts in inst/reproduce and inst/validation set
the simulations beside the published tables and the reference
implementations; their tables of judgments are installed in
inst/reproduce/results and inst/validation/results and summarized in the
vignettes.

## Test environments

* local: Windows 11 x64, R TO-FILL
* win-builder: R-devel (TO-FILL) and R-release (TO-FILL)
* GitHub Actions: macOS-latest (release), windows-latest (release),
  ubuntu-latest (devel, release, oldrel-1)

## R CMD check results

TO-FILL from the logs of win-builder

## Downstream dependencies

There are currently no downstream dependencies for this package.
