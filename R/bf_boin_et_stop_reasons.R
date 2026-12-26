#' Reasons for the End of a BF-BOIN-ET Trial
#'
#' @description
#'   Names of the stop codes of the engine of BF-BOIN-ET and MAB-BOIN, in the
#'   order of the codes from 0. Internal.
#'
#' @param mab
#'   Logical scalar. Whether to include the last reason, which only MAB-BOIN
#'   has.
#'
#' @return A character vector of length seven, or six without \code{mab}.
#'
#' @noRd
bf_boin_et_stop_reasons <- function(mab = TRUE) {
  c("no_admissible_dose", "lowest_dose_excluded", "top_dose_excluded",
    "no_lower_admissible_dose", "n_earlystop", "max_cohorts",
    if (mab) "no_higher_admissible_dose")
}
