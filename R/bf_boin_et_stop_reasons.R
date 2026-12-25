#' Reasons for the End of a BF-BOIN-ET Trial
#'
#' @description
#'   Names of the stop codes of the engine of BF-BOIN-ET and MAB-BOIN, in the
#'   order of the codes from 0. Internal.
#'
#' @return A character vector of length six.
#'
#' @noRd
bf_boin_et_stop_reasons <- function() {
  c("no_admissible_dose", "lowest_dose_excluded", "top_dose_excluded",
    "no_lower_admissible_dose", "n_earlystop", "max_cohorts")
}
