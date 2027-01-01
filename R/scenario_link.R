#' Response Probabilities Given the DLT Status for All Scenarios
#'
#' @description
#'   Internal helper of the simulation functions with a DLT and a response per
#'   patient. The probabilities matter with
#'   \code{resp_cor_type = "binary"} only and are zero otherwise.
#'
#' @param p_true,p_resp,resp_cor,resp_cor_type
#'   As in \code{\link{boin_et_simulate}}.
#'
#' @return
#'   List with the matrices \code{q0} and \code{q1}, laid out as the result of
#'   \code{scenario_rows()}.
#'
#' @noRd
scenario_link <- function(p_true, p_resp, resp_cor, resp_cor_type) {
  p_true <- scenario_rows(p_true)
  if (resp_cor_type != "binary") {
    zero <- matrix(0, nrow(p_true), ncol(p_true))
    return(list(q0 = zero, q1 = zero))
  }
  boin_et_resp_link(p_true, scenario_rows(p_resp), resp_cor)
}
