#' Simulation Function Behind a Design
#'
#' @description
#'   Internal helper of \code{\link{sim_random_scenarios}}. The functions that
#'   can be used are \code{\link{oc_3p3}} and those that simulate a design for
#'   one scenario; the latter are recognized by their argument \code{paired}.
#'
#' @param design A function of the package or its name.
#'
#' @return
#'   List with \code{name}, the name of the function, \code{fun}, the function,
#'   and \code{truth}, the names of its arguments with true values.
#'
#' @noRd
random_design <- function(design) {
  ns <- environment(random_design)
  all_names <- c("oc_3p3", ls(ns, pattern = "^sim_"))
  all_names <- all_names[vapply(all_names, function(nm) {
    arguments <- names(formals(get(nm, envir = ns)))
    nm == "oc_3p3" ||
      ("paired" %in% arguments && !"scenarios" %in% arguments)
  }, logical(1))]
  if (is.function(design)) {
    if (identical(design, get("sim_3p3", envir = ns))) design <- "sim_3p3"
    same <- vapply(all_names, function(nm) {
      identical(design, get(nm, envir = ns))
    }, logical(1))
    if (any(same)) design <- all_names[same][1L]
  }
  if (identical(design, "sim_3p3")) {
    stop("use design = oc_3p3 for the 3+3 design, which is exact",
         call. = FALSE)
  }
  if (!is.character(design) || length(design) != 1L ||
      !design %in% all_names) {
    stop("'design' must be oc_3p3 or a function that simulates a design for ",
         "one scenario, such as sim_boin or sim_boin12, or its name",
         call. = FALSE)
  }
  fun <- get(design, envir = ns)
  list(name = design, fun = fun,
       truth = intersect(c("p_true", "p_resp", "p_grade", "p_resp_grade",
                           "p_outcome", "pk_true"), names(formals(fun))))
}
