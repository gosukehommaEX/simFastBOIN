#' Groups of Scenarios by the Correct Dose
#'
#' @description
#'   Internal helper of \code{\link{sim_random_scenarios}}.
#'
#' @param correct Logical matrix with one row per scenario and one column per
#'   dose.
#' @param target_type \code{"MTD"} or \code{"OBD"}.
#' @param type \code{"single"}, scenarios with the same correct doses form a
#'   group, or \code{"combination"}, those with the same number of them do.
#'
#' @return Factor with one element per scenario.
#'
#' @noRd
random_group <- function(correct, target_type, type) {
  if (type == "combination") {
    key <- rowSums(correct)
    levels <- sort(unique(key))
    label <- paste(levels, "true", ifelse(levels == 1, target_type,
                                          paste0(target_type, "s")))
  } else {
    key <- as.numeric(correct %*% 2^(seq_len(ncol(correct)) - 1L))
    levels <- sort(unique(key))
    label <- vapply(match(levels, key), function(i) {
      at <- which(correct[i, ])
      paste(target_type, "at", if (length(at) == 1L) "dose" else "doses",
            paste(at, collapse = ", "))
    }, character(1))
  }
  label[levels == 0] <- paste("No", target_type)
  order <- c(which(levels > 0), which(levels == 0))
  factor(label[match(key, levels)], levels = label[order])
}
