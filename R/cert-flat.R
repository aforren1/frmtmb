#' The flat-direction test of the certificate: whether the Hessian at the
#' reported point, scaled to unit diagonal, has a direction the data do
#' not determine.
#'
#' `hess` is a Hessian the caller already holds (source "supplied").
#' Returns `list(run, ratio, flat, pars, source, seconds)`: `run` FALSE
#' where the fit has no outer parameters or the Hessian cannot be built,
#' `ratio` the smallest eigenvalue over the largest (NA when not run),
#' `flat` TRUE where `ratio` lies in [-1e-6, 1e-6), `pars` the outer
#' parameters that load on the flat direction, `source` "ad",
#' "richardson" or "supplied", and `seconds` the time the test took.
#'
#' This version runs no test; cert_build() reads its fields, and the
#' certificate says "not run".
#'
#' @noRd
cert_flat_check <- function(fit, hess = NULL) {
  list(run = FALSE, ratio = NA_real_, flat = FALSE, pars = character(),
       source = NA_character_, seconds = 0)
}
