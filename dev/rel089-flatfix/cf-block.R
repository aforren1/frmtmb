  if (out$flat && own) {
    # an ill-conditioned design is identified however small its natural
    # reading; an exact alias stays flat in any coordinates
    dz <- tryCatch(cert_flat_design(fit, free), error = keep_missing(NULL))
    if (!is.null(dz) && all(is.finite(dz$H))) {
      r2 <- cert_flat_read(dz$H, dz$E)
      if (r2$run) {
        out$coords <- "design"
        out$ratio <- r2$ratio
        out$flat <- r2$flat
        N <- if (r2$flat) dz$M %*% (r2$vec / r2$scale)
      }
    }
  }
  if (out$flat) {
    # loadings at unit diagonal, so that a parameter is named for its
    # share of the direction and not for its units
    Hs <- (H + t(H)) / 2
    D <- sqrt(abs(diag(Hs)))
    Q <- qr.Q(qr(N * D))
    load <- sqrt(rowSums(Q^2))
    hit <- which(load > cert_flat_load)
    on <- outer_par_names(fit)
    ev <- an$ev
    if (is.numeric(an$tier) && an$tier >= 3L && length(hit) &&
          !any(on[hit] %in% names(an$lost)) && length(ev) &&
          all(is.finite(ev)) && min(ev) >= cert_flat_tol * max(abs(ev))) {
      # the standard-error check's own spectrum (its tiers 3 and 4, from
      # its own Hessian and steps) has no eigenvalue this flat, so its
      # reading resolves the direction. That tier 3 removed nothing is no
      # such reading: it removes a direction only at 1e-9 of the largest,
      # below where one-step differences put an exact alias
      out$flat <- FALSE
      out$coords <- "se"
    } else {
      # the directions in natural units, so that the standard errors and
      # the predictions that move along them can drop them, and the
      # Hessian they were read from, whose inverse without them the other
      # parameters take (sdr_flat_lost())
      out$pars <- structure(cert_flat_names(fit)[hit], outer = on[hit],
                            null = Q / pmax(D, .Machine$double.xmin),
                            hess = Hs)
    }
  }
  done(out)
}

#' The flat verdict's parameters (outer names) lose their standard
#' errors, as the verdict says: NaN in what vcov() and summary() show,
#' reason "flat", and the flat directions `N` join those a prediction
#' must not move along (sdr_flat_lost()), on an sdreport the fit already
#' took and on every later one (sdr_rescue()). The other parameters take
#' the inverse of `H`, the Hessian the verdict read, with the flat
#' directions removed, as the standard-error check's tier 3 treats a
#' direction it removes: a parameter that loads on the direction below
#' `cert_flat_load` is not named, and the full inverse would give it the
#' flat direction's variance. They are explained, so a standard-error
#' report that waited for the first use (se_deferred_report()) does not
#' warn about them again.
#'
#' @noRd
cert_flat_lose <- function(fit, outer, N = NULL, H = NULL) {
  if (!length(outer) || !is.environment(fit$cache)) return(invisible(NULL))
  se_explain(fit, outer)
  fit$cache$se_flat_named <- unique(c(fit$cache$se_flat_named, outer))
  fit$cache$se_flat_null <- cbind(fit$cache$se_flat_null, N)
  if (is.matrix(H)) fit$cache$se_flat_hess <- H
  if (!is.null(fit$cache$sdr)) {
    fit$cache$sdr <- sdr_flat_lost(fit, fit$cache$sdr, outer,
                                   fit$cache$se_flat_null,
                                   fit$cache$se_flat_hess)
  }
  invisible(NULL)
}
