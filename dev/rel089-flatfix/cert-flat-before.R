# The flat-direction test of the fit certificate: at the reported point,
# is there a combination of the outer parameters that the data do not
# determine?

#' The flat-direction test at a fit's reported point.
#'
#' The outer Hessian at `fit$opt$par` is scaled to unit diagonal,
#' `D^-1/2 H D^-1/2` with `D = diag(H)`, so a direction is judged by its
#' curvature against the curvature of its own coordinates, never by
#' their units: a coefficient of a column in the millions has a tiny
#' diagonal and is determined. The fit is flat when the smallest
#' eigenvalue of that matrix over its largest lies in `[-1e-6, 1e-6)`.
#'
#' What an exact alias reads. Where the likelihood depends on two
#' parameters only through one combination, the curvature along the
#' level set of that combination is the likelihood's first derivative
#' in the combination times the level set's own curvature: zero at an
#' exact maximum, and at a stop first order in the stop's gradient, of
#' either sign. So the reading is the stop's error, not a curvature.
#' Two aliased variances under REML read 4e-9 (max |gradient| 3e-6);
#' the same model under ML stops looser (max |gradient| 5e-5 to 3.6e-4 on
#' 7 of 20 data sets) and reads 1.3e-6 to 5e-6 in absolute value there,
#' so the test misses it; on those 7 the standard-error check warns that the
#' likelihood is flat along them. Polishing that stop to a gradient of
#' 9e-6 moved the reading from 2.2e-6 to -5.6e-8.
#'
#' Why 1e-6, and why scaled. On 755 well-determined fits (5 ulp draws of
#' each of 151 models) nothing reads in `[-1e-6, 1e-6)`, and 77 of 197
#' fits that stopped short or lost a standard error without any warning
#' do. At 1e-9 it flagged none of the 197. Without the scaling (an
#' absolute curvature below 1e-6) it flagged 40 of the 755: a variance
#' at 0 on a correct fit has a tiny absolute curvature too. What the
#' scaling gives up is a single coordinate whose own curvature is tiny
#' and shared with no other parameter: its scaled diagonal is 1, so one
#' parameter alone is never flat here.
#'
#' The Hessian: without random effects the AD Hessian (the one the
#' standard-error check reads, kept on the objective), with random
#' effects, or where RTMB gives none, the Richardson Jacobian of the AD
#' gradient (cert_flat_jacobian()). `hess` (natural units, at the
#' reported point) is read in its place. The standard-error check's own
#' Hessian with random effects is not this one: its central differences
#' at one step read the REML alias above at 1.2e-7, 27 times the
#' Richardson reading and within a factor of 9 of the threshold.
#'
#' A Jacobian of differences can be noise: on random-slope fits with an
#' sd near 0 or a correlation at its limit, its asymmetry at unit
#' diagonal (half the largest `|S - S'|`, over the largest eigenvalue)
#' reached 2e-3 to 1, and its diagonal moved by a factor of 100 between
#' steps of 1e-3 and 1e-4. Above `cert_flat_asym` the reading is not
#' trusted, and the test does not run (`run = FALSE`).
#'
#' A diagonal entry that is not positive (with the asymmetry within the
#' bound) leaves the scaling undefined: the test says nothing on the
#' whole fit (`ratio = -Inf`, not flat), and the local convergence
#' verdicts read the point. An asym_laplace() location is one: its
#' kinked likelihood has zero AD curvature.
#'
#' `pars` names the outer parameters whose projection onto the flat
#' eigenvectors (all those below 1e-6 of the largest, in the scaled
#' coordinates, each of unit length) is above `cert_flat_load`.
#'
#' Returns `list(run, ratio, flat, pars, source, seconds)`: `run` FALSE
#' when the fit has no outer parameters or no finite Hessian could be
#' had, or its asymmetry is above the bound (then `ratio` is NA); `source` "ad",
#' "richardson" or "supplied". The objective's state (TMB's best point,
#' which sdreport() reads, and the inner solve's start) is restored. One
#' thing stays: on a fit without random effects whose AD Hessian the
#' fit never built, RTMB's Hessian tape is built and kept on the
#' objective, as the standard-error check would.
#'
#' @noRd
cert_flat_check <- function(fit, hess = NULL) {
  t0 <- as.numeric(Sys.time())
  out <- list(run = FALSE, ratio = NA_real_, flat = FALSE,
              pars = character(0),
              source = if (is.null(hess)) NA_character_ else "supplied",
              seconds = 0)
  done <- function(x) {
    x$seconds <- as.numeric(Sys.time()) - t0
    x
  }
  p <- fit$opt$par
  np <- length(p)
  obj <- fit$obj
  if (!np || is.null(obj)) return(done(out))
  H <- if (!is.null(hess)) {
    if (is.matrix(hess) && is.numeric(hess) && all(dim(hess) == np)) hess
  } else {
    h <- cert_flat_hessian(obj, p)
    out$source <- h$source
    h$H
  }
  if (is.null(H) || !all(is.finite(H))) return(done(out))
  rd <- cert_flat_read(H)
  if (!rd$run) return(done(out))
  out$run <- TRUE
  out$ratio <- rd$ratio
  out$flat <- rd$flat
  if (out$flat) {
    out$pars <- cert_flat_names(fit)[rd$load > cert_flat_load]
  }
  done(out)
}

#' The reading of a finite square matrix `H` (not yet symmetrized):
#' `list(run, ratio, flat, load, asym)`. `asym` is half the largest
#' `|H - H'|` at unit diagonal (scaled by `|diag|`) over the largest
#' absolute eigenvalue there, NA where a diagonal entry is 0; `load` the
#' projections onto the flat eigenvectors.
#'
#' @noRd
cert_flat_read <- function(H) {
  out <- list(run = FALSE, ratio = NA_real_, flat = FALSE, load = NULL,
              asym = NA_real_)
  Hs <- (H + t(H)) / 2
  d <- diag(Hs)
  a <- abs(d)
  e <- NULL
  if (all(a > 0)) {
    s <- 1 / sqrt(a)
    S <- Hs * outer(s, s)
    e <- eigen((S + t(S)) / 2, symmetric = TRUE)
    big <- max(abs(e$values))
    if (!is.finite(big) || big <= 0) return(out)
    out$asym <- max(abs(H - t(H)) / 2 * outer(s, s)) / big
    if (out$asym > cert_flat_asym) return(out)
  }
  out$run <- TRUE
  if (!all(d > 0)) {
    out$ratio <- -Inf
    return(out)
  }
  rel <- e$values / max(abs(e$values))
  out$ratio <- min(rel)
  out$flat <- out$ratio >= -cert_flat_tol && out$ratio < cert_flat_tol
  if (out$flat) {
    V <- e$vectors[, rel < cert_flat_tol, drop = FALSE]
    out$load <- sqrt(rowSums(V^2))
  }
  out
}

#' The flat test's threshold on the smallest scaled eigenvalue over the
#' largest (see cert_flat_check()).
#'
#' @noRd
cert_flat_tol <- 1e-6

#' The largest asymmetry at unit diagonal at which the Hessian is read
#' (see cert_flat_check()). Above it the reading is not trusted and not
#' read. On the measured draws the bound falls between 1.5e-4 and 1.8e-3,
#' and only random-slope Jacobians whose readings vary by orders of
#' magnitude over ulp draws lie far above it; some readings above it are
#' real (a ratio stable over ulp draws at an asymmetry of 1.9e-3). Every
#' flagged fit measured had an asymmetry of at most 3.3e-6.
#'
#' @noRd
cert_flat_asym <- 1e-3

#' A parameter is named when its projection onto the flat eigenvectors
#' is above this. On two aliased variances each projects at 0.71
#' (1 / sqrt(2)). Elsewhere a parameter outside the flat direction
#' projected at most 0.075, on a nonlinear ridge where three
#' coefficients share it; so this cut sits 1.34 above the largest
#' unnamed projection measured and 7 below the smallest named one.
#'
#' @noRd
cert_flat_load <- 0.1

#' The outer Hessian at `p` for the flat test, with the objective's state
#' kept: `list(H, source)`, `H` NULL when none is finite. `H` is not
#' symmetrized, so that its asymmetry can be read.
#'
#' @noRd
cert_flat_hessian <- function(obj, p) {
  saved <- obj_state_save(obj)
  on.exit(obj_state_restore(obj, saved), add = TRUE)
  if (!length(obj$env$random) && is.function(obj$he)) {
    Hx <- tryCatch(se_quiet(obj_he_cached(obj, p)), error = keep_missing(NULL))
    if (is.matrix(Hx) && all(dim(Hx) == length(p)) && all(is.finite(Hx))) {
      return(list(H = Hx, source = "ad"))
    }
  }
  gr <- function(q) {
    g <- tryCatch(se_quiet(as.numeric(obj$gr(q))),
                  error = keep_missing(NULL))
    if (length(g) == length(q)) g else rep(NaN, length(q))
  }
  list(H = cert_flat_jacobian(gr, as.numeric(p)), source = "richardson")
}

#' The Richardson Jacobian of `gr` at `x`: central differences at steps
#' `h, h/2, h/4, h/8` (`h = 1e-4 |x|`, `1e-4` where `|x|` is below
#' 1.8e-5), extrapolated three times: numDeriv::jacobian()'s defaults,
#' so from the same objective state its result is that function's.
#' Eight gradients per parameter, so on a Laplace objective its cost
#' grows with the number of outer parameters faster than the fit's.
#' NULL when a gradient is not finite.
#'
#' @noRd
cert_flat_jacobian <- function(gr, x) {
  n <- length(x)
  r <- 4L
  h <- abs(1e-4 * x) + 1e-4 * (abs(x) < sqrt(.Machine$double.eps / 7e-7))
  a <- array(NA_real_, c(n, r, n))
  for (k in seq_len(r)) {
    for (i in seq_len(n)) {
      up <- x
      dn <- x
      up[i] <- x[i] + h[i]
      dn[i] <- x[i] - h[i]
      g1 <- gr(up)
      g2 <- gr(dn)
      if (!all(is.finite(g1)) || !all(is.finite(g2))) return(NULL)
      a[, k, i] <- (g1 - g2) / (2 * h[i])
    }
    h <- h / 2
  }
  for (m in seq_len(r - 1L)) {
    a <- (a[, 2:(r + 1 - m), , drop = FALSE] * (4^m) -
            a[, 1:(r - m), , drop = FALSE]) / (4^m - 1)
  }
  matrix(a, n, n)
}

#' The names `pars` reports: the names summary() prints for a gp()
#' block's sd and length scales (`sdgp(gpx)`, `lscale(gpx)`), brms's name
#' of another covariance parameter where it has one of its own
#' (`sd_g__Intercept`), else the name confint() prints for the outer
#' parameter.
#'
#' @noRd
cert_flat_names <- function(fit) {
  nm <- outer_par_labels(fit)
  ai <- tryCatch(par_alias_index(fit), error = keep_missing(integer(0)))
  for (i in seq_along(nm)) {
    a <- names(ai)[ai == i]
    if (length(a)) nm[i] <- a[1L]
  }
  gp <- tryCatch(cert_flat_gp_names(fit), error = keep_missing(character(0)))
  pos <- as.integer(names(gp))
  ok <- !is.na(pos) & pos >= 1L & pos <= length(nm)
  nm[pos[ok]] <- gp[ok]
  nm
}

#' summary()'s row names of the gp() hyperparameters (its `$gp` block),
#' named by their positions among the outer parameters.
#'
#' @noRd
cert_flat_gp_names <- function(fit) {
  om <- outer_par_map(fit)
  th <- which(om$comp == "theta")
  if (length(th) != length(fit$frame[["par_template"]][["theta"]])) {
    return(character(0))
  }
  blocks <- fit$frame[["re_blocks"]]
  out <- character(0)
  for (e in gp_brms_terms(fit)) {
    for (k in seq_along(e$blocks)) {
      ti <- blocks[[e$blocks[k]]][["theta_idx"]]
      lab <- c(paste0("sdgp(", sub("^sdgp_", "", e$sdgp[k]), ")"),
               paste0("lscale(", sub("^lscale_", "", e$lscale[k, ]), ")"))
      if (length(lab) != length(ti) || any(ti > length(th))) next
      out[as.character(th[ti])] <- lab
    }
  }
  out
}
