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
#' A reading below the threshold in the parameters' own coordinates is
#' not yet the verdict. An identified but ill-conditioned fit reads
#' there too: a covariate 1e5 from zero read 2.29e-12, eight columns
#' whose design is singular below double precision -2.16e-17, while the
#' aliased variances read 4.3e-9, so no threshold at unit diagonal tells
#' them apart. Such a fit is read again where the fit and the
#' standard-error check judge a direction, and an exact alias stays flat
#' in any coordinates. A re-read in the designs' coordinates clears the
#' natural one only at a ratio at or above `cert_flat_design_tol`
#' (1e-3): those coordinates give every design direction unit curvature,
#' so an identified design reads near 1 there (at least 0.077 on the
#' fits measured), and indefinite ones read below 0. A re-read below
#' that bound says nothing about the natural flat direction:
#' - where the standard-error check took the designs' coordinates
#'   (se_reparam_cov()), its eigenvalues there;
#' - otherwise the Hessian along the coordinates of reparam_basis(),
#'   every fixed design of full rank with orthogonal columns, a
#'   nonlinear body's Jacobian, a random slope near its intercept's span
#'   (cert_flat_design()). Where those differences are too asymmetric to
#'   trust (a step of 1e-3 there is too long for a nonlinear body), the
#'   natural Hessian is read in coordinates that the data fix
#'   (cert_flat_affine()): the fixed designs, and of a nonlinear body
#'   only the parameters it is affine in, whose Jacobian columns are
#'   data. A unit step there moves the predictor by about one unit per
#'   row, so a flat reading there is a direction the likelihood does not
#'   read. A body's Jacobian in the other parameters depends on the
#'   estimate, and whitening it reads any ridge that is not exactly
#'   singular as well conditioned (a Michaelis-Menten fit run toward its
#'   linear limit, natural 1.2e-9, read 0.974), so those parameters keep
#'   their own coordinates. On a degree-6 raw polynomial beside
#'   `A * exp(-k * z)` the differences were asymmetric by 7e-3, and the
#'   reading with the polynomial's coefficients whitened clears it;
#' - a direction the standard-error check's tiers 3 and 4 read too, and
#'   kept, is resolved where their own spectrum has no eigenvalue below
#'   the threshold (`cert_flat_design_tol` for tier 4, which reads the
#'   designs' coordinates). That tier 3 removed nothing is not enough: it
#'   removes a direction only at 1e-9 of the largest, and its one-step
#'   differences put an exact alias above that.
#' - a flat direction along which the log-likelihood falls as its
#'   curvature says is determined (cert_flat_curves()).
#' `coords` says which reading stands: "natural", "design", "se" or
#' "steps".
#'
#' One direction has one verdict. A parameter that another verdict of
#' the fit names is explained and held: an edge (a variance at zero, a
#' gp() field at its basis's white limit, a family's edge), a standard
#' error the standard-error check lost (a limit, a flat direction, a
#' bound), a separation, an alias the fit end proved, and the
#' parameters of the certificate's other records (cert_build() keeps them
#' on the fit; `explained` adds to them). A gp() record prints its term's
#' label and holds the sd and length scales of the blocks it judged, by
#' their outer names (its `held`, cert_signal()), since one label can
#' name blocks on several responses, dpars or nlpars. The test reads the
#' Hessian of the parameters that remain. A short stop's verdict is about
#' the point, so the certificate does not pass its parameters here. Where
#' that reading is flat and the standard-error check waited for the first
#' use, the check's analysis runs first and the test reads again without
#' what it names (`se_first` TRUE); the certificate then gives the
#' check's report at the fit.
#'
#' `pars` names the outer parameters whose projection onto the flat
#' eigenvectors (all those below 1e-6 of the largest, in the scaled
#' coordinates, each of unit length) is above `cert_flat_load`; their
#' outer names are its attribute `outer` and the flat directions (natural
#' units, one column each) its attribute `null`, which cert_flat_lose()
#' reads.
#'
#' Returns `list(run, ratio, flat, pars, source, coords, se_first,
#' seconds)`: `run`
#' FALSE when the fit has no outer parameters, no finite Hessian could
#' be had, its asymmetry is above the bound, or every parameter is
#' explained (then `ratio` is NA); `source` "ad", "richardson" or
#' "supplied" (a supplied `hess` is read as it is, in its own
#' coordinates only). The objective's state (TMB's best point, which
#' sdreport() reads, and the inner solve's start) is restored. One
#' thing stays: on a fit without random effects whose AD Hessian the
#' fit never built, RTMB's Hessian tape is built and kept on the
#' objective, as the standard-error check would.
#'
#' @noRd
cert_flat_check <- function(fit, hess = NULL, explained = character(0),
                            unhold = character(0)) {
  t0 <- as.numeric(Sys.time())
  out <- list(run = FALSE, ratio = NA_real_, flat = FALSE,
              pars = character(0),
              source = if (is.null(hess)) NA_character_ else "supplied",
              coords = NA_character_, se_first = FALSE, seconds = 0)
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
  # what another verdict already named is explained; the test reads the
  # rest, with those parameters held
  free <- setdiff(seq_len(np), cert_flat_explained(fit, explained, unhold))
  if (!length(free)) return(done(out))
  rd <- cert_flat_read(H[free, free, drop = FALSE])
  # a supplied Hessian is read as it is; the fit's own is read again
  # where the fit and the standard-error check judge a direction
  own <- is.null(hess)
  if (own && rd$run && rd$flat && fit_se_waits(fit)) {
    # the standard-error check waited for the first use
    # (se_check_at_fit()), so what it names, a variance at its boundary
    # for one, is not yet held, and a reading with that parameter in can
    # be flat, or refuse its re-read, where the rest is identified. It runs
    # first here, on a fit the test would otherwise flag, and cert_build()
    # gives its report at the fit (cert_se_first_report())
    out$se_first <- TRUE
    an0 <- tryCatch(se_fit_analysis(fit, force = TRUE),
                    error = keep_missing(NULL))
    if (!is.null(an0)) {
      free <- setdiff(seq_len(np),
                      cert_flat_explained(fit, explained, unhold))
      if (!length(free)) return(done(out))
      rd <- cert_flat_read(H[free, free, drop = FALSE])
    }
  }
  if (!rd$run) return(done(out))
  out$run <- TRUE
  out$ratio <- rd$ratio
  out$flat <- rd$flat
  out$coords <- "natural"
  N <- NULL
  an <- if (own && is.environment(fit$cache)) fit$cache$se_fit_an
  if (out$flat) {
    N <- matrix(0, np, NCOL(rd$vec))
    N[free, ] <- rd$vec / rd$scale
    tr <- if (identical(an$tier, 4L) && length(an$ev) && length(free) == np) {
      min(an$ev) / max(abs(an$ev))
    }
    if (length(tr) && is.finite(tr) && tr >= cert_flat_design_tol) {
      # the standard-error check took the designs' coordinates, where
      # an ill-conditioned design is well conditioned (se_reparam_cov()):
      # a spectrum there that is positive and above the threshold is
      # the reading that matters
      out$coords <- "design"
      out$ratio <- tr
      out$flat <- FALSE
    }
  }
  if (out$flat && own) {
    # an ill-conditioned design is identified however small its natural
    # reading, and well conditioned in the design's coordinates, so its
    # re-read there is near 1. A ridge that a weak prior curves stays
    # small there (up to 1.05e-4) and an indefinite re-read says nothing
    # about the natural flat direction, so only one at or above
    # cert_flat_design_tol clears; an exact alias stays flat in any
    # coordinates
    dz <- tryCatch(cert_flat_design(fit, free), error = keep_missing(NULL))
    if (!is.null(dz) && all(is.finite(dz$H))) {
      r2 <- cert_flat_read(dz$H, dz$E)
      Mf <- dz$M
      if (!r2$run && isTRUE(r2$asym > cert_flat_asym)) {
        # the differences along the design's coordinates are too
        # asymmetric to read (a nonlinear body's step is too long there);
        # the natural Hessian in the coordinates the data fix needs no
        # step (cert_flat_affine())
        Mf <- tryCatch(cert_flat_affine(fit, dz, free),
                       error = keep_missing(NULL))
        if (!is.null(Mf)) {
          E0 <- abs(H - t(H)) / 2
          r2 <- cert_flat_read(crossprod(Mf, H %*% Mf),
                               crossprod(abs(Mf), E0 %*% abs(Mf)))
        }
      }
      if (r2$run && r2$ratio >= cert_flat_design_tol) {
        out$coords <- "design"
        out$ratio <- r2$ratio
        out$flat <- FALSE
      } else if (r2$run && r2$flat) {
        out$coords <- "design"
        out$ratio <- r2$ratio
        N <- Mf %*% (r2$vec / r2$scale)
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
    # tier 4 reads the designs' coordinates, so it clears as a re-read
    # there does
    tol_se <- if (identical(an$tier, 4L)) cert_flat_design_tol else {
      cert_flat_tol
    }
    if (is.numeric(an$tier) && an$tier >= 3L && length(hit) &&
          !any(on[hit] %in% names(an$lost)) && length(ev) &&
          all(is.finite(ev)) && min(ev) >= tol_se * max(abs(ev))) {
      # the standard-error check's own spectrum (its tiers 3 and 4, from
      # its own Hessian and steps) has no eigenvalue this flat, so its
      # reading resolves the direction. That tier 3 removed nothing is no
      # such reading: it removes a direction only at 1e-9 of the largest,
      # below where one-step differences put an exact alias
      out$flat <- FALSE
      out$coords <- "se"
    } else if (own && cert_flat_curves(fit, N, Hs)) {
      out$flat <- FALSE
      out$coords <- "steps"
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

#' Does the log-likelihood itself fall along every flat direction (the
#' columns of `N`, natural units) as the curvature there says it does?
#'
#' The ratio of eigenvalues compares a direction with the steepest one, so
#' one direction of extreme curvature makes every other look flat. A
#' gen_extreme_value() fit near xi = -1 has one: the upper end of the
#' support stops 9e-7 above the largest observation. Location and scale
#' read 2.3e-7 there with xi held, although their standard errors are
#' 0.04, and along the direction the likelihood falls as a quadratic, by
#' at most twice what the curvature says, to a loss of 1.
#' se_curvature_real() asks this. A ridge fails it: a straight step along
#' the exact aliases and the nonlinear ridges this test names loses at
#' least 1e4 times what the curvature says, or leaves the domain.
#'
#' @noRd
cert_flat_curves <- function(fit, N, H) {
  p <- fit$opt$par
  NCOL(N) > 0L && all(vapply(seq_len(NCOL(N)), function(j) {
    lam <- sum(N[, j] * (H %*% N[, j]))
    isTRUE(lam > 0) &&
      isTRUE(se_curvature_real(fit, p, seq_along(p), N[, j], lam))
  }, NA))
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
#' Another verdict that says its parameters have no standard error
#' (a step-function component of an ordinal mixture) takes the same path
#' with its own reason `why`, which summary() then gives, and unit
#' directions where it gives no `N`.
#'
#' @noRd
cert_flat_lose <- function(fit, outer, N = NULL, H = NULL, why = "flat") {
  if (!length(outer) || !is.environment(fit$cache)) return(invisible(NULL))
  se_explain(fit, outer)
  if (is.null(N)) {
    on <- outer_par_names(fit)
    j <- match(outer, on)
    N <- diag(1, length(on))[, j[!is.na(j)], drop = FALSE]
  }
  new <- setdiff(outer, fit$cache$se_flat_named)
  fit$cache$se_flat_why <- c(fit$cache$se_flat_why,
                             stats::setNames(rep(why, length(new)), new))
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

#' The positions of the outer parameters that another verdict of the fit
#' already names: the standard-error check's lost ones (any reason: a
#' boundary, a limit, flat, separation, a bound), those a fit-end
#' verdict explained (se_explained_pars()), and `named` with the
#' certificate's records that cert_build() kept on the fit
#' (`cache$cert_named`): the parameters of its other records, in any
#' of the spellings a record uses (the outer name, the name summary()
#' prints, brms's name). The outer parameters `unhold` are left out.
#'
#' @noRd
cert_flat_explained <- function(fit, named = character(0),
                                unhold = character(0)) {
  cache <- if (is.environment(fit$cache)) fit$cache else new.env()
  an <- cache$se_fit_an %||% cache$se_analysis
  # the flat verdict's own parameters (cert_flat_lose()) explain nothing
  # to a second reading; another verdict's lost there still does
  own <- cache$se_flat_named %||% character(0)
  own <- own[(cache$se_flat_why[own] %||% rep("flat", length(own))) %in%
               c("flat", NA)]
  nms <- c(named, cache$cert_named, names(an$lost),
           setdiff(c(names(cache$sdr$se_lost),
                     tryCatch(se_explained_pars(fit)$pars,
                              error = keep_missing(character(0)))), own))
  if (!length(nms)) return(integer(0))
  on <- outer_par_names(fit)
  hit <- on %in% nms
  for (alt in list(tryCatch(cert_flat_names(fit), error = keep_missing(NULL)),
                   tryCatch(outer_par_labels(fit), error = keep_missing(NULL)),
                   tryCatch(cert_par_display(fit, on),
                            error = keep_missing(NULL)))) {
    if (length(alt) == length(on)) hit <- hit | alt %in% nms
  }
  # read again with them free (se_lost_undetermined())
  which(hit & !on %in% unhold)
}

#' The outer Hessian over the positions `free` in the coordinates where
#' each fixed design, a nonlinear body's Jacobian and a random slope near
#' its intercept's span are well conditioned (reparam_basis(), the
#' standard-error check's), by the Richardson Jacobian of the gradient
#' along those coordinates: `list(H, M)`, `M` the coordinates' columns
#' (natural units), or NULL where no block covers a free parameter.
#'
#' @noRd
cert_flat_design <- function(fit, free) {
  pn <- names(fit$opt$par)
  np <- length(pn)
  M <- reparam_basis(fit$frame, pn, est = fit$estimates,
                     drop = setdiff(seq_len(np), free),
                     min_kappa = cert_flat_kappa)
  if (is.null(M) || !all(dim(M) == np) ||
        !length(intersect(attr(M, "pos"), free))) {
    return(NULL)
  }
  Mf <- reparam_cols(M, free)
  h <- reparam_hessian(fit$obj, as.numeric(fit$opt$par), Mf, rich_all = TRUE)
  if (is.null(h)) return(NULL)
  list(H = h$H, E = h$E, M = Mf, full = M)
}

#' The columns `free` of a basis like cert_flat_design()'s `dz$full`
#' that keeps only the blocks the data fix: the fixed designs (kinds
#' "design" and "ord") as they are, and of a nonlinear body's block only
#' the parameters the body is affine in (cert_flat_affine_pos()),
#' whitened by their Jacobian columns, which are then data. Every other
#' parameter keeps its own coordinate. NULL where no block is left.
#'
#' @noRd
cert_flat_affine <- function(fit, dz, free) {
  M <- dz$full
  pn <- names(fit$opt$par)
  np <- length(pn)
  Ma <- diag(1, np)
  any_block <- FALSE
  lps <- fit$frame[["linpreds"]]
  for (b in attr(M, "blocks") %||% list()) {
    if (b$kind %in% c("design", "ord")) {
      Ma[b$pos, b$pos] <- M[b$pos, b$pos]
      any_block <- TRUE
      next
    }
    if (!identical(b$kind, "nl")) next
    lp <- if (!is.null(names(lps))) lps[[b$key]] else lps[[as.integer(b$key)]]
    if (is.null(lp)) next
    jb <- reparam_nl_jacobian(fit$frame, lp, pn, fit$estimates)
    if (is.null(jb)) next
    aff <- intersect(cert_flat_affine_pos(fit, lp, pn, jb), b$pos)
    if (length(aff) < 2L) next
    Tb <- design_whitener(jb$J[, match(aff, jb$pos), drop = FALSE],
                          getOption("frmtmb.unit_ls_cells", 5e6),
                          cert_flat_kappa)
    if (is.null(Tb)) next
    Ma[aff, aff] <- Tb
    any_block <- TRUE
  }
  if (!any_block) return(NULL)
  Ma[, free, drop = FALSE]
}

#' The positions (in `pn`) of the parameters a nonlinear body `lp` is
#' affine in: their Jacobian columns `jb$J` (reparam_nl_jacobian(), at
#' the estimates) are the same, to `cert_flat_affine_tol` of their size,
#' at a second point where every one of the body's parameters has moved
#' by 1 percent of its size (or 0.01). `b * x^2` is affine in `b`;
#' `Vm * x / (K + x)` is affine in neither, since `Vm`'s column moves
#' with `K`.
#'
#' @noRd
cert_flat_affine_pos <- function(fit, lp, pn, jb) {
  map <- list(names = pn, comp = pn)
  pf <- structure(list(frame = fit$frame, spec = fit$frame[["spec"]],
                       estimates = fit$estimates), class = "frmtmb_fit")
  v0 <- fit_outer_vector(pf, map)
  v1 <- v0
  sgn <- rep_len(c(1, -1), length(jb$pos))
  v1[jb$pos] <- v0[jb$pos] + sgn * 1e-2 * pmax(1, abs(v0[jb$pos]))
  j1 <- reparam_nl_jacobian(fit$frame, lp, pn,
                            fit_set_outer(pf, v1, map)$estimates)
  if (is.null(j1) || !identical(j1$pos, jb$pos)) return(integer(0))
  same <- vapply(seq_along(jb$pos), function(k) {
    a <- jb$J[, k]
    sz <- max(abs(a))
    is.finite(sz) && sz > 0 &&
      max(abs(j1$J[, k] - a)) <= cert_flat_affine_tol * sz
  }, NA)
  jb$pos[same]
}

#' How far, relative to its largest entry, a Jacobian column may move
#' between two points for cert_flat_affine_pos() to call the body affine
#' in its parameter. The columns are central differences: an affine
#' parameter's column moves by rounding only (below 1e-10 here), a
#' nonlinear one's by about the 1 percent its parameters moved.
#'
#' @noRd
cert_flat_affine_tol <- 1e-6

#' The reading of a finite square matrix `H` (not yet symmetrized):
#' `list(run, ratio, flat, vec, scale, asym)`. `asym` is half the
#' largest `|H - H'|` at unit diagonal (scaled by `|diag|`) over the
#' largest absolute eigenvalue there, NA where a diagonal entry is 0;
#' `vec` the flat eigenvectors in the coordinates at unit diagonal, and
#' `scale` that diagonal's square roots (a direction in `H`'s own
#' coordinates is `vec / scale`).
#'
#' @noRd
cert_flat_read <- function(H, E = abs(H - t(H)) / 2) {
  out <- list(run = FALSE, ratio = NA_real_, flat = FALSE, vec = NULL,
              scale = NULL, asym = NA_real_)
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
    out$asym <- max(E * outer(s, s)) / big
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
    out$vec <- e$vectors[, rel < cert_flat_tol, drop = FALSE]
    out$scale <- sqrt(d)
  }
  out
}

#' The flat test's threshold on the smallest scaled eigenvalue over the
#' largest (see cert_flat_check()).
#'
#' @noRd
cert_flat_tol <- 1e-6

#' The ratio at or above which a re-read in the designs' coordinates
#' clears a flat natural reading (see cert_flat_check()). The identified
#' fits that a design re-read cleared read at least 0.0772 there. It is
#' not a bound on ridges in general: a ridge is kept flat because its
#' nonlinear parameters keep their own coordinates (cert_flat_affine()),
#' not because it reads below this. The one ridge family measured with
#' its whole Jacobian whitened (a weak prior on `exp(a)^k`, 89 fits) read
#' -3.1e-5 to 1.05e-4; a Michaelis-Menten ridge read 0.974.
#'
#' @noRd
cert_flat_design_tol <- 1e-3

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
#' (1 / sqrt(2)). The largest unnamed projection measured was 0.0744, a
#' group sd's log that moves with a nonlinear ridge three coefficients
#' share; so this cut sits 1.34 above it and 7 below the smallest named
#' one. A parameter below the cut still loads on the direction, so it
#' takes the inverse without the direction (sdr_flat_lost()), not its
#' variance.
#'
#' @noRd
cert_flat_load <- 0.1

#' The condition number from which a design gets its own coordinates for
#' the flat test's second reading (design_whitener()'s `min_kappa`):
#' every design of full rank. A degree-3 raw polynomial whose design has
#' a condition number near 3e6 at unit diagonal (its Hessian's) reads
#' 2.9e-7 in the coefficients' coordinates, under the threshold, although
#' lm() gives every coefficient a standard error.
#'
#' @noRd
cert_flat_kappa <- 1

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
