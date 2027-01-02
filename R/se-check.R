# Standard errors the outer Hessian cannot give: found at fit time,
# recovered where the Hessian still carries them, and said once.
#
# sdreport() inverts the outer Hessian with solve(), which refuses a
# matrix whose reciprocal condition number is below machine epsilon and
# then fills EVERY standard error with NaN. On `ls ~ mo(income) * age`
# (brms_monotonic's own data code) that happened
# on 72 of 200 data sets, 55 of them with optimizer code 0 and no
# warning: the interaction's simplex sat with a weight at 0, its
# softmax coordinate had run to -20 or beyond, and the likelihood was
# flat along that one coordinate to 1e-20 (frmtmb 0.68.1; a later change
# moved the simplex to a chart that reaches a face at a finite
# coordinate). The rest of the matrix is
# well conditioned. rcond() separated the two outcomes exactly: at most
# 1.54e-16 on every all-NaN fit, at least 2.68e-16 on every finite one.

#' The outer Hessian exactly as `autoscale_sdreport()` builds it, at the
#' point it builds it, with the objective's state left as it was found.
#'
#' `optimHess()` evaluates the objective at points around the optimum,
#' and TMB keeps the best point it has evaluated, which sdreport() then
#' reads; so the state is saved and restored, as nl_flat_message() does.
#'
#' Without random effects it is the AD Hessian (outer_hessian_ad()), and
#' central differences of the gradient (fd_hessian()) only where RTMB
#' cannot give one; with random effects TMB has no Hessian of the
#' Laplace objective, so it is always the differences.
#'
#' Returns `list(H, at, Hq, E, exact)`: `H` in natural units, `at` the
#' outer parameter vector it was taken at, `Hq` the autoscaled Hessian
#' when `par_units` are in play (what `autoscale_sdreport()` inverts),
#' `E` the noise of `H` (the AD Hessian's asymmetry, or fd_hessian()'s),
#' and `exact` `TRUE` for the AD Hessian.
#'
#' `pull` (logical, one per outer parameter) moves those parameters back
#' to the clamp before the Hessian is taken (se_edge_cor()).
#'
#' The last result is kept on the objective (`obj$env`), keyed on the
#' point (after `pull`) and the units: conv_headroom() and
#' grad_headroom() read it at the fit's own point, as the SE check does,
#' and on a Laplace objective with 100 parameters and n = 1e4 each one
#' cost 10 s.
#'
#' @noRd
fit_outer_hessian <- function(fit, pull = NULL) {
  obj <- fit$obj
  u <- fit$par_units
  # a block whose covariance is ill-conditioned in the user's
  # parameterization is differenced along its centered coordinates
  U <- outer_re_basis(fit)
  # a row pulled back leaves the other rows of its block where they are,
  # and a step of 1e-3 on an entry of 15 read its curvature, 4e-4, under
  # an asymmetry of 2.2e-3
  if (is.null(U) && length(attr(pull, "scale"))) {
    far <- se_us_cor_positions(fit)
    u <- rep_len(u %||% 1, length(fit$opt$par))
    u[far] <- u[far] * pmax(1, abs(se_pull_back(fit$opt$par, pull)[far]))
  }
  scaled <- !(is.null(u) || all(u == 1)) || !is.null(U)
  at <- se_pull_back(if (scaled) fit$opt$par else sdr_outer_point(obj),
                     pull)
  env <- obj$env
  key <- list(at = unname(as.numeric(at)), u = u, U = U)
  hit <- if (is.environment(env)) env$.frmtmb_outer_h
  if (!is.null(hit) && identical(hit$key, key)) return(hit$h)
  # such a block's curvature is taken on the centered tape through the
  # exact map (prefit_outer_hessian()): at the pre-fit's optimum on route
  # (b), at the fit's estimates mapped elsewhere
  if (!is.null(U) && !any(pull)) {
    h <- tryCatch(prefit_outer_hessian(fit, U), error = keep_missing(NULL))
    if (!is.null(h)) {
      if (is.environment(env)) env$.frmtmb_outer_h <- list(key = key, h = h)
      return(h)
    }
  }
  saved <- obj_state_save(obj)
  on.exit(obj_state_restore(obj, saved), add = TRUE)
  hx <- if (!length(obj$env$random)) outer_hessian_ad(obj, at)
  pn <- names(fit$opt$par)
  # the same differences, of a gradient that needs no inner solve where the
  # objective is the marginal of an exact gp() (gp_marginal_outer_gr())
  gr <- if (is.null(hx)) gp_marginal_outer_gr(fit, at)
  if (is.null(gr)) gr <- obj$gr
  # the centered coordinates' maps at this point (outer_re_coords())
  rc <- if (!is.null(U)) outer_re_coords(U, at)
  out <- if (!is.null(hx)) {
    # u is a diagonal scaling, so Hq is the exact Hessian in the
    # optimizer's units to one rounding per entry
    list(H = hx$H, at = at,
         Hq = if (!is.null(rc)) crossprod(rc$J, hx$H %*% rc$J) else
           if (scaled) hx$H * outer(u, u),
         U = U, J = rc$J, E = hx$E, exact = TRUE)
  } else if (!is.null(rc)) {
    # in a calendar year's units the correlation's row read as noise
    # beside sds whose curvature is 1e7 times larger; in the centered
    # coordinates every curvature is of one size (autoscale_re_basis())
    q0 <- stats::setNames(numeric(length(at)), names(at))
    gq <- function(q) rc$grad(q, as.numeric(gr(rc$p(q))))
    h <- fd_hessian(q0, gq, eps = outer_fd_steps(fit$frame, pn, u %||% 1))
    # a row the differences do not resolve, as prefit_outer_hessian() has
    # it measured: with both group variances at 0 that route is refused,
    # and a cumulative REML threshold beside x..x^7 read a standard error
    # of 1.2 to 8108 here, where its conditional one is 25462
    ax <- if (!any(pull)) {
      tryCatch(se_axis_measure(fit, h$H, h$E, q0,
                               function(q) obj$fn(rc$p(q)), gq, obj,
                               rep(1, length(at))),
               error = keep_missing(NULL))
    }
    if (!is.null(ax)) h <- ax
    Hn <- crossprod(rc$Ji, h$H %*% rc$Ji)
    Hn <- (Hn + t(Hn)) / 2
    dimnames(Hn) <- list(names(at), names(at))
    list(H = Hn, at = at, Hq = h$H, U = U, J = rc$J, Eq = h$E,
         E = crossprod(abs(rc$Ji), h$E %*% abs(rc$Ji)))
  } else if (!scaled) {
    h <- fd_hessian(at, gr, eps = outer_fd_steps(fit$frame, pn))
    list(H = h$H, at = at, Hq = NULL, E = h$E)
  } else {
    h <- fd_hessian(at / u, function(q) gr(q * u) * u,
                    eps = outer_fd_steps(fit$frame, pn, u))
    list(H = h$H / outer(u, u), at = at, Hq = h$H,
         E = h$E / outer(u, u))
  }
  if (is.environment(env)) env$.frmtmb_outer_h <- list(key = key, h = out)
  out
}

#' The AD Hessian of an objective without random effects at `at`,
#' symmetrized, with `E` its asymmetry (rounding only), or NULL when RTMB
#' cannot build it or it is not finite.
#'
#' sdreport() would otherwise invert optimHess()'s central differences,
#' whose step of 1e-3 is absolute: where that step moves a predictor by
#' much and the gradient is not linear along it, the covariance is wrong
#' and nothing warns. A poisson GLM with x ~ N(500, 100) had SEs 6.2
#' percent off, `a * exp(b * x)` with x on 20 + `[0, 1]` a correlation
#' 0.133 off. The SE check
#' already reads this Hessian as exact (se_fit_analysis()), so the
#' covariance and the check now see the same matrix.
#'
#' @noRd
outer_hessian_ad <- function(obj, at) {
  Hx <- tryCatch(se_quiet(obj_he_cached(obj, at)), error = function(e) NULL)
  np <- length(at)
  if (!is.matrix(Hx) || !all(dim(Hx) == np) || !all(is.finite(Hx))) {
    return(NULL)
  }
  H <- (Hx + t(Hx)) / 2
  dimnames(H) <- list(names(at), names(at))
  list(H = H, E = abs(Hx - t(Hx)) / 2)
}

#' fit_outer_hessian()'s `H` when it is taken at `p`, the fit's own
#' point, else NULL; with `kept_only`, only when it is already kept.
#'
#' @noRd
fit_outer_hessian_at <- function(fit, p, kept_only = FALSE) {
  u <- fit$par_units
  U <- outer_re_basis(fit)
  scaled <- !(is.null(u) || all(u == 1)) || !is.null(U)
  at <- if (scaled) fit$opt$par else sdr_outer_point(fit$obj)
  if (!identical(unname(as.numeric(at)), unname(as.numeric(p)))) {
    return(NULL)
  }
  if (kept_only) {
    hit <- fit$obj$env$.frmtmb_outer_h
    key <- list(at = unname(as.numeric(at)), u = u, U = U)
    if (is.null(hit) || !identical(hit$key, key)) return(NULL)
  }
  h <- tryCatch(fit_outer_hessian(fit), error = function(e) NULL)
  H <- h$H
  if (is.matrix(H) && all(dim(H) == length(p))) H
}

#' The steps fd_hessian() takes along the outer parameters, in the
#' coordinates `par / u`: 1e-3 over the root mean square of the design
#' column a coefficient multiplies (in those coordinates), where that is
#' above one, and 1e-3 otherwise. So a step moves a linear predictor by
#' about 1e-3 in root mean square over the rows; a row far out in a heavy
#' tail moves by more (1.7e-2 for the largest row of a lognormal column of
#' root mean square 50, whose SEs were still within 7e-6 of a Richardson
#' reference).
#'
#' The root mean square is the scale of a shifted column (it is |mean|
#' there), of a dummy and of an interaction. The alternative 1e-3 / max|x|
#' measured 30 times more accurate on heavy tails and equal elsewhere,
#' but it changes the steps of a standardized covariate (max |x| about 3),
#' so a design at unit scale would no longer keep 0.71.0's Hessian bit
#' for bit.
#'
#' The truncation of a central difference grows with the square of how
#' far the step moves the predictor, so the absolute 1e-3 of optimHess()
#' is wrong for a coefficient on a covariate of scale 500: on a poisson
#' GLMM with x ~ N(500, 100) the step moved the predictor by 0.5 per
#' row, the SEs were 0.37 percent off and the correlation 0.10, and the
#' SE check then called the group sd flat; with these steps the error is
#' 2.6e-7. The rule reads
#' the design only, so it decides nothing from a measured number that
#' rounding could move. A column narrower than one unit keeps 1e-3:
#' `par_units` already widen one below 1e-3 (autoscale), and between the
#' two the error is that of a unit column. A nonlinear body, a `mo()`
#' term and every other parameter keep 1e-3.
#'
#' @noRd
outer_fd_steps <- function(frame, pn, u = 1) {
  np <- length(pn)
  # 0 for a parameter no design column multiplies, whatever its unit
  s <- rep(0, np)
  for (lp in frame[["linpreds"]] %||% list()) {
    if (!is.null(lp[["constant"]]) || !is.null(lp[["nl_body"]]) ||
          length(lp[["mo"]] %||% list()) ||
          !isTRUE(lp[["par"]] %in% c("beta", "betad"))) {
      next
    }
    X <- lp[["X"]]
    if (!design_ok(X)) next
    pos <- tryCatch(outer_index_of(lp, pn, frame), error = function(e) NULL)
    if (length(pos) != ncol(X)) next
    rms <- tryCatch(sqrt(as.numeric(Matrix::colSums(X^2)) / nrow(X)),
                    error = function(e) NULL)
    if (length(rms) != length(pos) || !all(is.finite(rms))) next
    s[pos] <- pmax(s[pos], rms)
  }
  # in the coordinates par / u a column's scale is its own times u. An exact
  # gp() steps in the response's unit as well: at y * 1e6 and noise 1e-4 a step
  # of 1e-3 in mu reads rounding, 2 percent in a standard error. Every other
  # frame keeps its Hessian bit for bit.
  ru <- 1
  if (any(vapply(frame[["re_blocks"]] %||% list(), function(bk) {
    identical(bk[["covstruct"]], "gp")
  }, NA)) && !(length(u) == 1L && u == 1)) {
    ru <- tryCatch(predictor_par_units_resp(frame, pn, predictor_units(frame)),
                   error = function(e) 1)
  }
  1e-3 / pmax(1, s * rep_len(u, np) / ru)
}

#' stats::optimHess() with its default controls, written out so that the
#' unsymmetrized differences are kept.
#'
#' The arithmetic is optimHess()'s C code step for step: the same
#' gradient calls in the same order, the base point moved by `+ eps`,
#' `- 2 * eps` and `+ eps` in place, column `i` as
#' `(g(+) - g(-)) / (2 * eps)`, then `0.5 * (H[i, j] + H[j, i])`. So at
#' its default `eps`, `H` is the matrix sdreport() would build, bit for
#' bit (test-se-check.R pins it with identical()). fit_outer_hessian()
#' passes the steps of outer_fd_steps() instead and hands sdreport() the
#' result.
#'
#' `E` is half the asymmetry of the differences before they are
#' symmetrized: the Hessian's own noise, which on a Laplace objective
#' comes from the inner solve. Whether to build it at fit time at all is
#' se_check_at_fit()'s decision, made before the first gradient.
#'
#' A step of 0.001 is right only in coordinates where the objective
#' rises by a small amount over it, and `par` is in whatever coordinates
#' the caller chose (natural units, where `par_units` are in play). The
#' rise along coordinate `i`, `tau = 0.5 * H[i, i] * 0.001^2`, does not
#' depend on the coordinates. Where some columns rose by more than
#' `tau_band`, those columns are taken again with the step that gives a
#' rise of `tau_step`, and the retaken matrix is kept when those columns
#' are finite. With the
#' response units of 0.70.0 on brms_missings' fit_imp2 the steps of
#' `bmi_michl` and `bmi_michl:age` rose by about 0.03 and 0.09 and the
#' Hessian was indefinite, so every standard error was NaN;
#' retaken, the standard errors agree with a Richardson Jacobian of the
#' gradient to 5e-7 whatever the units. A
#' matrix whose every rise is within the band is the old Hessian bit for
#' bit. Up to 0.80.0 the retake was kept only where the first matrix did
#' not factor, because retaking moved the check's verdict on
#' test-se-tier.R's curved ridge; that verdict now
#' rests on the likelihood along the ridge (se_ridge_ritz()), and the
#' retake is what makes the rest of that Hessian readable.
#'
#' `eps` is the step, one per coordinate or one for all. Its default is
#' optimHess()'s; fit_outer_hessian() passes outer_fd_steps(), which is
#' that default wherever no design column is wider than one unit.
#'
#' @noRd
fd_hessian <- function(par, gr, tau_band = 1e-2, tau_step = 1e-4,
                       eps = 0.001) {
  n <- length(par)
  eps <- rep_len(eps, n)
  dpar <- par
  H <- matrix(0, n, n)
  for (i in seq_len(n)) {
    dpar[i] <- dpar[i] + eps[i]
    df1 <- as.numeric(gr(dpar))
    dpar[i] <- dpar[i] - 2 * eps[i]
    df2 <- as.numeric(gr(dpar))
    H[, i] <- (1 * (df1 - df2)) / (2 * eps[i] * 1 * 1)
    dpar[i] <- dpar[i] + eps[i]
  }
  d <- diag(H)
  redo <- which(is.finite(d) & d > 0 & 0.5 * d * eps^2 > tau_band)
  if (length(redo)) {
    H2 <- H
    for (i in redo) {
      h <- sqrt(2 * tau_step / d[i])
      dpar[i] <- par[i] + h
      df1 <- as.numeric(gr(dpar))
      dpar[i] <- par[i] - h
      df2 <- as.numeric(gr(dpar))
      H2[, i] <- (df1 - df2) / (2 * h)
      dpar[i] <- par[i]
    }
    # A retaken matrix is kept whenever it is finite, singular or not. On
    # test-se-tier.R's curved ridge the step of 1e-3 on k (estimated near
    # 0.08) raised the objective by 1.7 and left a noise of 17 in sigma's
    # row of 144, which the empty-row rule then read as flat in 3 of 41
    # draws a few ulps apart; retaken, the noise is 2e-7 of the largest
    # unit-diagonal entry in every draw, and the ridge is judged on the
    # likelihood (se_ridge_ritz()), not on the noise. Up to 0.80.0 the
    # retake was kept only when it factored
    # with its smallest eigenvalue above its noise, which a ridge never
    # does.
    if (all(is.finite(H2[, redo]))) H <- H2
  }
  E <- abs(H - t(H)) / 2
  H <- 0.5 * (H + t(H))
  # optimHess() names both margins after the parameters, and sdreport()
  # names its covariance from the matrix it is handed
  dimnames(H) <- list(names(par), names(par))
  list(H = H, E = E)
}

#' The parts of a TMB objective's environment that evaluating it moves:
#' the best point seen, which sdreport() reads, and the last point,
#' which seeds the next inner solve.
#'
#' @noRd
obj_state_save <- function(obj) {
  env <- obj$env
  keep <- intersect(c("last.par", "last.par.best", "value.best",
                      "last.par.ok", "last.par1", "last.par2"),
                    ls(env, all.names = TRUE))
  mget(keep, envir = env)
}

#' @noRd
obj_state_restore <- function(obj, saved) {
  for (nm in names(saved)) assign(nm, saved[[nm]], envir = obj$env)
  invisible(NULL)
}

#' The outer point sdreport() reads when it is not given one.
#'
#' @noRd
sdr_outer_point <- function(obj) {
  par <- obj$env$last.par.best
  r <- obj$env$random
  if (length(r)) par[-r] else par
}

#' A covariance whose every variance is a positive number, which is when
#' every standard error is finite. A Hessian that is not positive
#' definite can still give one; that case keeps sdreport()'s own
#' verdict (`pdHess`) and is not repaired here.
#'
#' @noRd
cov_usable <- function(V) {
  !inherits(V, "try-error") && is.matrix(V) && all(is.finite(V)) &&
    all(diag(V) > 0)
}

#' The covariance of the outer parameters from their Hessian, and which
#' parameters have no standard error, with the reason for each.
#'
#' Three tiers, each tried only when the one before has failed, so a fit
#' whose plain inverse is usable gets exactly what sdreport() gives:
#'
#' 1. `solve(H)`, sdreport()'s own inverse.
#' 2. The same inverse computed on `H` scaled to unit diagonal. It is
#'    the same matrix, so this can only differ from tier 1 where tier 1
#'    refused. For a fit without random effects `H` is first replaced by
#'    the exact AD Hessian `obj$he()`, because optimHess()'s absolute
#'    step of 1e-3 is wrong for a coefficient of 2e-5 on a covariate
#'    spanning 1e5 (its diagonal came out 1.3e96 against an exact 2.4e14)
#'    and leaves the domain of a parameter estimated at 5.9e-5 (a NaN
#'    row).
#' 3. What tier 2 cannot invert is a property of the likelihood, and
#'    se_tier3() decides which parameters it costs.
#'
#' Tiers 1 and 2 are kept only when se_tier3_could_act() finds nothing
#' tier 3 would remove. Without that, whether a parameter had a standard
#' error depended on the sign of noise: a log sd at exp(-29) on
#' `(1 | Subject/a)` has a finite-difference Hessian row of +7.1e-12 with
#' the reference BLAS and -7.1e-12 with OpenBLAS, so solve() gave it a
#' standard error of 375,150 on one platform and NaN on the other. Over
#' the eight test suites 117 fits accepted such a row with no warning,
#' 5 of 104 of them changing verdict with the BLAS;
#' and a nonlinear ridge with
#' a random effect kept a prediction standard error of 822,571. When
#' tier 3 then removes nothing, the tier 1 inverse is still the one
#' returned, so a healthy fit keeps sdreport()'s covariance bit for bit.
#'
#' `exact` says `H` is the AD Hessian (rounding is its only noise).
#'
#' Returns `list(V, shown, lost, null, tier)`: `V` the covariance kept
#' for propagation, `shown` the one vcov(), summary() and confint() read
#' (lost rows and columns NaN), `lost` the named reasons, `null` a basis
#' of the directions `V` leaves out (natural units, one column each),
#' which a prediction must not move along (jc_nonest()).
#'
#' A finite-difference Hessian's row whose diagonal it cannot resolve is
#' first measured again by the objective (se_axis_remeasure()); where
#' that changes it, the result is never tier 1, whose callers keep
#' sdreport()'s inverse of the Hessian before the change.
#'
#' @noRd
cov_from_hessian <- function(fit, H, E = NULL, exact = FALSE) {
  # a fit reported at a pre-fit's boundary stop: the pre-fit's analysis,
  # which held the boundary in the centered coordinates
  pb <- tryCatch(prefit_cov_boundary(fit, H), error = keep_missing(NULL))
  if (!is.null(pb)) return(pb)
  ax <- if (!exact) se_axis_remeasure(fit, H, E)
  if (is.null(ax)) return(cov_from_hessian0(fit, H, E, exact))
  an <- cov_from_hessian0(fit, ax$H, ax$E, exact)
  if (an$tier < 3L) {
    np <- NROW(H)
    # with its factor, which a centered fit's covariance carries
    # (prefit_cov())
    an <- list(V = an$V, shown = an$shown, lost = an$lost,
               null = matrix(0, np, 0L), flat = NULL, tier = 3L,
               remeasured = TRUE, root = an$root)
  }
  an$remeasured <- TRUE
  # which rows the objective measured, and whether the Hessian with them
  # is positive definite, for diagnose() (sdr_rescue_hessian())
  an$axis_rows <- attr(ax$H, "remeasured")
  # and agrees with the verdicts read off it: a direction tier 3 removed
  # is not one the standard errors read as curved (a ridge measured at
  # -1.6e-9 factored by chol() at rounding)
  an$axis_pd <- !length(an$lost) &&
    !inherits(try(chol(ax$H), silent = TRUE), "try-error")
  an
}

#' @noRd
cov_from_hessian0 <- function(fit, H, E = NULL, exact = FALSE) {
  np <- NROW(H)
  none <- stats::setNames(character(0), character(0))
  if (!np) return(list(V = H, shown = H, lost = none, tier = 1L))
  # a correlation run past the clamp leaves a Hessian of noise, and the
  # rest of it is read where the correlation is held at the clamp
  ec <- se_edge_cor(fit, np)
  if (any(ec)) {
    h <- tryCatch(fit_outer_hessian(fit, pull = ec),
                  error = function(e) NULL)
    if (!is.null(h) && all(dim(h$H) == np)) {
      H <- h$H
      E <- h$E
      # an AD Hessian at the clamp must not be swapped below for the one
      # at the fit's own point
      exact <- isTRUE(h$exact)
    }
  }
  # a fit reported at the pre-fit's optimum: the covariance of the
  # pre-fit's curvature taken through the exact map (prefit_cov()), with
  # an exact gp() field's white limit applied, which se_edge_sd() below
  # would have. Not beside an exact alias of group terms, whose flat split
  # that covariance holds as curvature of its size's noise
  if (!any(ec) &&
        !NCOL(tryCatch(re_alias_outer(fit), error = keep_missing(NULL)))) {
    pc <- tryCatch(prefit_cov(fit, H), error = keep_missing(NULL))
    if (!is.null(pc)) return(prefit_cov_gp_white(fit, pc))
  }
  V <- try(solve(H), silent = TRUE)
  tier1 <- if (cov_usable(V)) {
    list(V = V, shown = V, lost = none, tier = 1L)
  }
  p <- fit$opt$par
  # se_edge_limit()'s answer, NULL where it does not run
  el <- NULL
  held <- se_bound_held(fit, p, H)
  edge <- se_edge_sd(fit, H) | ec
  # a coefficient run to the end of its range, and what it leaves
  # undetermined. Not under importance sampling, which gives no boundary
  # verdict either
  if (is.null(fit$importance)) {
    # a probe that fails leaves the other rules' verdicts
    el <- tryCatch(se_edge_limit(fit, H, held | edge),
                   error = keep_missing(logical(np)))
    edge <- edge | as.vector(el)
  }
  # combinations of coefficients run off together, which tier 3 removes
  # as directions (se_limit_joint_dirs())
  joint <- attr(el, "joint")
  # and the ridge of an approximate field proved at its basis's white
  # limit, whatever the Hessian measured along it (gp_white_dirs())
  if (is.null(fit$importance)) {
    joint <- cbind(joint, tryCatch(gp_white_dirs(fit, np),
                                   error = keep_missing(NULL)))
  }
  # before the tiers: on an ill-conditioned fixed design the natural
  # inverse is inaccurate whichever tier accepts it (se_reparam_cov())
  if (!any(held) && !any(edge) && !NCOL(joint)) {
    rp <- se_reparam_cov(fit, H, p)
    if (!is.null(rp)) return(rp)
  }
  if (!is.null(tier1) && !NCOL(joint) &&
        !se_tier3_could_act(fit, H, E, exact, held, edge)) {
    return(tier1)
  }
  saved <- obj_state_save(fit$obj)
  on.exit(obj_state_restore(fit$obj, saved), add = TRUE)
  # the noise in H, which decides what tier 3 may read off it: an AD
  # Hessian is exact to rounding, a finite-difference one is not
  replaced <- FALSE
  if (!exact && !length(fit$obj$env$random)) {
    Hx <- tryCatch(obj_he_cached(fit$obj, p), error = function(e) NULL)
    if (is.matrix(Hx) && all(dim(Hx) == np) && all(is.finite(Hx))) {
      E <- abs(Hx - t(Hx)) / 2
      H <- (Hx + t(Hx)) / 2
      exact <- TRUE
      replaced <- TRUE
    }
  }
  D <- sqrt(abs(diag(H)))
  # tier 2 only where tier 1 refused; a tier 1 inverse that tier 3 might
  # act on goes straight to tier 3, which is what decides it
  if (is.null(tier1) && all(is.finite(H)) && isTRUE(all(D > 0))) {
    S <- H / outer(D, D)
    ev <- eigen(S, symmetric = TRUE, only.values = TRUE)$values
    # solve() inverts a scaled matrix with a condition number of 1e12,
    # which on `a + log(c0)` gave a standard error of 6810 on an
    # estimate of 0.99 along a ridge the likelihood is flat on. This
    # also asks for positive definiteness, which tier 1 did not: tier 2
    # is reached only when tier 1's standard errors were not finite.
    Vs <- if (min(ev) > se_flat_tol * max(abs(ev)) && !NCOL(joint) &&
                !se_tier3_could_act(fit, H, E, exact, held, edge)) {
      try(solve(S), silent = TRUE)
    }
    if (!is.null(Vs) && cov_usable(Vs)) {
      V <- Vs / outer(D, D)
      return(list(V = V, shown = V, lost = none, tier = 2L))
    }
  }
  if (is.null(E)) {
    E <- tryCatch(fd_hessian_noise(fit), error = function(e) NULL)
    if (is.null(E) || !all(dim(E) == np)) E <- matrix(0, np, np)
    E[!is.finite(E)] <- 0
  }
  # the covariance tier 3 builds is not needed where tier 1 stands
  lazy <- !is.null(tier1) && !replaced
  an <- se_tier3(fit, H, E, p, exact, held, edge, lazy = lazy,
                 joint = joint)
  # Tier 3 removed nothing, so a log sd the route deferred to it
  # (se_reparam_defer()) is interior, and the route may take the whole
  # Hessian: an sd at 0.033 times sigma on a degree-7 raw polynomial
  # kept a covariance 1.4e-3 from the exact one on the scale of the
  # correlation
  if (!length(an$lost) && !any(held) && !any(edge)) {
    rp <- se_reparam_cov(fit, H, p, defer = FALSE)
    if (!is.null(rp)) return(rp)
  }
  # a re-measured span is not the Hessian sdreport() inverted
  if (!length(an$lost) && lazy && !isTRUE(an$remeasured)) tier1 else an
}

#' prefit_cov()'s covariance with the white-limit verdict of every exact
#' gp() field applied (gp_exact_white()), as se_edge_sd() applies it on
#' the other paths: the field's length scales lose their standard error
#' ("flat", which se_relabel() makes "boundary"), held at their estimates
#' in what predictions read, as sdr_sep_lost() holds a separated
#' coefficient. On a fit whose random slope autoscale centers, the
#' pre-fit's return came before se_edge_sd(), so the length scale kept a
#' standard error of 300.9 on the log scale while frm() said it had none.
#' `pc` unchanged where no field is at its limit.
#'
#' @noRd
prefit_cov_gp_white <- function(fit, pc) {
  np <- NROW(pc$V)
  bks <- Filter(function(bk) identical(bk[["covstruct"]], "gp"),
                fit$frame[["re_blocks"]] %||% list())
  if (!length(bks) || !is.null(fit$importance)) return(pc)
  th <- fit$estimates[["theta"]]
  om <- outer_par_map(fit)
  thpos <- which(om$comp == "theta")
  if (!length(th) || length(thpos) != length(th) ||
        length(om$names) != np) {
    return(pc)
  }
  j <- integer(0)
  for (bk in bks) {
    ti <- bk[["theta_idx"]]
    ti <- ti[!is.na(ti) & ti >= 1L & ti <= length(th)]
    if (length(ti) < 2L) next
    if (isTRUE(tryCatch(gp_exact_white(fit, bk),
                        error = keep_missing(FALSE)))) {
      j <- c(j, thpos[ti[-1L]])
    }
  }
  j <- unique(j)
  if (!length(j)) return(pc)
  V <- pc$V
  V[j, ] <- 0
  V[, j] <- 0
  shown <- pc$V
  shown[j, ] <- NaN
  shown[, j] <- NaN
  root <- pc$root
  if (!is.null(root)) root[j, ] <- 0
  list(V = V, shown = shown,
       lost = stats::setNames(rep("flat", length(j)), om$names[j]),
       null = diag(1, np)[, j, drop = FALSE], flat = NULL, tier = 3L,
       root = root, ev = pc$ev)
}

#' Could se_tier3() remove a parameter from this Hessian? Asked before
#' tier 1 or tier 2 is accepted, with tier 3's own two tests, so that the
#' verdict does not depend on which tier ran:
#'
#' - a row no larger than the Hessian's noise (tier 3's empty-row rule,
#'   the same floors, in the optimizer's units);
#' - a unit-diagonal eigenvalue at or below `se_ridge_screen` of the
#'   largest. Tier 3 removes a direction only at or below `se_flat_tol`,
#'   or below `se_ridge_screen` when its curvature corrected for a
#'   curved ridge is (se_ridge_curvature()).
#'
#' An exact alias of group terms (re_alias_outer()) sends it there
#' whatever the Hessian reads. Two more of tier 3's reasons send it there too, so that they do not
#' depend on an unrelated eigenvalue: a parameter a bound holds (`held`;
#' a raw polynomial's top coefficient under an active `ub` was reported
#' at degree 5 and not at degree 3), and a log
#' standard deviation at its edge (`edge`, se_edge_sd()). A `TRUE` only
#' sends the Hessian to tier 3; tier 3 decides.
#'
#' @noRd
se_tier3_could_act <- function(fit, H, E, exact, held = logical(0),
                               edge = logical(0)) {
  np <- NROW(H)
  if (any(held) || any(edge)) return(TRUE)
  if (!all(is.finite(H))) return(TRUE)
  # two group terms on the same columns are flat by the design, and the
  # Hessian reads up to 2.7e-6 of the largest there
  if (NCOL(tryCatch(re_alias_outer(fit), error = keep_missing(NULL)))) {
    return(TRUE)
  }
  if (is.null(E) || !all(dim(E) == np)) E <- matrix(0, np, np)
  E[!is.finite(E)] <- 0
  u <- fit$par_units %||% rep(1, np)
  floor_i <- se_noise_mult * apply(E * outer(u, u), 1L, max)
  if (!exact) floor_i <- pmax(floor_i, se_empty_row)
  if (any(apply(abs(H * outer(u, u)), 1L, max) <= floor_i)) return(TRUE)
  D <- sqrt(abs(diag(H)))
  if (!all(D > 0)) return(TRUE)
  ev <- eigen(H / outer(D, D), symmetric = TRUE, only.values = TRUE)$values
  # se_ridge_screen, not se_flat_tol: a curved ridge's eigenvalue sits
  # above the second (se_ridge_curvature()). A model all of whose outer
  # parameters are linear coefficients has no curved ridge to look for
  # (se_linear_pars()); a 2051-coefficient bernoulli fit paid a full
  # decomposition for nothing
  lin <- tryCatch(se_linear_pars(fit), error = function(e) logical(0))
  scr <- if (length(lin) == np && all(lin)) se_flat_tol else se_ridge_screen
  min(ev) <= scr * max(abs(ev))
}

#' The parameters a bound holds (grad_bound_active(), or with the
#' Hessian `H` bound_held_by_step()), read only when the
#' box has a finite bound, since a gradient costs a sweep.
#'
#' @noRd
se_bound_held <- function(fit, p, H = NULL) {
  np <- length(p)
  box <- fit_outer_box(fit)
  if (!any(is.finite(c(box$lower, box$upper)))) return(logical(np))
  g <- tryCatch(drop(fit$obj$gr(p)), error = function(e) rep(NA_real_, np))
  if (is.null(H)) grad_bound_active(p, g, box) %in% TRUE else
    bound_held_by_step(fit, p, g, H, box)
}

#' Log standard deviations at their edge: the likelihood does not change
#' when one moves further toward zero (se_at_edge()). Asked of every log
#' sd whose curvature could allow it, because the empty-row floor is
#' absolute and the row of an sd at its boundary grows with n: on 100
#' groups of 10 an lme4-singular sd had a row of 4.99e-6, a standard
#' error of 1515 and no report. Near
#' zero the log-likelihood goes as c - a exp(2 theta), so a move of 2
#' down changes it by about a quarter of the curvature; a curvature above
#' `se_edge_screen` (in the optimizer's units) rules the edge out without
#' an evaluation.
#'
#' @noRd
se_edge_sd <- function(fit, H) {
  np <- NROW(H)
  out <- logical(np)
  th <- fit$estimates[["theta"]]
  if (!length(th)) return(out)
  om <- outer_par_map(fit)
  thpos <- which(om$comp == "theta")
  if (length(thpos) != length(th) || length(om$names) != np) return(out)
  sd_i <- tryCatch(log_sd_theta_index(fit), error = keep_missing(integer(0)))
  u <- fit$par_units %||% rep(1, np)
  for (k in unique(sd_i)) {
    j <- thpos[k]
    hd <- abs(H[j, j]) * u[j]^2
    if (!is.finite(hd) || hd > se_edge_screen) next
    out[j] <- se_at_edge(fit, om$names[j], -1) && se_sd_at_zero(fit, k)
  }
  # the one correlation of a block whose sd is at zero is undefined
  # there, however much curvature is left in it: on the gr(g, by = f)
  # fixture the slope sd at exp(-6.6) left its correlation a finite
  # standard error once the sd was out. A wider block's correlations
  # cannot be told apart here and keep their own verdicts.
  for (bk in fit$frame[["re_blocks"]] %||% list()) {
    ti <- bk[["theta_idx"]]
    ti <- ti[!is.na(ti) & ti >= 1L & ti <= length(th)]
    other <- setdiff(ti, sd_i)
    if (length(other) == 1L && any(out[thpos[intersect(ti, sd_i)]])) {
      out[thpos[other]] <- TRUE
    }
    # an exact field's length scales at its white limit, whatever their
    # rows read: 5.2e-6 there kept a standard error of 437.7 on the log
    # scale (gp_exact_white())
    if (identical(bk[["covstruct"]], "gp") &&
          isTRUE(tryCatch(gp_exact_white(fit, bk),
                          error = keep_missing(FALSE)))) {
      out[thpos[ti[-1L]]] <- TRUE
    }
  }
  out
}

#' The correlation parameter of a two-dimensional unstructured block
#' that has run past the clamp (`varcorr_cor_clamp`, a correlation of
#' 0.9999) to where the likelihood does not change as it moves further
#' out (se_at_edge()).
#'
#' Such a parameter is at the limit of its range, and its Hessian row
#' is noise. The block's covariance is singular to within `1 / t^2`
#' there. The dense density factorizes it and loses the digits that
#' the outer gradient is made of. On the `(1 | q | id)` fit of
#' test-review-v29.R the parameter stops between t = 1666 and 13371 on
#' ulp-moved data. At t = 1000, 3000 and 10000 the gradient of the two
#' log sds reaches 1.2e-3, 0.077 and 7.9 over ulp-moved points. A
#' code-0 stop at t = 2000 lost both sds as flat. The rank-one model
#' that the boundary corresponds to gives them standard errors of
#' 0.2177 and 0.2225. With the parameter held
#' at the clamp, the Hessian of the others gives 0.2177 and 0.2224 or
#' 0.2225 in 120 of 120 fits. So the caller removes the parameter
#' before the decomposition, as se_edge_sd() does an sd at zero. It
#' reads the rest of the Hessian at the clamp (se_pull_back()).
#'
#' In dimension 2 the parameter is the correlation,
#' `rho = t / sqrt(1 + t^2)`. In a wider block one Cholesky parameter
#' past 70.7 need not put any correlation near +/-1, and moving it alone
#' moves the interior correlations of its row.
#' What reaches the boundary there is a ROW: row `i` of the unnormalized
#' Cholesky factor is `(L[i, 1], ..., L[i, i - 1], 1)`, and when its
#' off-diagonal part runs out the row's own share, `1 / |row|`, goes to 0,
#' so the block's covariance turns singular with the correlations fixed by
#' the row's direction. So a row whose largest off-diagonal entry is past
#' the clamp is at its edge when doubling the whole row (the same
#' direction, half the share) leaves the log-likelihood where it is
#' (se_row_at_edge()), and it is pulled back along itself, to where its largest
#' entry is at the clamp (attribute `scale`, read by se_pull_back()). On
#' test-brms-names-specials.R's `(1 + poly(x, 2) | g)` under a tight prior
#' on one sd, row 3 stops at (808, 1814): the Hessian there was noise
#' (asymmetry 254 in the theta rows), and the check called `(Intercept)`,
#' both poly terms and three sds flat, where their profiles are clean
#' quadratics. With the row pulled back the asymmetry is 4.5e-4 and those
#' SEs are 0.283, 1.46 and 1.33 against 0.285, 1.45 and 1.30 from the
#' profile.
#'
#' Two rows far out multiply the digits they lose, so a marked row beside
#' another far one is pulled back further, until the product of the two is
#' `se_row_product`. With row 2 at an interior 81 and row 3 at its limit,
#' row 3 pulled to the clamp left the curvature of the sds noise (scaled
#' eigenvalues 74 and -74), and at 10 it was clean.
#'
#' Flat further out is not enough: a fit that stopped short can leave a
#' correlation far out where the likelihood is flat too, and be called a
#' boundary with no warning. So the parameter (or row) must also lose
#' when it moves back toward 0, the rest held (se_cor_gain_back()). One
#' that gains is not at its edge, and se_boundary_names() calls it short.
#'
#' @noRd
se_edge_cor <- function(fit, np) {
  out <- logical(np)
  scale <- rep(1, np)
  if (isTRUE(fit$quadrature)) return(out)
  th <- fit$estimates[["theta"]]
  if (!length(th)) return(out)
  om <- outer_par_map(fit)
  thpos <- which(om$comp == "theta")
  if (length(thpos) != length(th) || length(om$names) != np) return(out)
  tc <- se_cor_clamp_theta()
  inner <- se_cor_inner_centered(fit, th)
  for (bk in fit$frame[["re_blocks"]] %||% list()) {
    d <- bk[["dim"]]
    if (!identical(bk[["covstruct"]], "us") || !isTRUE(d >= 2L)) next
    ti <- bk[["theta_idx"]][-seq_len(d)]
    if (length(ti) != d * (d - 1L) / 2L || anyNA(ti) || any(ti < 1L) ||
          any(ti > length(th)) || any(thpos[ti] %in% inner)) {
      next
    }
    if (d == 2L) {
      for (k in ti[abs(th[ti]) > tc]) {
        out[thpos[k]] <- se_at_edge(fit, om$names[thpos[k]], sign(th[k])) &&
          !(se_cor_gain_back(fit, thpos[k]) > se_edge_tol)
      }
      next
    }
    # the lower triangle's entries, column by column (us_chol_L())
    lt <- matrix(0L, d, d)
    lt[lower.tri(lt)] <- seq_along(ti)
    big <- rep(0, d)
    at <- logical(d)
    for (i in 2:d) {
      k <- ti[lt[i, seq_len(i - 1L)]]
      big[i] <- max(abs(th[k]))
      at[i] <- big[i] > tc && se_row_at_edge(fit, thpos[k]) &&
        !(se_cor_gain_back(fit, thpos[k]) > se_edge_tol)
    }
    for (i in which(at)) {
      k <- ti[lt[i, seq_len(i - 1L)]]
      out[thpos[k]] <- TRUE
      # a marked row is pulled back too, to a third of the clamp
      other <- max(ifelse(at, tc / 3, big)[-i])
      scale[thpos[k]] <- min(tc, max(se_row_back_min,
                                     se_row_product / other)) / big[i]
    }
  }
  if (any(scale != 1)) attr(out, "scale") <- scale
  out
}

#' The outer positions of the correlation parameters of each block of
#' outer_re_basis() whose correlations, in the centered coordinates, are
#' inside the clamp: such a correlation is not at its edge, however far
#' out it lies in the column's own units. A year with sd 2 under
#' `gr(by =)` put one at -6811 (rho = -0.99999998922), where moving it
#' further out changed the log-likelihood by less than `se_edge_tol`,
#' and the check read its sds as flat.
#'
#' @noRd
se_cor_inner_centered <- function(fit, th) {
  U <- tryCatch(outer_re_basis(fit), error = keep_missing(NULL))
  out <- integer(0)
  for (b in attr(U, "blocks")) {
    v <- b$to_c(fit$opt$par[b$pos])
    d <- round((sqrt(8 * length(v) + 1) - 1) / 2)
    if (length(v) != d + d * (d - 1) / 2) next
    cor <- v[-seq_len(d)]
    if (length(cor) && all(abs(cor) <= se_cor_clamp_theta())) {
      out <- c(out, b$pos[-seq_len(d)])
    }
  }
  out
}

#' The product of two rows' largest entries up to which the curvature is
#' clean, and the least a row is pulled back to, where the limit's own
#' share of the row is 1 percent (se_edge_cor()).
#'
#' @noRd
se_row_product <- 500
#' @noRd
se_row_back_min <- 10

#' Does doubling the outer parameters `j` together, the rest held, change
#' the log-likelihood by no more than `se_edge_tol`? (A Cholesky row of a
#' wider `us()` block at its edge, se_edge_cor().) On a fit measured to be
#' at its maximum (us_edge_at_max()), by no more than `conv_at_max_tol`,
#' within which two points are the maximum alike: there a row at 914 whose
#' doubling cost 1.1e-6 was not at its edge, and its curvature, 1e-9, was
#' no number to judge the fit by.
#'
#' @noRd
se_row_at_edge <- function(fit, j) {
  p <- fit$opt$par
  obj <- fit$obj
  saved <- obj_state_save(obj)
  on.exit(obj_state_restore(obj, saved), add = TRUE)
  q <- p
  q[j] <- 2 * q[j]
  f0 <- tryCatch(obj$fn(p), error = function(e) NA_real_)
  f1 <- tryCatch(obj$fn(q), error = function(e) NA_real_)
  tol <- if (us_edge_at_max(fit)) conv_at_max_tol else se_edge_tol
  is.finite(f0) && is.finite(f1) && abs(f1 - f0) <= tol
}

#' How much log-likelihood moving the correlation parameters `j` back
#' toward 0, the rest held, gains: the best of the parameters (a Cholesky
#' row, or one entry in dimension 2) scaled along themselves so that the
#' largest is at the clamp, at 1, and at 0; 0 when none gains.
#'
#' At a limit the log-likelihood with the rest held rises all the way
#' out, so every point further in is worse, and a gain proves that the
#' fit stopped short of an interior correlation. Under
#' `autoscale = FALSE` a random slope on a column spread 1e-4 or 1e-5
#' (`y ~ 1 + (1 + x | g)`, 20 groups of 15) stopped with its parameter
#' at 157 to 2281, 1.68 to 35.1 units short of the fit on the
#' standardized column, and the move to the clamp alone gained 2.0e-4 to
#' 0.0195 on all 14 such fits. Kept per row in the
#' fit's cache, since the SE check and the headroom ask it of one point.
#'
#' @noRd
se_cor_gain_back <- function(fit, j) {
  p <- fit$opt$par
  key <- paste(j, collapse = "_")
  hit <- if (is.environment(fit$cache)) fit$cache$se_cor_back[[key]]
  if (!is.null(hit) && identical(hit$par, p)) return(hit$value)
  big <- max(abs(p[j]))
  if (!(big > 0)) return(0)
  obj <- fit$obj
  saved <- obj_state_save(obj)
  on.exit(obj_state_restore(obj, saved), add = TRUE)
  f <- function(x) {
    tryCatch(as.numeric(obj$fn(x)), error = function(e) NA_real_)
  }
  f0 <- f(p)
  fx <- vapply(c(se_cor_clamp_theta(), 1, 0) / big, function(s) {
    q <- p
    q[j] <- s * p[j]
    f(q)
  }, 0)
  fx <- fx[is.finite(fx)]
  out <- if (is.finite(f0) && length(fx)) max(0, f0 - min(fx)) else 0
  if (is.environment(fit$cache)) {
    fit$cache$se_cor_back[[key]] <- list(par = p, value = out)
  }
  out
}

#' Is the correlation parameter `k` (an index into `theta`) of block
#' `bk` one that a move of its Cholesky row back toward 0 gains on
#' (se_cor_gain_back())? Only a `us()` block's correlations are asked.
#'
#' @noRd
se_cor_short <- function(fit, bk, k) {
  d <- bk[["dim"]]
  if (!identical(bk[["covstruct"]], "us") || !isTRUE(d >= 2L)) return(FALSE)
  ti <- bk[["theta_idx"]][-seq_len(d)]
  pos <- match(k, ti)
  if (length(ti) != d * (d - 1L) / 2L || is.na(pos)) return(FALSE)
  lt <- matrix(0L, d, d)
  lt[lower.tri(lt)] <- seq_along(ti)
  i <- which(lt == pos, arr.ind = TRUE)[1L, 1L]
  thpos <- which(outer_par_map(fit)$comp == "theta")
  se_cor_gain_back(fit, thpos[ti[lt[i, seq_len(i - 1L)]]]) > se_edge_tol
}

#' The internal value of a two-dimensional unstructured block's
#' correlation parameter at the clamp: `rho = t / sqrt(1 + t^2)` (us_chol_cor()) solved for
#' `rho = varcorr_cor_clamp`.
#'
#' @noRd
se_cor_clamp_theta <- function() {
  varcorr_cor_clamp / sqrt(1 - varcorr_cor_clamp^2)
}

#' The outer positions of the correlation parameters of the `us()` blocks
#' of three or more terms.
#'
#' @noRd
se_us_cor_positions <- function(fit) {
  thpos <- which(outer_par_map(fit)$comp == "theta")
  out <- lapply(fit$frame[["re_blocks"]] %||% list(), function(bk) {
    d <- bk[["dim"]]
    if (!identical(bk[["covstruct"]], "us") || !isTRUE(d >= 3L)) return(NULL)
    thpos[bk[["theta_idx"]][-seq_len(d)]]
  })
  out <- unique(unlist(out))
  out[!is.na(out)]
}

#' `p` with the parameters `pull` marks moved back to the clamp, each on
#' its own side, or, where `pull` carries a `scale` (a row of a wider
#' block, se_edge_cor()), multiplied by it; `p` unchanged when nothing is
#' marked.
#'
#' @noRd
se_pull_back <- function(p, pull) {
  if (!length(pull) || !any(pull)) return(p)
  sc <- attr(pull, "scale")
  if (length(sc) == length(p)) {
    row <- pull & sc != 1
    p[row] <- p[row] * sc[row]
    pull <- pull & !row
  }
  p[pull] <- sign(p[pull]) * se_cor_clamp_theta()
  p
}

#' Is a log standard deviation that the likelihood ignores below its
#' estimate (se_at_edge()) at zero? Only if the likelihood reads it at
#' all: a larger value must change the log-likelihood, by a loss (a gain
#' is a fit that stopped short, se_sd_gain_up()). An sd the likelihood
#' does not depend on is flat in both directions and has no edge: on
#' test-diagnostics-ux.R's flat peak (an nl bump that is zero on every
#' row) the sd of `pk`'s group effect sat at 0.22, the objective did not
#' move at any value of it, and 0.69.0 called it "at zero".
#'
#' @noRd
se_sd_at_zero <- function(fit, k) {
  g <- se_sd_gain_up(fit, k)
  g <= se_edge_tol && isTRUE(attr(g, "moved") > se_edge_tol)
}

#' The curvature above which se_edge_sd() does not ask: 25 times the
#' largest curvature a move of 2 toward zero within `grad_tol` (1e-3)
#' allows.
#'
#' @noRd
se_edge_screen <- 0.1

#' Coefficients of a linear predictor that have run to the end of their
#' range, where the likelihood has no maximum at a finite value, and the
#' parameters that this leaves undetermined. The covariance parameters'
#' own boundary rule is se_edge_sd() and se_edge_cor(); this one reads
#' the fixed effects of every distributional parameter, a family
#' parameter's intercept among them.
#'
#' Such a fit reported huge finite standard errors with little or no
#' warning: a poisson fit to an all-zero response stopped at an
#' intercept of -636.8 with a standard error of 2.7e137 and only the
#' optimizer's code 9; a gaussian with every row right-censored stopped
#' at code 0 with standard errors of 6.4e8, 1.3e8 and 2.1e8 and no word
#' at all; a mixture precision at exp(23.4) kept 1.3e4.
#'
#' A coefficient is at the end of its range in direction `s` when, with
#' the others held, the objective (minus the log-likelihood) changes by
#' no more than `se_edge_tol` against the stop at `se_edge_step` natural
#' units that way (or falls), does not rise by more than that from there
#' to `se_edge_step + se_sd_far` units out, and rises by more than
#' `se_edge_tol` the other way (at `se_edge_step`, or where that is level
#' too, at zero or `se_sd_far` units back, whichever is further). The
#' last test asks that the likelihood reads the coefficient at all.
#' Where both sides are level at `se_edge_step`, the end is the side away
#' from zero, and no point on the way back to zero may be higher than the
#' stop. An interior maximum passes the first test only with a
#' curvature below about 5e-7 in natural units, a standard error above
#' about 1400 of them.
#'
#' A ray that gains more than `grad_tol` of log-likelihood is a stop on
#' the way up, not at the end: weights summing to n with `(1 | obs)`
#' left a Gamma shape at exp(15.6) with a gradient of 5.5e-6, and 12
#' units further out the log-likelihood was 0.047 higher.
#' The coefficient still has no standard
#' error, and its report is a warning that says how much the likelihood
#' still rises (`rise`).
#'
#' A parameter is then undetermined when its curvature, measured at the
#' stop and with every coefficient at its end moved `se_edge_step`
#' further, falls by more than the factor `se_limit_decay`: its standard
#' error grows without bound as the fit goes on toward the end. The
#' coefficients a limit model keeps (a mixture's means beside a
#' precision run to the binomial limit) keep their curvature there.
#'
#' Only coefficients whose curvature is at most `se_edge_screen` (in the
#' optimizer's units) are asked, so a fit with a maximum costs no
#' evaluation in most cases, and three objective evaluations when a
#' coefficient is that flat and has a maximum. Where the rule fires, the
#' curvature test costs four gradients per other outer parameter (3.6 s
#' of a 24 s negbinomial fit with `(1 | g)` at n = 2e4).
#' `skip` marks the parameters an earlier rule holds. The kinds ("end",
#' "undefined"), the directions and the estimates are kept in
#' `fit$cache$se_limit` for the message (se_limit_message()).
#'
#' @noRd
se_edge_limit <- function(fit, H, skip = logical(NROW(H))) {
  np <- NROW(H)
  out <- logical(np)
  p <- fit$opt$par
  om <- outer_par_map(fit)
  if (length(p) != np || length(om$names) != np || !np) return(out)
  # the latest analysis of this point is the one its report reads
  if (is.environment(fit$cache)) fit$cache$se_limit <- NULL
  skip <- rep_len(as.vector(skip) %in% TRUE, np)
  # every coefficient in its natural unit, whatever units the optimizer
  # ran in: under autoscale = FALSE a poisson `y ~ 0 + xs` with xs at
  # scale 1e-6 left its coefficient at 6.9e5, where a raw step of 2 moves
  # the predictor by 2e-6 and the likelihood by nothing, so the
  # coefficient read as level both ways (test-predfix.R). A smooth gives
  # the fit `par_units`, which leave such a column in raw units too: at
  # the maximum of `y ~ xs + s(z)` xs at 3.3e5 was called at its end
  cand <- se_limit_candidates(fit, om)
  u <- rep_len(fit$par_units %||% 1, np)
  u[cand] <- se_limit_units(fit, om)[cand]
  hd <- abs(diag(H)) * u^2
  # a row the Hessian cannot give is asked of the objective itself: a
  # negbinomial shape at exp(23.2) had a row that was not finite and
  # read level both ways
  cand <- cand[!skip[cand]]
  one <- cand[!is.finite(hd[cand]) | hd[cand] <= se_edge_screen]
  jd <- se_limit_joint_dirs(fit, H, p, u, cand, om)
  if (!length(one) && !length(jd)) return(out)
  obj <- fit$obj
  saved <- obj_state_save(obj)
  on.exit(obj_state_restore(obj, saved), add = TRUE)
  # under one-block quadrature a rule taped at each point: the fit's own
  # is frozen at the estimate (se_probe_fn())
  pf <- se_probe_fn(fit)
  fn <- function(q) tryCatch(se_quiet(pf(q)), error = function(e) NA_real_)
  f0 <- fn(p)
  if (!is.finite(f0)) return(out)
  tol <- fit$control$grad_tol %||% 1e-3
  dir <- numeric(np)
  gain <- numeric(np)
  for (j in one) {
    s <- se_limit_dir(function(t) {
      q <- p
      q[j] <- p[j] + t * u[j]
      fn(q) - f0
    }, p[j] / u[j])
    dir[j] <- s
    gain[j] <- attr(s, "gain") %||% 0
  }
  lim <- which(dir != 0)
  # one end per coefficient, then the combinations that run off together
  ends <- lapply(lim, function(j) {
    w <- numeric(np)
    w[j] <- dir[j]
    list(pos = j, w = w, gain = gain[j], joint = FALSE)
  })
  # beside a coefficient at its end alone, a combination through it
  # (se_limit_joint_dirs())
  # (not through the rest of a probability one coefficient separates,
  # which that separation leaves undetermined already)
  if (length(lim)) {
    so <- unlist(attr(se_limit_separating(fit, ends, om), "others"))
    jd <- se_limit_joint_dirs(fit, H, p, u, setdiff(cand, so), om, lim)
  }
  for (w in jd) {
    s <- se_limit_joint_dir(fn, f0, p, w, H, attr(w, "z"))
    if (s == 0) next
    # a level ray is no proof: the rows it moves must be certified, and
    # the direction kept is the one the certificate holds them on
    wc <- se_limit_joint_cert(fit, fn, f0, p, s * as.vector(w), om)
    if (is.null(wc)) next
    wc <- wc / sqrt(sum((wc / u)^2))
    wc[abs(wc) <= 1e-6 * max(abs(wc))] <- 0
    # the coefficients that ran off alone are that end already; the
    # others of a combination through them lose their rows with them
    ends[[length(ends) + 1L]] <- list(pos = setdiff(which(wc != 0), lim),
                                      w = wc,
                                      gain = attr(s, "gain") %||% 0,
                                      joint = TRUE,
                                      rows = any(wc[lim] != 0))
  }
  if (!length(ends)) return(out)
  epos <- lapply(ends, `[[`, "pos")
  lim <- unlist(epos)
  # each end's forward direction, in natural units
  mv <- Reduce(`+`, lapply(ends, function(e) e$w / u))
  erise <- vapply(ends, function(e) e$gain > tol, NA)
  rise <- rep(erise, lengths(epos))
  # a probability run off on some rows toward 1, or toward 0 on some and
  # 1 on others, is a separation of that parameter's model, as in a
  # separated bernoulli mean; in the second case every other coefficient
  # of it is undetermined too
  sp <- se_limit_separating(fit, ends, om)
  sepo <- setdiff(unlist(attr(sp, "others")), c(lim, which(skip)))
  und <- integer(0)
  rest <- setdiff(which(!skip), c(lim, sepo))
  # at a stop on the way up the curvature further out says nothing about
  # the stop: the coherence of frmtmb.coupling's test fit had a maximum
  # about 6 units out
  if (length(rest) && !any(rise)) {
    q <- p + mv * se_edge_step * u
    c0 <- se_limit_curv(fit, p, rest, u)
    c1 <- se_limit_curv(fit, q, rest, u)
    und <- c(und, rest[is.finite(c0) & is.finite(c1) & abs(c0) > 0 &
                         abs(c1) < se_limit_decay * abs(c0)])
  }
  # A joint end is not held here coefficient by coefficient: only its
  # combination is at the end, and the others stay determined (on
  # `y ~ g` with group a all zero, the mean of group b). Tier 3 removes
  # that one direction (attribute `joint`, se_tier3()).
  jt <- vapply(ends, `[[`, NA, "joint")
  rows <- vapply(ends, function(e) isTRUE(e$rows), NA)
  single <- unlist(epos[!jt | rows])
  out[c(single, sepo, und)] <- TRUE
  if (any(jt & !rows)) {
    attr(out, "joint") <- do.call(cbind, lapply(ends[jt & !rows], `[[`, "w"))
  }
  wdir <- sign(Reduce(`+`, lapply(ends, `[[`, "w")))[lim]
  if (is.environment(fit$cache)) {
    fit$cache$se_limit <- list(
      kind = stats::setNames(c(rep("end", length(lim)),
                               rep("sepother", length(sepo)),
                               rep("undefined", length(und))),
                             om$names[c(lim, sepo, und)]),
      dir = stats::setNames(wdir, om$names[lim]),
      est = stats::setNames(p[lim], om$names[lim]),
      rise = stats::setNames(rise, om$names[lim]),
      sep = stats::setNames(rep(as.vector(sp), lengths(epos)),
                            om$names[lim]),
      sep1 = stats::setNames(rep(attr(sp, "one"), lengths(epos)),
                             om$names[lim]),
      gain = stats::setNames(rep(vapply(ends, `[[`, 0, "gain"),
                                 lengths(epos)), om$names[lim]),
      joint = stats::setNames(rep(jt, lengths(epos)), om$names[lim]),
      jw = if (any(jt)) do.call(cbind, lapply(ends[jt], `[[`, "w")),
      par = p)
  }
  out
}

#' se_limit_dir() for a joint direction `w` (se_limit_joint_dirs()), with
#' two more conditions, since an estimate far out along a weak direction
#' is what collinear columns give too. Both sides must be level at
#' `se_edge_step`, and the loss on the way back to zero must exceed
#' `se_joint_quad` times what the curvature along `w` at the stop
#' (`w' H w`) and its slope predict for a quadratic. A run toward
#' infinity, whose curvature has decayed there, loses millions of times
#' more (`y ~ g` with group a all zero: about 50 against 7e-6); a weak
#' interior maximum loses what the quadratic says. On test-se-tier.R's
#' poisson pair at a correlation of 1 - 5e-11 (standard errors of 7135,
#' the fit 0.07 short of the maximum) the ray rose 1e-4 one way and the
#' first version called both coefficients a limit.
#'
#' @noRd
se_limit_joint_dir <- function(fn, f0, p, w, H, z) {
  at <- function(t) fn(p + t * w) - f0
  d <- c(at(se_edge_step), at(-se_edge_step))
  if (!all(is.finite(d) & d <= se_edge_tol)) return(0)
  s <- se_limit_dir(at, z)
  if (s == 0) return(0)
  zb <- max(se_sd_far, abs(z))
  back <- at(-s * zb)
  cv <- abs(sum(w * drop(H %*% w)))
  q <- 0.5 * cv * zb^2 + max(abs(d)) / se_edge_step * zb
  if (!is.finite(back) || !is.finite(q) || back <= se_joint_quad * q) {
    return(0)
  }
  s
}

#' How many times its quadratic prediction the way back must lose for a
#' joint direction to be an end (se_limit_joint_dir()).
#'
#' @noRd
se_joint_quad <- 10

#' Whether the joint direction `w` (forward, raw units) is a recession
#' direction of the likelihood, proved from the rows it moves rather than
#' from the ray's level. A level ray alone also passes an interior
#' maximum whose curvature is below about 5e-7: poisson `y ~ x` with one
#' count at x = 15 and another at 15 - 1e-4 has a finite MLE, yet the ray
#' was level to 1e-6 two and fourteen units out and the fit was told the
#' MLE does not exist.
#'
#' The direction is measured at the stop, so a row it should not move
#' moves by rounding of the run (on `zi ~ f`, level b's rows by 8e-8 of
#' level a's). Rows that move by at most `se_sep_move` of the largest
#' move, the way their outcome rules out, are held first: `w` is
#' projected on the coefficients that leave them in place, and where none
#' is left there is no end (the two counts 1e-4 apart above hold both
#' coefficients). Then a row moves when its predictor moves by more than
#' 1e-8 of the largest move. Returns the projected direction, or NULL.
#'
#' For a count or binary mean, a log or logit link's limit: every
#' row moved down must be 0 (and, for a bernoulli, every row moved up 1;
#' a count moved up refuses). For `hu`, every row moved up must be 0 and
#' every row moved down positive; for `zi` the same, except that a zero
#' moved down loses a bounded amount (to the count density's own zero);
#' for `zoi`, up 0 or 1 and down strictly between; for `coi`, among the
#' rows at 0 or 1, up 1 and down 0. Each row's log density is then
#' nondecreasing along the ray, so the supremum is at infinity. A mixing
#' weight (`theta`), and zi on a zero moved down, saturate: each row's
#' log density is monotone and bounded along the ray, so the objective
#' with every moved row 40 units past its own predictor must not have
#' risen by more than `se_edge_tol`. Any other predictor is not
#' certified, and its coefficients keep the "flat" verdict they had
#' without the joint search.
#'
#' @noRd
se_limit_joint_cert <- function(fit, fn, f0, p, w, om = outer_par_map(fit)) {
  ok <- se_limit_joint_cert1(fit, fn, f0, p, w, om)
  if (isTRUE(ok)) attr(ok, "w") else NULL
}

#' se_limit_joint_cert()'s test: TRUE with attribute `w`, or FALSE.
#'
#' @noRd
se_limit_joint_cert1 <- function(fit, fn, f0, p, w, om) {
  sup <- which(w != 0)
  if (!length(sup)) return(FALSE)
  for (lp in fit$frame[["linpreds"]] %||% list()) {
    pos <- tryCatch(se_lp_outer_pos(fit, lp, om), error = function(e) NULL)
    if (!length(pos) || !all(sup %in% pos)) next
    X <- lp[["X"]]
    if (is.null(X) || NCOL(X) != length(pos)) return(FALSE)
    X <- as.matrix(patch_mo_cols(fit, lp, X))
    a <- as.numeric(X %*% w[pos])
    if (!length(a) || !all(is.finite(a)) || !any(a != 0)) return(FALSE)
    dp <- lp[["dpar"]] %||% "mu"
    # the objective with every row the direction moves by more than
    # `se_sep_move` of the most 40 units past its own predictor (each
    # row's log density is monotone along the ray, and the rows moved
    # less move by less)
    far <- function() {
      eta <- as.numeric(X %*% p[pos])
      m <- abs(a) > se_sep_move * max(abs(a))
      t <- max((40 + abs(eta[m])) / abs(a[m]))
      if (!is.finite(t) || t > 1e12) return(FALSE)
      d <- fn(p + t * w) - f0
      is.finite(d) && d <= se_edge_tol
    }
    if (grepl("^theta[0-9]*$", dp)) {
      return(if (far()) structure(TRUE, w = w) else FALSE)
    }
    rs <- fit$spec$responses
    r <- if (!is.null(lp[["resp"]]) && lp[["resp"]] %in% names(rs)) {
      rs[[lp[["resp"]]]]
    } else if (length(rs) == 1L) rs[[1L]]
    fam <- r[["family"]][["family"]] %||% ""
    y <- fit$frame[["y"]][[lp[["resp"]] %||% 1L]]
    if (!is.numeric(y) || length(y) != length(a) || anyNA(y)) return(FALSE)
    count <- c("poisson", "negbinomial", "negbinomial2", "geometric",
               "binomial", "zero_inflated_poisson",
               "zero_inflated_negbinomial", "zero_inflated_binomial")
    if (dp %in% c("mu", "") && !(fam %in% c("bernoulli", count))) {
      return(FALSE)
    }
    if (!grepl("^(mu|zi|hu|zoi|coi)[0-9]*$", dp) && !identical(dp, "")) {
      return(FALSE)
    }
    # per row: a move its outcome rules out (`bad`), and a zero moved
    # toward no inflation, which loses a bounded amount (`soft`)
    viol <- function(a) {
      tol <- 1e-8 * max(abs(a))
      up <- a > tol
      dn <- a < -tol
      e <- y %in% c(0, 1)
      soft <- logical(length(a))
      bad <- if (dp %in% c("mu", "")) {
        if (fam == "bernoulli") {
          (dn & y != 0) | (up & y != 1)
        } else up | (dn & y != 0)
      } else if (grepl("^hu", dp)) {
        (up & y != 0) | (dn & !(y > 0))
      } else if (grepl("^zi", dp)) {
        soft <- dn & y == 0
        up & y != 0
      } else if (grepl("^zoi", dp)) {
        (up & !e) | (dn & e)
      } else {
        (up & e & y != 1) | (dn & e & y != 0)
      }
      list(bad = bad, soft = soft)
    }
    v <- viol(a)
    # rows moved by rounding of the run in a way their outcome rules out
    # are held, and the direction projected to leave them in place
    hold <- (v$bad | v$soft) & abs(a) <= se_sep_move * max(abs(a))
    if (any(hold)) {
      w0 <- max(abs(w[pos]))
      q <- qr(t(X[hold, , drop = FALSE]))
      if (q$rank) {
        Qh <- qr.Q(q)[, seq_len(q$rank), drop = FALSE]
        w[pos] <- w[pos] - drop(Qh %*% crossprod(Qh, w[pos]))
      }
      a <- as.numeric(X %*% w[pos])
      if (!all(is.finite(a)) || max(abs(a)) == 0 ||
            max(abs(w[pos])) <= sqrt(.Machine$double.eps) * w0) {
        return(FALSE)
      }
      v <- viol(a)
    }
    if (any(v$bad)) return(FALSE)
    if (any(v$soft) && !far()) return(FALSE)
    return(structure(TRUE, w = w))
  }
  FALSE
}

#' Combinations of one linear predictor's coefficients that have run off
#' together (se_edge_limit()), where no coefficient alone has: on a
#' poisson `y ~ g` with group a all zero, the intercept ran to -22.3 and
#' gb to 23.5, and on `y ~ x` with the one count at the largest x the
#' intercept ran to -436.5 and x to 208.8. Each coefficient alone moves
#' rows the data hold, so neither reads as an end, and 0.82.0 called both
#' "flat", where `y ~ 0 + g` read the same fit as a limit; a
#' treatment-coded `zi ~ f` with one level all zero stayed silent with
#' standard errors of 5374.
#'
#' The candidate is the estimate's own direction within the predictor's
#' flat subspace: the eigenvectors of its block of the Hessian, in natural
#' units, whose curvature is at most `se_edge_screen`. A run toward
#' infinity is what put the estimate far out along it. se_edge_limit()
#' then asks the ray along it as it asks one coefficient
#' (se_limit_dir()). A predictor whose block curves by more than
#' `se_edge_screen` in every direction (a Cholesky factor of the block
#' less that much exists) gives none, without an evaluation. Returns one
#' direction per predictor that has one, over the outer parameters in
#' raw units, of unit length in natural units, with attribute `z`, the
#' estimate's own coordinate along it.
#'
#' `lim` are the coefficients found at their end one at a time. The
#' search then runs over the others, with those adjusting as the
#' curvature has them (the Schur complement of their block): with `zi ~
#' f`, group b's zi ran to 0 through zi_fb alone, and group a's to 1
#' only together with it, along (zi_(Intercept), zi_fb) = (1, -1), which
#' a search that left zi_fb out could not see.
#'
#' @noRd
se_limit_joint_dirs <- function(fit, H, p, u, cand, om = outer_par_map(fit),
                                lim = integer(0)) {
  out <- list()
  np <- length(p)
  if (length(cand) < 2L) return(out)
  for (lp in fit$frame[["linpreds"]] %||% list()) {
    pos <- tryCatch(se_lp_outer_pos(fit, lp, om), error = function(e) NULL)
    pos <- intersect(pos, cand)
    if (length(pos) < 2L || length(pos) > sep_p_max) next
    Hb <- H[pos, pos, drop = FALSE] * outer(u[pos], u[pos])
    if (!all(is.finite(Hb))) next
    Hb <- (Hb + t(Hb)) / 2
    l <- which(pos %in% lim)
    r <- setdiff(seq_along(pos), l)
    if (!length(r)) next
    Hc <- Hb[r, r, drop = FALSE]
    B <- NULL
    if (length(l)) {
      B <- tryCatch(solve(Hb[l, l, drop = FALSE], Hb[l, r, drop = FALSE]),
                    error = function(e) NULL)
      if (is.null(B) || !all(is.finite(B))) next
      Hc <- Hc - Hb[r, l, drop = FALSE] %*% B
      Hc <- (Hc + t(Hc)) / 2
    }
    pd <- tryCatch(chol(Hc - diag(se_edge_screen, length(r))),
                   error = function(e) NULL)
    if (!is.null(pd)) next
    e <- eigen(Hc, symmetric = TRUE)
    fl <- e$values <= se_edge_screen
    Nf <- e$vectors[, fl, drop = FALSE]
    z <- p[pos] / u[pos]
    # weighted toward the flattest directions, as a Newton step within the
    # subspace would be: with `zi ~ f` the contrast of the level left
    # with rows (curvature 0.05) sits beside the run (2e-8), and the plain
    # projection mixed them
    dr <- drop(Nf %*% (crossprod(Nf, z[r]) /
                         pmax(abs(e$values[fl]), .Machine$double.xmin)))
    d <- numeric(length(pos))
    d[r] <- dr
    if (length(l)) d[l] <- -drop(B %*% dr)
    nd <- sqrt(sum(d^2))
    if (!is.finite(nd) || nd == 0) next
    d <- d / nd
    # a coefficient the direction hardly moves is not part of it
    d[abs(d) < 1e-6 * max(abs(d))] <- 0
    if (sum(d != 0) < 2L || !any(d[r] != 0)) next
    w <- numeric(np)
    w[pos] <- d * u[pos]
    out[[length(out) + 1L]] <- structure(w, z = sum(d * z))
  }
  out
}

#' Which of the `ends` (se_edge_limit(): `pos`, the forward direction `w`)
#' separate the rows of a probability parameter (`zi`, `hu`, `zoi`,
#' `coi`, a mixing `theta`). Two cases:
#'
#' - the run sends the probability to 0 on some rows and to 1 on others
#'   (the direction moves rows both ways); every other coefficient of that
#'   predictor is undetermined too (attribute `others`). On `bf(y ~ 1, zi ~
#'   x)` with every row below x = 0 a zero, zi_x ran to -1707 and
#'   zi_(Intercept), a 2-unit step of the slope moving the boundary by 0.1
#'   percent, kept a standard error of 1063 under the quiet message.
#' - the run sends a zero-inflation, hurdle or zero-one-inflation
#'   probability to 1 on some rows: those rows' outcomes are the inflated
#'   value alone, as a bernoulli fitted to them is quasi-separated. With
#'   `zi ~ 0 + f` and level a all zero, zi_fa ran to 21.9 under the quiet
#'   message that the probability "drops that part of the model".
#'   The other coefficients keep
#'   their own verdicts, as the bernoulli's do.
#'
#' Toward 0 alone, the family's limiting case on those rows (no excess
#' zeros), is not a separation, nor is a mixing weight or `coi` toward
#' either end alone.
#'
#' @noRd
se_limit_separating <- function(fit, ends, om = outer_par_map(fit)) {
  out <- logical(length(ends))
  one <- logical(length(ends))
  others <- vector("list", length(ends))
  for (lp in fit$frame[["linpreds"]] %||% list()) {
    dp <- lp[["dpar"]] %||% ""
    if (!grepl("^(zi|hu|zoi|coi|theta)[0-9]*$", dp)) next
    to1 <- grepl("^(zi|hu|zoi)[0-9]*$", dp)
    pos <- tryCatch(se_lp_outer_pos(fit, lp, om), error = function(e) NULL)
    X <- lp[["X"]]
    if (!length(pos) || is.null(X) || NCOL(X) != length(pos)) next
    X <- patch_mo_cols(fit, lp, X)
    for (i in seq_along(ends)) {
      if (!all(ends[[i]]$pos %in% pos)) next
      v <- as.numeric(X %*% ends[[i]]$w[pos])
      # a row the run moves at a thousandth of the pace of the rows it
      # sends off stays where it is; a joint end measured at the stop
      # carries that much of its neighbors (`zi ~ f`'s level b)
      tv <- se_sep_move * max(abs(v))
      up <- any(v > tv)
      if (up && any(v < -tv)) {
        out[i] <- TRUE
        others[[i]] <- setdiff(pos, ends[[i]]$pos)
      } else if (to1 && up) {
        out[i] <- TRUE
        one[i] <- TRUE
      }
    }
  }
  structure(out, others = others, one = one)
}

#' The parameters whose draws a prediction may hold where the fit is a
#' family's limiting case: a named logical over `names(lost)`, `TRUE` for
#' a "limit" parameter at its end (not one left undetermined) when
#' se_limit_quiet() calls the whole fit quiet. Such a parameter's flat
#' side is the limit model's, so it can be held there as a variance at
#' zero is; an undetermined parameter, or any limit parameter of a fit
#' that warns (a mean coefficient at its end, a separation, a ray that
#' still rises), has no variance to draw from.
#'
#' @noRd
se_limit_draw_held <- function(fit, lost) {
  out <- stats::setNames(logical(length(lost)), names(lost))
  if (!se_limit_quiet(fit, lost)) return(out)
  kind <- se_limit_info(fit)$kind[names(lost)]
  out[lost == "limit" & kind %in% "end"] <- TRUE
  out
}

#' Which way a coefficient has run off (+1 or -1), or 0 when it has not
#' (se_edge_limit()). `at(t)` is the change of the objective with the
#' coefficient moved `t` natural units, the rest held; `z` is the
#' coefficient in natural units, which places zero. Attribute `gain` is
#' the most log-likelihood the ray out gains.
#'
#' @noRd
se_limit_dir <- function(at, z) {
  d <- c(at(se_edge_step), at(-se_edge_step))
  lvl <- is.finite(d) & d <= se_edge_tol
  if (!any(lvl)) return(0)
  if (all(lvl)) {
    s <- sign(z)
    if (!is.finite(s) || s == 0) return(0)
    back <- at(-s * max(se_sd_far, abs(z)))
    # A maximum between the stop and zero shows at neither. A count model
    # started at a log shape of 30 stopped on that plateau, the
    # likelihood 6.9 higher at 1.6 and lower at zero, and was called the
    # poisson limit. Asked last, since only an end pays for it.
    walk <- function() {
      by <- max(se_edge_step, abs(z) / se_edge_walk)
      for (t in seq_len(floor(abs(z) / by)) * by) {
        d <- at(-s * t)
        if (is.finite(d) && d < -se_edge_tol) return(TRUE)
      }
      FALSE
    }
  } else {
    walk <- function() FALSE
    s <- if (lvl[1L]) 1 else -1
    back <- d[if (s > 0) 2L else 1L]
  }
  # a coefficient the likelihood does not read has no end to be at, and
  # one that gains on the way back is not at a maximum that way either
  if (!is.finite(back) || back <= se_edge_tol) return(0)
  near <- d[if (s > 0) 1L else 2L]
  far <- at(s * (se_edge_step + se_sd_far))
  # the likelihood turns down further out: not an end
  if (!is.finite(far) || far > near + se_edge_tol) return(0)
  if (walk()) return(0)
  structure(s, gain = max(0, -min(near, far)))
}

#' Natural units of the outer parameters for a fit the optimizer ran in
#' raw ones (no `par_units`): a linear predictor's coefficient in the
#' predictor's unit (predictor_units(), 1 on a link scale) over its
#' column's spread (predictor_col_spread()), and 1 elsewhere.
#'
#' @noRd
se_limit_units <- function(fit, om = outer_par_map(fit)) {
  u <- rep(1, length(om$names))
  units <- tryCatch(predictor_units(fit$frame), error = function(e) NULL)
  for (key in names(fit$frame[["linpreds"]])) {
    lp <- fit$frame[["linpreds"]][[key]]
    pos <- tryCatch(se_lp_outer_pos(fit, lp, om), error = function(e) NULL)
    if (!length(pos)) next
    s <- tryCatch(predictor_col_spread(lp, fit$frame),
                  error = function(e) numeric(0))
    if (length(s) != length(pos)) next
    s[!is.finite(s) | !(s > 0)] <- 1
    u[pos] <- (if (key %in% names(units)) units[[key]] else 1) / s
  }
  u
}

#' What se_edge_limit() found at the fit's own point: `list(kind, dir,
#' est, rise, sep, gain)`, empty when it found nothing there.
#'
#' @noRd
se_limit_info <- function(fit) {
  li <- if (is.environment(fit$cache)) fit$cache$se_limit
  if (is.null(li) || !identical(li$par, fit$opt$par)) {
    return(list(kind = character(0), dir = numeric(0), est = numeric(0),
                rise = logical(0), sep = logical(0), sep1 = logical(0),
                gain = numeric(0), joint = logical(0)))
  }
  li
}

#' The outer positions of the coefficients se_edge_limit() asks about:
#' those of every linear predictor of a family's distributional
#' parameters. A nonlinear parameter's coefficients are left to
#' nl_flat_message(), which reads a nonlinear body's own ridges.
#'
#' @noRd
se_limit_candidates <- function(fit, om = outer_par_map(fit)) {
  out <- integer(0)
  lps <- fit$frame[["linpreds"]] %||% list()
  nlp <- list()
  for (lp in lps) {
    if (!is.null(lp[["nl_body"]])) {
      nlp[[lp[["resp"]]]] <- c(nlp[[lp[["resp"]]]], lp[["nl_pars"]] %||%
                                 character(0))
    }
  }
  for (lp in lps) {
    if (lp[["dpar"]] %in% nlp[[lp[["resp"]]]]) next
    pos <- tryCatch(se_lp_outer_pos(fit, lp, om), error = function(e) NULL)
    out <- c(out, pos)
  }
  sort(unique(out))
}

#' Which of the outer positions `pos` are coefficients of a family
#' parameter (a distributional parameter outside the family's primary
#' ones), as against those of a mean.
#'
#' @noRd
se_limit_family_par <- function(fit, pos, om = outer_par_map(fit)) {
  fam_pos <- integer(0)
  for (lp in fit$frame[["linpreds"]] %||% list()) {
    fam <- fit$spec$responses[[lp[["resp"]]]]$family
    if (lp[["dpar"]] %in% (fam[["primary_dpars"]] %||% "mu")) next
    fam_pos <- c(fam_pos, tryCatch(se_lp_outer_pos(fit, lp, om),
                                   error = function(e) NULL))
  }
  pos %in% fam_pos
}

#' The curvature of the objective in each of the outer parameters `ks`
#' at `x`, in the optimizer's units: the AD Hessian's diagonal without
#' random effects, else central differences of the gradient a
#' thousandth of a unit apart. NA where it cannot be had.
#'
#' @noRd
se_limit_curv <- function(fit, x, ks, u) {
  obj <- fit$obj
  # one-block quadrature: the differences of a rule taped at `x`, since
  # the fit's own is frozen at the estimate and a Gauss-Kronrod tape's AD
  # Hessian can be NaN in every entry
  obj_at <- attr(quad_reanchored_fn(fit), "obj_at")
  if (is.function(obj_at)) {
    obj <- tryCatch(obj_at(x), error = function(e) NULL)
    if (is.null(obj)) return(rep(NA_real_, length(ks)))
  } else if (!length(obj$env$random)) {
    Hx <- tryCatch(se_quiet(obj$he(x)), error = function(e) NULL)
    if (!is.matrix(Hx) || !all(dim(Hx) == length(x))) {
      return(rep(NA_real_, length(ks)))
    }
    return(diag(Hx)[ks] * u[ks]^2)
  }
  gk <- function(k, t) {
    y <- x
    y[k] <- x[k] + t
    tryCatch(se_quiet(drop(obj$gr(y)))[k], error = function(e) NA_real_)
  }
  vapply(ks, function(k) {
    h <- 1e-3 * u[k]
    (gk(k, h) - gk(k, -h)) / (2 * h) * u[k]^2
  }, 0)
}

#' The factor by which a parameter's curvature must fall, between the
#' stop and `se_edge_step` further toward the end of the coefficients
#' that ran off, for se_edge_limit() to call it undetermined there. A
#' curvature that decays exponentially along the run falls by exp(-2)
#' over that move: the wiener parameters of frmtmb.eam's mixture whose
#' weight's logit ran to -23.4 read 0.1353353. One that converges to the
#' limit model's stays: the four other parameters of the Malingering_2
#' mixture, whose precision ran to exp(23.4), read 1 to eight digits.
#'
#' @noRd
se_limit_decay <- 0.5

#' The cosine, in the unit-diagonal metric, above which an eigenvector of
#' tier 3 stands for a joint end of se_edge_limit(). Far along a run the
#' Hessian vanishes along it and the eigenvector converges to it.
#'
#' @noRd
se_joint_cos <- 0.9

#' The share of the largest move below which se_limit_separating() counts
#' a row as not moved by an end.
#'
#' @noRd
se_sep_move <- 1e-3

#' Tier 3 of cov_from_hessian(): which parameters have no standard
#' error, why, and the covariance of the rest.
#'
#' In order, each step only over the parameters the earlier ones left:
#'
#' - `"bound"`: a bound holds the parameter (grad_bound_active()). The
#'   fit is a constrained optimum and the others are conditional on it.
#' - `"nonfinite"`: its Hessian row is not finite.
#' - `"flat"`, empty row: its row is no larger than the Hessian's own
#'   noise (`se_noise_mult` times the row's noise; on a finite-difference
#'   Hessian at least `se_empty_row`). A row of noise scaled to unit
#'   diagonal has a diagonal of +1 or -1 and would show up as curvature of
#'   either sign.
#' - Then the unit-diagonal matrix of the rest is decomposed. When its
#'   smallest eigenvalue is above `se_flat_tol` of the largest it is
#'   inverted as it is. Otherwise every direction whose eigenvalue is
#'   not above its threshold (`se_flat_tol` of the largest, or
#'   `se_dir_mult` times that direction's own noise `||Es v||`) is
#'   removed: flat when its eigenvalue is within the threshold of zero,
#'   negative below that.
#' - A removed direction that no objective evaluation has asked about
#'   (an eigenvalue below the Hessian's digits) is measured again with
#'   the confirmed small directions next to it by second differences of
#'   the objective (se_span_remeasure()); what the objective confirms is
#'   kept, at the curvature it measured.
#' - A flat direction is one the data do not determine. The part of the
#'   flat subspace that a linear predictor's design makes exactly flat
#'   (se_design_null()), and the split of two group terms on the same
#'   columns (re_alias_outer()), are known exactly: every parameter it moves is
#'   named, and a prediction is tested against it to rounding. For the
#'   rest, a parameter loses its standard error when its unit vector has
#'   a projection onto it above `tau`, the larger of sqrt(`se_flat_tol`)
#'   and the bound that the matrix's noise puts on the subspace's error
#'   (`se_noise_mult` times the norm of the noise along the removed
#'   directions over the eigenvalue gap), or above `se_dominant` of the
#'   largest projection where that is lower. That has no dilution: a
#'   flat direction shared by 120 coefficients loads 0.065 on each, far
#'   above tau, and every one of them is named. Where tau is the
#'   threshold, a prediction is judged against the same subspace with
#'   it (jc_nonest()); where the cap is, tau bounds nothing, and a
#'   prediction that reads a named parameter gets no standard error.
#' - A negative direction is named by its dominant parameters
#'   (loading at least `se_dominant` of the largest). It is `"concave"`
#'   when a step along it raises the log-likelihood by more than
#'   `grad_tol` (se_line_probe()), and `"flat"` otherwise. A parameter
#'   with a small loading on it keeps the curvature of the directions
#'   that are a maximum: on frmtmb.sample's `gr(g, by = f)` fixture a
#'   slope SD at exp(-6.6) and its correlation load 0.70 each on an
#'   eigenvalue of -1.18 and `x` loads 0.10; `x` keeps an SE close to
#'   lme4's 0.1009.
#'
#' The covariance kept for propagation is the pseudo-inverse over the
#' kept directions, zero in the rows of a removed parameter. `flat`
#' describes the flat subspace's columns of `null` for jc_nonest():
#' `list(cols, scale, tol)`, `scale` the unit-diagonal scaling of each
#' outer parameter (NA outside the decomposed block), or NULL. With
#' `lazy`, a covariance that loses nothing is not built (its caller
#' keeps sdreport()'s inverse then).
#'
#' @noRd
se_tier3 <- function(fit, H, E, p, exact = FALSE, held = NULL,
                     edge = logical(0), lazy = FALSE, joint = NULL) {
  np <- NROW(H)
  nm <- outer_par_names(fit)
  why <- character(np)
  # where each "flat" came from (se_flat_src_of())
  src <- character(np)
  if (is.null(held)) held <- se_bound_held(fit, p, H)
  why[held %in% TRUE] <- "bound"
  # a log sd the likelihood ignores below its estimate is at its edge
  # whatever the size of its row, which grows with n (se_edge_sd())
  if (length(edge) == np) {
    src[why == "" & edge] <- "edge"
    why[why == "" & edge] <- "flat"
  }
  # one parameter whose row is not finite also spoils a cell of every
  # other row, so rows go one at a time, the worst first
  repeat {
    f <- which(why == "")
    nbad <- rowSums(!is.finite(H[f, f, drop = FALSE]))
    if (!length(f) || !any(nbad > 0)) break
    why[f[which.max(nbad)]] <- "nonfinite"
  }
  f <- which(why == "")
  if (length(f)) {
    u <- fit$par_units %||% rep(1, np)
    Hu <- abs(H * outer(u, u))[f, f, drop = FALSE]
    Eu <- (E * outer(u, u))[f, f, drop = FALSE]
    # empty: within the row's own noise, which on an AD Hessian is
    # rounding, so that exact zeros are what it empties. A
    # finite-difference Hessian also errs by more than its asymmetry
    # shows (truncation, the inner solve), so there the measured floor
    # se_empty_row applies as well. Never relative to the largest entry:
    # a coefficient estimated at 5.9e-5 has a diagonal of 6.9e11 and
    # would empty sigma's row of 400
    floor_i <- se_noise_mult * apply(Eu, 1L, max)
    # a row the objective measured again (se_axis_remeasure()) has the
    # noise that measurement had, not the difference Hessian's floor: a
    # threshold whose curvature is 1.9e-9 and whose largest entry is 3e-7
    # was emptied by it beside a log sd at 0
    rem <- attr(H, "remeasured")
    if (!exact) floor_i <- pmax(floor_i, ifelse(f %in% rem, 0, se_empty_row))
    emp <- f[apply(Hu, 1L, max) <= floor_i]
    # the case is a dense field's noisy gradient; every other frame keeps its
    # verdicts, among them a peak that is flat off its own rows
    if (!exact && any(vapply(fit$frame[["re_blocks"]] %||% list(), function(bk) {
      identical(bk[["covstruct"]], "gp")
    }, NA))) {
      emp <- emp[!vapply(emp, se_row_curved, NA, fit = fit, p = p, u = u)]
    }
    why[emp] <- "flat"
    src[emp] <- "row"
  }
  # a zero diagonal beside a row that is not empty: some combination
  # with another parameter curves downward
  why[why == "" & (diag(H) == 0) %in% TRUE] <- "concave"
  V <- matrix(0, np, np)
  # the removed rows are directions a prediction must not move along
  out_rows <- which(why %in% c("flat", "nonfinite", "concave"))
  null <- diag(1, np)[, out_rows, drop = FALSE]
  free <- which(why == "")
  ev <- numeric(0)
  remeasured <- FALSE
  flat <- NULL
  ritz_flat <- NULL
  # the rest of an ill-conditioned design in its own coordinates, where
  # the eigenvalues below are rounding (se_reparam_cov())
  rp <- if (length(free) >= 2L && length(free) < np && !NCOL(joint)) {
    se_reparam_cov(fit, H, p, free)
  }
  if (!is.null(rp)) {
    V[free, free] <- rp$V[free, free]
    sc <- rep(NA_real_, np)
    sc[free] <- sqrt(abs(diag(H)))[free]
    flat <- list(cols = integer(0), scale = sc, tol = NA_real_,
                 dscale = sqrt(abs(diag(H))))
    lost <- why != ""
    shown <- V
    shown[lost, ] <- NaN
    shown[, lost] <- NaN
    return(list(V = V, shown = shown,
                lost = stats::setNames(why[lost], nm[lost]), null = null,
                flat = flat, tier = 3L, ev = rp$ev, remeasured = FALSE,
                root = rp$root, flat_src = se_flat_src_of(why, src, nm)))
  }
  if (length(free)) {
    Hf <- H[free, free, drop = FALSE]
    Df <- sqrt(abs(diag(Hf)))
    # The split of two group terms on the same columns is flat by the
    # design (re_alias_outer()), so it is taken out before the
    # decomposition: a difference Hessian reads it at up to 2.7e-6 of the
    # largest, of either sign, and mixes it with the directions the data
    # determine. One that moves a parameter removed above is not taken,
    # since with that parameter held there is no split
    Qa <- NULL
    al <- tryCatch(re_alias_outer(fit), error = keep_missing(NULL))
    if (NCOL(al) && NROW(al) == np) {
      al <- al[, colSums(al[-free, , drop = FALSE] != 0) == 0, drop = FALSE]
      qa <- qr(al[free, , drop = FALSE] * Df)
      if (qa$rank && qa$rank < length(free)) {
        Qa <- qr.Q(qa, complete = TRUE)
      }
    }
    e <- if (is.null(Qa)) {
      eigen(Hf / outer(Df, Df), symmetric = TRUE)
    } else {
      C <- Qa[, -seq_len(qa$rank), drop = FALSE]
      Qa <- Qa[, seq_len(qa$rank), drop = FALSE]
      A <- crossprod(C, (Hf / outer(Df, Df)) %*% C)
      e <- eigen((A + t(A)) / 2, symmetric = TRUE)
      list(values = c(e$values, numeric(ncol(Qa))),
           vectors = cbind(C %*% e$vectors, Qa))
    }
    alias_k <- length(e$values) + 1L - seq_len(NCOL(Qa))
    ev <- e$values
    big <- max(abs(ev))
    Es <- E[free, free, drop = FALSE] / outer(Df, Df)
    # each direction against its own noise, ||Es v_k||, which bounds how
    # far the noise can move that eigenvalue. The norm of the whole
    # block's noise did not: on (1 + x | g2) with no g2 variation and a
    # 40-level factor it was 0.033, above the identified intercept-
    # against-contrasts eigenvalue of 0.022 whose own noise is 0.0012,
    # and the intercept and 39 contrasts lost SEs lme4 reports (RB4)
    # Computed only where it can decide anything: ||Es v|| is at most
    # ||Es||_F, so a direction whose eigenvalue is above three times that
    # and above se_ridge_screen of the largest is kept whatever its own
    # noise, and its product costs as much as the decomposition (13.5 s
    # of 46 on a 2051-coefficient bernoulli fit)
    nk <- rep(sqrt(sum(Es^2)), length(ev))
    ask <- which(ev <= max(se_ridge_screen * big, se_dir_mult * nk[1L]))
    if (length(ask)) {
      nk[ask] <- sqrt(colSums((Es %*% e$vectors[, ask, drop = FALSE])^2))
    }
    thr <- pmax(se_flat_tol * big, se_dir_mult * nk)
    # once the empty, bound and non-finite rows are out, a positive
    # definite remainder is inverted as it is
    keep <- if (min(ev) > se_flat_tol * big) rep(TRUE, length(ev)) else {
      ev > thr
    }
    keep[alias_k] <- FALSE
    # A ridge the likelihood is flat along, beside a direction it curves
    # along weakly, is judged on the likelihood measured on the ridge's
    # floor (se_ridge_ritz()), not on the Hessian's eigenvectors: on
    # test-se-tier.R's c0 + exp(a)^k the flat direction (true eigenvalue
    # 0) sits 9e-7 below c0's (real, its SE 69 with k held), and the
    # Hessian's noise mixed the two by 7e-3, so whether theta_1 or c0 was
    # named changed with the draw. Asked of the small directions that
    # load on a parameter outside a primary linear predictor, as
    # se_ridge_curvature() is, when there are two or more of them. One
    # alone cannot be mixed with another, and keeps its verdicts: on
    # test-latres.R's cancelling ARMA roots (ar at 1 - 1e-6, ma at
    # -0.999) the one small direction read a curvature of 2.7e-4 on the
    # floor, so the limit lost its NaN and its message
    nonlin <- !se_linear_pars(fit)[free]
    ritz_k <- integer(0)
    ritz_all <- integer(0)
    ritz_nz <- integer(0)
    if (any(nonlin)) {
      # a direction that curves downward beyond its noise is not a ridge
      # but an ascent, which se_line_probe() asks about below: on the
      # binomial Michaelis-Menten run to K = 1e8 (test-nl-start.R) the
      # likelihood still rises along it
      small <- setdiff(which(ev <= se_ridge_screen * big & ev >= -thr),
                       alias_k)
      small <- small[vapply(small, function(k) {
        sqrt(sum(e$vectors[nonlin, k]^2)) > se_ridge_nonlin
      }, NA)]
      small <- small[order(ev[small])][seq_len(min(length(small),
                                                   se_span_max))]
      rz <- if (length(small) >= 2L && length(small) < length(ev)) {
        se_ridge_ritz(fit, p, free, e, Df, small, keep)
      }
      if (!is.null(rz)) {
        e$vectors[, small] <- rz$vectors
        ev[small] <- e$values[small] <- rz$values
        nk[small] <- rz$noise
        thr[small] <- pmax(se_flat_tol * big, se_dir_mult * rz$noise)
        keep[small] <- ev[small] > thr[small]
        # A direction it keeps is decided; one it does not goes to the
        # step test and the re-measurement below as any other, with the
        # vector it measured. Its own error cannot tell a ridge from weak
        # real curvature: the ridge reads 1e-12 to 2.4e-10 against an
        # error of 7e-11, and so does a raw polynomial's weakest direction
        # (test-se-reparam.R), which is real, as the step test confirms
        # and a straight step off the curved ridge does not
        ritz_k <- small[keep[small]]
        ritz_all <- small
        ritz_nz <- small[!keep[small] & abs(ev[small]) <= rz$noise]
      }
    }
    # A small positive eigenvalue can be real curvature: a raw polynomial
    # of degree 5 on [1, 2] has one at 1e-11 of the largest, and lm()
    # and lme4 report every standard error of it. With (1 | g) and degree
    # 6 the finite-difference eigenvalue is 2.1e-13 of the largest
    # against an asymmetry noise of 1.9e-12, and sdreport()'s inverse
    # still matched lme4's standard errors to 0.4 percent,
    # so the noise bound
    # cannot decide it. A step along the direction that the quadratic
    # model says loses 2 * grad_tol of log-likelihood does: a ridge loses
    # nothing (se_curvature_real()). Below 100 machine epsilons of the
    # largest the eigenvalue itself has no digits left to trust.
    try_k <- setdiff(which(!keep & ev > 100 * .Machine$double.eps * big),
                     ritz_k)
    for (k in try_k) {
      keep[k] <- se_curvature_real(fit, p, free, e$vectors[, k] / Df, ev[k])
    }
    # A small eigenvalue above that can still sit on a ridge the
    # likelihood is flat along: off the ridge's floor by the optimizer's
    # tolerance, the curvature across a curved ridge leaks into the
    # Hessian along it (c0k at 1.3e-5, a + exp(b) at up to 8.7e-7).
    # The curvature measured on the ridge's
    # floor tells them apart (se_ridge_curvature()); where it is no
    # larger than the threshold above, the step test decides, at the
    # step that curvature calls for. Only a direction that loads on a
    # parameter outside a primary linear predictor can be such a ridge
    # (se_linear_pars()); the others are not asked, which spared a
    # calendar-year covariate on 1e5 rows 8 gradients of the Laplace
    # objective.
    ridge_k <- setdiff(which(keep & ev <= se_ridge_screen * big),
                       c(try_k, ritz_k))
    ridge_k <- ridge_k[vapply(ridge_k, function(k) {
      sqrt(sum(e$vectors[nonlin, k]^2)) > se_ridge_nonlin
    }, NA)]
    for (k in ridge_k[order(ev[ridge_k])]) {
      c0 <- se_ridge_curvature(fit, p, free, e, Df, k, keep)
      if (!is.finite(c0) || c0 > thr[k]) next
      keep[k] <- c0 > 100 * .Machine$double.eps * big &&
        se_curvature_real(fit, p, free, e$vectors[, k] / Df, c0)
    }
    # Directions along which a linear predictor's design is exactly
    # flat (se_design_null()), in this block's metric. They are named
    # and tested exactly below, and a removed direction that lies in
    # them needs no measurement. Asked only when a direction was
    # removed, since it decomposes the designs.
    Nd <- if (any(!keep) || length(se_mo_gaps(fit))) {
      tryCatch(se_design_null(fit), error = function(e) NULL)
    }
    Qd <- NULL
    if (NCOL(Nd)) {
      Qs <- Nd[free, , drop = FALSE] * Df
      if (any(Qs != 0)) Qd <- qr.Q(qr(Qs))
    }
    if (!is.null(Qa)) Qd <- qr.Q(qr(cbind(Qa, Qd)))
    in_design <- function(k) {
      !is.null(Qd) && sum(crossprod(Qd, e$vectors[, k])^2) > 0.99
    }
    # An exactly flat direction is removed whatever the Hessian measured
    # along it: a mo() simplex split by a category no row is in curves by
    # 3e-9 of the largest at a stop the optimizer's tolerance away from
    # the floor of that curved ridge, above se_flat_tol, and the ridge
    # rule read 1.6 times its threshold there, so 8 of 160 such fits kept
    # zeta SEs up to 949 in silence on 0.70.0
    if (!is.null(Qd) && any(keep)) {
      kk <- which(keep)
      keep[kk[vapply(kk, in_design, NA)]] <- FALSE
    }
    # A removed direction the objective was never asked about (its
    # eigenvalue is below the digits the Hessian has, or within its
    # noise of zero and not positive) may be real curvature the
    # finite-difference Hessian cannot resolve, and the kept directions
    # next to it may be mixed with it. The Hessian on their span is
    # measured again by second differences of the objective
    # (se_span_remeasure()): on a degree-7 raw polynomial with (1 | g)
    # the directions at 8.9e-15 and 1.37e-11 of the largest are real,
    # and the standard errors come within 10 percent of lmer()'s, where
    # 0.69.0 kept five at 0.05 to 0.12 times lmer()'s.
    # A direction the step test
    # confirmed is never removed on the Hessian's word.
    rescued <- try_k[keep[try_k]]
    unmeas <- which(!keep & ev <= 100 * .Machine$double.eps * big &
                      ev >= -thr)
    # So is one that the ridge's floor read within that reading's own error
    # and the step test refused: the noise sized its step. On
    # test-se-reparam.R's polynomial beside 0.05 exp(-k z) a curvature of
    # 4.6e-13 read 1.2e-12 to 2.3e-12 on 5 of 20 draws, the step was too
    # short to lose what the test asks, and up to five standard errors
    # were lost at the maximum; the draws that read below zero kept them.
    # One the step test passed keeps its reading: measured again over the
    # longer step, a gen_extreme_value() fit at xi = -1 took standard
    # errors 29 percent below the exact ones it had
    unmeas <- union(unmeas, ritz_nz[!keep[ritz_nz]])
    unmeas <- setdiff(unmeas[!vapply(unmeas, in_design, NA)], ritz_k)
    S <- union(unmeas, rescued)
    if (length(unmeas) && length(S) <= se_span_max) {
      sp <- se_span_remeasure(fit, p, free, e, Df, S)
      if (!is.null(sp)) {
        remeasured <- TRUE
        e$vectors[, S] <- sp$vectors
        ev[S] <- e$values[S] <- sp$values
        keep[S] <- sp$confirmed
        nk[S] <- sqrt(colSums((Es %*% sp$vectors)^2))
        # what the objective measured is not the Hessian's noise
        thr[S] <- se_flat_tol * big
        thr[S[sp$confirmed]] <- 0
      }
    }
    # A combination of coefficients run off together (se_edge_limit())
    # is removed whatever its curvature: the probe measured the ray, and
    # its eigenvalue sits just above the flat threshold where the run
    # stopped early (a treatment-coded `zi ~ f` with level a all zero,
    # 2e-8 of the largest). The eigenvector it is closest to stands for
    # it, which a run far along it puts within a few degrees.
    joint_k <- integer(0)
    for (k in seq_len(NCOL(joint))) {
      w <- joint[, k]
      if (any(w[-free] != 0)) next
      ws <- w[free] * Df
      ws <- ws / sqrt(sum(ws^2))
      cs <- abs(drop(crossprod(e$vectors, ws)))
      kk <- which.max(cs)
      if (cs[kk] > se_joint_cos) {
        keep[kk] <- FALSE
        joint_k <- c(joint_k, kk)
      }
    }
    # A curvature the objective confirms below machine epsilon of the
    # largest cannot be held beside the others in one double-precision
    # covariance. Its own measurement is accurate (kept
    # beside the covariance, the SEs were 1.000 to 1.020 times exact on
    # the routes that added it), but every consumer that reads the
    # matrix whole (emmeans, marginaleffects, vcov() itself, an ordinal
    # fit's category route) then got 0.3 to 255929 times the true SE in
    # silence. So, as in
    # 0.69.0, the parameters it carries get no SE, and neither does a
    # prediction that reads them. The design is identified, so the
    # reason is "illcond", not "flat": a parameter whose variance such
    # a direction carries more than `se_ill_share` of. Accurate SEs on
    # such designs are filed.
    ill <- which(keep & ev < .Machine$double.eps * big)
    ill_on <- logical(length(free))
    if (length(ill)) {
      kk <- which(keep)
      vt <- drop(e$vectors[, kk, drop = FALSE]^2 %*% (1 / ev[kk]))
      vi <- drop(e$vectors[, ill, drop = FALSE]^2 %*% (1 / ev[ill]))
      # a loading below sqrt(se_flat_tol) is at the precision of the
      # directions themselves, and divided by a curvature this small any
      # noise is a large share: on the degree-8 polynomial the share
      # alone took sigma's SE, though a gaussian model's sigma has no
      # loading on its coefficients' directions
      ld <- sqrt(rowSums(e$vectors[, ill, drop = FALSE]^2))
      ill_on <- vi > se_ill_share * vt & ld > sqrt(se_flat_tol)
      keep[ill] <- FALSE
    }
    rem <- setdiff(which(!keep), ill)
    gap <- if (any(keep) && length(rem)) {
      min(ev[keep]) - max(ev[rem])
    } else big
    # The removed subspace's own noise, ||Es V_rem||, over the gap bounds
    # its angle to the true one (Davis and Kahan's sin-theta theorem in
    # its residual form). The norm of the whole block's noise bounds it
    # no better and is ruled by the largest directions: on the degree-7
    # polynomial it was 6.5e-8 against 3.4e-12 on the two smallest.
    tau <- max(sqrt(se_flat_tol),
               se_noise_mult * sqrt(sum(nk[rem]^2)) / max(gap, 1e-300))
    neg <- rem[ev[rem] < -thr[rem]]
    flat_k <- setdiff(rem, neg)
    conc <- vapply(neg, function(k) {
      se_line_probe(fit, p, free, e$vectors[, k] / Df, ev[k])
    }, NA)
    dominant <- function(k) {
      a <- abs(e$vectors[, k])
      a >= se_dominant * max(a)
    }
    mark <- character(length(free))
    msrc <- character(length(free))
    # confirmed ascents first, so a parameter on one is called concave
    for (k in neg[order(!conc)]) {
      on <- dominant(k) & mark == ""
      mark[on] <- if (conc[match(k, neg)]) "concave" else "flat"
      if (!conc[match(k, neg)]) msrc[on] <- "neg"
    }
    # The flat subspace splits in two: the part a design makes exactly
    # flat, known exactly, and the rest, known only to the Hessian's
    # precision.
    Fr <- e$vectors[, flat_k, drop = FALSE]
    dq <- NULL
    if (length(flat_k) && !is.null(Qd)) {
      dq <- Qd[, colSums(crossprod(Fr, Qd)^2) > 0.5, drop = FALSE]
      if (NCOL(dq)) {
        Fr <- Fr - dq %*% crossprod(dq, Fr)
        sv <- svd(Fr)
        Fr <- sv$u[, sv$d > 0.5, drop = FALSE]
      }
    }
    if (NCOL(dq)) {
      # every parameter the exact direction moves, by its exact loading
      pd <- sqrt(rowSums(dq^2))
      on <- pd > se_pred_tol * max(pd) & mark == ""
      mark[on] <- "flat"
      msrc[on] <- "design"
      Nx <- matrix(0, np, NCOL(dq))
      Nx[free, ] <- dq / Df
      null <- cbind(null, Nx)
    }
    flat_tol <- NA_real_
    if (NCOL(Fr)) {
      # one threshold for a parameter and for a prediction (jc_nonest())
      # where tau bounds the subspace's error; where it says nothing
      # (above half the largest projection), the parameters that carry
      # the direction are named and a prediction that reads any of them
      # gets none, as in 0.69.0: the cap is a rule for naming
      # parameters, not an error bound, and a hypothesis 0.12 off an
      # exact alias passed under it
      proj <- sqrt(rowSums(Fr^2))
      flat_tol <- min(tau, se_dominant * max(proj))
      on <- proj > flat_tol & mark == ""
      mark[on] <- "flat"
      msrc[on] <- "subspace"
      # a parameter on a combination run off together (se_edge_limit()) is
      # at the end of its range, not undetermined by the data
      if (length(joint_k)) {
        jl <- sqrt(rowSums(e$vectors[, joint_k, drop = FALSE]^2))
        msrc[on & jl > flat_tol] <- "joint"
      }
    }
    mark[ill_on & mark == ""] <- "illcond"
    why[free[mark != ""]] <- mark[mark != ""]
    src[free[mark != ""]] <- msrc[mark != ""]
    capped <- NCOL(Fr) > 0L && tau > flat_tol
    # An "illcond" parameter is lost as a row is: a prediction that
    # reads it at all gets no SE. Its direction alone would not do:
    # inside the data's range a prediction's cosine with it is 1e-10,
    # far below se_pred_tol, and yet the direction carries most of its
    # variance
    ic <- free[mark == "illcond"]
    if (length(ic)) null <- cbind(null, diag(1, np)[, ic, drop = FALSE])
    if (length(neg) || capped) {
      # a downward direction (or a flat one whose error is not bounded)
      # stands for the parameters it named; the small loading of a
      # parameter that keeps its standard error is not part of it, or
      # every prediction through that parameter would lose its band
      # (mo() seed 12: zeta1_2 at 0.022 on zeta2_2's concave direction
      # took every conditional_effects() band)
      Vr <- cbind(e$vectors[, neg, drop = FALSE], if (capped) Fr)
      Vr[mark == "", ] <- 0
      Vr <- Vr[, colSums(Vr^2) > 0, drop = FALSE]
      Nk <- matrix(0, np, NCOL(Vr))
      Nk[free, ] <- Vr / Df
      null <- cbind(null, Nk)
    }
    if (NCOL(Fr) && !capped) {
      # A flat direction is kept whole, with the loadings of parameters
      # that keep their standard error: the likelihood is flat along the
      # whole of it and not along a part.
      # jc_nonest() reads it as a subspace in this metric with the
      # threshold that decided the parameters, which tau makes an error
      # bound here.
      Nf <- matrix(0, np, NCOL(Fr))
      Nf[free, ] <- Fr / Df
      sc <- rep(NA_real_, np)
      sc[free] <- Df
      flat <- list(cols = NCOL(null) + seq_len(NCOL(Fr)), scale = sc,
                   tol = flat_tol)
      null <- cbind(null, Nf)
    }
    # `lazy`: the caller keeps its own inverse unless something is lost,
    # and this product costs as much as the decomposition
    if (any(keep) && !(lazy && all(why == "") && !remeasured)) {
      U <- e$vectors[, keep, drop = FALSE]
      Vf <- U %*% (t(U) / ev[keep])
      if (NCOL(dq)) {
        # the exact directions replace the measured ones they stand for:
        # the inverse on the complement of everything removed
        Rm <- cbind(dq, Fr, e$vectors[, c(neg, ill), drop = FALSE])
        qm <- qr(Rm)
        C <- qr.Q(qm, complete = TRUE)[, -seq_len(qm$rank), drop = FALSE]
        if (NCOL(C)) {
          A <- e$vectors %*% (ev * t(e$vectors))
          Ac <- crossprod(C, A %*% C)
          Vc <- tryCatch(solve((Ac + t(Ac)) / 2), error = function(e) NULL)
          if (!is.null(Vc) && all(is.finite(Vc))) Vf <- C %*% Vc %*% t(C)
        }
      }
      V[free, free] <- Vf / outer(Df, Df)
      if (length(ill)) {
        # The optimizer's gradient test cannot see how far short it
        # stopped where the curvature is this small: on degree-8 fits
        # at code 0 a Newton step gains up to 4.5 of log-likelihood,
        # along the ill-conditioned direction and the weak ones beside
        # it, and the gain stated was 0.97 to 1.09 times the true
        # shortfall on every such fit.
        # The
        # message says so (se_lost_clauses()). g' V g / 2 over the kept
        # covariance and the direction, which is what a Newton step
        # gains; only the message reads it
        g <- tryCatch(se_quiet(as.numeric(fit_outer_gr(fit, p))),
                      error = function(e) NULL)
        if (length(g) == np && all(is.finite(g)) &&
              is.environment(fit$cache)) {
          di <- e$vectors[, ill, drop = FALSE] / Df
          fit$cache$se_ill_gain <- (sum(g * (V %*% g)) +
                                      sum(drop(g[free] %*% di)^2 /
                                            ev[ill])) / 2
        }
      }
    }
    # What jc_nonest() reads besides `null`: the flat subspace's columns
    # (when tau bounds it) and the unit-diagonal scaling of every outer
    # parameter, in which it measures every cosine, so that a verdict
    # does not depend on the optimizer's units
    dsc <- sqrt(abs(diag(H)))
    flat <- c(flat %||% list(cols = integer(0), scale = {
      sc <- rep(NA_real_, np)
      sc[free] <- Df
      sc
    }, tol = NA_real_), list(dscale = dsc))
    # the directions the Rayleigh-Ritz step measured and that stayed
    # removed: the convergence check asks the objective along these, and
    # along nothing else, where its quadratic model fails
    # (headroom_checked())
    rf <- setdiff(ritz_all, which(keep))
    if (length(rf)) {
      ritz_flat <- matrix(0, np, length(rf))
      ritz_flat[free, ] <- e$vectors[, rf, drop = FALSE] / Df
    }
  }
  lost <- why != ""
  shown <- V
  shown[lost, ] <- NaN
  shown[, lost] <- NaN
  # `ev` is kept for diagnosis: the spectrum the verdicts were read from
  list(V = V, shown = shown, lost = stats::setNames(why[lost], nm[lost]),
       null = null, flat = flat, tier = 3L, ev = ev, remeasured = remeasured,
       ritz_flat = ritz_flat, flat_src = se_flat_src_of(why, src, nm))
}

#' Where each parameter tier 3 lost as "flat" came from: "edge" (a log
#' sd at its edge, se_edge_sd()), "row" (an empty row), "neg" (a
#' downward direction the line probe did not confirm), "design" (a
#' direction a design makes exactly flat, se_design_null()) or
#' "subspace" (the flat subspace of the decomposition). Only the last
#' two are directions the data do not determine (se_report()).
#'
#' @noRd
se_flat_src_of <- function(why, src, nm) {
  f <- why == "flat"
  stats::setNames(src[f], nm[f])
}

#' The noise of the finite-difference outer Hessian of a fit with random
#' effects, when the caller did not keep it: rebuilt, only when tier 3
#' is reached, at the cost of the Hessian itself.
#'
#' @noRd
fd_hessian_noise <- function(fit) fit_outer_hessian(fit)$E

#' Is a direction of negative curvature a real ascent? One step each
#' way along it, sized so that the quadratic model predicts a gain of
#' twice `grad_tol` in log-likelihood; the direction counts as concave
#' when the better step really gains more than `grad_tol`. On a
#' finite-difference Hessian a near-zero standard deviation's row turns
#' into an eigenvalue of -0.16 to -10.6 that the objective does not
#' follow (at most 1.2e-8 along it).
#'
#' @noRd
se_line_probe <- function(fit, p, free, dir_free, lambda) {
  tol <- fit$control$grad_tol %||% 1e-3
  obj <- fit$obj
  saved <- obj_state_save(obj)
  on.exit(obj_state_restore(obj, saved), add = TRUE)
  d <- numeric(length(p))
  d[free] <- dir_free * sqrt(4 * tol / abs(lambda))
  f0 <- tryCatch(obj$fn(p), error = function(e) NA_real_)
  fu <- tryCatch(obj$fn(p + d), error = function(e) NA_real_)
  fd <- tryCatch(obj$fn(p - d), error = function(e) NA_real_)
  # both steps can leave the domain (c0 + exp(a)^k seeds 4 and 8), and
  # min() of nothing warns "no non-missing arguments"
  best <- c(fu, fd)[is.finite(c(fu, fd))]
  gain <- if (length(best)) f0 - min(best) else NA_real_
  is.finite(gain) && gain > tol
}

#' Is a small positive eigenvalue real curvature? Symmetric second
#' differences along its direction, `c(t) = f(p + t) + f(p - t) - 2 f(p)`,
#' at a full step sized so that the quadratic model predicts a loss of
#' twice `grad_tol` each way (`c` = 4 `grad_tol`) and at half of it. The
#' curvature is real when `c(full)` is at least 2 `grad_tol` and
#' `c(full) / c(half)` is between 3 and 5.5 (a quadratic gives 4).
#'
#' Symmetric, because the fit need not be stationary along a weak
#' direction: on a poisson pair at a correlation of 1 - 5e-11 the
#' gradient's linear term moved the two full steps by +0.072 and -0.068
#' against a curvature loss of 0.002, and a rule on each side's own loss
#' took the standard errors of 20 of 20 identified fits, which glm()
#' reports. The
#' second difference cancels that term. The ratio keeps out a straight
#' step off a curved ridge, which loses as the fourth power of the step
#' (ratio 16): on c0 + exp(a)^k with a ~ 1 + (1 | g), seed 77, the ridge
#' direction lost 5.6e-3 at a ratio of 15.5, while the objective moved
#' at most 5.2e-11 along the ridge itself. Along a straight
#' ridge the likelihood does not move, and a step that leaves the
#' domain is not a confirmation.
#'
#' @noRd
se_curvature_real <- function(fit, p, free, dir_free, lambda) {
  tol <- fit$control$grad_tol %||% 1e-3
  obj <- fit$obj
  saved <- obj_state_save(obj)
  on.exit(obj_state_restore(obj, saved), add = TRUE)
  d <- numeric(length(p))
  d[free] <- dir_free * sqrt(4 * tol / lambda)
  f <- function(x) tryCatch(se_quiet(obj$fn(x)), error = function(e) NA_real_)
  f0 <- f(p)
  full <- f(p + d) + f(p - d) - 2 * f0
  half <- f(p + d / 2) + f(p - d / 2) - 2 * f0
  r <- full / half
  all(is.finite(c(full, half, r))) && full >= 2 * tol &&
    r > se_quad_lo && r < se_quad_hi
}

#' The curvature of the likelihood along the small eigenvector `k` of
#' the unit-diagonal Hessian `e` over `free`, corrected for a curved
#' ridge: the Hessian along the direction, measured again where the
#' other directions are stationary and extrapolated to a step of zero.
#'
#' At a point on a ridge the likelihood is flat along, the curvature
#' along the ridge is zero. A fit stops within the optimizer's tolerance
#' of the ridge, and there the gradient across a curved ridge leaks into
#' the Hessian along it: `a + exp(b)` showed eigenvalues up to 8.7e-7 and
#' c0k up to 1.3e-5, which no threshold on the
#' eigenvalue tells from real curvature. Two corrections take the leak
#' out. Newton steps on the other directions (those kept with a larger
#' eigenvalue, the Hessian held) move the estimate onto the ridge's
#' floor. The curvature along the direction is then read from central
#' differences of the gradient at 0.001 and 0.01 unit-diagonal steps; a
#' straight line leaves a curved ridge, so that curvature grows as the
#' square of the step there and not on real curvature, and the two
#' differences are extrapolated to a step of zero. On `a + exp(b)` seed 4
#' the eigenvalue 8.7e-7 becomes about 1e-11, while a raw polynomial of
#' degree 5 and a poisson pair at a correlation of 1 - 5e-9 keep theirs
#' (5.4e-11 to 7.1e-11 and 4.0e-9 to 5.6e-9, unchanged to three digits).
#'
#' Returns the corrected curvature, NA when a gradient is not finite.
#'
#' @noRd
se_ridge_curvature <- function(fit, p, free, e, Df, k, keep) {
  obj <- fit$obj
  saved <- obj_state_save(obj)
  on.exit(obj_state_restore(obj, saved), add = TRUE)
  vk <- e$vectors[, k]
  oth <- which(keep & seq_along(keep) != k & e$values > e$values[k])
  U <- e$vectors[, oth, drop = FALSE]
  lo <- e$values[oth]
  # the gradient in the unit-diagonal coordinates
  g <- function(x) {
    r <- tryCatch(se_quiet(as.numeric(obj$gr(x)))[free] / Df,
                  error = function(e) NULL)
    if (length(r) == length(free) && all(is.finite(r))) r
  }
  crit <- function(gs) sum(drop(crossprod(U, gs))^2 / lo)
  x <- p
  gx <- g(x)
  if (is.null(gx)) return(NA_real_)
  if (length(oth)) {
    cx <- crit(gx)
    for (it in seq_len(se_ridge_iter)) {
      y <- x
      y[free] <- x[free] - drop(U %*% (drop(crossprod(U, gx)) / lo)) / Df
      gy <- g(y)
      if (is.null(gy)) break
      cy <- crit(gy)
      if (!(cy < cx)) break
      x <- y
      gx <- gy
      cx <- cy
    }
  }
  curv <- function(h) {
    d <- numeric(length(p))
    d[free] <- h * vk / Df
    gp <- g(x + d)
    gm <- g(x - d)
    if (is.null(gp) || is.null(gm)) return(NA_real_)
    sum((gp - gm) * vk) / (2 * h)
  }
  c1 <- curv(se_ridge_step)
  c2 <- curv(10 * se_ridge_step)
  # On a ridge the polish takes most of the eigenvalue away at the small
  # step (2.5e-9 against 8.7e-7 on a + exp(b) seed 4; 1.7e-8 against
  # 7.2e-8 on a mo() simplex with an unobserved category, seed 3 with
  # age). Where it does not, the direction curves as the eigenvalue
  # says, and a likelihood that changes its shape within the larger step
  # must not be extrapolated: frmtmb.eam's LBA fit with a wall 0.3 units
  # along its smallest direction (eigenvalue 0.0020) read 0.0020 and
  # 0.0024 at these steps and 5.2 at ten times the larger one
  if (!is.finite(c1) || c1 > se_ridge_shrink * e$values[k]) return(c1)
  (100 * c1 - c2) / 99
}

#' The unit-diagonal Hessian on the span of the small directions `S` of
#' `e`, measured on the ridge's floor, and its eigen-decomposition there
#' (a Rayleigh-Ritz step).
#'
#' The larger directions (kept, outside `S`) are first made stationary by
#' Newton steps with the Hessian held, as in se_ridge_curvature(). The
#' Hessian times each direction of `S` is then read from central
#' differences of the gradient at steps of `se_ridge_step` and ten times
#' it, extrapolated to a step of zero, and projected on `S`. A ridge
#' gives an eigenvalue of zero to the precision of the gradient, a real
#' direction its curvature, whatever the finite-difference Hessian's noise
#' was. On test-se-tier.R's ridge, 41 draws with y moved by a few ulps:
#' the flat eigenvalue reads 1e-12 to 2.4e-10 against c0's 8.85e-7, and
#' the flat direction matches the invariance's tangent to 1e-6, where the
#' Hessian's own eigenvector was 7e-3 off.
#'
#' `noise` is the measurement's own error bound: half the asymmetry of
#' the projected matrix plus what the extrapolation moved it by, the part
#' of the change that is not quadratic (spectral norms).
#'
#' Where every eigenvalue is more than `se_ridge_shrink` of the Hessian's,
#' in order, there is no ridge to take apart, and the Hessian's directions
#' and curvatures stand, as in se_ridge_curvature(). On a
#' gen_extreme_value() fit at xi = -1 the steps read 7.0e-4 where the
#' curvature is 1.05e-3, and the standard errors were 9 percent too large.
#'
#' Returns `list(values, vectors, noise)` (vectors as columns of the free
#' block, unit length), or NULL when a gradient is not finite or there is
#' no ridge.
#'
#' @noRd
se_ridge_ritz <- function(fit, p, free, e, Df, S, keep) {
  obj <- fit$obj
  saved <- obj_state_save(obj)
  on.exit(obj_state_restore(obj, saved), add = TRUE)
  oth <- setdiff(which(keep & e$values > max(e$values[S])), S)
  U <- e$vectors[, oth, drop = FALSE]
  lo <- e$values[oth]
  g <- function(x) {
    r <- tryCatch(se_quiet(as.numeric(obj$gr(x)))[free] / Df,
                  error = function(e) NULL)
    if (length(r) == length(free) && all(is.finite(r))) r
  }
  crit <- function(gs) sum(drop(crossprod(U, gs))^2 / lo)
  x <- p
  gx <- g(x)
  if (is.null(gx)) return(NULL)
  if (length(oth)) {
    cx <- crit(gx)
    for (it in seq_len(se_ridge_iter)) {
      y <- x
      y[free] <- x[free] - drop(U %*% (drop(crossprod(U, gx)) / lo)) / Df
      gy <- g(y)
      if (is.null(gy)) break
      cy <- crit(gy)
      if (!(cy < cx)) break
      x <- y
      gx <- gy
      cx <- cy
    }
  }
  V <- e$vectors[, S, drop = FALSE]
  hv <- function(v, h) {
    d <- numeric(length(p))
    d[free] <- h * v / Df
    gp <- g(x + d)
    gm <- g(x - d)
    if (is.null(gp) || is.null(gm)) return(NULL)
    (gp - gm) / (2 * h)
  }
  W1 <- W2 <- matrix(0, NROW(V), NCOL(V))
  for (i in seq_len(NCOL(V))) {
    w1 <- hv(V[, i], se_ridge_step)
    w2 <- hv(V[, i], 10 * se_ridge_step)
    if (is.null(w1) || is.null(w2)) return(NULL)
    W1[, i] <- w1
    W2[, i] <- w2
  }
  B1 <- crossprod(V, W1)
  B <- crossprod(V, (100 * W1 - W2) / 99)
  Bs <- (B + t(B)) / 2
  nz <- norm(abs(B - t(B)) / 2, "2") + norm(B1 - B, "2")
  eb <- eigen(Bs, symmetric = TRUE)
  # No ridge among them, so the Hessian's own reading stands: the steps
  # above are long for a likelihood with a wall near the point, whose
  # curvature they misread by their own length
  if (min(e$values[S]) > 0 &&
        all(eb$values > se_ridge_shrink * sort(e$values[S], TRUE))) {
    return(NULL)
  }
  list(values = eb$values, vectors = V %*% eb$vectors,
       noise = rep(nz, NCOL(V)))
}

#' The fraction of the eigenvalue below which se_ridge_curvature()
#' reads the small step's curvature as a ridge's.
#'
#' @noRd
se_ridge_shrink <- 0.5

#' The fraction of the largest at or below which se_tier3() corrects a
#' kept eigenvalue for a curved ridge (se_ridge_curvature()). The curved
#' ridges of the attack set stop at 1.4e-5.
#'
#' @noRd
se_ridge_screen <- 1e-3

#' The loading on parameters outside the primary linear predictors
#' (se_linear_pars()) below which se_tier3() does not ask
#' se_ridge_curvature() about a direction (the norm of the direction's
#' unit-diagonal loadings on them).
#'
#' @noRd
se_ridge_nonlin <- 0.1

#' The Newton steps se_ridge_curvature() takes at most, and its smaller
#' gradient step in unit-diagonal units (the larger is ten times it).
#'
#' @noRd
se_ridge_iter <- 20L

#' @noRd
se_ridge_step <- 0.001

#' The outer positions of a linear predictor's coefficients, or `NULL`
#' when they are not outer parameters (beta under REML or profiling, a
#' nonlinear body without coefficients of its own).
#'
#' @noRd
se_lp_outer_pos <- function(fit, lp, om = outer_par_map(fit)) {
  idx <- lp[["idx"]]
  par <- lp[["par"]]
  if (!length(idx) || !is.null(lp[["nl_body"]]) ||
        !par %in% c("beta", "betad")) {
    return(NULL)
  }
  pos <- which(om$comp == par)
  if (par == "betad" && length(fx <- fit$frame[["betad_fixed_idx"]])) {
    idx <- match(idx, setdiff(seq_len(max(c(idx, fx))), fx))
  }
  if (anyNA(idx) || max(idx) > length(pos)) return(NULL)
  pos[idx]
}

#' Which outer parameters enter the likelihood linearly: the
#' coefficients of a family's primary linear predictor that is not a
#' nonlinear parameter. Along a direction of those alone the likelihood
#' of a generalized linear model is concave, so there is no curved
#' ridge for se_ridge_curvature() to find.
#'
#' @noRd
se_linear_pars <- function(fit) {
  om <- outer_par_map(fit)
  out <- logical(length(om$names))
  lps <- fit$frame[["linpreds"]] %||% list()
  nlp <- list()
  for (lp in lps) {
    if (!is.null(lp[["nl_body"]])) {
      nlp[[lp[["resp"]]]] <- c(nlp[[lp[["resp"]]]], lp[["nl_pars"]] %||%
                                 character(0))
    }
  }
  for (lp in lps) {
    fam <- fit$spec$responses[[lp[["resp"]]]]$family
    prim <- fam[["primary_dpars"]] %||% "mu"
    if (!lp[["dpar"]] %in% prim || lp[["dpar"]] %in% nlp[[lp[["resp"]]]]) {
      next
    }
    pos <- tryCatch(se_lp_outer_pos(fit, lp, om), error = function(e) NULL)
    out[pos] <- TRUE
  }
  out
}

#' An orthonormal basis, in the outer parameters' natural units, of the
#' directions along which some linear predictor's coefficients change
#' and its fixed design does not: `X d = 0` exactly. The frame drops
#' such columns before the fit, but a smooth's fixed columns join the
#' design after that check: brms's example fit 1 has `s(Age).fx1 =
#' -0.0464 + 0.1900 Age` to 1.3e-16. Along these directions the
#' likelihood is exactly flat, so they need no Hessian at all, and a
#' prediction is estimable when it is orthogonal to them to rounding.
#' The rank uses the frame's own test (design_rank_qr()). A
#' design whose QR would cost more than `se_design_flops`
#' is not decomposed; its alias is then judged by the Hessian alone.
#'
#' The directions a `mo()` simplex is flat along because a category no
#' row is in splits two of its steps (se_mo_null()) join them: they are
#' exact in the same sense.
#'
#' Returns a matrix with one column per direction (none: zero columns).
#'
#' @noRd
se_design_null <- function(fit) {
  om <- outer_par_map(fit)
  np <- length(om$names)
  out <- matrix(0, np, 0L)
  for (lp in fit$frame[["linpreds"]] %||% list()) {
    X <- lp[["X"]]
    if (is.null(X) || NCOL(X) < 2L ||
          as.numeric(NROW(X)) * NCOL(X)^2 > se_design_flops) {
      next
    }
    pos <- tryCatch(se_lp_outer_pos(fit, lp, om), error = function(e) NULL)
    if (length(pos) != NCOL(X)) next
    X <- tryCatch(as.matrix(patch_mo_cols(fit, lp, X)),
                  error = function(e) NULL)
    if (is.null(X) || !all(is.finite(X))) next
    qx <- design_rank_qr(X)
    r <- qx$rank
    p <- NCOL(X)
    if (r >= p) next
    R <- qr.R(qx)
    Z <- rbind(-backsolve(R[seq_len(r), seq_len(r), drop = FALSE],
                          R[seq_len(r), (r + 1L):p, drop = FALSE]),
               diag(1, p - r))
    N <- matrix(0, p, p - r)
    N[qx$pivot, ] <- Z
    # the QR is of the scaled columns, X / s: back to X's coefficients
    s <- sqrt(colSums(X^2) / max(1L, nrow(X)))
    s[!is.finite(s) | !(s > 0)] <- 1
    N <- N / s
    M <- matrix(0, np, p - r)
    M[pos, ] <- N
    out <- cbind(out, M)
  }
  mo_n <- tryCatch(se_mo_null(fit, om), error = function(e) NULL)
  if (NCOL(mo_n) && nrow(mo_n) == np) out <- cbind(out, mo_n)
  if (NCOL(out)) out <- qr.Q(qr(out))
  out
}

#' The interior categories of each `mo()` term that no row the term
#' reads is in: list of `list(mi, gap)`, empty when there is none.
#' Increments `w_c` and `w_(c + 1)` of a simplex enter a row only
#' through their sum when category `c` is not observed (a row at `x`
#' reads `w_1 + ... + w_x`).
#'
#' @noRd
se_mo_gaps <- function(fit) {
  out <- list()
  for (lp in fit$frame[["linpreds"]] %||% list()) {
    for (mi in lp[["mo"]] %||% list()) {
      D <- mi[["D"]] %||% 0L
      codes <- mi[["codes"]]
      if (D < 2L || !length(codes)) next
      rows <- if (is.null(mi[["mult"]])) rep(TRUE, length(codes)) else {
        mi[["mult"]] != 0
      }
      gap <- setdiff(seq_len(D - 1L), unique(codes[rows %in% TRUE]))
      if (length(gap)) out[[length(out) + 1L]] <- list(mi = mi, gap = gap)
    }
  }
  out
}

#' The directions, in the outer parameters' natural units, along which a
#' `mo()` simplex is exactly flat because a category is not observed
#' (se_mo_gaps()): `w_c - w_(c + 1)` carried to the simplex's
#' coordinates through the Jacobian of its chart at the estimates. One
#' column each; none when the coordinates are not outer parameters.
#'
#' @noRd
se_mo_null <- function(fit, om = outer_par_map(fit)) {
  np <- length(om$names)
  out <- matrix(0, np, 0L)
  for (g in se_mo_gaps(fit)) {
    mi <- g$mi
    D <- mi[["D"]]
    pos <- which(om$comp == mi[["zeta"]])
    z <- fit$estimates[[mi[["zeta"]]]]
    if (length(pos) != D - 1L || length(z) != D - 1L) next
    Jw <- RTMB::MakeTape(function(x) mo_simplex(x, mi[["chart"]]),
                         z)$jacobian(z)
    if (!all(is.finite(Jw))) next
    for (c0 in g$gap) {
      dw <- numeric(D)
      dw[c0] <- 1
      dw[c0 + 1L] <- -1
      dz <- tryCatch(qr.solve(Jw, dw), error = function(e) NULL)
      # the chart is singular at a face; the direction is then not one
      # of its coordinates' and is left to the Hessian
      if (is.null(dz) || sum((Jw %*% dz - dw)^2) > 1e-12 * sum(dw^2)) next
      n <- numeric(np)
      n[pos] <- dz
      out <- cbind(out, n)
    }
  }
  out
}

#' Evaluate a probe of the objective with its warnings muffled. A probe
#' steps far from the estimate on purpose, and what the model's own
#' code says there (an ODE solver's "Excessive precision requested" on
#' frmtmb.ode's test-ode-nlf.R, where a ridge is followed to steps of
#' 4^20) is not about the fit.
#'
#' @noRd
se_quiet <- function(expr) {
  withCallingHandlers(expr, warning = function(w) {
    invokeRestart("muffleWarning")
  })
}

#' The curvature of the objective along `d` (natural units, unit length
#' in the unit-diagonal metric) measured by symmetric second differences
#' of the objective itself, at a step that grows by 4 until the change
#' reaches 4 `grad_tol`: the step test's own evaluation, without an
#' eigenvalue to size it. Returns the curvature when the change is
#' quadratic there (full over half step between `se_quad_lo` and
#' `se_quad_hi`), 0 when the objective does not move by 4 `grad_tol`
#' within a step of 4^20 (flat), and NA when a step leaves the domain or
#' the change is not quadratic (a straight step off a curved ridge),
#' neither of which confirms curvature. `fn`, where given, is the
#' objective in the coordinates of `p` (se_axis_measure()).
#'
#' @noRd
se_obj_curv <- function(fit, p, d, fn = NULL) {
  tol <- fit$control$grad_tol %||% 1e-3
  obj <- fit$obj
  fn <- fn %||% function(x) obj$fn(x)
  f <- function(x) tryCatch(se_quiet(fn(x)), error = function(e) NA_real_)
  f0 <- f(p)
  if (!is.finite(f0)) return(NA_real_)
  s <- 1
  for (it in 0:20) {
    full <- f(p + s * d) + f(p - s * d) - 2 * f0
    if (!is.finite(full)) return(NA_real_)
    if (full >= 4 * tol) {
      half <- f(p + s * d / 2) + f(p - s * d / 2) - 2 * f0
      r <- full / half
      ok <- is.finite(r) && r > se_quad_lo && r < se_quad_hi
      return(if (ok) structure(full / s^2, step = s) else NA_real_)
    }
    s <- 4 * s
  }
  0
}

#' A finite-difference Hessian `H` with each row whose diagonal it does
#' not resolve measured again by the objective: `list(H, E)`, or NULL
#' where nothing changes.
#'
#' A row is unresolved when its diagonal is at most `se_axis_mult` times
#' the row's own noise, the largest entry of `E` in it (the asymmetry the
#' run measured), so that its curvature, and whether it is a maximum
#' there, is the noise's. On a cumulative REML fit of x..x^7 with
#' `(1 | g)`, x in `[1, 2]`, the first threshold's diagonal read -3.75e-7,
#' 5.96e-8 and 9.77e-7 on three draws a few ulps apart, against noise of
#' 4.3e-7, 3.2e-7 and 1.8e-7, where the objective's own curvature along
#' it is 1.3069e-9 and the reference's eigenvalue 1.310e-9: the check
#' lost the threshold on the first ("flat") and kept a covariance 750
#' times too narrow along it on the others, coefficient standard errors
#' 0.85 to 0.96 relative off in silence.
#' Such a row is asked of the objective (se_obj_curv()):
#' where its second differences are quadratic and positive, the row
#' becomes `H e_i` by central differences of the gradient at the step
#' that took, and `E` there the difference from the same at half the
#' step, the measurement's own noise. Where the objective is flat along
#' the row, or not quadratic (an sd at 0, a correlation at its bound),
#' the row is left to the verdicts after. A row the Hessian resolves
#' (a positive diagonal above `se_axis_mult` times its noise) is not
#' asked, nor is
#' any row of a Hessian that resolves no row to `se_axis_res` times its
#' noise; one whose measurement does not hold (se_axis_agree) or agrees
#' with the diagonal within the measurement's own noise is left, so such
#' a fit keeps its covariance bit for bit.
#'
#' A row tier 3 would empty whatever its asymmetry says, its largest
#' entry in the optimizer's units at most `se_empty_row`, is asked too:
#' the asymmetry can understate a row's noise, and there may be none to
#' measure it by (the only outer parameter, or a Hessian handed without
#' `E`). A cumulative REML fit of x..x^7 without a group term has its
#' threshold as its only outer parameter, with a curvature of 1.3e-9 to
#' 1.7e-9, and lost it "flat" on 20 of 20 draws; with `(1 | g)` one draw
#' read the threshold's diagonal as -1.28e-7, 144 times its asymmetry,
#' where the curvature is 1.34e-9.
#'
#' The checks prove that secants agree: the gradient's at the step `s`,
#' at half of it and at a quarter, and the objective's at `s` and at a
#' quarter. That is the curvature at the estimate only under Taylor's
#' model of the objective along the row: where a secant's curvature is
#' `c(h) = c(0) + b h^2` over `[0, s]`, `c(s)` is within `4 / 3` of
#' `|c(s) - c(s / 2)|`, so within `4 / 3` se_axis_agree, of `c(0)`, and
#' the quarter step checks the model. A curvature that changes and
#' changes back within the quarter step is not seen: a mock objective
#' `C x^2 / 2 - A (1 - cos(kappa x))` whose period divides `s / 4`
#' passes every check and reads twice the curvature at the estimate.
#' Without the quarter step a period of `s / 2` did the same. No real
#' model was found to do either.
#'
#' The measured rows are taken together, and only where the standard
#' errors of every parameter from the Hessian with the step's secants
#' and from the one with the half step's agree within se_axis_agree.
#'
#' @noRd
se_axis_remeasure <- function(fit, H, E) {
  np <- NROW(H)
  if (!np) return(NULL)
  # no noise was handed in: only the floor below can ask a row
  no_e <- is.null(E)
  if (no_e) E <- matrix(0, np, np)
  if (!all(dim(E) == np)) return(NULL)
  p <- fit$opt$par
  if (length(p) != np) return(NULL)
  # A Hessian fit_outer_hessian() differenced in a block's centered
  # coordinates (its kept record carries the map `J`) is not asked. Its
  # noise here is a bound mapped from those coordinates, not a row's own,
  # and these natural axes are not the coordinates such a fit's covariance
  # is read in (prefit_cov()). prefit_outer_hessian() asks its rows, on
  # the centered tape
  env <- fit$obj$env
  kept <- if (is.environment(env)) env$.frmtmb_outer_h$h
  if (!is.null(kept$J) && identical(kept$H, H)) return(NULL)
  obj <- fit$obj
  u <- fit$par_units %||% rep(1, np)
  if (length(u) != np) u <- rep(1, np)
  ax <- se_axis_measure(fit, H, E, p, function(x) obj$fn(x),
                        function(x) obj$gr(x), obj, u)
  if (is.null(ax)) return(NULL)
  # the other rows keep the noise tier 3 would have read for them
  if (no_e) {
    E0 <- tryCatch(fd_hessian_noise(fit), error = function(e) NULL)
    if (is.null(E0) || !all(dim(E0) == np)) E0 <- matrix(0, np, np)
    E0[!is.finite(E0)] <- 0
    done <- attr(ax$H, "remeasured")
    E0[done, ] <- ax$E[done, ]
    E0[, done] <- ax$E[, done]
    ax$E <- E0
  }
  ax
}

#' se_axis_remeasure()'s measurement of a Hessian `H` with noise `E` at the
#' point `q0` of the objective `fn` and its gradient `gr` (`obj` is the
#' objective whose state is restored after): `list(H, E)` with the rows it
#' replaced in attribute `remeasured`, or NULL. `u` are the units of the
#' coordinates, which the floor of an empty row is judged in.
#'
#' @noRd
se_axis_measure <- function(fit, H, E, q0, fn, gr, obj, u) {
  np <- NROW(H)
  d <- diag(H)
  ne <- apply(abs(E), 1L, max)
  ok <- is.finite(d) & is.finite(ne) & apply(is.finite(H), 1L, all)
  # and only where some row is precise: a Hessian that resolves no row
  # beyond se_axis_res times its noise is rough throughout (test-se-limit.R's
  # runs to a limit resolve their best row 8 to 168 times), which the
  # verdicts after judge whole. Measured against the largest diagonal, a
  # threshold whose noise was 1.5e-6 of a log sd's diagonal of 2.8e-2 was
  # not asked, and rounding decided whether it was lost
  res <- abs(d) / ne
  res <- max(res[ok & ne > 0], 0)
  # a Hessian with no asymmetry anywhere has no noise to call it rough
  precise <- res >= se_axis_res || !any(ne[ok] > 0)
  # A diagonal that is not positive is not a curvature at a maximum: it is
  # the noise's, or an ascent, which the objective tells apart. The
  # asymmetry understated it: a threshold read -2.9e-7 at 103 times its
  # asymmetry and -1.3e-6 as the only outer parameter, where the
  # curvature is 1.3e-9, and tier 3 called the stop an ascent
  ask <- which(ok & ((ne > 0 & abs(d) <= se_axis_mult * ne) | d <= 0) &
                 precise)
  # and a row tier 3 would empty on its floor (se_empty_row) whatever its
  # asymmetry says, which may have none to judge it by
  rmax <- apply(abs(H * outer(u, u)), 1L, max)
  ask <- sort(union(ask, which(ok & rmax <= se_empty_row)))
  if (!length(ask)) return(NULL)
  saved <- obj_state_save(obj)
  on.exit(obj_state_restore(obj, saved), add = TRUE)
  grq <- function(x) {
    r <- tryCatch(se_quiet(as.numeric(gr(x))), error = function(e) NULL)
    if (length(r) == np && all(is.finite(r))) r
  }
  fq <- function(x) tryCatch(se_quiet(fn(x)), error = function(e) NA_real_)
  W <- matrix(NA_real_, np, np)
  W2 <- matrix(NA_real_, np, np)
  for (i in ask) {
    e <- numeric(np)
    e[i] <- 1
    c0 <- se_obj_curv(fit, q0, e, fn = fn)
    s <- attr(c0, "step")
    if (!is.finite(c0) || !(c0 > 0) || is.null(s)) next
    gd <- lapply(c(1, 1 / 2, 1 / 4), function(h) {
      gp <- grq(q0 + h * s * e)
      gm <- grq(q0 - h * s * e)
      if (!is.null(gp) && !is.null(gm)) (gp - gm) / (2 * h * s)
    })
    if (any(vapply(gd, is.null, NA))) next
    w <- gd[[1L]]
    w2 <- gd[[2L]]
    w4 <- gd[[3L]]
    # the objective's own curvature at the quarter step: a central
    # difference of the gradient reads a periodic term as zero wherever
    # its half period divides the step, the objective's does not
    c4 <- (fq(q0 + s / 4 * e) + fq(q0 - s / 4 * e) - 2 * fq(q0)) / (s / 4)^2
    # The measurement stands only where it is the curvature and not a
    # secant: the gradient's difference says what the objective's does,
    # and the half and quarter steps say the same, within se_axis_agree.
    # At the step se_obj_curv() takes along a well-curved row (1 in the
    # optimizer's units) that does not hold: a diagonal of 43.45 read
    # 36.93 there, and a badly scaled poisson GLMM then lost its sd
    # (test-autoscale.R). A cross term is judged on its own scale in the
    # unit-diagonal metric, sqrt(H_ii H_jj): judged against the row's
    # largest entry, a cross term of -1.787e-8 that read -1.808e-8 at the
    # half step (1.2 percent, 5.8e-7 on its own scale) left a diagonal
    # that agreed within 1e-4. The row's largest entry stays a scale a
    # cross term may be judged on, for a neighbor whose own diagonal is
    # noise
    sc <- pmax(sqrt(abs(w[i]) * abs(d)), max(abs(w)))
    sc[i] <- abs(w[i])
    if (!(w[i] > 0) || abs(w[i] / c0 - 1) > se_axis_agree ||
          !isTRUE(abs(c4 / c0 - 1) <= se_axis_agree) ||
          any(!(abs(w - w2) <= se_axis_agree * sc)) ||
          any(!(abs(w2 - w4) <= se_axis_agree * sc))) {
      next
    }
    # A diagonal within the measurement's own noise (the step against the
    # half step) is left as it is, so a fit the differences resolve keeps
    # its covariance bit for bit. Within a fixed share of it (10 percent)
    # a cumulative REML threshold of x..x^6 kept diagonals 6.09e-8 to
    # 6.75e-8 against a curvature of 5.82e-8 to 6.23e-8, and its standard
    # error moved with rounding from 0.952 to 1.0014 of a Richardson one
    if (abs(w[i] - d[i]) <= abs(w[i] - w2[i])) next
    W[, i] <- w
    W2[, i] <- w2
  }
  done <- which(colSums(is.finite(W)) == np)
  if (!length(done)) return(NULL)
  put <- function(M, A) {
    for (i in done) M[i, ] <- M[, i] <- A[, i]
    # a pair both measured again takes the mean of its two differences
    for (i in done) for (j in done) {
      if (i < j) M[i, j] <- M[j, i] <- (A[j, i] + A[i, j]) / 2
    }
    M
  }
  Hw <- put(H, W)
  Hw2 <- put(H, W2)
  # The rows are taken only where the standard errors they give hold
  # between the step and its half, every one of them, within
  # se_axis_agree: a row is judged by what it does to the covariance and
  # beside the other measured rows, not pair by pair. On a poisson GLMM of
  # x + 1e6 the intercept's cross term moved by 8e-4 of its scale at a
  # correlation within 1e-12 of 1, and the slope's standard error by a
  # factor of 6600; on a mock whose weak row is 0.99 correlated with two
  # others jointly, though 0.7 with each, a pairwise bound let through
  # standard errors 1.94 times the true ones
  # over the rows tier 3 keeps: one it empties or that curves downward is
  # removed whatever the measurement says
  keep <- which(ok & (seq_len(np) %in% done | (d > 0 & rmax > se_empty_row)))
  se_of <- function(M) {
    V <- tryCatch(solve(M[keep, keep, drop = FALSE]), error = function(e) NULL)
    if (is.null(V) || !all(is.finite(diag(V))) || any(diag(V) <= 0)) {
      return(NULL)
    }
    sqrt(diag(V))
  }
  s1 <- se_of(Hw)
  s2 <- se_of(Hw2)
  if (is.null(s1) || is.null(s2) ||
        !(max(abs(s1 / s2 - 1)) <= se_axis_agree)) {
    return(NULL)
  }
  En <- E
  for (i in done) En[i, ] <- En[, i] <- abs(W[, i] - W2[, i])
  for (i in done) for (j in done) {
    if (i < j) {
      En[i, j] <- En[j, i] <- max(En[i, j], abs(W[j, i] - W[i, j]) / 2)
    }
  }
  # se_tier3() reads which rows the objective measured
  attr(Hw, "remeasured") <- done
  list(H = Hw, E = En)
}

#' Rows whose diagonal is at most this many times the row's own noise are
#' measured again by the objective (se_axis_remeasure()). The first
#' threshold of the cumulative fit described there read 0.19 to 5.4
#' times its noise over three draws; at 100 a diagonal still within two
#' orders of its noise, whose curvature the Hessian has at most two
#' digits of, is asked.
#'
#' @noRd
se_axis_mult <- 100

#' How many times its noise the Hessian's best-resolved row must exceed
#' for se_axis_remeasure() to ask any row: on the cumulative design with
#' `(1 | g)` the log sd's row was 6.7e5 times its noise, and on
#' test-se-limit.R's runs to a limit, whose Hessians are rough
#' throughout, no row was above 168 times.
#'
#' @noRd
se_axis_res <- 1e4

#' How far the measurements of se_axis_remeasure() may disagree, as a
#' share: the gradient's difference against the objective's, and each
#' against the same at half the step and at a quarter. On the cumulative
#' threshold they agreed within 2e-4 (1.3066e-9 against 1.3069e-9).
#'
#' @noRd
se_axis_agree <- 0.01

#' Re-measure the unit-diagonal Hessian on the span of the directions
#' `S` of `e` by symmetric second differences of the objective
#' (se_obj_curv(), cross terms from the sums of pairs), so that a
#' direction the finite-difference Hessian could not resolve from its
#' neighbours is resolved by the objective. On a degree-7 raw
#' polynomial with (1 | g) the two smallest eigenvalues re-measure as
#' 1.37e-11 and 8.09e-15, and the standard errors come within 9 percent
#' of lmer()'s.
#'
#' Returns `list(values, vectors, confirmed)` for the span (vectors as
#' columns of the free block, unit length), or NULL when a measurement
#' is not confirmed.
#'
#' @noRd
se_span_remeasure <- function(fit, p, free, e, Df, S) {
  obj <- fit$obj
  saved <- obj_state_save(obj)
  on.exit(obj_state_restore(obj, saved), add = TRUE)
  m <- length(S)
  V <- e$vectors[, S, drop = FALSE]
  nat <- function(v) {
    d <- numeric(length(p))
    d[free] <- v / Df
    d
  }
  B <- matrix(0, m, m)
  for (i in seq_len(m)) {
    B[i, i] <- se_obj_curv(fit, p, nat(V[, i]))
    if (!is.finite(B[i, i])) return(NULL)
  }
  for (i in seq_len(m)) for (j in seq_len(m)) {
    if (i >= j || B[i, i] == 0 || B[j, j] == 0) next
    # the curvature along u_i + u_j, a vector of length sqrt(2)
    cij <- se_obj_curv(fit, p, nat((V[, i] + V[, j]) / sqrt(2)))
    if (!is.finite(cij)) return(NULL)
    B[i, j] <- B[j, i] <- (2 * cij - B[i, i] - B[j, j]) / 2
  }
  eb <- eigen(B, symmetric = TRUE)
  W <- V %*% eb$vectors
  # A flat direction measured with an error keeps the curvature of the
  # directions it is mixed with, by the square of the mixing: the alias
  # a_(Intercept) + b_(Intercept) of an nl `a + b` with (1 | g) read
  # 1.95e-19 mixed with a + b (curvature 2), and 1.7e-23 after the span
  # was re-measured, still mixed with a near-collinear pair at 6e-8.
  # The Hessian times
  # the direction, from central differences of the gradient at the same
  # step, shows the mixing: its part along another direction u_j with a
  # positive curvature lambda_j (in the span or outside it) accounts for
  # (u_j' H w)^2 / lambda_j of the curvature. A direction is confirmed
  # when most of its curvature remains after that.
  out <- setdiff(which(e$values > 0), S)
  g <- function(x) {
    r <- tryCatch(se_quiet(as.numeric(obj$gr(x)))[free] / Df,
                  error = function(e) NULL)
    if (length(r) == length(free) && all(is.finite(r))) r
  }
  conf <- vapply(seq_len(m), function(k) {
    if (eb$values[k] <= 0) return(FALSE)
    c0 <- se_obj_curv(fit, p, nat(W[, k]))
    if (!is.finite(c0) || c0 <= 0) return(FALSE)
    inn <- setdiff(which(eb$values > 0), k)
    U <- cbind(e$vectors[, out, drop = FALSE], W[, inn, drop = FALSE])
    lam <- c(e$values[out], eb$values[inn])
    if (!NCOL(U)) return(TRUE)
    s <- attr(c0, "step")
    gp <- g(p + s * nat(W[, k]))
    gm <- g(p - s * nat(W[, k]))
    if (is.null(gp) || is.null(gm)) return(FALSE)
    hw <- (gp - gm) / (2 * s)
    mix <- sum(crossprod(U, hw)^2 / lam)
    c0 - mix > se_span_keep * c0
  }, NA)
  list(values = eb$values, vectors = W, confirmed = conf)
}

#' The share of a re-measured curvature that must remain once the
#' mixing with the other directions is taken out
#' (se_span_remeasure()).
#'
#' @noRd
se_span_keep <- 0.5

#' The share of a parameter's variance above which a direction too
#' weakly curved for double precision (below machine epsilon of the
#' largest curvature) takes its standard error (se_tier3(), "illcond").
#'
#' @noRd
se_ill_share <- 0.01

#' The most directions se_span_remeasure() re-measures at once; each
#' pair costs a measurement.
#'
#' @noRd
se_span_max <- 4L

#' The most work, in rows times columns squared, se_design_null() spends
#' on one design's QR decomposition (about a second).
#'
#' @noRd
se_design_flops <- 1e10

#' The band of full-step over half-step second difference that
#' se_curvature_real() takes as quadratic (4 exactly); the fourth power
#' of a curved ridge gives 16.
#'
#' @noRd
se_quad_lo <- 3

#' @noRd
se_quad_hi <- 5.5

#' A direction of the unit-diagonal Hessian with an eigenvalue at most
#' this fraction of the largest is one the likelihood does not curve
#' along. se_tier3_could_act() reads it before either inverse is kept.
#' Exact ridges give 1e-16 to 2e-16 there and a mo() simplex coordinate
#' the likelihood does not read gives an exactly zero diagonal or a
#' decoupled row (a softmax weight run to 0 did too, before the
#' simplex chart changed), so the value is not delicate; it is the threshold
#' nl_flat_message() uses for the same question. Its
#' square root is the smallest projection onto a flat subspace that
#' takes a parameter's standard error.
#'
#' @noRd
se_flat_tol <- 1e-9

#' A quantity this many times the Hessian's own noise is real; below it,
#' it is noise. The noise is the asymmetry of the Hessian before it is
#' symmetrized (fd_hessian_noise(), or the AD Hessian's rounding).
#'
#' @noRd
se_noise_mult <- 10

#' A direction of the unit-diagonal Hessian is noise when its eigenvalue
#' is within this many times its own noise `||Es v||` of zero. That
#' noise bounds the eigenvalue's error (Weyl, restricted to the
#' direction), so a small multiple is enough; the block's whole noise
#' norm was not a bound on any one direction and took identified ones.
#'
#' @noRd
se_dir_mult <- 3

#' A finite-difference Hessian row whose largest entry is at most this,
#' in the optimizer's units, is empty whatever its asymmetry says.
#' Measured on the 47 fits of the eight test suites where tier 3 first
#' ran: the 71 rows it
#' emptied had largest entries of at most 5.6e-7, and the smallest row
#' it kept was 1.7e-6, a nearly saturated simplex coordinate. Not
#' applied to an exact AD Hessian, whose rows are emptied only at its
#' rounding.
#'
#' @noRd
se_empty_row <- 1e-6

#' On a removed direction, the parameters whose loading is at least this
#' fraction of the largest are its own and lose their standard error.
#' Flat directions also apply the projection rule of se_tier3(), which a
#' direction shared by many parameters cannot dilute.
#'
#' @noRd
se_dominant <- 0.5

#' The coefficients the separation warning named (check_convergence())
#' lose their standard error on every path, as the warning says: NaN in
#' what vcov() shows, held at their estimates in what predictions read,
#' reason "separation". Without this, a fit that stopped at nlminb's
#' limit kept sdreport()'s values, 6.2e132 for x with the reference BLAS,
#' and a probit fit at code 0 whose Hessian was not
#' finite kept them NaN with no reason.
#'
#' @noRd
sdr_sep_lost <- function(fit, sdr, named) {
  V0 <- sdr$cov.fixed
  nm <- outer_par_names(fit)
  j <- match(named, nm)
  j <- j[!is.na(j)]
  if (!length(j) || length(nm) != NROW(V0)) return(sdr)
  lost <- sdr$se_lost %||% stats::setNames(character(0), character(0))
  # what the Hessian of the stop made of a named parameter is the
  # separation's doing, and summary() says so, as a prediction does
  # (se_lost_why())
  re <- names(lost) %in% named & lost %in% c("nocurv", "flat", "limit")
  if (any(re)) {
    lost[re] <- "separation"
    sdr$se_lost <- lost
  }
  j <- setdiff(j, match(names(lost), nm))
  if (!length(j)) return(sdr)
  dn <- dimnames(V0)
  prop <- sdr$cov_fixed_prop %||% V0
  prop[j, ] <- 0
  prop[, j] <- 0
  shown <- V0
  shown[j, ] <- NaN
  shown[, j] <- NaN
  sdr$cov_fixed_raw <- sdr$cov_fixed_raw %||% V0
  sdr$cov.fixed <- shown
  sdr$cov_fixed_prop <- prop
  # the factor holds the separated coefficients at their estimates too
  if (!is.null(sdr$cov_fixed_root)) sdr$cov_fixed_root[j, ] <- 0
  dimnames(sdr$cov.fixed) <- dimnames(sdr$cov_fixed_prop) <- dn
  sdr$se_lost <- c(lost, stats::setNames(rep("separation", length(j)),
                                         nm[j]))
  # a measured limit's marks stay with its columns (sdr_runoff_lost())
  sdr$se_null <- joint_null_add(sdr$se_null %||% matrix(0, length(nm), 0L),
                                diag(1, length(nm))[, j, drop = FALSE],
                                alias = FALSE)
  sdr
}

#' The parameters a family's fit-end verdict says ran off toward the end
#' of their range, where the likelihood has no maximum (a thres()
#' threshold that bounds only categories no row takes, ordbeta()'s
#' cutpoints with no row at an end), lose their standard errors, as a
#' separated coefficient does (sdr_sep_lost()): NaN wherever shown,
#' reason "runoff", on an sdreport the fit already took and on every
#' later one (sdr_rescue()). The Hessian's inverse gave them finite
#' numbers, 9005 for a thres() threshold and 677 for an ordbeta() xi.
#' `N` (outer coordinates, natural units, a column per direction; unit
#' columns where NULL) spans the directions they run along. The fit-end
#' check runs before the standard-error check, which then does not warn
#' about them again (se_explain()), and neither does vcov().
#'
#' `decay`: does what a prediction reads fall off at least exponentially,
#' at a rate of one per unit of `N` or faster, as the parameters run
#' along `N` (a logit, probit or cloglog tail beyond a threshold or a
#' cutpoint that moves away from every row; a log gap moves it faster)?
#' Then a prediction's move at the estimate, per unit along `N`, bounds
#' its move all the way to the limit (jc_nonest_null()). The callers say
#' TRUE only for the links named in se_runoff_decay_links (and, for
#' ordbeta(), se_runoff_decay_xi and se_runoff_decay_kappa); a cauchit
#' or softit tail falls off as a power, and its directions keep the
#' strict test.
#'
#' @noRd
se_runoff_lose <- function(fit, pars, N = NULL, decay = TRUE) {
  if (!length(pars) || !is.environment(fit$cache)) return(invisible(NULL))
  on <- outer_par_names(fit)
  j <- match(pars, on)
  if (is.null(N)) N <- diag(1, length(on))[, j[!is.na(j)], drop = FALSE]
  fit$cache$se_runoff_named <- unique(c(fit$cache$se_runoff_named, pars))
  ro <- c(attr(fit$cache$se_runoff_null, "runoff"),
          rep(isTRUE(decay), NCOL(N)))
  fit$cache$se_runoff_null <- cbind(fit$cache$se_runoff_null, N)
  attr(fit$cache$se_runoff_null, "runoff") <- ro
  fit$cache$warned_nonfinite_cov <- TRUE
  if (!is.null(fit$cache$sdr)) {
    fit$cache$sdr <- sdr_runoff_lost(fit, fit$cache$sdr,
                                     fit$cache$se_runoff_named,
                                     fit$cache$se_runoff_null)
  }
  invisible(NULL)
}

#' The lost standard errors `lost` (the check's analysis, by outer name)
#' with the run-off parameters of se_runoff_lose() labeled as
#' sdr_runoff_lost() labels them once an sdreport is taken. Without it, a
#' fit with no sdreport yet showed, in the certificate's evidence, only
#' the threshold the Hessian lost as "flat" and not the one it kept.
#'
#' @noRd
se_runoff_labels <- function(lost, cache) {
  ro <- if (is.environment(cache)) cache$se_runoff_named
  if (!length(ro)) return(lost)
  lost <- lost %||% stats::setNames(character(0), character(0))
  lost[names(lost) %in% ro & lost %in% c("nocurv", "flat")] <- "runoff"
  add <- setdiff(ro, names(lost))
  c(lost, stats::setNames(rep("runoff", length(add)), add))
}

#' sdr_sep_lost() for the parameters of a run-off verdict
#' (se_runoff_lose()): their rows of `cov.fixed` are NaN, reason
#' "runoff". A curvature reason the Hessian gave one ("flat", "nocurv")
#' is the run-off's doing; a limit the check measured keeps its reason,
#' whose clause gives where the parameter stopped and which way it runs,
#' and whose range a prediction reads (se_limit_ranges_of()).
#'
#' What predictions read holds the directions `N` (the inverse without
#' them, `V - V N (N' V N)^-1 N' V`, and its factor), so a draw stays in
#' the model at the limit, and `N` joins the directions a prediction must
#' not move along (jc_nonest()). Held along `N` alone and not per
#' parameter: with no exact 0, ordbeta()'s xi falls as kappa rises, and
#' `xi + kappa`, which the rows at 1 read, keeps its variance. The other
#' parameters keep the inverse of the Hessian: without the run-off
#' directions their standard errors moved by at most 7.4e-8 of
#' themselves on 20 ulp draws each of five thres() and ordbeta() fits.
#'
#' A prediction is asked how far it moves along `N`, not its cosine
#' (attribute `limit`), and, where `N` decays (attribute `runoff`,
#' se_runoff_lose()), against a share of its standard error
#' (jc_nonest_null()). With the cosine, a thres() probit fit's P(Y = 3)
#' was NaN on 11 of 200 rows that the run-off of `Intercept[3]` moves by
#' at most 5.6e-9, or 4.0e-7 of the standard error. The
#' Hessian's own direction of a parameter named here (a unit column, as
#' `N`'s) is asked the same way, so a row's standard error does not hang
#' on which of the two lost it.
#'
#' @noRd
sdr_runoff_lost <- function(fit, sdr, named, N) {
  V0 <- sdr$cov.fixed
  nm <- outer_par_names(fit)
  np <- length(nm)
  j <- match(named, nm)
  j <- j[!is.na(j)]
  if (!length(j) || np != NROW(V0) || NROW(N) != np) return(sdr)
  decay <- attr(N, "runoff")
  if (length(decay) != NCOL(N)) decay <- rep(FALSE, NCOL(N))
  lost <- sdr$se_lost %||% stats::setNames(character(0), character(0))
  re <- names(lost) %in% named & lost %in% c("nocurv", "flat")
  if (any(re)) {
    lost[re] <- "runoff"
    sdr$se_lost <- lost
  }
  sdr <- se_null_runoff_mark(sdr, N, decay)
  # the parameters the Hessian lost already keep their NaN and reason;
  # their directions are held and marked all the same, or which of the
  # two lost them would choose the prediction rule (ordbeta() with no
  # exact 0: on 1 of 20 ulp draws the Hessian lost xi and kappa, and N
  # kept a variance of 0.007 in what predictions read)
  hl <- match(names(lost), nm)
  hl <- hl[!is.na(hl)]
  j <- setdiff(j, hl)
  dn <- dimnames(V0)
  prop <- sdr$cov_fixed_prop %||% V0
  root <- sdr$cov_fixed_root
  f <- which(is.finite(diag(prop)))
  # a column of N on parameters lost before this step: the Hessian's
  # pseudo-inverse leaves its own direction out in its own metric, so N
  # keeps a variance there that is not the run-off's (0.007 on that
  # ordbeta() draw). Conditioning on N there, as the hold below does,
  # also moves parameters off N; the hold's limit on the full inverse is
  # the projection off N, which leaves each parameter off N as the draws
  # where the Hessian kept the run-off have it (to 4 digits)
  # (a loading below se_pred_tol of the column's largest is none:
  # ordbeta_runoff_dirs() gave xi's contrasts 4.5e-16)
  ld <- abs(N) > se_pred_tol *
    rep(apply(abs(N), 2L, max), each = np)
  pre <- colSums(ld) > 0 &
    colSums(ld[setdiff(seq_len(np), hl), , drop = FALSE]) == 0
  Np <- N[f, pre, drop = FALSE]
  Np <- Np[, colSums(abs(Np)) > 0, drop = FALSE]
  if (ncol(Np) && all(is.finite(prop[f, f]))) {
    q <- qr(Np)
    Q <- qr.Q(q)[, seq_len(q$rank), drop = FALSE]
    A <- prop[f, f, drop = FALSE]
    A <- A - Q %*% crossprod(Q, A)
    prop[f, f] <- A - tcrossprod(A %*% Q, Q)
    if (!is.null(root) && NROW(root) == np) {
      root[f, ] <- root[f, , drop = FALSE] -
        Q %*% crossprod(Q, root[f, , drop = FALSE])
      sdr$cov_fixed_root <- root
    }
  }
  Nf <- N[f, !pre, drop = FALSE]
  Nf <- Nf[, colSums(abs(Nf)) > 0, drop = FALSE]
  if (ncol(Nf) && all(is.finite(prop[f, f]))) {
    VN <- prop[f, f, drop = FALSE] %*% Nf
    # a direction the Hessian lost already has no variance left here;
    # with it N'VN is singular and nothing was held: on the thres()
    # probit fit, tau_raw_4 lost as flat left tau_raw_3's variance of
    # 3.8e4 in what predictions read
    use <- colSums(Nf * VN) > .Machine$double.eps *
      max(1, abs(diag(prop[f, f, drop = FALSE])))
    Nf <- Nf[, use, drop = FALSE]
    VN <- VN[, use, drop = FALSE]
  }
  if (ncol(Nf) && all(is.finite(prop[f, f]))) {
    G <- crossprod(Nf, VN)
    held <- tryCatch(solve(G, t(VN)), error = keep_missing(NULL))
    if (!is.null(held)) {
      prop[f, f] <- prop[f, f] - VN %*% held
      if (!is.null(root) && NROW(root) == np) {
        root[f, ] <- root[f, , drop = FALSE] - VN %*%
          solve(G, crossprod(Nf, root[f, , drop = FALSE]))
        sdr$cov_fixed_root <- root
      }
    }
  }
  sdr$cov_fixed_prop <- prop
  dimnames(sdr$cov_fixed_prop) <- dn
  if (length(j)) {
    shown <- V0
    shown[j, ] <- NaN
    shown[, j] <- NaN
    sdr$cov_fixed_raw <- sdr$cov_fixed_raw %||% V0
    sdr$cov.fixed <- shown
    dimnames(sdr$cov.fixed) <- dn
    sdr$se_lost <- c(lost, stats::setNames(rep("runoff", length(j)), nm[j]))
  }
  # the columns of N not yet in se_null: a second verdict on the same
  # sdreport adds only its own
  k1 <- sdr$se_runoff_ncol %||% 0L
  new <- seq_len(NCOL(N)) > k1
  if (any(new)) {
    U <- sdr$se_null %||% matrix(0, np, 0L)
    lim <- attr(U, "limit")
    ro <- attr(U, "runoff")
    k0 <- NCOL(U)
    # cbind() drops the attributes: a measured limit's marks are kept
    U <- cbind(U, N[, new, drop = FALSE])
    attr(U, "limit") <- c(if (length(lim) == k0) lim else logical(k0),
                          rep(TRUE, sum(new)))
    attr(U, "runoff") <- c(if (length(ro) == k0) ro else logical(k0),
                           decay[new])
    sdr$se_null <- U
  }
  sdr$se_runoff_ncol <- NCOL(N)
  sdr
}

#' `sdr` with each column of `sdr$se_null` that is the Hessian's own
#' direction of the run-off (in the span of `N`, to 1e-6 of its length)
#' marked as the columns of `N` it lies on are: attribute `limit`, and
#' `runoff` where all of them decay (sdr_runoff_lost()). Other columns
#' keep their marks. The Hessian finds the run-off direction only to its
#' own precision: on ordbeta() with no exact 0 its column was 1.6e-9 to
#' 2.5e-9 off N. A column of the flat subspace (`se_null_flat$cols`) that
#' is the run-off leaves that subspace and takes the run-off's test, so
#' that which path lost the direction does not choose the test a
#' prediction gets: on 3 of 40 ulp draws of an ordbeta() with no exact 0
#' the flat test found it.
#'
#' @noRd
se_null_runoff_mark <- function(sdr, N, decay) {
  U <- sdr$se_null
  if (!NCOL(U) || NROW(U) != NROW(N) || !NCOL(N)) return(sdr)
  k0 <- NCOL(U)
  lim <- attr(U, "limit")
  ro <- attr(U, "runoff")
  lim <- if (length(lim) == k0) lim else logical(k0)
  ro <- if (length(ro) == k0) ro else logical(k0)
  Nz <- N
  Nz[!is.finite(Nz)] <- 0
  fc <- sdr$se_null_flat$cols %||% integer(0)
  on <- logical(k0)
  for (k in seq_len(k0)) {
    u <- U[, k]
    nu <- sqrt(sum(u^2))
    if (!is.finite(nu) || nu == 0) next
    b <- tryCatch(qr.coef(qr(Nz), u), error = keep_missing(NULL))
    if (is.null(b)) next
    b[is.na(b)] <- 0
    if (sqrt(sum((u - Nz %*% b)^2)) > 1e-6 * nu) next
    on[k] <- TRUE
    lim[k] <- TRUE
    ro[k] <- all(decay[abs(b) > 0] %in% TRUE)
  }
  attr(U, "limit") <- lim
  attr(U, "runoff") <- ro
  sdr$se_null <- U
  if (any(on[fc])) sdr$se_null_flat$cols <- fc[!on[fc]]
  sdr
}

#' The parameters the certificate's flat-direction verdict names
#' (cert_flat_lose()) lose their standard errors, as the verdict says:
#' NaN in what vcov() and summary() show, reason "flat" (or that of
#' another verdict that took this path, `se_flat_why`), and the flat
#' directions `N` (natural units, one column each; unit columns where
#' none is given) join the directions a prediction must not move along.
#' Unlike a separated coefficient, the parameters are not held in what
#' predictions read: the data determine every combination off those
#' directions, so a prediction that does not move along them keeps its
#' standard error. Two aliased group terms: a prediction through both
#' keeps it, one through either alone has none. The directions join with
#' their loadings on the parameters the verdict does not name set to 0,
#' so that a prediction of an unnamed parameter alone keeps the standard
#' error the verdict gives it.
#'
#' The parameters not otherwise lost take the inverse of `H` (the Hessian
#' the verdict read, natural units) with the directions `N` removed, the
#' pseudo-inverse the standard-error check's tier 3 builds over the
#' directions it keeps. The full inverse gave a parameter that loads on
#' the flat direction below the naming cut that direction's variance: on
#' a nonlinear ridge whose group sd moves with it, 15.77 for the sd's
#' log against 0.305 without the two flat directions. Where `H` or the
#' reduced matrix is not usable, the covariance stays as it was.
#'
#' @noRd
sdr_flat_lost <- function(fit, sdr, named, N = NULL, H = NULL) {
  V0 <- sdr$cov.fixed
  nm <- outer_par_names(fit)
  np <- length(nm)
  j <- match(named, nm)
  j <- j[!is.na(j)]
  if (!length(j) || np != NROW(V0)) return(sdr)
  lost <- sdr$se_lost %||% stats::setNames(character(0), character(0))
  # the reason of the verdict that named it (cert_flat_lose()): a
  # curvature reason the Hessian gave a parameter that verdict names is
  # its doing, as a separation's is (sdr_sep_lost()). The check lost two
  # of a step-function component's thresholds "flat" on half the ulp
  # draws of one fit, and the others with the component's reason
  why_of <- function(n) {
    w <- unname(fit$cache$se_flat_why[n] %||% rep(NA, length(n)))
    w[is.na(w)] <- "flat"
    w
  }
  re <- names(lost) %in% named & lost %in% c("nocurv", "flat", "limit") &
    why_of(names(lost)) != "flat"
  if (any(re)) {
    lost[re] <- why_of(names(lost)[re])
    sdr$se_lost <- lost
  }
  j <- setdiff(j, match(names(lost), nm))
  if (!length(j)) return(sdr)
  if (!is.matrix(N) || NROW(N) != np) N <- diag(1, np)[, j, drop = FALSE]
  dn <- dimnames(V0)
  prop <- sdr$cov_fixed_prop %||% V0
  shown <- V0
  keep <- setdiff(seq_len(np), match(names(lost), nm))
  kc <- flat_kept_cov(H, N, keep)
  if (!is.null(kc)) {
    shown[keep, keep] <- kc$V
    prop[keep, keep] <- kc$V
    if (!is.null(sdr$cov_fixed_root)) {
      root <- matrix(0, np, NCOL(kc$root), dimnames = list(rownames(V0),
                                                           NULL))
      root[keep, ] <- kc$root
      sdr$cov_fixed_root <- root
    }
  }
  shown[j, ] <- NaN
  shown[, j] <- NaN
  sdr$cov_fixed_raw <- sdr$cov_fixed_raw %||% V0
  sdr$cov_fixed_prop <- prop
  sdr$cov.fixed <- shown
  dimnames(sdr$cov.fixed) <- dimnames(sdr$cov_fixed_prop) <- dn
  sdr$se_lost <- c(lost, stats::setNames(why_of(nm[j]), nm[j]))
  # a prediction moves along the verdict's directions only through the
  # parameters it names: the others keep a standard error (above), and a
  # loading below the naming cut on one of them, which OpenBLAS's
  # eigenvectors carry and the reference BLAS's do not, made vcov()'s
  # threshold rows and x NaN at a loading of 1e-3
  Nn <- N
  Nn[-match(named[named %in% nm], nm), ] <- 0
  # keeping the marks of a limit's and a run-off's columns
  # (sdr_runoff_lost())
  sdr$se_null <- joint_null_add(sdr$se_null %||% matrix(0, np, 0L), Nn,
                                alias = FALSE)
  sdr
}

#' The inverse of `H[keep, keep]` with the directions `N[keep, ]` removed:
#' `W (W' H W)^-1 W'`, `W` the complement of `N` in the coordinates at
#' unit diagonal (taken back to natural units), and its factor
#' `W R^-1` (`W' H W = R' R`). NULL where `H` is missing, not finite, or
#' the reduced matrix does not factor.
#'
#' @noRd
flat_kept_cov <- function(H, N, keep) {
  if (!is.matrix(H) || NROW(H) != NROW(N) || !length(keep)) return(NULL)
  Hk <- H[keep, keep, drop = FALSE]
  Nk <- N[keep, , drop = FALSE]
  if (!all(is.finite(Hk)) || !all(is.finite(Nk))) return(NULL)
  D <- sqrt(abs(diag(Hk)))
  if (!all(D > 0)) return(NULL)
  m <- qr(Nk * D)$rank
  if (m >= length(keep)) return(NULL)
  Q <- qr.Q(qr(Nk * D), complete = TRUE)
  W <- Q[, (m + 1L):length(keep), drop = FALSE] / D
  R <- tryCatch(chol(crossprod(W, Hk %*% W)), error = function(e) NULL)
  if (is.null(R)) return(NULL)
  root <- W %*% backsolve(R, diag(NCOL(W)))
  list(V = tcrossprod(root), root = root)
}

#' Put the covariance of `cov_from_hessian()` into an sdreport, and
#' record which standard errors are lost and the directions they span.
#'
#' The fit-time check's own analysis wins when it found something
#' (`fit$cache$se_analysis`): on a model without random effects it was
#' read off the exact Hessian, and sdreport()'s finite-difference
#' Hessian can invert a matrix the exact one shows to be singular, which
#' would print finite standard errors under a warning that says they do
#' not exist. Otherwise sdreport()'s own inverse is kept whenever
#' cov_from_hessian() would keep it: usable, and on a fit with random
#' effects with nothing tier 3 would remove.
#'
#' Random-effect standard errors (`diag.cov.random`) are left as
#' sdreport() computed them: they are built from the same failed
#' inverse inside sdreport(), and redoing that is outside this repair.
#'
#' @noRd
sdr_rescue <- function(fit, sdr, H = NULL) {
  sdr <- sdr_rescue_hessian(fit, sdr, H)
  sep <- if (is.environment(fit$cache)) fit$cache$se_sep_named
  if (length(sep)) sdr <- sdr_sep_lost(fit, sdr, sep)
  ro <- if (is.environment(fit$cache)) fit$cache$se_runoff_named
  if (length(ro)) {
    sdr <- sdr_runoff_lost(fit, sdr, ro, fit$cache$se_runoff_null)
  }
  fl <- if (is.environment(fit$cache)) fit$cache$se_flat_named
  if (length(fl)) {
    sdr <- sdr_flat_lost(fit, sdr, fl, fit$cache$se_flat_null,
                         fit$cache$se_flat_hess)
  }
  # asym_laplace() without random effects: refused by name wherever the
  # fit stopped
  ald_sdr_refuse(fit, sdr)
}

#' A variance that is zero, negative or not finite is never shown: its
#' row and column of `cov.fixed` become NaN, and the parameter is lost
#' with the reason "nocurv". The paths of sdr_rescue_hessian() that keep
#' sdreport()'s own inverse call this.
#'
#' solve() inverts a Hessian with a zero diagonal entry and nonzero
#' cross terms, `[[0, B], [B', C]]`, and the block of the result for the
#' other parameters is exactly 0. asym_laplace's log density is
#' piecewise linear in its location, so its AD Hessian is that matrix,
#' and its fits stop short (the gradient check), which keeps sdreport()'s
#' inverse: standard errors of exactly 0 and intervals of zero width.
#' 0.71.0's differences across the kinks
#' gave noise there rather than 0.
#'
#' @noRd
sdr_nan_nonpos <- function(fit, sdr) {
  V0 <- sdr$cov.fixed
  v <- if (is.matrix(V0)) diag(V0)
  j <- which(!(is.finite(v) & v > 0))
  nm <- outer_par_names(fit)
  if (!length(j) || length(nm) != NROW(V0)) return(sdr)
  shown <- V0
  shown[j, ] <- NaN
  shown[, j] <- NaN
  sdr$cov_fixed_raw <- sdr$cov_fixed_raw %||% V0
  sdr$cov.fixed <- shown
  # what predictions read: a NaN row there makes every prediction NaN,
  # which is right when the covariance is not one
  if (!is.null(sdr$cov_fixed_prop)) {
    sdr$cov_fixed_prop[j, ] <- NaN
    sdr$cov_fixed_prop[, j] <- NaN
  }
  lost <- sdr$se_lost %||% stats::setNames(character(0), character(0))
  j <- setdiff(j, match(names(lost), nm))
  if (length(j)) {
    sdr$se_lost <- c(lost, stats::setNames(rep("nocurv", length(j)), nm[j]))
  }
  sdr
}

#' @noRd
sdr_rescue_hessian <- function(fit, sdr, H = NULL) {
  V0 <- sdr$cov.fixed
  if (!length(V0)) return(sdr)
  an <- if (is.environment(fit$cache)) fit$cache$se_analysis
  # The analysis applies whatever the optimizer's code where the stop is
  # the maximum (check_convergence() measures it), so a ridge is judged
  # on either side of code 0. A stop short of the maximum
  # keeps sdreport()'s own answer, which its convergence warning says
  # is that of the stop: a curvature verdict there is not one about the
  # data (on test-review-v29.R's correlation run to 1 the check called
  # every coefficient of an identified model flat, from finite
  # differences whose asymmetry was 320), unless the check made the fit
  # a boundary stop (se_boundary_stop())
  short <- identical(fit$cache$se_explained, "convergence")
  if (!is.null(an) && short && !isTRUE(fit$cache$se_boundary_stop)) {
    an <- NULL
  }
  if (is.null(an)) {
    # Without random effects the fit-time check read the exact Hessian
    # and found nothing, and sdreport() inverted that same Hessian
    # (fit_outer_hessian()), or differences where RTMB had none, which
    # must not overrule it. With random effects an inverse that is
    # usable can still rest on a row of noise (cov_from_hessian()), so
    # it is looked at unless there is no Hessian to look at.
    hc <- if (is.environment(fit$cache)) fit$cache$hessian_fixed
    if (cov_usable(V0) &&
          (!length(fit$obj$env$random) || is.null(H) ||
             (isTRUE(hc$clean) && identical(H, hc$H)))) {
      return(sdr_nan_nonpos(fit, sdr))
    }
    if (short) return(sdr_nan_nonpos(fit, sdr))
    same <- !is.null(H) && identical(H, hc$H)
    E <- if (same) hc$E
    exact <- same && isTRUE(hc$exact)
    if (is.null(H)) {
      h <- tryCatch(fit_outer_hessian(fit), error = function(e) NULL)
      H <- h$H
      E <- h$E
      exact <- isTRUE(h$exact)
    }
    if (is.null(H)) return(sdr)
    an <- cov_from_hessian(fit, H, E, exact = exact)
    if (an$tier == 1L) {
      # the joint-precision sdreport of the same fit need not ask again
      if (same) fit$cache$hessian_fixed$clean <- TRUE
      return(sdr)
    }
  }
  if (!all(dim(an$V) == dim(V0))) return(sdr)
  dn <- dimnames(V0)
  # sdreport()'s own inverse, which diagnose() reads its smallest
  # eigenvalue from
  sdr$cov_fixed_raw <- V0
  sdr$cov.fixed <- an$shown
  dimnames(sdr$cov.fixed) <- dn
  sdr$cov_fixed_prop <- an$V
  dimnames(sdr$cov_fixed_prop) <- dn
  # the factor the propagating routes read instead of the matrix
  # (se_reparam_cov(), jc_rowvar())
  sdr$cov_fixed_root <- an$root
  if (!is.null(an$root)) rownames(sdr$cov_fixed_root) <- dn[[1L]]
  sdr$se_lost <- se_relabel(fit, an$lost)
  sdr$se_flat_src <- an$flat_src
  sdr$se_null <- an$null
  sdr$se_null_flat <- an$flat
  # sdreport()'s `pdHess` is of the Hessian before the measurement
  if (length(an$axis_rows)) {
    sdr$se_axis <- list(rows = outer_par_names(fit)[an$axis_rows],
                        pd = isTRUE(an$axis_pd))
  }
  se_null_drop_held(fit, sdr)
}

#' `sdr` without the null directions of family parameters held at their
#' end (se_limit_draw_held()): a prediction reads such a parameter at its
#' estimate, with no variance, as a variance component at zero reads its
#' sd, and keeps its standard error. On a zero_inflated_binomial() whose
#' zi intercept ran to its limit, fitted() moved by
#' at most 2.7e-9 per logit unit along zi, and its standard errors are
#' the binomial model's to 2.8e-10; with the direction kept every row
#' was NaN, against the message's "the other standard errors are kept".
#' A parameter the limit leaves
#' undetermined, or a limit of a fit that warns, keeps its direction.
#'
#' The directions that remain and load only on limit parameters (an end
#' that is not a separation, or a parameter it leaves undetermined) are
#' marked in the attribute `limit` of `sdr$se_null`, one logical per
#' column. jc_nonest() asks of such a direction whether a quantity
#' actually moves along it, not its cosine: the cosine is taken in the
#' unit-diagonal metric, where the vanishing curvature of a parameter at
#' its limit makes a negligible move look large.
#'
#' @noRd
se_null_drop_held <- function(fit, sdr) {
  N <- sdr$se_null
  lost <- sdr$se_lost
  # a latent block at its limit is held there too, as its boundary message
  # says (latres_limit_report()): on a bernoulli ar(cov = TRUE) fit with
  # sderr at 0.0015 and ar[1] at 1, the one flat direction (the two
  # trading off at a fixed marginal sd) took every in-sample fitted()
  # standard error, where the (1 | g) model the data read as gives them
  lat <- tryCatch(latres_limit_par(fit, names(lost)),
                  error = keep_missing(logical(length(lost))))
  if (!NCOL(N) || !(any(lost == "limit") || any(lat))) return(sdr)
  nm <- outer_par_names(fit)
  held <- se_limit_draw_held(fit, lost) | lat
  hpos <- match(names(lost)[held], nm)
  # the parameters a direction moves, read in the unit-diagonal metric
  # against the threshold that named them (se_tier3()): the latent's
  # direction loads 2.2e-5 on a coefficient beside 0.71 on each of sderr
  # and ar[1], and the coefficient is not on it
  fl <- sdr$se_null_flat
  U <- if (length(fl$dscale) == NROW(N) && all(is.finite(fl$dscale))) {
    N * fl$dscale
  } else N
  U <- abs(U) / rep(pmax(sqrt(colSums(U^2)), .Machine$double.xmin),
                    each = NROW(U))
  tl <- if (isTRUE(is.finite(fl$tol))) fl$tol else sqrt(se_flat_tol)
  drop <- apply(N != 0, 2L, function(nz) any(nz) && all(which(nz) %in% hpos))
  # the latent's own direction by its loadings, the others exactly as before
  if (any(lat)) {
    lpos <- match(names(lost)[lat], nm)
    drop <- drop | apply(U > tl, 2L, function(on) {
      any(on) && all(which(on) %in% lpos)
    })
  }
  keep <- which(!drop)
  if (any(drop)) {
    fl <- sdr$se_null_flat
    if (!is.null(fl$cols)) {
      fc <- match(fl$cols, keep)
      fl$cols <- fc[!is.na(fc)]
      sdr$se_null_flat <- fl
    }
    N <- N[, keep, drop = FALSE]
  }
  li <- se_limit_info(fit)
  ln <- names(lost)[lost == "limit"]
  ok <- li$kind[ln] %in% c("end", "undefined") &
    !(li$sep[ln] %in% TRUE)
  lpos <- match(ln[ok], nm)
  attr(N, "limit") <- if (NCOL(N)) {
    apply(N != 0, 2L, function(nz) any(nz) && all(which(nz) %in% lpos))
  } else logical(0)
  sdr$se_null <- N
  sdr
}

#' se_limit_ranges() for the limit parameters of `sdr$se_lost` that a
#' prediction may move along (an end that is not a separation, or a
#' parameter it leaves undetermined), or NULL. get_joint_cov() asks it
#' once per fit, so a fit that is never predicted from pays nothing.
#'
#' @noRd
se_limit_ranges_of <- function(fit, sdr) {
  lost <- sdr$se_lost
  if (!any(lost == "limit")) return(NULL)
  li <- se_limit_info(fit)
  ln <- names(lost)[lost == "limit"]
  ok <- li$kind[ln] %in% c("end", "undefined") & !(li$sep[ln] %in% TRUE)
  tryCatch(se_limit_ranges(fit, ln[ok]), error = keep_missing(NULL))
}

#' How far each limit direction can move with the likelihood level, for
#' jc_limit_extrap().
#'
#' The move test of jc_nonest() reads a quantity's derivative at the
#' estimate, which says nothing about a row outside the data: a `zi ~ x`
#' fit whose zi ran to its end (seed 7, zi_x at
#' -0.32 and undetermined) read the expected count at new x = -10 as
#' 0.099 with a standard error of 0.049, where a slope of -3 fits as well
#' and sends zi to 1 there.
#'
#' One direction per limit parameter, a joint end as one (`jw`), each
#' scaled to unit length in natural units (se_limit_units()). The level
#' range is found by doubling from half a unit to 1024 units each way,
#' the rest held, while the objective stays within `se_edge_tol` of the
#' stop's; that is up to 24 evaluations per direction for at most
#' `se_range_dirs` directions, paid once by a fit with a limit that is
#' predicted from.
#'
#' An undetermined parameter is moved with the ends at the far end of
#' their level ranges, toward their limits (`base`), and its own range is
#' measured there. The limit is the model the fit describes, so only what
#' moves there is undetermined. On frmtmb.eam's `mixture(wiener(max_ndt
#' = 0.4), lognormal())` with the wiener weight's logit at -23.4, the
#' wiener parameters moved at the stop shifted every fitted row's mean
#' (the mixture's mean is unbounded in the boundary separation, times a
#' weight of 6e-11) and gave 232 of 300 residuals a NaN standard error;
#' with the weight at 0 they do not enter the mean. The `zi ~ x` slope
#' above, with zi's intercept 1024 units further down, still sends zi to
#' 1 at x = -10 and leaves x = 3 where it is.
#'
#' Each entry: `pos` (outer positions), `w` (the direction, raw units),
#' `base` (the ends' shift, or NULL) and `t`, a grid over the level range.
#'
#' @noRd
se_limit_ranges <- function(fit, names) {
  if (!length(names)) return(NULL)
  li <- se_limit_info(fit)
  om <- outer_par_map(fit)
  p <- fit$opt$par
  np <- length(p)
  u <- se_limit_units(fit, om)
  unit <- function(w) w / sqrt(sum((w / u)^2))
  axis <- function(n, s = 1) {
    w <- numeric(np)
    w[match(n, om$names)] <- s
    unit(w)
  }
  jw <- if (is.matrix(li$jw) && NROW(li$jw) == np) li$jw
  dirs <- list()
  und <- logical(0)
  jn <- names[li$joint[names] %in% TRUE]
  for (n in setdiff(names, jn)) {
    dirs[[length(dirs) + 1L]] <- axis(n)
    und <- c(und, identical(unname(li$kind[n]), "undefined"))
  }
  for (k in seq_len(if (length(jn)) NCOL(jw) else 0L)) {
    # only a combination through a parameter asked for
    if (!any(om$names[jw[, k] != 0] %in% jn)) next
    dirs[[length(dirs) + 1L]] <- unit(jw[, k])
    und <- c(und, FALSE)
  }
  # a bound on the evaluations; the directions past it keep the move test
  # at the estimate alone
  keep <- seq_len(min(length(dirs), se_range_dirs))
  dirs <- dirs[keep]
  und <- und[keep]
  obj <- fit$obj
  saved <- obj_state_save(obj)
  on.exit(obj_state_restore(obj, saved), add = TRUE)
  # under one-block quadrature the fit's own tape is frozen at the
  # estimate and reads garbage away from it, so each point gets a rule
  # taped there (se_probe_fn())
  pf <- se_probe_fn(fit)
  fn <- function(q) tryCatch(se_quiet(pf(q)), error = function(e) NA_real_)
  f0 <- fn(p)
  if (!is.finite(f0)) return(NULL)
  level <- function(q) {
    d <- fn(q) - f0
    is.finite(d) && d <= se_edge_tol
  }
  reach <- function(q, w, s) {
    t <- 0
    for (k in seq_len(se_range_steps)) {
      tk <- 0.5 * 2^(k - 1L)
      if (!level(q + s * tk * w)) break
      t <- tk
    }
    t
  }
  base <- numeric(np)
  if (any(und)) {
    ends <- names(li$kind)[li$kind %in% "end"]
    ends <- ends[!(li$rise[ends] %in% TRUE)]
    ev <- lapply(ends[!(li$joint[ends] %in% TRUE)], function(n) {
      axis(n, sign(li$dir[[n]]))
    })
    for (k in seq_len(NCOL(jw))) ev[[length(ev) + 1L]] <- unit(jw[, k])
    for (v in ev) base <- base + reach(p, v, 1) * v
    # ends that interact may not be level together at their far ends
    for (k in seq_len(se_range_steps)) {
      if (level(p + base)) break
      base <- base / 2
    }
    if (!level(p + base)) base <- numeric(np)
  }
  out <- list()
  for (i in seq_along(dirs)) {
    w <- dirs[[i]]
    q <- if (und[i]) p + base else p
    ext <- c(reach(q, w, -1), reach(q, w, 1))
    if (all(ext == 0)) next
    out[[length(out) + 1L]] <- list(
      pos = seq_len(np), w = w, base = if (und[i] && any(base != 0)) base,
      t = seq(-ext[1L], ext[2L], length.out = se_range_grid))
  }
  out
}

#' The steps of se_limit_ranges()'s doubling search: half a natural unit
#' to `0.5 * 2^11 = 1024` units.
#'
#' @noRd
se_range_steps <- 12L

#' The points of se_limit_ranges()'s grid over a level range.
#'
#' @noRd
se_range_grid <- 41L

#' The most limit directions se_limit_ranges() measures, at up to 24
#' evaluations each: a factor with many levels at their end would
#' otherwise pay that per level.
#'
#' @noRd
se_range_dirs <- 50L

#' The fit-time standard-error check.
#'
#' Runs on the user's own call, after every other fit-time verdict, on
#' every fit at its maximum, whatever the optimizer reported: its code
#' is rounding's choice on a ridge, and nlminb's "false convergence"
#' also fires at a maximum, so a check that skipped those fits judged
#' the same model on one platform and not on another.
#' check_convergence() measures whether the stop is the maximum; a fit
#' that stopped short of it is left to its convergence warning, which
#' says so. An earlier check that named some parameters explains those
#' parameters only (se_explained_pars()).
#'
#' Cost. On a model without random effects the check reads the exact AD
#' Hessian, and the finite-difference one only when that shows a problem.
#' That is one gradient sweep per coefficient, so its share of the fit
#' grows with the number of coefficients (1.19 to 1.24 at 301). With
#' random effects it builds the finite-difference Hessian (fd_hessian(),
#' two to four gradients per outer parameter), which a later summary()
#' reuses,
#' when se_check_at_fit() says so: a decision on counted work, never on
#' the clock, so the same call warns at the same place on any machine
#' (a wall-clock budget deferred the same fit 1
#' time in 20 idle and 3 in 20 under load). Otherwise the check waits
#' for the first standard-error use, which builds the same Hessian
#' anyway and warns then (se_deferred_report()). The costs measured
#' against `check_se = "ignore"` are in the findings.
#' `frmtmb_control(check_se = "ignore")` skips
#' it.
#'
#' @noRd
se_check <- function(fit, control) {
  act <- control$check_se %||% "warning"
  if (identical(act, "ignore") || !length(fit$opt$par) ||
        !is.environment(fit$cache)) {
    return(invisible(NULL))
  }
  if (identical(fit$cache$se_explained, "convergence")) {
    # a stop short of the maximum: its convergence warning says the
    # standard errors are those of the stop, and vcov() must not say it
    # again in older words
    fit$cache$warned_nonfinite_cov <- TRUE
    return(invisible(NULL))
  }
  lost <- if (!is.null(fit$cache$sdr)) {
    fit$cache$sdr$se_lost
  } else {
    # under "stop" the check does not wait: a deferred check stopped at
    # the first summary() instead of at frm()
    an <- tryCatch(se_fit_analysis(fit, force = identical(act, "stop")),
                   error = keep_missing(identity))
    if (inherits(an, "error")) {
      re_check_act(act, paste0("The standard errors could not be ",
                               "computed: building the Hessian at the ",
                               "optimum failed (", conditionMessage(an),
                               ")"), cert = "se_failed")
      return(invisible(NULL))
    }
    if (is.null(an)) {
      fit$cache$se_deferred <- act
      return(invisible(NULL))
    }
    an$lost
  }
  se_report(fit, lost, act)
}

#' The fit-time analysis behind se_check(), or NULL when
#' se_check_at_fit() leaves it to the first standard-error use. Caches
#' what a later sdreport() reuses: the finite-difference Hessian
#' (`hessian_fixed`) and, when it found something, the analysis itself
#' (`se_analysis`). `force` builds the Hessian even where
#' se_check_at_fit() would wait. The result is kept (`se_fit_an`), so
#' that check_convergence() and nl_flat_message(), which ask before
#' se_check() does, do not make it build twice.
#'
#' @noRd
se_fit_analysis <- function(fit, force = FALSE) {
  if (is.environment(fit$cache) && !is.null(fit$cache$se_fit_an)) {
    return(fit$cache$se_fit_an)
  }
  an <- se_fit_analysis0(fit, force)
  if (!is.null(an) && is.environment(fit$cache)) fit$cache$se_fit_an <- an
  an
}

#' @noRd
se_fit_analysis0 <- function(fit, force) {
  ald <- ald_se_analysis(fit)
  if (!is.null(ald)) {
    fit$cache$se_analysis <- ald
    return(ald)
  }
  obj <- fit$obj
  p <- fit$opt$par
  if (!length(obj$env$random)) {
    saved <- obj_state_save(obj)
    Hx <- tryCatch(obj_he_cached(obj, p), error = function(e) NULL)
    obj_state_restore(obj, saved)
    if (is.matrix(Hx) && all(dim(Hx) == length(p)) && all(is.finite(Hx))) {
      Hs <- (Hx + t(Hx)) / 2
      an <- cov_from_hessian(fit, Hs, abs(Hx - t(Hx)) / 2, exact = TRUE)
      if (an$tier > 1L) {
        an$lost <- se_relabel(fit, an$lost)
        fit$cache$se_analysis <- an
      }
      return(an)
    }
  }
  if (!force && !se_check_at_fit(fit)) return(NULL)
  h <- fit_outer_hessian(fit)
  an <- cov_from_hessian(fit, h$H, h$E)
  # sdr_rescue() then keeps sdreport()'s inverse of this same Hessian
  # without asking again (tier 3's line probes evaluate the objective)
  h$clean <- an$tier == 1L
  fit$cache$hessian_fixed <- h
  if (an$tier > 1L) {
    an$lost <- se_relabel(fit, an$lost)
    fit$cache$se_analysis <- an
  }
  an
}

#' Does the fit-time check build the finite-difference Hessian of a fit
#' with random effects now, or leave it to the first standard-error use?
#'
#' Counted work, so the answer is the same on every run and every
#' machine: the build costs two gradients per outer parameter, and two
#' more for each column fd_hessian() takes again, so at most four, and it
#' runs when that bound is at most `se_check_share` of the objective and
#' gradient evaluations the optimizer made (`fit$opt$evals`, counted by
#' optimize_obj()), or when the fit has at most `se_check_np_free` outer
#' parameters. A fit without a count (a path that did not go through
#' optimize_obj()) has only the second rule. The retake took 16 to 20, 8
#' to 12 and 10 to 16 gradients on an LMM and a poisson GLMM of 1e5 rows
#' and a nonlinear fit of 2e4.
#'
#' @noRd
se_check_at_fit <- function(fit) {
  np <- length(fit$opt$par)
  if (np <= se_check_np_free) return(TRUE)
  ev <- fit$opt$evals
  is.numeric(ev) && length(ev) == 1L && is.finite(ev) &&
    4 * np <= se_check_share * ev
}

#' A gradient costs more than an objective value (on a Laplace
#' objective about two to four times), so a quarter of the counted
#' evaluations keeps the build under about a third of the fit's own
#' optimization work; see the findings for the measured costs.
#'
#' @noRd
se_check_share <- 0.25

#' Twenty gradients: what the smallest models always pay, so that
#' ordinary small fits are checked where they are made.
#'
#' @noRd
se_check_np_free <- 10L

#' Warn about the lost standard errors that no earlier check explained.
#'
#' @noRd
se_report <- function(fit, lost, act) {
  if (!length(lost)) return(invisible(NULL))
  # vcov() would otherwise say it again
  fit$cache$warned_nonfinite_cov <- TRUE
  ex <- se_explained_pars(fit)
  lost <- lost[!names(lost) %in% ex$pars]
  # a latent block at its limit is said by latres_limit_report(), whose
  # message names those parameters and says their Est.Error is NA: a
  # bernoulli ar(cov = TRUE) fit with sderr at 0.0015 and ar[1] at 1, a
  # ridge the objective measures as flat, also warned them "flat"
  lost <- lost[!latres_limit_par(fit, names(lost))]
  if (!length(lost)) return(invisible(NULL))
  kink <- lost == ald_se_reason
  if (any(kink)) ald_se_report(fit, lost[kink], act)
  lost <- lost[!kink]
  if (!length(lost)) return(invisible(NULL))
  bnd <- lost == "boundary"
  # a smooth, gp() or hsgp() block at zero is a term reduced to its
  # unpenalized part, which mgcv reports in silence and which most GAM
  # fits end with; only a block over grouping levels is lme4's singular
  # fit, the same split check_re_structure() makes
  said <- bnd & se_par_grouped(fit, names(lost)) &
    !latres_limit_par(fit, names(lost))
  # a length scale the likelihood does not read keeps its start's value,
  # and a prediction at a new position depends on it
  unread <- bnd & fit$cache$se_boundary_kind[names(lost)] %in% "gpflat"
  if (any(unread)) {
    se_boundary_act(act, gp_flat_message(fit, names(lost)[unread]),
                    pars = names(lost)[unread])
  }
  if (any(said)) {
    se_boundary_act(act, se_boundary_message(fit, lost[said]),
                    pars = names(lost)[said])
  }
  # family parameters at the end of their range, which leave nothing
  # undetermined, are the family's limiting case: a boundary fit too
  quiet <- lost == "limit" & se_limit_quiet(fit, lost)
  # a subclass of its own, which the nonlinear restart reads as the flat
  # direction it is (nl_flat_warning())
  if (any(quiet)) {
    se_boundary_act(act, se_limit_message(fit, lost[quiet]), cert = "limit",
                    pars = names(lost)[quiet])
  }
  # a coefficient run off toward the end of its range, where the
  # likelihood has no maximum, and those it leaves undetermined: an edge,
  # as separation is. Their standard errors are NaN and the others are
  # those of the model at the limit (the check removed the directions);
  # it stays a warning. A ray that still rises is a stop on the way up
  edge <- !bnd & !quiet & lost == "limit" & se_limit_edge(fit, lost)
  if (any(edge)) {
    re_check_act(act, latres_par_text(fit, se_lost_message(fit,
                                                           lost[edge])),
                 cert = "runoff", pars = names(lost)[edge])
  }
  rest <- !bnd & !quiet & !edge
  # a direction the curvature does not determine is the flat test's
  # verdict, whichever check measured it: the same ridge read
  # "undetermined" from the flat test and "se" from here by how flat it
  # was (a poisson ray at 1e-3 and at 1e-4)
  flat <- rest & se_lost_undetermined(fit, lost)
  # the worse level first: under check_se = "error" the first verdict
  # is the one that stops
  if (any(flat)) {
    re_check_act(act, latres_par_text(fit, se_lost_message(fit,
                                                           lost[flat])),
                 cert = "lost_flat", pars = names(lost)[flat])
  }
  if (any(rest & !flat)) {
    re_check_act(act, latres_par_text(fit, se_lost_message(fit,
                                                           lost[rest &
                                                                  !flat])),
                 cert = "lost_se", pars = names(lost)[rest & !flat])
  }
  invisible(NULL)
}

#' Are the "limit" parameters of `lost` (se_edge_limit()) all at the end
#' of their range or left undetermined there, none of them on a ray that
#' still rises? Then each is at an edge (se_report()).
#'
#' @noRd
se_limit_edge <- function(fit, lost) {
  nm <- names(lost)[lost == "limit"]
  if (!length(nm)) return(FALSE)
  li <- se_limit_info(fit)
  !anyNA(li$kind[nm]) && !any(li$rise[nm] %in% TRUE)
}

#' Which of `lost` (se_report()) are directions the data do not determine,
#' named by no other verdict of the fit: lost "flat" in an exact null,
#' whatever its source in tier 3 (se_flat_src_of()), which is a design's
#' (se_design_null(), with a mo() simplex step no row reads) or the
#' split of two group terms on the same columns (re_alias_outer()); or
#' in tier 3's flat subspace where the
#' flat-direction test, reading them free, calls them flat too
#' (cert_flat_check(), which reads an ill-conditioned design again in
#' its own coordinates). Tier 3's subspace alone is no proof: it removes
#' a direction below 1e-9 of the largest, and the identified raw
#' polynomial of test-se-reparam.R's body reads 1.6e-13 to 3e-13 there
#' at its maximum on 3 of 20 ulp draws. Nor is the flat test's reading:
#' a parameter at an end of its range is flat there too, so one the
#' likelihood ignores on one side only, along its own coordinate or along
#' a flat direction that moves a variance component (se_one_sided_dir():
#' a gp() field at its white limit, log sd 6 and log length scale -11),
#' is an edge. An exact alias is level on both sides. A direction of
#' coefficients alone is the limit check's.
#'
#' The check's "flat" is also an edge: a log sd the likelihood ignores
#' below its estimate, a row emptied by a
#' coefficient run off (a zero-inflation intercept at -21), a downward
#' direction the line probe did not confirm, a combination run off
#' together. Those keep the level "se" they had. So does a direction
#' another verdict names, whose level is that verdict's: the thresholds
#' an ordinal mixture's `ord_unplaced` holds.
#'
#' @noRd
se_lost_undetermined <- function(fit, lost) {
  out <- lost == "flat"
  if (!any(out)) return(out)
  src <- se_flat_src(fit)[names(lost)]
  named <- c(fit$cache$cert_named, cert_named_live(c("lost_se",
                                                     "lost_flat")))
  # a loss in an exact null is that null, whatever tier 3 or the flat
  # test read, since rounding decides those: a mo() simplex step no row
  # reads is an emptied row, not an edge (se_design_null()), and the
  # split of two group terms on the same columns (re_alias_outer())
  # reads 1.3e-6 to 2.2e-6 either side of the flat test's 1e-6 cut and
  # "neg" or "subspace" in tier 3, by the seed
  ex <- out & !src %in% "design" & !names(lost) %in% named
  if (any(ex)) {
    on <- outer_par_names(fit)
    j <- match(names(lost)[ex], on)
    nulls <- list(
      design = tryCatch(se_design_null(fit), error = keep_missing(NULL)),
      alias = tryCatch(re_alias_outer(fit), error = keep_missing(NULL)))
    for (k in names(nulls)) {
      N <- nulls[[k]]
      if (!NCOL(N) || NROW(N) != length(on) || anyNA(j)) next
      ld <- rowSums(abs(N[j, , drop = FALSE])) >
        sqrt(.Machine$double.eps) * max(abs(N))
      src[which(ex)[ld]] <- k
    }
  }
  out <- out & src %in% c("design", "alias", "subspace") &
    !names(lost) %in% named
  sub <- out & src %in% "subspace"
  if (any(sub)) {
    fl <- tryCatch(cert_flat_check(fit, unhold = names(lost)[sub]),
                   error = keep_missing(NULL))
    conf <- if (isTRUE(fl$flat)) attr(fl$pars, "outer") else character(0)
    out[sub] <- names(lost)[sub] %in% conf
    # a parameter the likelihood ignores on one side only is at an end
    # of its range (an sd at 0, a coefficient run off), which the flat
    # test also reads as flat; one it ignores on both sides, or on
    # neither (a combination), is not determined
    one <- which(out & sub)
    edge <- vapply(names(lost)[one], se_one_sided, NA, fit = fit)
    thn <- tryCatch({
      om <- outer_par_map(fit)
      om$names[om$comp == "theta"]
    }, error = keep_missing(character(0)))
    # or one it ignores on one side of a flat direction that moves a
    # variance component: the ridge of a gp() field to its white limit,
    # its sd and length scale together. A direction of coefficients
    # alone is the limit check's (se_edge_limit()): a ray with a finite
    # maximum two counts 1e-4 apart at the top of a poisson `y ~ x` is
    # level outward for 20 units, yet the data determine it no better
    # than at 1e-3, where the flat test reads it
    Nl <- if (length(one)) attr(fl$pars, "null")
    on <- outer_par_names(fit)
    if (NCOL(Nl) && NROW(Nl) == length(on)) {
      for (k in seq_len(NCOL(Nl))) {
        v <- Nl[, k]
        if (!all(is.finite(v)) || !any(v != 0)) next
        mv <- on[abs(v) > 1e-3 * max(abs(v))]
        if (!any(names(lost)[one] %in% mv) || !any(mv %in% thn)) next
        if (se_one_sided_dir(fit, v)) {
          edge <- edge | names(lost)[one] %in% mv
        }
      }
    }
    # and a block whose sd is at 0 has no correlation or range to
    # determine: those are undefined there (se_boundary_names())
    for (bk in fit$frame[["re_blocks"]] %||% list()) {
      bn <- thn[intersect(bk[["theta_idx"]], seq_along(thn))]
      if (any(names(lost)[one][edge] %in% bn)) {
        edge <- edge | names(lost)[one] %in% bn
      }
    }
    out[one[edge]] <- FALSE
  }
  out
}

#' The sources of the fit's "flat" losses (se_flat_src_of()), from the
#' analysis that made them.
#'
#' @noRd
se_flat_src <- function(fit) {
  cache <- fit$cache
  if (!is.environment(cache)) return(character(0))
  c(cache$sdr$se_flat_src, cache$se_fit_an$flat_src,
    cache$se_analysis$flat_src)
}

#' Are the "limit" parameters of `lost` (se_edge_limit()) all
#' coefficients of family parameters, none of them on a ray that still
#' rises? Then the fit is the family's limiting case (a beta_binomial()
#' precision run to the binomial, a negbinomial() shape to the poisson,
#' a student() `nu` to the gaussian, a zero-inflation probability to
#' zero), and the means keep the standard errors of the limit model, so
#' it gets the boundary message, as a variance component at zero does.
#' A family parameter's other coefficients that the limit leaves
#' undetermined (`nu ~ x`'s slope at the gaussian limit) join it, as the
#' correlation of a block whose variance is zero joins that boundary. A
#' mean coefficient at its end or left undetermined, or a covariance
#' parameter left undetermined, is a fit with no maximum likelihood
#' estimate for the mean model, and warns. So does a probability's slope
#' that separates its rows (se_limit_separating()), and a ray that still
#' rises, which is a stop on the way up and not a limit.
#'
#' @noRd
se_limit_quiet <- function(fit, lost) {
  nm <- names(lost)[lost == "limit"]
  if (!length(nm)) return(FALSE)
  li <- se_limit_info(fit)
  if (anyNA(li$kind[nm]) || any(li$rise[nm] %in% TRUE) ||
        any(li$sep %in% TRUE)) {
    return(FALSE)
  }
  om <- outer_par_map(fit)
  all(se_limit_family_par(fit, match(nm, om$names), om))
}

#' The boundary message for family parameters at the end of their range.
#'
#' @noRd
se_limit_message <- function(fit, lost) {
  kind <- se_limit_info(fit)$kind[names(lost)]
  ends <- names(lost)[kind %in% "end"]
  und <- names(lost)[kind %in% "undefined"]
  one <- length(ends) == 1L
  paste0("Boundary fit: ", se_limit_where(fit, ends),
         if (length(und)) {
           paste0("; ", paste(und, collapse = ", "),
                  if (length(und) == 1L) " is" else " are",
                  " undefined there, since the likelihood's curvature ",
                  "along ", if (length(und) == 1L) "it" else "them",
                  " vanishes at that limit")
         },
         ". The likelihood ",
         "does not fall as ", if (one) "it moves" else "they move",
         " further that way, so ",
         if (one && !length(und)) "it has" else "these have",
         " no standard error (NaN in summary(), vcov() and confint()); ",
         "the other standard errors are kept, as those of the model at ",
         "that limit. A family parameter at an end of its range is a ",
         "limiting case of the family: at the upper end beta_binomial() ",
         "becomes binomial(), negbinomial() poisson() and student() ",
         "gaussian(), at the lower end student() becomes the Cauchy, ",
         "and an intercept of a zero-inflation or mixing probability at ",
         "its limit drops that part of the model on the rows it reaches")
}

#' "`name` is at the end of its range, at `est` on the link scale and
#' moving toward +Inf", one clause per parameter.
#'
#' @noRd
se_limit_where <- function(fit, nms) {
  li <- se_limit_info(fit)
  one <- function(n) {
    paste0(n, " is at the end of its range (", format(li$est[[n]],
                                                        digits = 4),
           " on its link scale, moving toward ",
           if (li$dir[[n]] > 0) "+Inf" else "-Inf", ")")
  }
  paste(vapply(nms, one, ""), collapse = "; ")
}

#' The term labels of the random-effect blocks with a parameter at the
#' edge of its parameter space (`se_lost` "boundary").
#'
#' @noRd
se_boundary_blocks <- function(fit) {
  lost <- tryCatch(sdr_of(fit)$se_lost, error = keep_missing(NULL))
  bn <- names(lost)[lost == "boundary"]
  if (!length(bn)) return(character(0))
  om <- outer_par_map(fit)
  thn <- om$names[om$comp == "theta"]
  out <- character(0)
  for (bk in fit$frame[["re_blocks"]] %||% list()) {
    if (any(thn[bk[["theta_idx"]]] %in% bn)) {
      out <- c(out, bk[["term_label"]])
    }
  }
  out
}

#' Does each named outer parameter belong to a random-effect block over
#' grouping levels (rather than a smooth, gp() or hsgp() block)?
#'
#' @noRd
se_par_grouped <- function(fit, nms) {
  om <- outer_par_map(fit)
  thn <- om$names[om$comp == "theta"]
  out <- logical(length(nms))
  for (bk in fit$frame[["re_blocks"]] %||% list()) {
    if (is.null(bk[["levels"]])) next
    out[nms %in% thn[bk[["theta_idx"]]]] <- TRUE
  }
  out
}

#' A variance component at its boundary is reported at the level lme4
#' reports a singular fit: a message, not a warning. It is an ordinary
#' outcome of a correct fit (lme4 tells it apart from a convergence
#' problem for that reason): on 600 simulated random-intercept and
#' binomial fits it fired on 185, every one a fit lme4 calls singular,
#' so as a warning it would reach a third of such fits.
#' The `check_se` setting still decides:
#' "ignore" is silent and "stop" stops.
#'
#' @noRd
se_boundary_act <- function(what, msg, cert = "boundary",
                            pars = character(0), held = character(0)) {
  # an edge of the certificate (R/cert.R), whose class an error under
  # "stop" keeps
  switch(what %||% "warning",
         ignore = invisible(NULL),
         stop = cert_signal(msg, cert, pars = pars, kind = "error",
                            held = held),
         cert_signal(msg, cert, pars = pars, held = held))
}

#' The covariance parameters at the edge of their parameter space: a
#' parameter of a random-effect block that the standard-error check found
#' flat, and where the likelihood does not change as it moves further
#' toward its own end (se_at_edge()), toward zero for a log standard
#' deviation and toward the nearer infinity for the others (a
#' correlation or mixing parameter at its limit, a range run off). The
#' other flat parameters of a block whose standard deviation is at zero
#' join them, since a correlation or a range is undefined there. `lost`
#' is the named reasons of se_tier3().
#'
#' Asked of the likelihood and not of the estimate's size, because the
#' size is in the response's units: a cut at an sd of 1e-4, which
#' diagnose() reads, called a binomial group sd of 1.35e-4 that lme4
#' reports as singular an unidentified parameter (bin15, seed 57). A
#' parameter that
#' trades off against another (an
#' observation-level sd against sigma) is flat too, but moving it alone
#' costs likelihood, so it keeps its warning.
#'
#' Each name's kind ("zero", "limit", "undefined", "gpflat" for an exact
#' gp() length scale the likelihood does not read (gp_flat_scales()), or
#' "gpwhite" for an
#' approximate gp() at the white limit of its basis) is kept in
#' `fit$cache$se_boundary_kind` for the message.
#'
#' @noRd
se_boundary_names <- function(fit, lost) {
  th <- fit$estimates[["theta"]]
  if (!length(th)) return(character(0))
  om <- outer_par_map(fit)
  thn <- om$names[om$comp == "theta"]
  if (length(thn) != length(th)) return(character(0))
  sd_i <- tryCatch(log_sd_theta_index(fit), error = keep_missing(integer(0)))
  # a log sd run so far toward zero that its Hessian row overflows is
  # asked as a flat one is: a cumulative REML fit's group log sd at
  # -354.9 was "nonfinite", and predict() drew at the estimates where a
  # boundary holds the sd at zero and draws the rest
  flat <- names(lost)[lost == "flat" |
                        (lost == "nonfinite" & names(lost) %in% thn[sd_i])]
  if (!length(flat)) return(character(0))
  kind <- character(0)
  row <- logical(length(om$names))
  if (us_edge_at_max(fit)) {
    row <- tryCatch(as.vector(se_edge_cor(fit, length(om$names))),
                    error = keep_missing(row))
  }
  for (bk in fit$frame[["re_blocks"]] %||% list()) {
    ti <- bk[["theta_idx"]]
    ti <- ti[!is.na(ti) & ti >= 1L & ti <= length(th)]
    cand <- ti[thn[ti] %in% flat]
    if (!length(cand)) next
    dir <- ifelse(cand %in% sd_i, -1, sign(th[cand]))
    # a log sd whose row overflowed has no step further toward zero that
    # the objective can take; level over a step back up, it is at zero
    # (the cumulative fit at -354.9 rose by 1.6e-11 over 10 log units)
    over <- thn[cand] %in% names(lost)[lost == "nonfinite"]
    edge <- cand[vapply(seq_along(cand), function(i) {
      dir[i] != 0 && (se_at_edge(fit, thn[cand[i]], dir[i]) ||
                        (over[i] && cand[i] %in% sd_i &&
                           se_edge_off(fit, thn[cand[i]], dir[i]) &&
                           se_at_edge(fit, thn[cand[i]], -dir[i])))
    }, NA)]
    # a wider block's correlations reach their limit as a row, and one
    # entry moved alone turns the row (se_edge_cor())
    edge <- union(edge, cand[thn[cand] %in% om$names[row]])
    # an sd the optimizer left near zero short of an interior maximum is
    # flat toward zero too; a larger value that gains tells the two apart
    short <- edge[edge %in% sd_i][vapply(edge[edge %in% sd_i], function(j) {
      se_sd_gain_up(fit, j) > se_edge_tol
    }, NA)]
    # and one the likelihood does not read at any value is flat, with no
    # edge to be at (se_sd_at_zero())
    unread <- edge[edge %in% sd_i][vapply(edge[edge %in% sd_i], function(j) {
      !isTRUE(attr(se_sd_gain_up(fit, j), "moved") > se_edge_tol)
    }, NA)]
    # a correlation the optimizer left far out short of an interior one is
    # flat further out too; a move back toward 0 that gains tells the two
    # apart (se_cor_gain_back())
    shortcor <- edge[!(edge %in% sd_i)][vapply(edge[!(edge %in% sd_i)],
                                               function(j) {
      se_cor_short(fit, bk, j)
    }, NA)]
    edge <- setdiff(edge, c(short, unread, shortcor))
    k <- stats::setNames(ifelse(edge %in% sd_i, "zero", "limit"),
                         thn[edge])
    if (any(edge %in% sd_i)) {
      # a correlation or a range of a block whose variance is zero is
      # not at a limit, even where moving it changes nothing: it is
      # undefined there
      und <- setdiff(cand, edge[edge %in% sd_i])
      k <- k[edge %in% sd_i]
      k <- c(k, stats::setNames(rep("undefined", length(und)), thn[und]))
    } else if (identical(bk[["covstruct"]], "gp") &&
                 gp_exact_white(fit, bk)) {
      # an exact field's length scale at its white limit, in data units
      # and so of either sign (gp_exact_white())
      ls <- intersect(cand, ti[-1L])
      k <- c(k[setdiff(names(k), thn[ls])],
             stats::setNames(rep("limit", length(ls)), thn[ls]))
    } else if (length(cand) == length(ti) && gp_basis_white(bk, th[ti])) {
      # an approximate field under its basis's spacing is at a boundary
      # only where the ridge is proved level out to the white limit
      # (gp_white_ridge()); one step within grad_tol also passed a stop
      # 4.3e-4 short of it
      if (gp_white_ridge(fit, bk)) {
        k <- stats::setNames(rep("gpwhite", length(cand)), thn[cand])
      }
    } else if (is.null(bk[["levels"]]) && length(ti) >= 2L &&
                 length(cand) == length(ti) &&
                 se_block_ridge_edge(fit, thn[ti])) {
      # a gp() or hsgp() term none of whose hyperparameters the data
      # determine, flat along a joint move (an hsgp length scale at
      # exp(-11.9) where only sd^2 * length scale matters), which no
      # single coordinate's probe sees;
      # the curve keeps its uncertainty given them, as mgcv's does. A
      # one-hyperparameter block (an s() term) must pass the probe
      # itself: s(x) + s(x2) with x2 = x has both sds at log 0.42, flat
      # only jointly, and a move of either by -2 costs 0.99
      k <- stats::setNames(rep("limit", length(cand)), thn[cand])
    }
    # a length scale the likelihood does not read has no end to be at: the
    # probe above has no direction from a log of 0, the default start, and
    # calls any other start a limit. One verdict for every start
    unreadls <- setdiff(intersect(cand, gp_flat_scales(list(bk))),
                        if (any(edge %in% sd_i)) cand)
    k[thn[unreadls]] <- rep("gpflat", length(unreadls))
    kind <- c(kind, k, stats::setNames(rep("short", length(short)),
                                       thn[short]),
              stats::setNames(rep("shortcor", length(shortcor)),
                              thn[shortcor]))
  }
  kind <- kind[!duplicated(names(kind))]
  if (is.environment(fit$cache)) {
    fit$cache$se_boundary_kind <- c(fit$cache$se_boundary_kind, kind)
  }
  names(kind)[!kind %in% c("short", "shortcor")]
}

#' How much log-likelihood a larger value of a log standard deviation
#' gains: the best of the sd at 0.01, 0.03, 0.1, 0.3 and 1 times the
#' scale of its term (the residual sd where the response has one, else
#' 1 on the link scale), where that is above the estimate, the rest
#' held; 0 when none gains. At a boundary every interior value is worse,
#' so the callers refuse the boundary on any gain above `se_edge_tol`.
#'
#' A fit can stop far short of an interior maximum with an sd near zero,
#' where the log-likelihood is flat toward zero, so the edge test alone
#' calls it a boundary: on y ~ x + (1 | g) with the response in units of
#' 1e-3, seed 36, nlminb stopped with "false convergence (8)" at an sd
#' of 1.7e-12 times sigma, 0.825 below lme4's log-likelihood at 0.33.
#' With the
#' response in units of 1e3, seed 23, the fit stopped 7e-4 below lme4,
#' whose sd is 0.053 times sigma; held at the fit's other values the
#' log-likelihood gains 4.3e-4 at 0.03 sigma and loses at 0.1 sigma,
#' which is why the grid starts low and the threshold is not `grad_tol`.
#'
#' Attribute `moved` is the largest change of the log-likelihood over
#' the same values, either sign: 0 when none was asked, so a caller that
#' needs the likelihood to read the sd (se_sd_at_zero()) refuses then.
#' Attribute `at` is the log sd of the best gain, NULL when none gains.
#' The answer is kept per sd in the fit's cache, since se_edge_sd() and
#' se_boundary_names() both ask it of the same point.
#'
#' @noRd
se_sd_gain_up <- function(fit, k) {
  key <- paste0("sd_up_", k)
  hit <- if (is.environment(fit$cache)) fit$cache$se_sd_up[[key]]
  if (!is.null(hit) && identical(hit$par, fit$opt$par)) return(hit$value)
  out <- se_sd_gain_up0(fit, k)
  if (is.environment(fit$cache)) {
    fit$cache$se_sd_up[[key]] <- list(par = fit$opt$par, value = out)
  }
  out
}

#' @noRd
se_sd_gain_up0 <- function(fit, k) {
  none <- structure(0, moved = 0)
  th <- fit$estimates[["theta"]]
  om <- outer_par_map(fit)
  thpos <- which(om$comp == "theta")
  p <- fit$opt$par
  if (length(thpos) != length(th) || length(om$names) != length(p)) {
    return(none)
  }
  scale <- se_sd_scale(fit, k)
  up <- log(c(0.01, 0.03, 0.1, 0.3, 1) * scale)
  up <- up[up > p[thpos[k]]]
  # a quadrature tape is not accurate above the sd it was fitted at: on
  # test-quadrature-defects.R's nested beta fit, an sd at exp(-11.2)
  # moved up by 2 lowered it by 0.009 and moved to 0.01 by 17, where the
  # Laplace objective rose by 0.0015. So the rule is anchored again at
  # each value (se_probe_fn())
  obj <- fit$obj
  fn <- se_probe_fn(fit)
  saved <- obj_state_save(obj)
  on.exit(obj_state_restore(obj, saved), add = TRUE)
  f0 <- tryCatch(fn(p), error = function(e) NA_real_)
  if (!is.finite(f0)) return(none)
  # an sd in a block far out in its column's units moves with the rest
  # of the block held in the centered coordinates (se_sd_move())
  mv <- se_sd_move(fit, p, thpos[k])
  # the best gain over the moves, and the plain move's own, which alone
  # says whether the likelihood reads the sd (`moved`)
  at <- function(v) {
    fx <- vapply(mv(v), function(q) {
      tryCatch(se_quiet(fn(q)), error = function(e) NA_real_)
    }, 0)
    c(if (any(is.finite(fx))) f0 - min(fx[is.finite(fx)]) else NA_real_,
      f0 - fx[1L])
  }
  g2 <- vapply(up, at, numeric(2))
  gain <- g2[1L, ]
  gain1 <- g2[2L, ]
  # where the plain move's best gain was, for an escape from the stop
  # (sd_up_escape(), which moves the sd alone): an escape to a centered
  # move's point landed a two-slope year (seed 6) where every sd was
  # at zero to each move, 29.5 short, as a boundary
  ok1 <- is.finite(gain1) & gain1 > 0
  best <- if (any(ok1)) up[ok1][which.max(gain1[ok1])]
  up <- up[is.finite(gain)]
  gain <- gain[is.finite(gain)]
  # Whether the likelihood reads the sd at all is asked beyond the
  # grid too: a group effect off the response's scale (an nl term
  # times 1e-4) moved the objective by less than 1e-6 over the grid and
  # by 6.5 to 40 at the log sd + 10,
  # where an sd the likelihood ignores
  # (test-diagnostics-ux.R's flat peak) moves it by nothing
  far2 <- at(p[thpos[k]] + se_sd_far)
  far <- far2[1L]
  moved <- max(abs(c(gain1[is.finite(gain1)], far2[2L][is.finite(far2[2L])],
                     0)))
  # and a gain out there is a stop short of a maximum the grid does not
  # reach: the grid is on the response's scale, and the sd of a random
  # slope on a column spread 1e-5 has its maximum near 1e5 times that.
  # Under autoscale = FALSE such a stop at sd 1, 9.2 units short, was
  # called "at zero"
  g1 <- c(gain1[is.finite(gain1)], 0)
  if (isTRUE(far2[2L] > max(g1))) best <- p[thpos[k]] + se_sd_far
  if (isTRUE(far > max(c(0, gain)))) gain <- c(gain, far)
  # `plain`, the plain move's best gain, is what sd_up_escape() asks
  structure(if (length(gain)) max(0, gain) else 0, moved = moved,
            at = best, plain = max(g1, far2[2L], na.rm = TRUE))
}

#' The scale of the term of the `k`th theta, against which
#' se_sd_gain_up() places its grid and smooth_sd_refit() its starts: the
#' median residual sd (a mixture component's own, `sigma<k>` for
#' `mu<k>`) where the term is in one of the response's location
#' predictors on the identity link and the response has one, else 1 on
#' the term's own predictor scale.
#'
#' A term in another predictor, such as sigma's, or behind another link
#' is not in the response's units: the sd of a smooth in sigma's
#' log-link predictor does not change when y is scaled, but the residual
#' sd does. At y * 100 a line at 0.01 of that sd was log(0.01 * 450) =
#' 1.5, and a measured case stayed short.
#' It is still a guess: a nonlinear parameter a location body
#' reaches is read in y's units whatever its own (exp(B): 496.8 at y *
#' 1000), and a count family has no residual sd to read, so
#' smooth_sd_refit() chooses its direction without it.
#'
#' @noRd
se_sd_scale <- function(fit, k) {
  for (bk in fit$frame[["re_blocks"]] %||% list()) {
    if (!k %in% bk[["theta_idx"]]) next
    key <- bk[["components"]][[1L]]$lp_key
    lp <- fit$frame[["linpreds"]][[key]]
    if (!se_sd_on_y_scale(fit, lp)) break
    # the residual's own scale: under ar(cov = TRUE) sigma is the
    # innovation sd, smaller than a residual's
    rs <- lp[["resp"]]
    dp <- tryCatch(autocor_marg_dpars(fit, rs, eval_dpars(fit, b = NULL)[[rs]]),
                   error = keep_missing(NULL))
    sg <- dp[[if (grepl("^mu[0-9]+$", lp[["dpar"]])) {
      sub("^mu", "sigma", lp[["dpar"]])
    } else "sigma"]]
    if (is.numeric(sg) && length(sg) && all(is.finite(sg))) {
      return(stats::median(sg))
    }
    break
  }
  1
}

#' The outer points with the log standard deviation at outer position
#' `j` set to `v`, the rest held, as a function of `v` returning a list
#' of points, the plain move first, for se_sd_gain_up(), which keeps the
#' best gain and reads whether the likelihood reads the sd off the plain
#' move alone. Where `j` is in a block of outer_re_basis(), the sd also
#' moves with the rest of the block held in its centered coordinates,
#' once with the correlations of its row held and once with them at 0,
#' since at an sd of 0 they mean nothing. On a nested-year design
#' (seed 506) under `autoscale = FALSE` the second level's slope sd
#' stopped at exp(-28.5), 0.389 short, with its correlation parameter
#' at -1.95; every plain move up lost, so it was called a boundary with
#' no warning. A first build took the
#' centered moves alone, and also for `moved`: on the out-of-sample
#' two-slope year (seed 6) every sd was then called at zero, in a
#' boundary message on a fit 29.5 units short that 0.84.0 warned on.
#'
#' @noRd
se_sd_move <- function(fit, p, j) {
  plain <- function(v) {
    q <- p
    q[j] <- v
    list(q)
  }
  U <- tryCatch(outer_re_basis(fit), error = keep_missing(NULL))
  for (b in attr(U, "blocks")) {
    i <- match(j, b$pos)
    if (is.na(i) || is.null(b$T)) next
    tc <- b$to_c(p[b$pos])
    # a slope's centered log sd is its own plus the log of its scale
    shift <- -log(b$T[i, i])
    # at an sd of 0 the correlations of its row are not determined, so
    # the move is also taken with them at 0
    d <- nrow(b$T)
    lt <- matrix(0L, d, d)
    lt[lower.tri(lt)] <- seq_len(d * (d - 1L) / 2L)
    rc <- d + c(lt[i, ], lt[, i])[c(lt[i, ], lt[, i]) > 0]
    if (length(tc) == d + 1L) rc <- d + 1L
    return(function(v) {
      w <- tc
      w[i] <- v + shift
      w0 <- w
      w0[rc] <- 0
      c(plain(v), lapply(list(w, w0), function(u) {
        q <- p
        q[b$pos] <- b$to_raw(u)
        q
      }))
    })
  }
  plain
}

#' Is the predictor `lp` one of the response's location predictors on
#' the identity link, where a term's coefficients are in the response's
#' units? The location predictors are the response's primary ones: `mu`,
#' each `mu<k>` of a mixture, and the nonlinear parameters a location
#' body reaches, which keep the residual's scale as a slope of `mu` does.
#'
#' @noRd
se_sd_on_y_scale <- function(fit, lp) {
  lk <- lp[["link"]]
  if (is.list(lk)) lk <- lk[["name"]]
  if (!identical(lk, "identity")) return(FALSE)
  for (r in fit$spec$responses %||% list()) {
    if (!identical(r[["resp_name"]], lp[["resp"]])) next
    prim <- r[["primary_dpars"]] %||% r[["family"]][["primary_dpars"]] %||%
      "mu"
    return(lp[["dpar"]] %in% prim)
  }
  FALSE
}

#' How far up, on the log scale, se_sd_gain_up() asks whether the
#' likelihood reads a standard deviation at all.
#'
#' @noRd
se_sd_far <- 10

#' Is a block of hyperparameters flat along its own flattest direction?
#' The block's rows of the outer Hessian the check kept
#' (`hessian_fixed`), scaled to unit diagonal; a move along the smallest
#' eigenvector, scaled so that its largest component is `se_edge_step`,
#' leaves the likelihood within `grad_tol` on at least one side.
#'
#' @noRd
se_block_ridge_edge <- function(fit, names) {
  H <- if (is.environment(fit$cache)) fit$cache$hessian_fixed$H
  nm <- outer_par_names(fit)
  j <- match(names, nm)
  p <- fit$opt$par
  if (is.null(H) || anyNA(j) || NROW(H) != length(p)) return(FALSE)
  Hb <- H[j, j, drop = FALSE]
  D <- sqrt(abs(diag(Hb)))
  if (!all(is.finite(Hb)) || !all(D > 0)) return(FALSE)
  v <- eigen(Hb / outer(D, D), symmetric = TRUE)$vectors
  v <- v[, ncol(v)] / D
  v <- v * se_edge_step / max(abs(v))
  tol <- fit$control$grad_tol %||% 1e-3
  obj <- fit$obj
  saved <- obj_state_save(obj)
  on.exit(obj_state_restore(obj, saved), add = TRUE)
  f <- function(x) tryCatch(obj$fn(x), error = function(e) NA_real_)
  f0 <- f(p)
  ch <- vapply(c(1, -1), function(s) {
    q <- p
    q[j] <- q[j] + s * v
    abs(f(q) - f0)
  }, 0)
  is.finite(f0) && any(is.finite(ch) & ch <= tol)
}

#' Is the estimate at the end of this parameter's range, as far as the
#' likelihood can tell? One objective evaluation with the parameter
#' moved by `se_edge_step` in direction `dir` (a factor of 0.14 on a
#' standard deviation), the rest held: at an end, moving further changes
#' the log-likelihood by no more than `se_edge_tol`.
#'
#' Not within `grad_tol`: an interior estimate with little curvature
#' also changes by less than that. Asked of every log sd (se_edge_sd()),
#' a `grad_tol` test called 5 of 331 fits lme4 does not call singular
#' boundary fits (sds of 0.014 to 0.074), whose
#' log-likelihood falls by 1e-5 or more; at a boundary it moves by
#' about 1e-8 (ri20 seed 30). Two-sided, so that
#' a parameter whose log-likelihood still rises toward its end (a
#' correlation beside an sd at exp(-6.6), rising 9.3e-5 over a move of
#' 2) is not called settled there.
#'
#' @noRd
se_at_edge <- function(fit, name, dir) {
  p <- fit$opt$par
  j <- match(name, outer_par_names(fit))
  if (is.na(j) || length(p) != length(outer_par_names(fit))) return(FALSE)
  obj <- fit$obj
  fn <- se_probe_fn(fit)
  saved <- obj_state_save(obj)
  on.exit(obj_state_restore(obj, saved), add = TRUE)
  q <- p
  q[j] <- q[j] + dir * se_edge_step
  f0 <- tryCatch(fn(p), error = function(e) NA_real_)
  f1 <- tryCatch(fn(q), error = function(e) NA_real_)
  is.finite(f0) && is.finite(f1) && abs(f1 - f0) <= se_edge_tol
}

#' Does the likelihood ignore parameter `name` on one side of its
#' estimate only, the rest held? Then it is at an end of its range: an sd
#' at 0, a coefficient run off. Each side is moved by `se_one_sided_steps`
#' in turn, until the objective changes by more than `se_edge_tol` (or
#' leaves its domain, an end too); a side that never changes is ignored.
#' FALSE where both sides change (a combination that moving one
#' parameter alone breaks) or neither does (a parameter the likelihood
#' does not read at all). A group log sd at -10.5 or a residual log sd at
#' -18.2 is level for a step of 2 either way, which se_at_edge() alone
#' cannot tell from a parameter the likelihood does not read.
#'
#' @noRd
se_one_sided <- function(fit, name) {
  j <- match(name, outer_par_names(fit))
  if (is.na(j)) return(FALSE)
  v <- numeric(length(outer_par_names(fit)))
  v[j] <- 1
  se_one_sided_dir(fit, v)
}

#' se_one_sided() along direction `v` of the outer parameters (natural
#' units, scaled so that its largest entry is 1), the steps along `v`.
#' A ridge to an end moves several parameters at once: a gp() field's sd
#' up as its length scale goes to 0 (the white limit, log sd 6 and log
#' length scale -11). Moving either alone changes the likelihood on both
#' sides; moving along the ridge does so on one side only.
#'
#' @noRd
se_one_sided_dir <- function(fit, v) {
  p <- fit$opt$par
  if (length(p) != length(v) || !any(v != 0) || anyNA(v)) return(FALSE)
  v <- v / max(abs(v))
  obj <- fit$obj
  fn <- se_probe_fn(fit)
  saved <- obj_state_save(obj)
  on.exit(obj_state_restore(obj, saved), add = TRUE)
  f0 <- tryCatch(se_quiet(fn(p)), error = function(e) NA_real_)
  if (!is.finite(f0)) return(FALSE)
  moves <- vapply(c(1, -1), function(dir) {
    for (s in se_one_sided_steps) {
      f1 <- tryCatch(se_quiet(fn(p + dir * s * v)),
                     error = function(e) NA_real_)
      if (!is.finite(f1) || abs(f1 - f0) > se_edge_tol) return(TRUE)
    }
    FALSE
  }, NA)
  xor(moves[1L], moves[2L])
}

#' The steps se_one_sided() takes on each side, smallest first: that of
#' se_at_edge(), then far enough to reach the scale of a log sd run to
#' -18 or a coefficient run to -21.
#'
#' @noRd
se_one_sided_steps <- c(2, 5, 10, 20)

#' Does a step of se_at_edge()'s size along `dir` leave the objective's
#' domain, where the objective is finite at the fit? Then the parameter
#' has run to the end its parameterization can represent in that
#' direction (a log sd whose exp(-2 theta) overflows toward zero).
#'
#' @noRd
se_edge_off <- function(fit, name, dir) {
  p <- fit$opt$par
  j <- match(name, outer_par_names(fit))
  if (is.na(j) || length(p) != length(outer_par_names(fit))) return(FALSE)
  obj <- fit$obj
  fn <- se_probe_fn(fit)
  saved <- obj_state_save(obj)
  on.exit(obj_state_restore(obj, saved), add = TRUE)
  q <- p
  q[j] <- q[j] + dir * se_edge_step
  f0 <- tryCatch(se_quiet(fn(p)), error = function(e) NA_real_)
  f1 <- tryCatch(se_quiet(fn(q)), error = function(e) NA_real_)
  is.finite(f0) && !is.finite(f1)
}

#' Is a row under its noise floor curved all the same, measured along its own
#' parameter at two steps, each a thousandth of its unit and more?
#'
#' The Hessian's steps are in absolute predictor units, so that a design at unit
#' scale keeps its Hessian bit for bit, and at y * 1000 and noise 0.1 they read
#' the `lscale` gradient's rounding: the floor is the row's largest asymmetry,
#' one noisy partner sets it, and the `(Intercept)` row, curvature 0.6 at two
#' steps within 1e-4, read flat and took every fitted standard error.
#' A row that is noise does not read one number twice.
#'
#' @noRd
se_row_curved <- function(j, fit, p, u) {
  obj <- fit$obj
  saved <- obj_state_save(obj)
  on.exit(obj_state_restore(obj, saved), add = TRUE)
  h <- 1e-3 * u[j]
  d <- function(s) {
    q <- p
    q[j] <- p[j] + s * h
    up <- drop(obj$gr(q))[j]
    q[j] <- p[j] - s * h
    (up - drop(obj$gr(q))[j]) / (2 * s * h)
  }
  d1 <- tryCatch(d(1), error = function(e) NA_real_)
  d2 <- tryCatch(d(4), error = function(e) NA_real_)
  isTRUE(d1 > 0 && d2 > 0 && abs(d1 / d2 - 1) <= 0.1 && d1 * u[j]^2 > se_empty_row)
}

#' The rounding allowed in se_at_edge(): a Laplace objective's inner
#' solve is accurate to far below this, and a quadrature one moved by 2
#' changed by 3e-9.
#'
#' @noRd
se_edge_tol <- 1e-6

#' How far se_at_edge() moves a parameter on its internal scale.
#'
#' A step of 2 on the log scale tells a standard deviation the data
#' ignore (its row is noise, so the change is below 1e-6) from one that
#' trades off against another parameter (an observation-level sd moved
#' alone costs whole units of log-likelihood). A step of 20 left the
#' range where a quadrature objective is accurate: on the nested beta
#' fit of test-quadrature-defects.R an sd at exp(-11.2) moved by -5
#' changed it by 1.8, by -20 gave NaN, and by -2 changed it by 3e-9.
#'
#' @noRd
se_edge_step <- 2

#' The most points se_limit_dir() reads on the way back to zero.
#'
#' @noRd
se_edge_walk <- 24

#' The message for variance components at their boundary.
#'
#' @noRd
se_boundary_message <- function(fit, lost) {
  nms <- names(lost)
  kind <- fit$cache$se_boundary_kind[nms]
  kind[is.na(kind)] <- "limit"
  lab <- se_boundary_labels(fit, nms)
  part <- function(k, one, more) {
    n <- lab[kind == k]
    if (!length(n)) return(NULL)
    paste(paste(n, collapse = ", "),
          if (length(n) == 1L) paste("is", one) else paste("are", more))
  }
  parts <- c(part("zero", "at zero", "at zero"),
             part("limit", "at the limit of its range",
                  "at the limits of their ranges"),
             part("undefined",
                  "undefined there, since a standard deviation of its term
                   is zero",
                  "undefined there, since a standard deviation of their
                   terms is zero"))
  parts <- gsub("\\s+", " ", parts)
  one <- length(lost) == 1L
  paste0("Boundary (singular) fit: ", paste(parts, collapse = "; "),
         ". The likelihood does not change as ",
         if (one) "it moves" else "they move", " further that way, so ",
         if (one) "it has" else "they have",
         " no standard error (NaN in summary(), vcov() and confint()); ",
         "the other standard errors are kept. lme4 reports such a fit as ",
         "singular; diagnose() lists the components at the boundary")
}

#' The message for the length scales of an exact gp() that the likelihood
#' does not read (gp_flat_scales()).
#'
#' @noRd
gp_flat_message <- function(fit, nms) {
  one <- length(nms) == 1L
  paste0("The likelihood does not depend on ",
         paste(se_boundary_labels(fit, nms), collapse = ", "),
         ", ", if (one) "a gp() length scale" else "gp() length scales",
         " along which every row of a level has the same position. ",
         if (one) "It keeps" else "They keep",
         " the starting value and ", if (one) "has" else "have",
         " no standard error (NaN in summary(), vcov() and confint()); ",
         "no other estimate depends on ", if (one) "it" else "them",
         ". A prediction at another ",
         "position of that level depends on the starting value, and ",
         "fitted() gives it no standard error. A prior on the length ",
         "scale determines it (set_prior(), class \"lscale\")")
}

#' brms's name for a covariance parameter where it has one of its own
#' (`sd_g__Intercept`, `cor_g__Intercept__x`, par_alias_index()), and
#' otherwise `theta_k (sd of <term> <column>)` or `theta_k (in <term>)`.
#'
#' @noRd
se_boundary_labels <- function(fit, nms) {
  out <- flat_par_display(fit, nms)
  om <- outer_par_map(fit)
  thn <- om$names[om$comp == "theta"]
  for (bk in fit$frame[["re_blocks"]] %||% list()) {
    hit <- out %in% thn[bk[["theta_idx"]]]
    out[hit] <- paste0(out[hit], " (in ", bk[["term_label"]], ")")
  }
  ai <- tryCatch(par_alias_index(fit), error = keep_missing(integer(0)))
  pos <- match(nms, om$names)
  for (i in seq_along(nms)) {
    a <- names(ai)[ai == pos[i]]
    if (length(a) && !is.na(pos[i])) out[i] <- a[1L]
  }
  out
}

#' The deferred half of se_check(): the first standard-error use of a fit
#' whose check waited (se_check_at_fit()) reports what it finds, once.
#'
#' Once means once to the CALLER. Several readers of the covariance run
#' it inside their own suppressWarnings() (fixef() reads vcov() that
#' way), and a report raised there was muffled and then marked as given,
#' so the fit lost its warning for good. Inside
#' such a call the report stays pending for the next standard-error use;
#' the readers that suppress call se_flush_deferred() first, so that
#' their own caller gets it.
#'
#' @noRd
se_deferred_report <- function(fit, sdr) {
  act <- if (is.environment(fit$cache)) fit$cache$se_deferred
  if (is.null(act) || se_muffled_inside()) return(invisible(NULL))
  fit$cache$se_deferred <- NULL
  # what it says joins the certificate (fit_cert())
  withCallingHandlers(se_report(fit, sdr$se_lost, act),
                      frmtmb_cert = function(cnd) {
                        fit$cache$cert_late <- c(fit$cache$cert_late,
                                                 cnd$cert$reasons)
                      })
  # a family check that reads the covariance waited with it
  fit_end_deferred_checks(fit)
}

#' Is this call running inside a suppressWarnings() that frmtmb or one of
#' its extensions wrote? A user's own suppressWarnings() is the user
#' declining the warning, which counts as delivered.
#'
#' @noRd
se_muffled_inside <- function() {
  sw <- base::suppressWarnings
  par <- sys.parents()
  for (i in seq_len(sys.nframe())) {
    if (!identical(sys.function(i), sw) || par[i] < 1L) next
    # the function that called it, not the environment it ran in: a
    # testthat test environment also has the namespace above it
    te <- environment(sys.function(par[i]))
    if (is.environment(te) && isNamespace(te) &&
          startsWith(getNamespaceName(te), "frmtmb")) {
      return(TRUE)
    }
  }
  FALSE
}

#' Deliver a pending deferred report before a covariance reader that
#' runs under suppressWarnings(), so that the report reaches its caller.
#' Errors are left to the reader, which handles them its own way.
#'
#' @noRd
se_flush_deferred <- function(fit) {
  if (is.environment(fit$cache) && (!is.null(fit$cache$se_deferred) ||
                                      !is.null(fit$cache$fit_end_deferred))) {
    tryCatch(sdr_of(fit), error = keep_missing(NULL))
  }
  invisible(NULL)
}

#' What other checks have already explained: `list(pars)`.
#'
#' Precedence is per parameter. An earlier warning explains the
#' parameters it is about and no others, so a verdict on one parameter
#' does not hide another verdict on the same fit:
#'
#' - the structural checks that run before the fit name theirs, and
#'   record them as the frame attribute `se_explained` only when they
#'   warned, not under "ignore": a grouping factor with one level
#'   explains that term's standard deviation, an observation-level
#'   effect its standard deviation and the residual sd;
#' - a family's fit-end check (fit_end_checks()) and the nonlinear
#'   flat-direction warning (nl_flat_message()) record the parameters
#'   their warning is about (se_explain()); a warning that names none
#'   explains none. Explaining every lost parameter instead hid the
#'   boundary message of a group sd at 0 beside the nonlinear alias of
#'   `y ~ a + b + c * x`, `a ~ 1 + (1 | g)`, on 20 of 20 ulp draws;
#' - the separation warning of check_convergence() explains the
#'   coefficients it names;
#' - the convergence verdict explains the whole fit, and se_check()
#'   returns before asking.
#'
#' @noRd
se_explained_pars <- function(fit) {
  # the parameters a fit-end verdict named (se_explain())
  named <- fit$cache$se_explained_named %||% character(0)
  # the coefficients check_convergence() named in its separation warning
  sep <- c(fit$cache$se_explained_sep %||% character(0), named)
  ent <- attr(fit$frame, "se_explained")
  if (!length(ent)) return(list(pars = sep))
  om <- outer_par_map(fit)
  th <- om$names[om$comp == "theta"]
  bd <- names(fit$frame[["par_template"]][["betad"]])
  out <- character(0)
  for (e in ent) {
    out <- c(out, th[e$theta_idx])
    if (identical(e$kind, "olre")) {
      lp <- fit$frame[["linpreds"]][[linpred_key(e$resp, "sigma")]]
      if (!is.null(lp) && identical(lp[["par"]], "betad")) {
        out <- c(out, bd[lp[["idx"]]])
      }
      # the simplex of a mo() term on sigma moves along with its cells
      for (m in lp[["mo"]]) out <- c(out, om$names[om$comp == m$zeta])
    }
  }
  list(pars = c(out[!is.na(out)], sep))
}

#' Record the outer parameters a fit-end verdict names (se_explained_pars()),
#' just before it warns. `pars` are outer parameter names (se_lp_pars(),
#' outer_par_names() for a verdict on every standard error).
#'
#' @noRd
se_explain <- function(fit, pars) {
  if (is.environment(fit$cache) && length(pars)) {
    fit$cache$se_explained_named <- unique(c(fit$cache$se_explained_named,
                                             pars))
  }
  invisible(NULL)
}

#' The outer names of the coefficients of response `resp`'s linear
#' predictors for `dpars` (or of `lp` itself, columns `cols`). A held
#' or nonlinear predictor contributes none of its own.
#'
#' @noRd
se_lp_pars <- function(fit, resp = NULL, dpars = character(0), lp = NULL,
                       cols = NULL) {
  lps <- if (!is.null(lp)) list(lp) else {
    lapply(dpars, function(dp) fit$frame[["linpreds"]][[linpred_key(resp, dp)]])
  }
  om <- outer_par_map(fit)
  out <- character(0)
  for (q in lps) {
    if (is.null(q) || !is.null(q[["constant"]]) || is.null(q[["par"]])) next
    cp <- q[["par"]]
    idx <- q[["idx"]]
    if (!is.null(cols)) idx <- idx[cols]
    pos <- seq_along(fit$frame[["par_template"]][[cp]])
    if (identical(cp, "betad")) {
      pos <- setdiff(pos, fit$frame[["betad_fixed_idx"]])
    }
    nm <- om$names[om$comp == cp]
    if (length(nm) != length(pos)) next
    hit <- nm[match(idx, pos)]
    out <- c(out, hit[!is.na(hit)])
  }
  unique(out)
}

#' A flat mean coefficient of a binomial-type fit that has run far out
#' on the link, in a predictor separation_check() found separated, is
#' separation, which says what happened better than "flat" does.
#' A flat variance component at
#' zero is a boundary fit (se_boundary_names()).
#'
#' @noRd
se_relabel <- function(fit, lost) {
  if (!length(lost)) return(lost)
  # first, so that a covariance parameter it leaves undetermined is not
  # read as a boundary of its own
  lk <- se_limit_info(fit)$kind
  lost[names(lost) %in% names(lk) & lost == "flat"] <- "limit"
  lost[names(lost) %in% se_boundary_names(fit, lost) &
         lost %in% c("flat", "nonfinite")] <- "boundary"
  kind <- fit$cache$se_boundary_kind
  lost[names(lost) %in% names(kind)[kind == "short"] &
         lost == "flat"] <- "short"
  lost[names(lost) %in% names(kind)[kind == "shortcor"] &
         lost == "flat"] <- "shortcor"
  if (fit$REML || isTRUE(fit$control$profile)) return(lost)
  om <- outer_par_map(fit)
  pb <- which(om$comp == "beta")
  sep <- character(0)
  for (lp in fit$frame[["linpreds"]]) {
    fam <- fit$spec$responses[[lp[["resp"]]]]$family
    if (!identical(lp[["par"]], "beta") ||
          !fam[["family"]] %in% separation_families ||
          !lp[["dpar"]] %in% (fam[["primary_dpars"]] %||% "mu")) next
    pos <- pb[lp[["idx"]]]
    pos <- pos[!is.na(pos)]
    sep <- c(sep, om$names[pos][abs(fit$opt$par[pos]) > 10])
  }
  # only where check_convergence()'s certificate proved separation in
  # that predictor: a flat coefficient above 10 on unseparated data (a
  # bernoulli polynomial) is not one
  sep <- intersect(sep, fit$cache$se_explained_sep %||% character(0))
  # a proved separation says more than a coefficient at the end of its
  # range (se_edge_limit()), which it is too
  hit <- names(lost) %in% sep & lost %in% c("flat", "limit")
  lost[hit] <- "separation"
  lost
}

#' Separation in a binomial-type mean, proved rather than guessed.
#'
#' The maximum likelihood of a binomial-type mean does not exist when
#' some combination `d` of the coefficients moves every observation it
#' moves toward that observation's own outcome (complete separation when
#' it moves all of them, quasi-complete otherwise; Albert and Anderson
#' 1984). The likelihood then rises without end along `d`, the optimizer
#' stops wherever its limits do, and that stop is platform-dependent: on
#' `yb ~ z + x` with `yb = z > 0` nlminb stopped at code 0 after 1939
#' evaluations with the reference BLAS and at code 9 ("function
#' evaluation limit reached") after 1997 with OpenBLAS, which then said
#' nothing about separation.
#'
#' The fit itself supplies `d`. The observations whose fitted
#' probability is still away from both ends hold the estimate in place,
#' so the runaway direction lies in the null space of their rows of the
#' design; the projection of the estimate onto that null space is the
#' candidate. It is a certificate, checked exactly as the definition
#' reads: no observation it moves against its outcome (an observation
#' with both outcomes among its trials must not move), at least one
#' moved. A design without such a direction is never named, whatever the
#' size of its estimates, so a large but finite effect is not a false
#' alarm. brglm2's detect_separation() decides the same question with a
#' linear program; this asks it only along the direction the fit took.
#' The claim is about the objective the fit maximized, so a direction
#' that a proper prior's density moves is no certificate: the prior
#' gives the objective a maximum along it (sep_prior_free()).
#'
#' A separation that only a proper prior holds (sep_held()) is a
#' different verdict: the objective has a maximum, but the likelihood is
#' flat to rounding where it is, so the data do not determine those
#' coefficients. Its hits are returned apart, with their own text.
#'
#' Returns `NULL` or `list(message, pars, named, held)`: `message`,
#' `pars` (the outer names of every coefficient of a predictor with a
#' hit) and `named` (those `d` loads on) for the hits no prior holds,
#' `NULL` where every hit is held; `held` the same three for the held
#' hits, or `NULL`.
#'
#' @noRd
separation_check <- function(fit) {
  if (!length(fit$opt$par) || fit$REML || isTRUE(fit$control$profile)) {
    return(NULL)
  }
  om <- outer_par_map(fit)
  pb <- which(om$comp == "beta")
  hits <- list()
  for (lp in fit$frame[["linpreds"]]) {
    rspec <- fit$spec$responses[[lp[["resp"]]]]
    fam <- rspec$family
    if (!is.null(lp[["nl_body"]])) {
      h <- tryCatch(sep_certificate_nl(fit, lp, rspec),
                    error = keep_missing(NULL))
      if (!is.null(h)) hits[[length(hits) + 1L]] <- h
      next
    }
    if (!identical(lp[["par"]], "beta") ||
          !fam[["family"]] %in% c("binomial", "bernoulli", "beta_binomial") ||
          !lp[["dpar"]] %in% (fam[["primary_dpars"]] %||% "mu") ||
          !(lp[["link"]]$name %||% "") %in% sep_links ||
          is.null(lp[["X"]]) || !ncol(lp[["X"]])) {
      next
    }
    h <- tryCatch(sep_certificate(fit, lp, rspec), error = keep_missing(NULL))
    if (is.null(h)) {
      h <- tryCatch(sep_held(fit, lp, rspec, om, pb),
                    error = keep_missing(NULL))
    }
    if (is.null(h)) next
    # every coefficient of this predictor: the separated observations
    # carry no curvature, so a standard error any of them loses is lost
    # to the separation, named or not (on complete separation the
    # Hessian of the whole predictor vanishes)
    pos <- pb[lp[["idx"]]]
    h$pars <- om$names[pos[!is.na(pos)]]
    h$named <- om$names[pos[h$cols][!is.na(pos[h$cols])]]
    # a few names and the count: a 2050-level factor with 339 separated
    # levels listed every one of them
    cn <- colnames(lp[["X"]])[h$cols]
    h$label <- paste0(coef_block_key(fit, lp), ": ",
                      paste(utils::head(cn, sep_name_max), collapse = ", "),
                      if (length(cn) > sep_name_max) {
                        paste0(" and ", length(cn) - sep_name_max,
                               " more (", length(cn), " coefficients)")
                      })
    hits[[length(hits) + 1L]] <- h
  }
  if (!length(hits)) return(NULL)
  held <- vapply(hits, function(h) isTRUE(h$held), NA)
  stopped <- if (!isTRUE(fit$opt$convergence == 0)) {
    paste0(" (", fit$opt$message, ")")
  }
  out <- sep_verdict(hits[!held], stopped, held = FALSE)
  out$held <- sep_verdict(hits[held], stopped, held = TRUE)
  out
}

#' The text and names of separation_check()'s hits of one kind: those no
#' prior holds (`held = FALSE`), whose maximum is at infinity, or those
#' only a prior holds. `NULL` for no hits.
#'
#' @noRd
sep_verdict <- function(hits, stopped, held) {
  if (!length(hits)) return(NULL)
  complete <- all(vapply(hits, `[[`, NA, "complete"))
  moved <- sum(vapply(hits, `[[`, 0L, "moved"))
  lead <- paste0(
    "The data separate the outcomes (", if (complete) "complete" else
      "quasi-complete", " separation): along a combination of ",
    paste(vapply(hits, `[[`, "", "label"), collapse = "; "), " every ",
    "observation that moves (", moved, ") moves toward its own outcome")
  msg <- if (held) {
    paste0(lead, ". Only the prior on these coefficients gives the ",
           "penalized objective a maximum that way, and the likelihood is ",
           "flat to rounding where it holds them: the standard-error check ",
           "finds no curvature along it. The reported values are where ",
           "the optimizer stopped", stopped, ", and these coefficients have ",
           "no standard error. Set a narrower prior on them, or remove or ",
           "merge the separating predictor")
  } else {
    paste0(lead, ", so the likelihood rises without end and the maximum ",
           "likelihood estimates do not exist. The reported values are ",
           "where the optimizer stopped", stopped, ", and these ",
           "coefficients have no standard error. Remove or merge the ",
           "separating predictor, or set a prior on it (set_prior()) to ",
           "keep it finite")
  }
  list(message = msg, pars = unique(unlist(lapply(hits, `[[`, "pars"))),
       named = unique(unlist(lapply(hits, `[[`, "named"))))
}

#' A separation that only a prior holds, too weakly to measure: the
#' certificate of sep_certificate() for one linear predictor, flagged
#' `held`, or `NULL`.
#'
#' A proper prior on a coefficient the separating direction moves gives
#' the objective a maximum along it (sep_prior_free()), so the data's
#' certificate alone is no verdict. But the further out that maximum,
#' the less of its curvature is left: the likelihood is flat to rounding
#' there, and the prior's curvature, `1 / s^2` under `normal(0, s)`, is
#' all there is. When the standard-error check finds no curvature
#' (lost as "flat", "limit" or "nocurv") on a coefficient the data's
#' direction moves, the covariance of every coefficient it moves rests
#' on that unmeasured direction. `normal(0, s)` on the slope of `y ~ z`,
#' `y = z > 0`, 100 rows: at s = 1e3 and 1e4 the fit is at its maximum
#' and its standard errors are right to 3e-5; from 1e5 the check lost
#' the slope as "limit" and kept the intercept's, 89 percent low at
#' 1e7 and 99 percent at 1e8, under a warning that said the other
#' standard errors were kept. Those fits get the separation verdict
#' instead, which names the coefficients and drops their standard
#' errors. Not under `check_se = "ignore"`, which asks for no analysis.
#'
#' @noRd
sep_held <- function(fit, lp, rspec, om, pb) {
  if (identical(fit$control$check_se, "ignore") ||
        is.null(sep_prior_free(fit, lp, rep(1, length(lp[["idx"]])),
                               fit$estimates[["beta"]][lp[["idx"]]]))) {
    return(NULL)
  }
  h <- sep_certificate(fit, lp, rspec, prior = FALSE)
  if (is.null(h)) return(NULL)
  pos <- pb[lp[["idx"]]]
  moved <- om$names[pos[h$cols][!is.na(pos[h$cols])]]
  an <- se_fit_analysis(fit, force = TRUE)
  lost <- an$lost
  if (!any(names(lost)[lost %in% c("flat", "limit", "nocurv")] %in% moved)) {
    return(NULL)
  }
  h$held <- TRUE
  h
}

#' How many coefficients the separation warning names before it gives
#' the count.
#'
#' @noRd
sep_name_max <- 5L

#' Links whose inverse reaches 0 and 1 only in the limit, so that
#' separation sends the linear predictor to infinity.
#'
#' @noRd
sep_links <- c("logit", "probit", "cloglog", "cauchit", "loglog")

#' The certificate of separation_check() for a nonlinear body of a
#' binomial-type mean, or `NULL`: `list(moved, complete, pars, named,
#' label)`.
#'
#' A body that is linear in one of its coefficients, `a / (x + b)` in
#' `a`, scales every row's value when that coefficient grows. Where each
#' row it moves has the sign of its own outcome, the likelihood rises
#' without end along it, as along a separating direction of a linear
#' predictor. On bernoulli data that `a / (x + b)` separates at x = 2
#' (y = 1 for x > 2), a fit from a = 1221, b = -2.01 stopped at code 0
#' with log-likelihood -5e-268 and standard errors of 9e133 and 1e131,
#' which the check kept with no warning.
#' The linearity is read where it is used, at 2 and 1000 times the
#' estimate, every row to 1e-10 of the body's largest value; a body with
#' a random effect is not read (nl_body_at() holds them at 0).
#'
#' The claim is about the objective the fit maximized, so it is read there
#' too: at 2, 10, 100 and 1000 times the estimate the objective
#' (`fit$obj$fn`, with any prior) must be no worse than at the point
#' before (the fit first), every point inside the box the optimizer had. A
#' proper prior on the coefficient gives the objective a maximum the
#' likelihood lacks: `normal(0, 2)` on `a` on the data above, 12 seeds,
#' put the objective at 1000 times `a` 1.3e5 to 2.9e6 above the fit, and a
#' certificate that read the likelihood alone warned on all 12, one of
#' them a converged fit with finite standard errors.
#'
#' @noRd
sep_certificate_nl <- function(fit, lp, rspec) {
  fam <- rspec$family
  if (!fam[["family"]] %in% c("binomial", "bernoulli", "beta_binomial") ||
        !lp[["dpar"]] %in% (fam[["primary_dpars"]] %||% "mu") ||
        !(lp[["link"]]$name %||% "") %in% sep_links) {
    return(NULL)
  }
  frame <- fit$frame
  bc <- nl_body_coefs(frame, lp)
  if (!identical(names(bc$coefs), "beta")) return(NULL)
  for (np in bc$seen) {
    q <- frame[["linpreds"]][[linpred_key(lp[["resp"]], np)]]
    if (!is.null(q[["Z"]])) return(NULL)
  }
  rn <- rspec$resp_name %||% lp[["resp"]]
  y <- frame[["y"]][[rn]]
  est <- fit$estimates
  eta <- nl_body_at(frame, lp, est)
  n <- length(eta)
  if (!n || !is.numeric(y) || is.matrix(y) || length(y) != n ||
        !all(is.finite(eta)) || !any(eta != 0)) {
    return(NULL)
  }
  av <- frame[["aterm_values"]][[rn]] %||% list()
  size <- rep_len(av[["trials"]] %||% 1, n)
  w <- rep_len(av[["weights"]] %||% 1, n)
  use <- is.finite(y) & size > 0 & w > 0
  # +1 every trial a success, -1 every trial a failure, 0 both occur
  s <- ifelse(y >= size, 1, ifelse(y <= 0, -1, 0))[use]
  m <- eta[use]
  # growing the coefficient moves every row whose value is not 0, in
  # proportion, so none may be passed over as small: beside a pole one row
  # can be 1e10 times the rest
  mv <- m != 0
  if (!any(mv) || any(s[mv] == 0) || any(s[mv] * m[mv] < 0)) return(NULL)
  om <- outer_par_map(fit)
  pb <- which(om$comp == "beta")
  at_all <- bc$coefs[["beta"]]
  nm_all <- om$names[pb[at_all]]
  obj <- fit$obj
  p0 <- fit$opt$par
  if (is.null(obj) || length(p0) != length(om$names)) return(NULL)
  bx <- fit_outer_box(fit)
  lo <- rep_len(bx$lower, length(p0))
  hi <- rep_len(bx$upper, length(p0))
  saved <- obj_state_save(obj)
  on.exit({
    try(se_quiet(obj$fn(p0)), silent = TRUE)
    obj_state_restore(obj, saved)
  }, add = TRUE)
  val <- function(x) {
    tryCatch(as.numeric(se_quiet(obj$fn(x))), error = function(e) NA_real_)
  }
  f0 <- val(p0)
  if (!is.finite(f0)) return(NULL)
  for (k in seq_along(at_all)) {
    at <- at_all[k]
    c0 <- est[["beta"]][at]
    if (!is.finite(c0) || c0 == 0 || is.na(nm_all[k])) next
    lin <- vapply(c(2, 1000), function(f) {
      t2 <- est
      t2[["beta"]][at] <- f * c0
      e2 <- nl_body_at(frame, lp, t2)
      length(e2) == n && all(is.finite(e2)) &&
        all(abs(e2 - f * eta) <= 1e-10 * f * max(abs(eta)))
    }, NA)
    if (!all(lin)) next
    j <- pb[at]
    if (is.na(j) || j > length(p0)) next
    # no worse at each point than at the one before it, out to 1000 times:
    # under cauchy(0, 1) on `a` a fit that stopped short fell to 9.31 at 2
    # times and 7.96 at 10, then rose to 17.16 at 1000, a maximum that two
    # points below the fit did not see (seed 804)
    fs <- c(2, 10, 100, 1000)
    v <- vapply(fs, function(f) {
      q <- p0
      q[j] <- f * p0[j]
      if (q[j] < lo[j] || q[j] > hi[j]) return(NA_real_)
      val(q)
    }, 0)
    if (!all(is.finite(v)) ||
          !all(diff(c(f0, v)) <= 1e-12 * max(1, abs(f0)))) {
      next
    }
    complete <- all(mv)
    return(list(moved = sum(mv), complete = complete,
                pars = nm_all[!is.na(nm_all)],
                named = if (complete) nm_all[!is.na(nm_all)] else nm_all[k],
                label = paste0(coef_block_key(fit, lp), " (nonlinear body ",
                               deparse1(lp[["nl_body"]]), "): ", nm_all[k])))
  }
  NULL
}

#' The certificate of separation_check() for one linear predictor, or
#' `NULL`: `list(cols, moved, complete)`.
#'
#' The design stays as the frame holds it, sparse or dense: an earlier
#' version made it dense and took a singular value decomposition of it,
#' 54 to 68 s and 2.3 GB on a 500-level factor at n = 1e5 with
#' `sparse_x = TRUE`, where the fit itself took 96 s and 297 MB.
#' The candidates are, in order:
#'
#' - the estimate's own direction, which needs no decomposition and is
#'   what a complete separation that stopped short shows (a probit fit
#'   whose underflow stopped it at a slope of 19.1 kept nine
#'   observations above a tail of 1e-3, so the holding rows had full
#'   rank);
#' - the null space of the holding rows, from the eigenvectors of their
#'   p x p cross product at about zero, scaled to unit columns. Squaring
#'   the conditioning does no harm: every candidate is verified on every
#'   row, so a near-null direction can only yield a true certificate. It
#'   is skipped when no observation has left a tail of 1e-3 (no row
#'   outside the holding set); above `sep_p_max` columns single columns
#'   are tried instead (sep_column_cert()).
#'
#' `prior = FALSE` reads the data alone, ignoring the priors
#' (sep_held()).
#'
#' @noRd
sep_certificate <- function(fit, lp, rspec, prior = TRUE) {
  rn <- rspec$resp_name %||% lp[["resp"]]
  y <- fit$frame[["y"]][[rn]]
  X <- patch_mo_cols(fit, lp, lp[["X"]])
  n <- nrow(X)
  if (!is.numeric(y) || is.matrix(y) || length(y) != n) return(NULL)
  av <- fit$frame[["aterm_values"]][[rn]] %||% list()
  size <- rep_len(av[["trials"]] %||% 1, n)
  w <- rep_len(av[["weights"]] %||% 1, n)
  use <- is.finite(y) & size > 0 & w > 0
  if (!any(use)) return(NULL)
  beta <- fit$estimates[["beta"]][lp[["idx"]]]
  xb <- as.numeric(X %*% beta)
  eta <- xb
  b <- fit$estimates[["b"]]
  if (!is.null(lp[["Z"]]) && length(b)) {
    eta <- eta + as.numeric(lp_Z(fit, lp) %*% expand_b(fit$frame, b,
                                                   fit$estimates[["theta"]]))
  }
  if (!is.null(lp[["offset"]])) eta <- eta + lp[["offset"]]
  mu <- lp[["link"]]$linkinv(eta)
  # +1 every trial a success, -1 every trial a failure, 0 both occur
  s <- ifelse(y >= size, 1, ifelse(y <= 0, -1, 0))[use]
  tail <- ifelse(s > 0, 1 - mu[use], ifelse(s < 0, mu[use], 1))
  Xu <- if (all(use)) X else X[use, , drop = FALSE]
  sc <- sqrt(as.numeric(Matrix::colSums(Xu^2)))
  sc[!is.finite(sc) | sc == 0] <- 1
  # the largest entry of the unit-column design, without forming it
  xs_max <- if (inherits(Xu, "sparseMatrix")) {
    Xd <- methods::as(Xu, "CsparseMatrix")
    j <- rep.int(seq_len(ncol(Xd)), diff(Xd@p))
    if (length(Xd@x)) max(abs(Xd@x) / sc[j]) else 0
  } else {
    max(vapply(seq_len(ncol(Xu)), function(k) max(abs(Xu[, k])) / sc[k], 0))
  }
  verify <- function(d_s, m = NULL) {
    if (!all(is.finite(d_s)) || !any(d_s != 0)) return(NULL)
    nrm <- sqrt(sum(d_s^2))
    d_s <- d_s / nrm
    m <- if (is.null(m)) as.numeric(Xu %*% (d_s / sc)) else m / nrm
    # a direction the whole design hardly moves (near-collinear
    # columns) moves observations by rounding, whose signs prove nothing
    if (max(abs(m)) <= 1e-6 * xs_max) return(NULL)
    tol <- 1e-8 * max(abs(m))
    mv <- abs(m) > tol
    if (!any(mv) || any(s[mv] == 0) || any(s[mv] * m[mv] < 0)) return(NULL)
    dd <- abs(d_s)
    list(cols = which(dd > 1e-6 * max(dd)), moved = sum(mv),
         complete = all(mv))
  }
  # a candidate is sought only among the directions no prior and no
  # bound stops (sep_prior_free())
  pf <- if (prior) sep_prior_free(fit, lp, sc, beta)
  if (isTRUE(pf$none)) return(NULL)
  bs <- beta * sc
  out <- if (is.null(pf)) {
    verify(bs, if (all(use)) xb else xb[use])
  } else {
    verify(pf$proj(bs))
  }
  if (!is.null(out)) return(out)
  if (all(s == 0 | tail > 1e-3)) return(NULL)
  if (ncol(Xu) > sep_p_max) {
    return(sep_column_cert(Xu, s, skip = pf$touched))
  }
  # tighter thresholds keep more observations in the holding set; the
  # certificate is exact at any of them, so trying several only widens
  # what is found
  for (tau in c(1e-3, 1e-6, 1e-9)) {
    hold <- s == 0 | tail > tau
    if (all(hold)) next
    N <- sep_null_space(Xu[hold, , drop = FALSE], sc, pf$G0)
    if (!NCOL(N)) next
    cand <- cbind(N %*% crossprod(N, bs), N, -N)
    for (k in seq_len(NCOL(cand))) {
      out <- verify(if (is.null(pf)) cand[, k] else pf$proj(cand[, k]))
      if (!is.null(out)) return(out)
    }
  }
  NULL
}

#' The directions of one predictor's coefficients that no prior stops,
#' for sep_certificate(), on the unit-column scale `sc`: `NULL` where no
#' prior reads them, `list(none = TRUE)` where every direction is
#' stopped, else `list(proj, touched, G0)`.
#'
#' Along a separating direction `d` the log-likelihood rises to a
#' finite limit and no further: each observation `d` moves has a log
#' mass below 0 that rises toward 0, and the others do not change. A
#' prior adds the log density of each argument it reads, `u_k + t v_k`
#' (`v_k` the entry's linear map of `d`; a centered Intercept's argument
#' moves with every coefficient its offset names). Where some `v_k` is
#' not 0 and the density is proper with a log density bounded above
#' (sep_prior_stops()), the run to infinity along `d` ends: that log
#' density goes to minus infinity as `t` grows or as it nears the end of
#' a support that ends there, or the support's box holds the
#' coefficient, while the likelihood stays below its limit. So the run
#' to infinity along `d` that separation claims does not happen, and
#' `d` proves nothing. Where every `v_k` is 0 the prior is
#' constant along `d`, the objective rises without end as the
#' likelihood does, and `d` is a certificate. The candidates are
#' therefore the directions with `v = 0` for every proper entry:
#' `proj()` projects a candidate onto them (`NULL` when nothing is
#' left), `touched` are the columns some such entry reads (the
#' single-column search skips them) and `G0` adds those constraints to
#' sep_null_space(). `normal(0, 2)` on the slope of `y ~ z`, y = 1 for
#' z > 0: the penalized fit converges with finite standard errors, and
#' the check that ignored the prior warned and dropped them.
#' A bound stops a direction as a density's support does, so a
#' coefficient that runs toward its own finite bound (sep_bound_stops())
#' counts with the ones a prior reads: a flat prior with `lb = -5, ub =
#' 5` is `uniform(-5, 5)` up to a constant, and gets its verdict.
#'
#' @noRd
sep_prior_free <- function(fit, lp, sc, beta) {
  ent <- tryCatch(fit_prior_entries(fit), error = keep_missing(NULL))
  ent <- Filter(sep_prior_stops, ent %||% list())
  held <- sep_bound_stops(fit, lp, beta)
  if (!length(ent) && !length(held)) return(NULL)
  idx <- lp[["idx"]]
  p <- length(idx)
  par <- lp[["par"]]
  rows <- list()
  for (e in ent) {
    # the argument of the density is the coefficient (when the entry is
    # on this predictor) plus its offset's combination of coefficients
    ow <- numeric(p)
    o <- e[["offset"]]
    if (!is.null(o) && identical(o[["comp"]], par)) {
      jo <- match(o[["idx"]], idx)
      wv <- rep_len(o[["w"]] %||% 1, length(jo))
      ok <- !is.na(jo)
      for (i in which(ok)) ow[jo[i]] <- ow[jo[i]] + wv[i]
    }
    own <- if (identical(e[["comp"]], par)) {
      match(e[["idx"]], idx)
    } else NA_integer_
    for (j in own) {
      a <- ow
      if (!is.na(j)) a[j] <- a[j] + 1
      nz <- which(a != 0)
      if (length(nz) == 1L) {
        held <- c(held, nz)
      } else if (length(nz)) {
        rows[[length(rows) + 1L]] <- a
      }
    }
  }
  held <- unique(held)
  if (!length(held) && !length(rows)) return(NULL)
  free <- setdiff(seq_len(p), held)
  touched <- held
  Q <- NULL
  if (length(rows) && length(free)) {
    A <- do.call(rbind, rows)[, free, drop = FALSE]
    touched <- c(touched, free[colSums(abs(A)) > 0])
    A <- sweep(A, 2L, sc[free], "/")
    nr <- sqrt(rowSums(A^2))
    A <- A[nr > 0, , drop = FALSE] / nr[nr > 0]
    if (nrow(A)) {
      q <- qr(t(A))
      Q <- qr.Q(q)[, seq_len(q$rank), drop = FALSE]
    }
  }
  if (length(free) - NCOL(Q) <= 0L) return(list(none = TRUE))
  proj <- function(d) {
    v <- d[free]
    if (!is.null(Q)) v <- v - as.numeric(Q %*% crossprod(Q, v))
    x <- numeric(p)
    x[free] <- v
    # a candidate that lay in the stopped directions leaves rounding
    if (!(sqrt(sum(x^2)) > 1e-8 * sqrt(sum(d^2)))) return(NULL)
    x
  }
  G0 <- NULL
  if (p <= sep_p_max) {
    G0 <- matrix(0, p, p)
    diag(G0)[held] <- 1
    if (!is.null(Q)) G0[free, free] <- G0[free, free] + tcrossprod(Q)
  }
  list(none = FALSE, proj = proj, touched = sort(unique(touched)), G0 = G0)
}

#' The coefficients of one predictor that a bound of the fit's box stops
#' on the side their estimates lie (sep_prior_free()).
#'
#' @noRd
sep_bound_stops <- function(fit, lp, beta) {
  box <- fit_outer_box(fit)
  if (!any(is.finite(c(box$lower, box$upper)))) return(integer(0))
  pos <- outer_index_of(lp, names(fit$opt$par), fit$frame)
  if (length(pos) != length(beta)) return(integer(0))
  which((beta > 0 & is.finite(box$upper[pos])) |
          (beta < 0 & is.finite(box$lower[pos])))
}

#' Does a resolved prior entry stop a separation (sep_prior_free())?
#' A proper density on a coefficient's own scale whose log density is
#' bounded above does: the objective then has a finite maximum along the
#' direction. `flat`, the improper one, is constant and does not; a
#' density read through a change of variables is not one a mean
#' coefficient carries. Nor does a density infinite at an end of its
#' support (prior_end_density(): gamma with shape below 1, beta with
#' either shape below 1): the objective has no maximum there either.
#' `gamma(0.5, 1)` on a separating slope stopped quietly at a local mode,
#' 6.19, where the objective is unbounded as the slope nears 0; such a
#' prior gets the separation verdict, as before.
#'
#' @noRd
sep_prior_stops <- function(e) {
  d <- e[["dist"]]
  identical(e[["scale"]] %||% "internal", "internal") &&
    isTRUE((d[["kind"]] %||% "") %in% sep_prior_kinds) &&
    !identical(prior_end_density(d, 1L), "infinite") &&
    !identical(prior_end_density(d, 2L), "infinite")
}

#' The proper prior densities sep_prior_stops() reads.
#'
#' @noRd
sep_prior_kinds <- c("normal", "t", "logistic", "exponential", "gamma",
                     "inv_gamma", "lognormal", "uniform", "beta")

#' Single columns as certificates, for a design too wide to decompose:
#' a column whose nonzero rows all move toward their own outcome under
#' +e_j or -e_j (a level of a factor whose rows are all 0, or all 1) is
#' separation by the definition, checked in O(nnz). On a 2050-level
#' factor with `sparse_x = TRUE` and 39 levels of all 0 nothing was named.
#' Every certified column is named. A column in `skip` (one a prior
#' stops, sep_prior_free()) is not a candidate.
#'
#' @noRd
sep_column_cert <- function(X, s, skip = NULL) {
  if (length(skip)) {
    keep_j <- setdiff(seq_len(ncol(X)), skip)
    if (!length(keep_j)) return(NULL)
    out <- sep_column_cert(X[, keep_j, drop = FALSE], s)
    if (!is.null(out)) out$cols <- keep_j[out$cols]
    return(out)
  }
  if (inherits(X, "sparseMatrix")) {
    Xd <- methods::as(X, "CsparseMatrix")
    j <- rep.int(seq_len(ncol(Xd)), diff(Xd@p))
    v <- Xd@x * s[Xd@i + 1L]
    mixed <- s[Xd@i + 1L] == 0
  } else {
    nz <- which(X != 0)
    j <- (nz - 1L) %/% nrow(X) + 1L
    i <- (nz - 1L) %% nrow(X) + 1L
    v <- X[nz] * s[i]
    mixed <- s[i] == 0
  }
  keep <- v != 0 | mixed
  j <- j[keep]
  v <- v[keep]
  mixed <- mixed[keep]
  if (!length(j)) return(NULL)
  bad <- tapply(mixed, j, any)
  pos <- tapply(v > 0, j, all) & !bad
  neg <- tapply(v < 0, j, all) & !bad
  cols <- as.integer(names(bad))[pos | neg]
  if (!length(cols)) return(NULL)
  moved <- sum(tabulate(j, ncol(X))[cols])
  list(cols = cols, moved = moved, complete = FALSE)
}

#' The most columns sep_certificate() decomposes: its cross product is
#' p x p and dense, and its eigen decomposition grows as p^3.
#'
#' @noRd
sep_p_max <- 2000L

#' An orthonormal basis of the null space of `A`'s columns scaled by
#' `sc` (`A diag(1 / sc) v = 0`), from the eigenvectors of the p x p
#' cross product, which a sparse `A` gives without being made dense.
#' The cut, 1e-10 of the largest eigenvalue (a singular value of 1e-5
#' of the largest), errs toward too many directions, which the caller's
#' verification on every row makes harmless. `G0`, on the same scale,
#' adds directions to exclude (a prior's, sep_prior_free()).
#'
#' @noRd
sep_null_space <- function(A, sc, G0 = NULL) {
  p <- ncol(A)
  if (!nrow(A) && is.null(G0)) return(diag(1, p))
  G <- if (nrow(A)) as.matrix(Matrix::crossprod(A)) / outer(sc, sc) else 0
  if (!is.null(G0)) G <- G + G0
  e <- eigen((G + t(G)) / 2, symmetric = TRUE)
  keep <- e$values <= 1e-10 * max(e$values, 0)
  e$vectors[, keep, drop = FALSE]
}

#' One clause per reason, naming the parameters. A mo() simplex
#' coordinate also names its term, since `zeta2_1` alone says nothing.
#'
#' @noRd
se_lost_clauses <- function(fit, lost) {
  mo_lab <- character(0)
  for (lp in fit$frame[["linpreds"]]) {
    for (mi in lp[["mo"]] %||% list()) mo_lab[mi$zeta] <- mi$label
  }
  label <- function(n) {
    z <- sub("_[0-9]+$", "", n)
    if (z %in% names(mo_lab)) {
      paste0(n, " (simplex of ", mo_lab[[z]], ")")
    } else n
  }
  # a coefficient at the end of its range and one it leaves undetermined
  # (se_edge_limit()) read differently
  li <- se_limit_info(fit)
  hit <- lost == "limit"
  hn <- names(lost)[hit]
  lost[hit] <- paste0("limit_", ifelse(
    li$kind[hn] %in% c("undefined", "sepother"), li$kind[hn],
    ifelse(li$rise[hn] %in% TRUE, "rise",
           ifelse(li$sep1[hn] %in% TRUE, "sep1",
                  ifelse(li$sep[hn] %in% TRUE, "sep", "end")))))
  # the fit's own kind of run-off (se_runoff_lose()), by the verdict that
  # named it; both before the certificate is built
  rr <- names(fit$cert$reasons) %||% c("thres_unplaced", "ordbeta_no_max",
                                       "zoi_coi", "xbeta_no_max")
  runoff_what <- paste(c(
    if ("thres_unplaced" %in% rr) {
      "a threshold that bounds only categories no row takes"
    },
    if ("ordbeta_no_max" %in% rr) {
      "a cutpoint of ordbeta() with no row at its end"
    },
    if ("zoi_coi" %in% rr) {
      "a coi or zoi with no row at its end"
    },
    if ("xbeta_no_max" %in% rr) {
      "a kappa at 0, where xbeta() is Beta()"
    }), collapse = ", or ")
  if (!nzchar(runoff_what)) runoff_what <- "a cutpoint no row places"
  # an approximate field at its basis's white limit (se_boundary_names())
  # is a boundary that the generic clause, a variance at zero or a range
  # at its limit, does not describe: sdgp is neither
  bkind <- if (is.environment(fit$cache)) fit$cache$se_boundary_kind
  lost[lost == "boundary" & bkind[names(lost)] %in% "gpwhite"] <- "gpwhite"
  lost[lost == "boundary" & bkind[names(lost)] %in% "gpflat"] <- "gpflat"
  # asym_laplace()'s location, lost as flat where the refusal by name does
  # not reach (a random effect outside mu): its curvature is 0 by the
  # kinks, not because the data do not determine it
  kn <- tryCatch(ald_kink_names(fit), error = keep_missing(character(0)))
  lost[lost == "flat" & names(lost) %in% names(kn)] <- "kinkre"
  # the split of two group terms on the same columns, by the terms
  al <- list()
  thn <- tryCatch({
    om <- outer_par_map(fit)
    om$names[om$comp == "theta"]
  }, error = keep_missing(character(0)))
  for (pr in tryCatch(re_alias_pairs(fit), error = keep_missing(NULL))) {
    m <- rowSums(abs(pr$U))
    if (length(m) != length(thn)) next
    on <- names(lost) %in% thn[m > sqrt(.Machine$double.eps) * max(m)] &
      lost %in% c("flat", "alias")
    lost[on] <- "alias"
    if (any(on)) al <- c(al, pr$term)
  }
  # coefficients that ran off only in combination say so
  together <- function(n) {
    if (any(li$joint[n] %in% TRUE)) " together" else ""
  }
  text <- function(r, one, n) {
    it <- if (one) "it" else "them"
    moves <- paste0(if (one) "it moves" else "they move", together(n))
    switch(r,
      bound = paste0("a bound holds ", it, ", so the fit is a constrained ",
                     "optimum there"),
      limit_sep = paste0("the data separate the rows of ",
                         if (one) "its" else "their",
                         " probability: as ", moves,
                         " further, the probability goes to 0 on some rows ",
                         "and to 1 on others and the likelihood does not ",
                         "fall, so the maximum likelihood estimate does not ",
                         "exist"),
      limit_sep1 = paste0("the data separate the rows of ",
                          if (one) "its" else "their",
                          " probability: as ", moves, " further, ",
                          "the probability goes to 1 on some rows, whose ",
                          "outcomes are all the inflated value, and the ",
                          "likelihood does not fall, so the maximum ",
                          "likelihood estimate does not exist"),
      limit_sepother = paste0("the other coefficients of that probability, ",
                              "which the separation leaves undetermined"),
      limit_end = paste0("the likelihood does not fall as ", moves,
                         " further toward the end of ",
                         if (one) "its range" else "their ranges",
                         ", so the maximum likelihood estimate does not ",
                         "exist and the optimizer stopped where its ",
                         "tolerances did"),
      limit_rise = paste0("the likelihood is level where the fit stopped ",
                          "and still rises as ", moves,
                          " further the way shown, so the fit stopped on ",
                          "the way up and not at a maximum, if there is ",
                          "one"),
      limit_undefined = paste0("the data do not determine ", it, " at ",
                               "that limit, since the likelihood's ",
                               "curvature along ", it, " vanishes as the ",
                               "parameters at the end of their ranges move ",
                               "further"),
      short = paste0("the fit stopped short of the maximum: ",
                     if (one) "this standard deviation is" else
                       "these standard deviations are",
                     " near zero, where the likelihood is flat, but a ",
                     "larger value raises the log-likelihood, so ",
                     if (one) "it is" else "they are",
                     " not at a boundary. Refit from a larger starting ",
                     "value (start =; see par_template())"),
      shortcor = paste0("the fit stopped short of the maximum: ",
                        if (one) "this correlation is" else
                          "these correlations are",
                        " at the limit of the range, where the likelihood ",
                        "is flat, but a value nearer 0 raises the ",
                        "log-likelihood, so ", if (one) "it is" else
                          "they are",
                        " not at a boundary. Refit from a value nearer 0 ",
                        "(start =; see par_template()), or, for a random ",
                        "slope on a badly scaled column, with ",
                        "frmtmb_control(autoscale = TRUE)"),
      boundary = paste0("at the edge of the parameter space (a variance ",
                        "at zero, or a correlation, mixing or range ",
                        "parameter at its limit), where the likelihood no ",
                        "longer changes: a boundary, or singular, fit"),
      gpwhite = paste0("an approximate gp() term at the white limit of its ",
                       "basis: the likelihood stays level from the ",
                       "estimate to a length scale of 0, where every basis ",
                       "function gets the same prior weight, and reads only ",
                       "sdgp^2 times the product of the length scales, ",
                       "which hypothesis() reports: a boundary fit"),
      gpflat = paste0("the likelihood does not depend on ", it, ", since ",
                      "every row of a gp() level has the same position ",
                      "there; ", if (one) "the estimate is its start" else
                        "the estimates are their starts"),
      separation = paste0("the data separate the outcomes, so ",
                          if (one) "the estimate runs" else
                            "the estimates run",
                          " off toward infinity and the optimizer stopped ",
                          "where its tolerances did"),
      runoff = paste0("no row of the data places ", it, ": the likelihood ",
                      "does not fall as ", moves, " further toward the ",
                      "end of ",
                      if (one) "its range" else "their ranges",
                      ", so the maximum likelihood estimate does not ",
                      "exist and the optimizer stopped where its ",
                      "tolerances did (", runoff_what, ")"),
      degenerate = paste0("a component of the ordinal mixture is a step ",
                          "function of its predictors, a degenerate ",
                          "boundary where its slopes and thresholds run ",
                          "off, so ", if (one) "this estimate" else
                            "these estimates", " and ",
                          if (one) "its standard error" else
                            "their standard errors", " mean nothing"),
      # "or too nearly flat": a curved ridge the profile bends along
      # slightly is named on a corrected curvature, not on zero
      flat = paste0("the likelihood is flat along ", it, ", or too nearly ",
                    "flat for its curvature to be measured, at the ",
                    "estimates, so the data do not determine ", it,
                    " there (a standard deviation at 0 does this, and so do ",
                    "a mo() simplex split by a category no row is in and ",
                    "parameters that enter only through a combination)",
                    # flat_par_note()'s remedy, for the model it is about
                    if (fit_has_nlpars(fit)) {
                      paste0(". A nonlinear term that has left its own ",
                             "support does this too; give it a starting ",
                             "value that puts it back (see par_template())")
                    }),
      alias = paste0("the group terms ", paste(al, collapse = "; "),
                     " have columns of the design in common, so the data ",
                     "determine the sum of their covariances there and not ",
                     "the split between them. Drop one of the terms"),
      # the data do determine them: the design is ill-conditioned, and
      # the remedy is the design's
      illcond = paste0("the design is ill-conditioned: the likelihood ",
                       "curves along ", it, " by less than machine ",
                       "precision of its largest curvature, so one ",
                       "double-precision covariance cannot hold ",
                       if (one) "its standard error" else
                         "their standard errors",
                       " beside the others. Centering the covariate, or ",
                       "poly() for its powers, removes this",
                       ill_short_clause(fit)),
      concave = paste0("a step along ", it, " raises the log-likelihood, ",
                       "so the estimates are not a maximum in that ",
                       "direction and other starting values may reach a ",
                       "higher one"),
      nonfinite = paste0("the Hessian is not finite in ",
                         if (one) "its row" else "their rows"),
      nocurv = paste0("the inverse of the Hessian where the fit stopped ",
                      "gives ", if (one) "it a variance that is" else
                        "them variances that are",
                      " zero, negative or not finite, so the ",
                      "curvature there does not measure the uncertainty (a ",
                      "log density with a kink in a parameter, such as ",
                      "asym_laplace()'s in its location, has no curvature ",
                      "along it)"),
      kinkre = paste0("the ", paste(unique(kn[n]), collapse = " and "),
                      " log density is linear in mu on each side of its ",
                      "mode, so the likelihood's curvature along ", it,
                      " is 0 by its kinks, not because the data do not ",
                      "determine ", it, ", and the Hessian carries no ",
                      "information about ", if (one) "its" else "their",
                      " uncertainty. For intervals use ",
                      paste(ald_se_routes, collapse = "; or ")),
      kink = ald_se_why(fit, one))
  }
  out <- character(0)
  for (r in c("bound", "limit_end", "limit_rise", "limit_sep", "limit_sep1",
              "limit_sepother", "limit_undefined", "boundary", "gpwhite",
              "separation", "runoff", "degenerate", "short", "alias",
              "flat", "illcond",
              "concave",
              "shortcor",
              "kinkre",
              "nonfinite", "nocurv", ald_se_reason)) {
    n <- names(lost)[lost == r]
    if (!length(n)) next
    lab <- if (r %in% c("boundary", "gpwhite")) {
      se_boundary_labels(fit, n)
    } else {
      vapply(n, label, "")
    }
    if (r %in% c("limit_end", "limit_rise", "limit_sep", "limit_sep1")) {
      lab <- paste0(lab, " (at ", vapply(n, function(k) {
        format(li$est[[k]], digits = 4)
      }, ""), ", toward ", ifelse(li$dir[n] > 0, "+Inf", "-Inf"),
      if (r == "limit_rise") {
        paste0(", where the log-likelihood rises by a further ",
               vapply(n, function(k) format(li$gain[[k]], digits = 2), ""))
      }, ")")
    }
    out <- c(out, paste0(paste(lab, collapse = ", "), ": ",
                         text(r, length(n) == 1L, n)))
  }
  out
}

#' The clause the "illcond" reason adds when a Newton step gains more
#' than `se_ill_gain` of log-likelihood (se_tier3() keeps the gain in
#' `fit$cache$se_ill_gain`): the optimizer's gradient test cannot see
#' that shortfall where the curvature is this small.
#'
#' @noRd
ill_short_clause <- function(fit) {
  gain <- if (is.environment(fit$cache)) fit$cache$se_ill_gain
  if (!isTRUE(is.finite(gain) && gain > se_ill_gain)) return("")
  paste0(". The optimizer also stopped short of the maximum, where its ",
         "gradient test cannot see: a Newton step raises the ",
         "log-likelihood by ", format(signif(gain, 2)),
         ", so the estimates are not at the maximum")
}

#' The log-likelihood gain of a Newton step on an ill-conditioned fit
#' above which its message says the estimates are not at the maximum:
#' there they are a tenth of a standard error from it (the gain is half
#' the squared distance in standard errors).
#'
#' @noRd
se_ill_gain <- 0.005

#' The warning.
#'
#' Under REML or `profile = TRUE` the coefficients are inner, and their
#' standard errors come from the joint covariance, which carries this
#' repair (joint_cov_whole()): a coefficient that a lost direction moves
#' (joint_cov_lift()) gets none, as an ML fit's coefficient along it
#' does, and the others are taken with the lost parameters held. So the
#' REML clause names the coefficients beside the predictions.
#'
#' @noRd
se_lost_message <- function(fit, lost) {
  np <- length(fit$opt$par)
  # a refcat = NA family's flat direction is known in advance, so it is
  # named rather than left among the generic reasons
  # and only when the lost parameters reach every category's predictor,
  # which the shift moves; an sd at 0 alone is not it
  na_ref <- any(vapply(fit$spec$responses, function(r) {
    is.function(r$family[["refcat_first"]]) &&
      all(vapply(r$family[["primary_dpars"]], function(d) {
        any(grepl(paste0(d, "_"), names(lost), fixed = TRUE))
      }, NA))
  }, NA))
  paste0("Standard errors are not available for ", length(lost), " of ",
         np, " parameters. ", paste(se_lost_clauses(fit, lost),
                                    collapse = ". "),
         if (na_ref) {
           paste0(". Under refcat = NA a common shift of every category's ",
                  "predictor leaves the likelihood unchanged, so the ",
                  "category probabilities are determined and the ",
                  "coefficients are not: set a reference category, or a ",
                  "prior on each predictor")
         },
         if (needs_jp(fit)) {
           paste0(". The other standard errors are kept, with these held; ",
                  "a coefficient or a prediction that moves along these ",
                  "directions gets none")
         } else {
           paste0(". The other standard errors are kept, and a ",
                  "prediction that moves along these directions gets none")
         },
         "; summary() and diagnose() list them. See the ",
         "'Convergence problems' section of vignette('diagnostics')")
}

#' Rows of a prediction gradient that move along a direction the fit
#' does not determine.
#'
#' `jc$null` (sdr_rescue(), through get_joint_cov()) spans the directions
#' the propagation covariance leaves out. A prediction whose gradient
#' `G` (rows, over the joint-covariance positions `pos`) has a component
#' along one of them has no finite standard error, and the covariance
#' would otherwise give it a finite and too small one.
#' The component is a cosine in the unit-diagonal metric
#' of the outer Hessian where se_tier3() recorded its scaling
#' (`jc$flat$dscale`), so it depends neither on how a coefficient is
#' scaled nor on the optimizer's units (else in the optimizer's units);
#' a prediction that does not read a lost simplex coordinate has an
#' exactly zero component and keeps its band. This is predict()'s
#' `alias_null` estimability test, for the directions the Hessian lost
#' and for a design alias the frame's own check did not see (a smooth's
#' fixed column), which se_tier3() passes as exact columns.
#'
#' The columns of a flat subspace (`jc$flat`, se_tier3()) are read as
#' one subspace, in the unit-diagonal metric of the Hessian it came
#' from, against the threshold that decided which parameters lost their
#' standard error there, which se_tier3() passes only where it is the
#' noise bound tau: a prediction is estimable when its projection
#' onto the subspace is at most `tol` of its norm. That threshold bounds
#' how far the measured subspace can be from the true one, so an
#' estimable prediction stays below it, and a prediction of a single
#' parameter gets that parameter's verdict.
#'
#' A row that reads a lost parameter whose variance is not finite in
#' `jc$V` is non-estimable too (jc_nan_lost()): its standard error comes
#' out NaN whatever the null basis says, and the caller's warning must
#' say why.
#'
#' Attribute `nocurv` marks the rows whose only cause is a lost parameter
#' of reason "nocurv" (a curvature that gives no variance, such as at a
#' stop short of the maximum), which se_pred_warn() words apart.
#'
#' @noRd
jc_nonest <- function(jc, G, pos) {
  n <- NROW(G)
  if (!n || !length(pos)) return(rep(FALSE, n))
  nul <- as.vector(jc_nonest_null(jc, G, pos))
  nan <- jc_nan_lost(jc, G, pos)
  out <- nul | as.vector(nan)
  nc <- attr(nan, "nocurv")
  if (length(nc) == n && any(nc & !nul)) attr(out, "nocurv") <- nc & !nul
  sz <- attr(nan, "size")
  if (length(sz) == n && any(sz)) attr(out, "size") <- sz
  rp <- attr(nan, "repair")
  if (length(rp) == n && any(rp)) attr(out, "repair") <- rp
  out
}

#' The rows of `G` that read a lost parameter (`jc$lost_pos`) whose
#' variance in `jc$V` is not finite. Where the fit stopped short, or a
#' separation explained it, the standard-error check keeps sdreport()'s
#' inverse with NaN rows and builds no null basis, so such a row's
#' standard error was NaN with no warning: the separated bernoulli of
#' test-se-limit.R at seed 514 warned under the reference BLAS (code 0,
#' the analysis) and not under OpenBLAS 0.3.26 (code 1, the separation
#' warning as the convergence verdict), with 240 of 240 fitted values
#' NaN on both.
#'
#' @noRd
jc_nan_lost <- function(jc, G, pos) {
  n <- NROW(G)
  out <- rep(FALSE, n)
  lp <- jc$lost_pos
  V <- jc$V
  if (!length(lp) || is.null(V)) return(out)
  why <- jc$lost_why
  if (length(why) != length(lp)) why <- rep(NA_character_, length(lp))
  ok <- !is.na(lp) & lp >= 1L & lp <= NROW(V)
  lp <- lp[ok]
  why <- why[ok]
  dv <- vapply(lp, function(i) as.numeric(V[i, i]), 0)
  j <- match(lp[!is.finite(dv)], pos)
  nc <- why[!is.finite(dv)] %in% c("nocurv", ald_se_reason)
  sz <- why[!is.finite(dv)] %in% "size"
  rp <- why[!is.finite(dv)] %in% "repair"
  nc <- nc[!is.na(j)]
  sz <- sz[!is.na(j)]
  rp <- rp[!is.na(j)]
  j <- j[!is.na(j)]
  if (!length(j)) return(out)
  cnt <- function(M) {
    if (inherits(M, "Matrix")) as.numeric(Matrix::rowSums(M)) else {
      rowSums(as.matrix(M))
    }
  }
  Gj <- abs(G[, j, drop = FALSE]) > 0
  out <- cnt(Gj) > 0
  # every such parameter the row reads is one without curvature; and the
  # rows that read one lost to the size limit (joint_cov_repair())
  other <- if (any(!nc)) cnt(Gj[, !nc, drop = FALSE]) > 0 else FALSE
  any_sz <- if (any(sz)) cnt(Gj[, sz, drop = FALSE]) > 0 else FALSE
  # and one the repair could not carry into (get_joint_cov())
  any_rp <- if (any(rp)) cnt(Gj[, rp, drop = FALSE]) > 0 else FALSE
  structure(out, nocurv = out & !other, size = out & any_sz,
            repair = out & any_rp)
}

#' The reasons of `sdr$se_lost`, unnamed, as jc_nan_lost() reads them. A
#' coefficient the separation check named (check_convergence()'s
#' `se_sep_named`) is "separation" whatever reason the Hessian gave it.
#' Under OpenBLAS 0.3.26 and 0.3.32 test-se-limit.R's separated
#' bernoulli stops at code 1 with every coefficient "nocurv", and its
#' fitted values were told they read a stop without curvature, beside a
#' fit warning that named the separation.
#'
#' @noRd
se_lost_why <- function(fit, sdr) {
  lost <- sdr$se_lost
  why <- unname(lost)
  sep <- if (is.environment(fit$cache)) fit$cache$se_sep_named
  why[names(lost) %in% sep & why %in% "nocurv"] <- "separation"
  why
}

#' The rows of a prediction that a limit direction leaves undetermined
#' away from the estimate (se_limit_ranges(), `jc$limit_range`): moved
#' along the direction anywhere within the range where the likelihood is
#' level, with the ends at their limits first where the entry has a
#' `base`, the quantity changes by more than `se_limit_move` of its
#' standard error `se`. Every row is asked. `preds` holds, per linear
#' predictor the quantity reads, its values `eta` and its design `A` over
#' the joint positions `coef_pos`; `value(etas)` gives the quantity per
#' row at a list of those predictors' values, the rest held.
#'
#' On the `zi ~ x` fit of se_limit_ranges() the fitted rows stay put over
#' the range; new x = -10 moves from 0.099 to 0 against a standard error
#' of 0.049, while x = 3, where zi stays below 2e-6, moves by 1e-4 of its
#' standard error. On a ZIP with
#' `zi ~ x + z` and zi_x at its end, a new row at (x, z) = (1, 1), inside
#' every column's range, reads 0.22 at the stop and 4.06 at the limit,
#' 8.3 standard errors apart.
#'
#' @noRd
jc_limit_extrap <- function(jc, preds, value, se) {
  n <- length(se)
  out <- rep(FALSE, n)
  if (!length(jc$limit_range) || !n || !length(preds)) return(out)
  eta0 <- lapply(preds, `[[`, "eta")
  if (!all(lengths(eta0) == n)) return(out)
  # each predictor's move along a coefficient vector over `pos`
  move <- function(vec, pos) {
    lapply(preds, function(pr) {
      j <- match(pr$coef_pos, pos)
      wd <- vec[j]
      wd[is.na(wd)] <- 0
      if (!any(wd != 0)) return(0)
      as.numeric(pr$A %*% wd)
    })
  }
  at <- function(a, b, t) {
    Map(function(e, ai, bi) e + bi + ai * t, eta0, a, b)
  }
  v0 <- NULL
  for (e in jc$limit_range) {
    a <- move(e$w, e$pos)
    if (all(vapply(a, function(x) all(x == 0), NA))) next
    b <- if (length(e$base)) move(e$base, e$pos) else lapply(a, function(x) 0)
    if (is.null(v0)) v0 <- value(eta0)
    mv <- rep(0, n)
    for (t in e$t) {
      mv <- pmax(mv, abs(value(at(a, b, t)) - v0), na.rm = TRUE)
    }
    out <- out | (mv > se_limit_move * se) %in% TRUE
  }
  out
}

#' The share of a prediction's standard error by which a move within a
#' limit direction's level range makes it undetermined
#' (jc_limit_extrap()). Below it the reported standard error changes no
#' digit that matters.
#'
#' @noRd
se_limit_move <- 0.01

#' The share of a prediction's standard error that its move per unit
#' along a decaying run-off direction may reach (jc_nonest_null()):
#' se_limit_move over a reach of ten units, so the bound holds for a
#' tail that falls off at a rate of 0.1 per unit or faster (an ordinal
#' discrimination down to 0.1). On six thres() and ordbeta() fits
#' with a run-off, the run-off moves a prediction that keeps its
#' standard error, all the way to the limit, by at most 1.3e-5 of it,
#' and one that loses it by 0.33 of it or more.
#'
#' @noRd
se_runoff_move <- 1e-3

#' The links of an ordinal threshold whose tails fall off at least
#' exponentially, so that a run-off threshold's move per unit bounds its
#' move to the limit (se_runoff_lose()'s `decay`). A link must be named
#' here to take se_runoff_move; any other keeps the strict test. cauchit
#' falls off as a power on both tails, and softit (`1 / (1 + eta)`) on
#' its upper one.
#'
#' @noRd
se_runoff_decay_links <- c("logit", "probit", "probit_approx", "cloglog")

#' The links of ordbeta()'s cutpoint parameters under which a run-off
#' goes on to infinity, where the cutpoint's logistic tail falls off:
#' xi's identity (log1p stops at -1), and every positive link of kappa.
#'
#' @noRd
se_runoff_decay_xi <- "identity"
se_runoff_decay_kappa <- c("log", "identity", "softplus", "squareplus")

#' jc_nonest() over the null basis: the directions the propagation
#' covariance leaves out.
#'
#' @noRd
jc_nonest_null <- function(jc, G, pos) {
  N <- jc$null
  n <- NROW(G)
  fl <- jc$flat
  if (is.null(N) || !NCOL(N) || !n || !length(pos)) return(rep(FALSE, n))
  # a gradient over every latent of a latent residual stays sparse: dense,
  # it is n^2 numbers (R/joint-sparse.R)
  sp <- inherits(G, "sparseMatrix")
  G <- if (sp) methods::as(G, "CsparseMatrix") else as.matrix(G)
  if (!sp) {
    # Every test below is a ratio within a row, so a row is scaled where its
    # squares underflow: its norm is 0 then, and rounding is over it. An
    # exact gp() with its sd at 0 loads 1e-291 at a position far from the data
    low <- which(rowSums(G^2) < 1e-290)
    top <- apply(abs(G[low, , drop = FALSE]), 1L, max)
    low <- low[top > 0]
    G[low, ] <- G[low, , drop = FALSE] / top[top > 0]
  }
  bad <- rep(FALSE, n)
  fc <- intersect(fl$cols %||% integer(0), seq_len(NCOL(N)))
  oc <- setdiff(seq_len(NCOL(N)), fc)
  if (length(oc)) {
    # cosines in the unit-diagonal metric where the check recorded it,
    # else in the optimizer's units
    s <- if (length(fl$dscale) == NROW(N)) fl$dscale else {
      1 / (jc$units %||% rep(1, NROW(N)))
    }
    s[!is.finite(s) | !(s > 0)] <- 1
    Nq <- N[, oc, drop = FALSE] * s
    if (sp) {
      Gq <- G %*% Matrix::Diagonal(x = 1 / s[pos])
      num <- abs(as.matrix(Gq %*% Nq[pos, , drop = FALSE]))
      gn <- sqrt(as.numeric(Matrix::rowSums(Gq^2)))
    } else {
      Gq <- G / rep(s[pos], each = n)
      num <- abs(Gq %*% Nq[pos, , drop = FALSE])
      gn <- sqrt(rowSums(Gq^2))
    }
    den <- outer(gn, sqrt(colSums(Nq^2)))
    # the split of two group terms with the same design moves their
    # effects by exact opposites, so a row moves along it wherever its
    # terms do not cancel. The cosine is not asked: far from zero a slope's
    # intercept and correlation move by thousands of what the row does
    al <- attr(N, "alias")
    if (length(al) == NCOL(N) && any(al[oc])) {
      ac <- which(al[oc])
      den[, ac] <- as.matrix(abs(Gq) %*% abs(Nq[pos, ac, drop = FALSE]))
    }
    cos_bad <- num > se_pred_tol * den
    # A direction of a parameter at its limit, or one the limit leaves
    # undetermined (se_null_drop_held()), is asked how far the quantity
    # moves along it, against what the parameters with a standard error
    # move it by (`Gq` over them, about its standard error): on a
    # zero_inflated_binomial() with `zi ~ x` whose zi ran to its end, the
    # rows move by about 1e-9 per unit along zi_x, and the cosine called
    # 195 of 200 of them NaN
    lim <- attr(N, "limit")
    if (length(lim) == NCOL(N) && any(lim[oc])) {
      lc <- which(lim[oc])
      # a loading below se_pred_tol of the column's largest is none: a
      # flat direction of ordbeta() with no exact 0 loads every parameter
      # by up to 2.3e-9 of its largest, which left no position to measure
      # the SE by, and every fitted() row NaN. The cut only picks where
      # the SE is measured; the move reads every loading of N
      Na <- abs(as.matrix(N))
      ld <- Na > se_pred_tol *
        rep(apply(Na, 2L, max), each = NROW(Na))
      kp <- which((rowSums(ld) == 0)[pos])
      ref <- if (!length(kp)) rep(0, n) else if (sp) {
        sqrt(as.numeric(Matrix::rowSums(Gq[, kp, drop = FALSE]^2)))
      } else sqrt(rowSums(Gq[, kp, drop = FALSE]^2))
      ch <- abs(as.matrix(G %*% N[pos, oc[lc], drop = FALSE]))
      # a run-off direction that decays (sdr_runoff_lost()): the move
      # per unit at the estimate bounds the move to the limit, which is
      # asked against a share of the standard error, as a level range is
      # (jc_limit_extrap())
      ro <- attr(N, "runoff")
      share <- if (length(ro) == NCOL(N)) {
        ifelse(ro[oc[lc]] %in% TRUE, se_runoff_move, se_pred_tol)
      } else rep(se_pred_tol, length(lc))
      cos_bad[, lc] <- ch > outer(ref, share)
    }
    bad <- rowSums(cos_bad, na.rm = TRUE) > 0
  }
  if (length(fc)) {
    r <- which(is.finite(fl$scale) & fl$scale > 0)
    j <- match(r, pos)
    r <- r[!is.na(j)]
    j <- j[!is.na(j)]
    if (length(r)) {
      Gs <- as.matrix(G[, j, drop = FALSE]) / rep(fl$scale[r], each = n)
      Bs <- N[r, fc, drop = FALSE] * fl$scale[r]
      num <- sqrt(rowSums((Gs %*% Bs)^2))
      bad <- bad | (num > fl$tol * sqrt(rowSums(Gs^2))) %in% TRUE
    }
  }
  bad
}

#' `jc` without the null columns that span only variance components at
#' their boundary (`jc$boundary`), which the fit's boundary message
#' named; a flat subspace keeps the columns that remain.
#'
#' @noRd
jc_drop_boundary <- function(jc) {
  b <- jc$boundary
  if (!any(b)) return(jc)
  keep <- which(!b)
  if (!is.null(jc$flat)) {
    fc <- match(jc$flat$cols, keep)
    jc$flat$cols <- fc[!is.na(fc)]
  }
  # subsetting drops the marks, and a limit's or a run-off's column
  # would take the cosine
  N <- jc$null
  jc$null <- N[, keep, drop = FALSE]
  for (a in c("limit", "runoff", "alias")) {
    v <- attr(N, a)
    if (length(v) == NCOL(N)) attr(jc$null, a) <- v[keep]
  }
  jc
}

#' The cosine above which a prediction counts as moving along a lost
#' parameter's own row or a downward direction. se_tier3() zeroes every
#' loading of a downward direction on a parameter that keeps its
#' standard error, so a prediction that loads no lost parameter has a
#' component of exactly zero there and the threshold does not decide
#' it. A flat subspace has its own threshold (jc_nonest()).
#'
#' @noRd
se_pred_tol <- 1e-6

#' The one warning a call gives when some of its predictions (or
#' hypotheses) lost their standard error to jc_nonest(). Given the fit,
#' it names the parameters without a standard error, so that a reader of
#' fitted() learns which ones from fitted() itself.
#'
#' @noRd
se_pred_warn <- function(bad, what = "predictions", fit = NULL) {
  if (!any(bad)) return(invisible(NULL))
  # rows that read coefficients of a REML fit whose sparse covariance did
  # not factor (joint_cov_repair(), jcs_joint_cov())
  sz <- attr(bad, "size")
  if (length(sz) == length(bad) && any(sz %in% TRUE)) {
    frm_warning(sum(sz %in% TRUE), " of ", length(bad), " ", what,
                " read coefficients whose covariance this REML fit cannot ",
                "give accurately: above ", format(joint_root_limit()),
                " joint parameters it is read by sparse solves in the ",
                "coordinates of the design, and there the inner block of ",
                "the joint precision does not factor. Their standard ",
                "errors are NaN; draw from the fit with ",
                "frmtmb.sample::frm_sample()", call. = FALSE,
                class = "frmtmb_se_lost_prediction")
    if (all(sz[bad %in% TRUE] %in% TRUE)) return(invisible(NULL))
  }
  # rows that read a parameter the check's covariance could not reach
  # (get_joint_cov())
  rp <- attr(bad, "repair")
  if (length(rp) == length(bad) && any(rp %in% TRUE)) {
    frm_warning(sum(rp %in% TRUE), " of ", length(bad), " ", what,
                " read parameters whose covariance this fit cannot give: ",
                "the standard-error check replaced the curvature of the ",
                "outer parameters, and the inner block of the joint ",
                "precision does not invert to carry it to the others. ",
                "Their standard errors are NaN; diagnose() shows the ",
                "check's verdicts", call. = FALSE,
                class = "frmtmb_se_lost_prediction")
    if (all(rp[bad %in% TRUE] %in% TRUE)) return(invisible(NULL))
  }
  # A parameter whose curvature where the fit stopped gives no variance
  # is not a direction the data leave open: on an asym_laplace() fit,
  # which stops at false convergence on the kinks of its likelihood, every
  # parameter is "nocurv"
  nc <- attr(bad, "nocurv")
  if (length(nc) == length(bad) && all(nc[bad %in% TRUE] %in% TRUE)) {
    frm_warning(sum(bad), " of ", length(bad), " ", what, " read a ",
                "parameter whose variance the curvature where the fit ",
                "stopped does not give (a stop short of the maximum, or a ",
                "log density with a kink, such as asym_laplace()'s in its ",
                "location, which has no Hessian standard error by design), ",
                "so their standard errors are NaN; summary() lists those ",
                "parameters and why", call. = FALSE,
                class = "frmtmb_se_lost_prediction")
    return(invisible(NULL))
  }
  lost <- if (!is.null(fit)) {
    names(tryCatch(sdr_of(fit)$se_lost, error = keep_missing(NULL)))
  }
  # group terms with the same design (re_alias_null())
  al <- if (!is.null(fit) && is.environment(fit$cache)) {
    fit$cache$re_alias_terms
  }
  frm_warning(sum(bad), " of ", length(bad), " ", what, " move along a ",
              "direction the fit does not determine (a parameter without ",
              "a standard error",
              if (length(lost)) paste0(": ", paste(lost, collapse = ", ")),
              if (length(al)) {
                paste0("; or the split between group terms with the same ",
                       "design, whose variances only add: ",
                       paste(al, collapse = "; "))
              },
              "), so their standard errors are NaN; ",
              "summary() lists those parameters", call. = FALSE,
              class = "frmtmb_se_lost_prediction")
}

#' Is a fit the optimizer stopped short at a boundary, as lme4 calls a
#' singular fit? The largest gradient (`g`, in the optimizer's units) is
#' within `grad_tol`, and every standard error the check loses there is
#' a boundary one, or one of a coefficient at the end of its range or
#' left undetermined by it (se_edge_limit()). The analysis is built even
#' where se_check_at_fit() would wait, since its answer decides which
#' report the fit gets; under
#' `check_se = "ignore"` it is not asked, and the convergence warning
#' stays.
#'
#' With the gradient vector `gvec`, a gradient above `grad_tol` is asked
#' too: where it lies on coefficients at the end of their range whose ray
#' gains nothing (se_edge_limit(), not "rising"), it is the rounding of a
#' log density at that limit and not a stop short. A negbinomial() shape
#' on poisson data stopped at exp(23.2) with code 8 and a gradient of
#' 1.35e-3 there, while the objective moved by 2.1e-9 two units out; the
#' convergence warnings then kept the shape's standard error "nocurv"
#' and the limit was not named.
#' Attribute `grad`: the largest gradient over the other parameters,
#' which the gradient check then reads.
#'
#' @noRd
se_boundary_stop <- function(fit, g, control, gvec = NULL) {
  tol <- control$grad_tol %||% 1e-3
  if (!is.finite(g) ||
        (g > tol && length(gvec) != length(fit$opt$par)) ||
        identical(control$check_se, "ignore") ||
        !is.environment(fit$cache)) {
    return(FALSE)
  }
  gu <- abs(gvec * (fit$par_units %||% 1))
  # the analysis is forced only where it could explain the gradient: on
  # a linear predictor's coefficients alone
  if (g > tol && (!all(is.finite(gu)) ||
                    !all(which(gu > tol) %in% se_limit_candidates(fit)))) {
    return(FALSE)
  }
  an <- tryCatch(se_fit_analysis(fit, force = TRUE),
                 error = keep_missing(NULL))
  lost <- an$lost
  # a coefficient at the end of its range is a stop at a supremum, which
  # the SE check reports in place of the optimizer's code
  ok <- length(lost) > 0L && all(lost %in% c("boundary", "limit"))
  g2 <- g
  if (ok && g > tol) {
    g2 <- se_boundary_stop_rest(fit, gvec)
    ok <- g2 <= tol
  }
  # the boundary explains the code, not a stop short along the other
  # parameters, which a Newton step over them measures (conv_headroom()
  # holds a parameter at its edge): a cumulative REML fit with its group
  # sd at zero stopped at the evaluation limit 0.183 below the maximum
  # along a weak threshold, and as a boundary stop gave no warning
  if (ok && !isTRUE(fit$opt$convergence == 0)) {
    room <- tryCatch(conv_headroom(fit, gvec), error = keep_missing(NA_real_))
    if (isTRUE(room > tol)) ok <- FALSE
  }
  fit$cache$se_boundary_stop <- ok
  if (ok) se_boundary_stop_set(fit)
  structure(ok, grad = g2)
}

#' Mark a fit as a boundary stop. An sdreport taken at the fit (`se =
#' TRUE`) predates the analysis and kept its own covariance, as for any
#' fit that stopped short, so it is taken again.
#'
#' @noRd
se_boundary_stop_set <- function(fit) {
  fit$cache$se_boundary_stop <- TRUE
  if (!is.null(fit$cache$sdr)) {
    fit$cache$sdr <- tryCatch(autoscale_sdreport(fit),
                              error = keep_missing(function(e) fit$cache$sdr))
  }
  invisible(fit)
}

#' The largest gradient component, in the optimizer's units, left once
#' its projection on the level ends' directions is removed (se_edge_limit():
#' each single end that is not rising, and each joint end's direction
#' `jw`). Only the part along an end is the rounding of the density at
#' its limit. Dropping the whole gradient of a joint end's coefficients
#' hid a stop short: poisson `y ~ g` with group a all zero, started at
#' (-25, 24.5) with one iteration, stopped with a gradient of 94.2 on
#' each coefficient, all of it along (1, 1), across the end (-1, 1), and
#' group b's mean 85 percent off, under the limit message alone.
#'
#' @noRd
se_boundary_stop_rest <- function(fit, gvec) {
  u <- fit$par_units %||% rep(1, length(gvec))
  u <- rep_len(u, length(gvec))
  gn <- gvec * u
  li <- se_limit_info(fit)
  nm <- outer_par_names(fit)
  lev <- names(li$kind)[li$kind %in% "end"]
  lev <- lev[!(li$rise[lev] %in% TRUE)]
  D <- NULL
  single <- lev[!(li$joint[lev] %in% TRUE)]
  for (n in single) {
    e <- numeric(length(gn))
    e[match(n, nm)] <- 1
    D <- cbind(D, e)
  }
  jw <- li$jw
  if (is.matrix(jw) && NROW(jw) == length(gn)) {
    for (k in seq_len(NCOL(jw))) {
      w <- jw[, k]
      if (!any(nm[w != 0] %in% lev)) next
      D <- cbind(D, w / u)
    }
  }
  if (is.null(D)) return(max(abs(gn)))
  q <- qr(D)
  Q <- qr.Q(q)[, seq_len(q$rank), drop = FALSE]
  max(abs(gn - drop(Q %*% crossprod(Q, gn))))
}
