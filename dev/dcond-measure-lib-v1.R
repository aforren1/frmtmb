# SUPERSEDED (punch round 1, 2026-12-09): the first instrument, kept so
# that the review scripts dev/dcond-rev-*.R reproduce against it (point
# their source() here). Its noise floor is unsound; see
# dev/dcond-findings.md, section 3, and dev/dcond-measure-lib.R.

# Lane dcond (design round d089), phase 1a, item 3: the scale measurement.
#
# dcond_measure(fit) reports, at a fit's reported optimum, the outer
# Hessian's eigenvalues and condition number in each coordinate system
# the package uses and in candidate standardized ones, and the noise
# floor of the finite-difference Hessian along each eigenvector.
#
# A coordinate system is a linear map p = p0 + T r around the optimum p0
# (p the outer parameters as taped). In each one the Hessian is
# MEASURED, as the package would measure it there: central differences
# of the gradient in r, g_r(r) = T' g(p0 + T r), at step h = 1e-3 per
# coordinate (optimHess()'s step). It is not the natural Hessian rotated,
# because rotating a measured matrix keeps the natural coordinates'
# rounding, which is the question.
#
# The noise floor along a unit eigenvector v of that matrix is the larger
# of (a) the curvature along v measured twice, c(h) and c(h/2) with
# c(s) = v' T' (g(p0 + s T v) - g(p0 - s T v)) / (2 s), as |c(h) - c(h/2)|
# (rounding plus truncation, what a second measurement disagrees by) and
# (b) |v|' E |v| with E the asymmetry of the measured matrix (the
# package's own noise measure, fd_hessian()'s E). A direction is BELOW
# the floor when |lambda| <= floor.
#
# A reference Hessian H_ref in natural coordinates: the AD Hessian
# obj$he() for a fit without random effects, else a Richardson
# extrapolation of central differences in the Jacobi coordinates at the
# optimum (steps 1e-3 and 5e-4). kappa_ref of a system is the condition
# number of T' H_ref T: what the system's conditioning is when the
# Hessian is known well, against kappa, what a measurement in it sees.
#
# Systems (columns of the table; a system identical to an earlier one is
# reported as such and not measured again):
#   natural      T = I: the tape's own outer parameters.
#   units        T = diag(par_units): the diagonal units nlminb is
#                handed (scale = 1/par_units) and that the convergence
#                check and fit_outer_hessian() read.
#   optimizer    T = M diag(units_q): opt_coords()'s basis with its
#                units, the coordinates nlminb iterates in.
#   design       T = reparam_basis() with its defaults: the coordinates
#                se_reparam_cov(), newton_polish() and the headroom use.
#   jacobi_opt   T = diag(1 / sqrt|diag H_ref|): unit diagonal at the
#                optimum, the metric of the SE tiers.
#   jacobi_start T = diag(1 / sqrt|diag H_start|): candidate rule A,
#                standardized by a scale measured at the start.
#   white_start  T = V |Lambda|^-1/2 of H_start (eigenvalues floored at
#                1e-12 of the largest): candidate rule B, full
#                standardization by the start's curvature.
# plus `package`: the Hessian fit_outer_hessian() itself returns (Hq
# where it differences in other coordinates, else H), with its own E as
# the floor, which is what autoscale_sdreport() and the SE check invert.
#
# H_start is measured in natural coordinates at obj$par, the start the
# reported fit's optimizer run was handed (a pre-fit's mapped optimum on
# the autoscale route).

dcond_ns <- asNamespace("frmtmb")
dcond_fn <- function(name) get(name, envir = dcond_ns)

dcond_sym <- function(H) (H + t(H)) / 2

dcond_fdH <- function(grT, nr, h = 1e-3) {
  H <- matrix(NA_real_, nr, nr)
  for (i in seq_len(nr)) {
    e <- numeric(nr)
    e[i] <- h
    H[, i] <- (grT(e) - grT(-e)) / (2 * h)
  }
  list(H = dcond_sym(H), E = abs(H - t(H)) / 2)
}

dcond_eig <- function(H) {
  if (!all(is.finite(H))) return(NULL)
  ev <- eigen(dcond_sym(H), symmetric = TRUE)
  ev
}

dcond_kappa <- function(values) {
  a <- abs(values)
  if (!length(a) || !all(is.finite(a))) return(NA_real_)
  if (min(a) == 0) return(Inf)
  max(a) / min(a)
}

# measure one system; T maps r to p - p0
dcond_system <- function(gr, p0, T, h = 1e-3, H_ref = NULL,
                         noise_dirs = TRUE) {
  nr <- ncol(T)
  grT <- function(r) {
    g <- gr(p0 + drop(T %*% r))
    drop(crossprod(T, g))
  }
  m <- dcond_fdH(grT, nr, h)
  ev <- dcond_eig(m$H)
  out <- list(kappa = NA_real_, nneg = NA_integer_, nbelow = NA_integer_,
              minratio = NA_real_, kappa_ref = NA_real_,
              values = NULL, floor = NULL)
  if (!is.null(H_ref)) {
    er <- dcond_eig(crossprod(T, H_ref %*% T))
    if (!is.null(er)) out$kappa_ref <- dcond_kappa(er$values)
  }
  if (is.null(ev)) return(out)
  lam <- ev$values
  V <- ev$vectors
  fl_e <- vapply(seq_len(nr), function(k) {
    a <- abs(V[, k])
    sum(a * (m$E %*% a))
  }, 0)
  fl_d <- if (noise_dirs) {
    vapply(seq_len(nr), function(k) {
      v <- V[, k]
      cs <- function(s) {
        sum(v * (grT(s * v) - grT(-s * v))) / (2 * s)
      }
      c1 <- tryCatch(cs(h), error = function(e) NA_real_)
      c2 <- tryCatch(cs(h / 2), error = function(e) NA_real_)
      abs(c1 - c2)
    }, 0)
  } else rep(NA_real_, nr)
  fl <- pmax(fl_e, fl_d, na.rm = TRUE)
  ratio <- abs(lam) / fl
  out$kappa <- dcond_kappa(lam)
  out$nneg <- sum(lam < 0)
  out$nbelow <- sum(!(abs(lam) > fl))
  out$minratio <- suppressWarnings(min(ratio))
  out$values <- lam
  out$floor <- fl
  out
}

# the reference Hessian in natural coordinates
dcond_href <- function(fit, gr, p0) {
  obj <- fit$obj
  if (!length(obj$env$random)) {
    Hx <- tryCatch(obj$he(p0), error = function(e) NULL)
    if (is.matrix(Hx) && all(is.finite(Hx))) {
      return(list(H = dcond_sym(Hx), how = "ad"))
    }
  }
  # Richardson in Jacobi coordinates of a first natural measurement
  np <- length(p0)
  h0 <- dcond_fdH(function(r) gr(p0 + r), np)$H
  d <- abs(diag(h0))
  d[!is.finite(d) | d == 0] <- 1
  D <- diag(1 / sqrt(d), np)
  grT <- function(r) drop(crossprod(D, gr(p0 + drop(D %*% r))))
  a <- dcond_fdH(grT, np, 1e-3)$H
  b <- dcond_fdH(grT, np, 5e-4)$H
  R <- (4 * b - a) / 3
  Di <- diag(sqrt(d), np)
  list(H = dcond_sym(Di %*% R %*% Di), how = "richardson")
}

dcond_same <- function(A, B) {
  isTRUE(all.equal(unname(A), unname(B), tolerance = 0))
}

# dcond_measure(): a data frame, one row per system, and the per-eigen
# detail as attribute "detail".
dcond_measure <- function(fit, id = "fit", budget_s = 240,
                          max_np = 60L) {
  obj <- fit$obj
  p0 <- fit$opt$par
  np <- length(p0)
  base <- data.frame(id = id, np = np, system = NA_character_,
                     kappa = NA_real_, kappa_ref = NA_real_,
                     nneg = NA_integer_, nbelow = NA_integer_,
                     minratio = NA_real_, same_as = NA_character_,
                     note = NA_character_, stringsAsFactors = FALSE)
  if (np < 1L) {
    base$note <- "no outer parameters"
    return(base)
  }
  if (np > max_np) {
    base$note <- paste0("skipped: np ", np, " > ", max_np)
    return(base)
  }
  saved <- dcond_fn("obj_state_save")(obj)
  on.exit({
    dcond_fn("obj_state_restore")(obj, saved)
  }, add = TRUE)
  gr <- function(p) as.numeric(obj$gr(p))
  t0 <- proc.time()[["elapsed"]]
  g0 <- tryCatch(gr(p0), error = function(e) NULL)
  tg <- max(proc.time()[["elapsed"]] - t0, 0.01)
  if (is.null(g0) || !all(is.finite(g0))) {
    base$note <- "gradient not finite at the optimum"
    return(base)
  }
  # about 6 np gradients per system, 9 systems, plus the references
  if (tg * np * 70 > budget_s) {
    base$note <- sprintf("skipped: one gradient %.2fs, np %d", tg, np)
    return(base)
  }
  ref <- tryCatch(dcond_href(fit, gr, p0), error = function(e) NULL)
  H_ref <- ref$H
  u <- fit$par_units %||% rep(1, np)
  u <- rep_len(u, np)
  bounds <- if (is.environment(fit$cache) && !is.null(fit$cache$bounds)) {
    fit$cache$bounds
  } else list(lower = -Inf, upper = Inf)
  optimizer <- fit$control$optimizer %||% "nlminb"
  cs <- tryCatch(dcond_fn("opt_coords")(obj, optimizer, bounds,
                                         fit$par_units),
                 error = function(e) NULL)
  T_opt <- if (!is.null(cs$basis)) {
    cs$basis$M %*% diag(rep_len(cs$units %||% 1, np), np)
  } else if (identical(optimizer, "optim") || is.function(optimizer)) {
    diag(1, np)   # L-BFGS-B and a caller's function get no units
  } else diag(u, np)
  M_des <- tryCatch(dcond_fn("reparam_basis")(fit$frame, names(p0),
                                               est = fit$estimates),
                    error = function(e) NULL)
  T_des <- if (!is.null(M_des) && all(dim(M_des) == np)) {
    matrix(as.numeric(M_des), np, np)
  }
  T_jo <- if (!is.null(H_ref)) {
    d <- abs(diag(H_ref))
    d[!is.finite(d) | d == 0] <- 1
    diag(1 / sqrt(d), np)
  }
  ps <- obj$par
  Hs <- if (length(ps) == np && all(is.finite(ps))) {
    tryCatch(dcond_fdH(function(r) gr(ps + r), np)$H,
             error = function(e) NULL)
  }
  T_js <- T_ws <- NULL
  if (!is.null(Hs) && all(is.finite(Hs))) {
    d <- abs(diag(Hs))
    d[!is.finite(d) | d == 0] <- 1
    T_js <- diag(1 / sqrt(d), np)
    es <- eigen(Hs, symmetric = TRUE)
    a <- pmax(abs(es$values), max(abs(es$values)) * 1e-12)
    T_ws <- es$vectors %*% diag(1 / sqrt(a), np)
  }
  systems <- list(natural = diag(1, np), units = diag(u, np),
                  optimizer = T_opt, design = T_des, jacobi_opt = T_jo,
                  jacobi_start = T_js, white_start = T_ws)
  rows <- list()
  detail <- list()
  done <- list()
  for (nm in names(systems)) {
    T <- systems[[nm]]
    r <- base
    r$system <- nm
    if (is.null(T)) {
      r$note <- "not defined for this fit"
      rows[[nm]] <- r
      next
    }
    same <- Filter(function(k) dcond_same(systems[[k]], T), names(done))
    if (length(same)) {
      r[c("kappa", "kappa_ref", "nneg", "nbelow", "minratio")] <-
        rows[[same[1L]]][c("kappa", "kappa_ref", "nneg", "nbelow",
                           "minratio")]
      r$same_as <- same[1L]
      rows[[nm]] <- r
      next
    }
    m <- tryCatch(dcond_system(gr, p0, T, H_ref = H_ref),
                  error = function(e) e)
    if (inherits(m, "error")) {
      r$note <- paste("error:", conditionMessage(m))
    } else {
      r$kappa <- m$kappa
      r$kappa_ref <- m$kappa_ref
      r$nneg <- m$nneg
      r$nbelow <- m$nbelow
      r$minratio <- m$minratio
      detail[[nm]] <- m[c("values", "floor")]
    }
    rows[[nm]] <- r
    done[[nm]] <- TRUE
  }
  # the package's own Hessian, as the SE path inverts it
  r <- base
  r$system <- "package"
  h <- tryCatch(suppressWarnings(dcond_fn("fit_outer_hessian")(fit)),
                error = function(e) NULL)
  if (!is.null(h)) {
    Hp <- h$Hq %||% h$H
    Ep <- h$Eq %||% (if (!is.null(h$Hq) && is.null(h$J)) {
      h$E * outer(u, u)
    } else h$E)
    ev <- dcond_eig(Hp)
    if (!is.null(ev)) {
      fl <- if (!is.null(Ep)) {
        vapply(seq_len(np), function(k) {
          a <- abs(ev$vectors[, k])
          sum(a * (Ep %*% a))
        }, 0)
      } else rep(NA_real_, np)
      r$kappa <- dcond_kappa(ev$values)
      r$nneg <- sum(ev$values < 0)
      r$nbelow <- sum(!(abs(ev$values) > fl))
      r$minratio <- suppressWarnings(min(abs(ev$values) / fl))
      r$note <- paste0(if (isTRUE(h$exact)) "ad" else "fd",
                       if (!is.null(h$J)) ", centered U" else
                         if (!is.null(h$Hq)) ", units" else "")
      detail$package <- list(values = ev$values, floor = fl)
    }
  } else {
    r$note <- "fit_outer_hessian() failed"
  }
  rows$package <- r
  out <- do.call(rbind, rows)
  out$href <- ref$how %||% NA_character_
  out$t_grad <- tg
  attr(out, "detail") <- detail
  out
}

# Context of a fit for the calibration table.
dcond_context <- function(fit, id) {
  fam <- tryCatch(paste(vapply(fit$spec$responses, function(r) {
    f <- r$family
    if (is.list(f) && !is.null(f$family)) f$family else
      paste(class(f), collapse = "/")
  }, ""), collapse = "+"), error = function(e) NA_character_)
  fml <- tryCatch(paste(deparse(fit$call$formula, width.cutoff = 500L),
                        collapse = " "), error = function(e) NA_character_)
  cc <- if (is.environment(fit$cache)) fit$cache$conv_classes
  data.frame(
    id = id, family = fam, formula = substr(fml, 1L, 200L),
    np = length(fit$opt$par), nre = length(fit$obj$env$random),
    REML = isTRUE(fit$REML), quadrature = isTRUE(fit$quadrature),
    autoscaled = isTRUE(fit$autoscaled),
    route_b = !is.null(fit$opt$prefit_point),
    basis = !is.null(fit$obj$env$.frmtmb_opt_basis),
    beta_whiten = !is.null(fit$beta_whiten),
    units = !is.null(fit$par_units) && any(fit$par_units != 1),
    conv = fit$opt$convergence %||% NA_integer_,
    conv_classes = paste(cc %||% character(0), collapse = ","),
    stringsAsFactors = FALSE)
}
