# Lane dcond (design round d089), phase 1a, item 3: the scale measurement,
# version 2 (punch round 1). Version 1 is dev/dcond-measure-lib-v1.R; its
# noise floor was unsound (dev/reviews/2026-12-09-dcond.md, BLOCKER 1).
#
# dcond_measure(fit) asks, at a fit's reported optimum and for each
# coordinate system, whether the outer Hessian measured in that system
# gets each of its eigen-directions right.
#
# A system is a linear map p = p0 + T r around the optimum p0. In it:
#
# 1. The Hessian H_T is measured as the package measures one
#    (fd_hessian()'s rule): central differences of g_r(r) = T' g(p0 + T r)
#    at 1e-3 per coordinate, a column whose rise 0.5 d h^2 exceeds 1e-2
#    retaken at the step that rises 1e-4, and a column whose differences
#    are not finite retaken at a step 10 times smaller (up to 6 times).
#    Its eigen-directions are (lambda_k, v_k).
#
# 2. Along each v_k the curvature c_k = v_k' T' H T v_k is measured
#    ALONG the direction, not read off the matrix: central differences
#    of the directional gradient, c(s) = v' (g_r(s v) - g_r(-s v)) / (2 s).
#    Quick path: 4 jitters at s = 1e-3 (s (1 + 0.03 j)) and 4 at 5e-4;
#    accepted when the jitters agree (|c| > 50 (sd + R)), the two scales
#    agree to 1 percent, the rise 0.5 |c| s^2 is at most 1e-2, and
#    lambda_k is within 5 percent of c. Otherwise the full path, a scan
#    of steps chosen per direction in NATURAL units: from a natural move
#    s |T v| of 10 down by factors of 8 to 1e-9, 4 jitters at each (a
#    step whose gradient is not finite, or whose differences are all 0
#    after a larger step moved, is skipped). At step i the
#    estimate is the jitters' mean m_i, with uncertainty
#    u_i = 4 sd_i / 2 + (64/63) |m_i - m_(i+1)| (the second term is the
#    truncation of m_i if c(s) = c0 + b s^2); c_k = m_i and u_k = u_i at
#    the SMALLEST step with u_i <= 0.1 |m_i| (a larger step can agree
#    with its neighbour on a plateau of the objective far from the
#    optimum), else at the i with the smallest u_i. The scan stops after
#    3 steps in a row with u_i > |m_i| once a step has resolved c to 10
#    percent. Time guards: each gradient is cut
#    at 20 s (setTimeLimit), and none starts later than 3 budgets after
#    dcond_measure() began; a direction cut short is "unmeasured" and its
#    system "incomplete".
#
# 3. Verdict per direction:
#      flat       |c_k| <= u_k: no curvature distinguishable from 0;
#      resolved   not flat, |lambda_k - c_k| <= 0.25 |c_k|, and the k-th
#                 eigenvalue of a second matrix measured at steps 7
#                 percent longer is within 25 percent of lambda_k (not
#                 asked of the package's own matrix, which is given): the
#                 system's measured matrix has this direction right, and
#                 not by the luck of one draw of the noise;
#      below      not flat, and lambda_k is off by more than 25 percent
#                 (noise, truncation, or the eigenvalue being rounding of
#                 the largest one);
#      unmeasured c_k not finite at any step.
#    R = 10 n eps max|lambda| is the eigenvalue's rounding resolution.
#    `kappa` is max|lambda| / min|lambda| only where min|lambda| > 100 R,
#    else NA with `kappa_capped`; `kappa_dir` is max|c| / min|c| over the
#    directions that are not flat (Rayleigh quotients: a lower bound on
#    the true condition number).
#
# Systems (as in version 1):
#   natural      T = I
#   units        T = diag(par_units)
#   optimizer    T = M diag(units_q) (opt_coords()), I for optim or a
#                caller's optimizer
#   design       T = reparam_basis() with its defaults
#   jacobi_opt   T = diag(1 / sqrt|c_ii|), c_ii the curvature along each
#                natural axis at the optimum, measured as in 2
#   jacobi_start candidate A: the same at obj$par, the start the reported
#                run was handed
#   white_start  candidate B: T = V |Lambda|^-1/2 of the package-rule
#                Hessian at obj$par (eigenvalues floored at 1e-12 of
#                the largest)
#   package      fit_outer_hessian()'s own matrix (Hq, or H), with T = its
#                J, diag(par_units) or I
# A system that cannot be built (a Hessian at the start that is not
# finite) is reported as not built, never as resolved.

dcond_ns <- asNamespace("frmtmb")
dcond_fn <- function(name) get(name, envir = dcond_ns)
dcond_sym <- function(H) (H + t(H)) / 2
dcond_eps <- .Machine$double.eps
# the time guards of one dcond_measure() call (see dcond_dir())
dcond_clock <- new.env()
dcond_clock$deadline <- Inf
dcond_clock$call_cap <- 20

# 1. the package's rule
dcond_fdH <- function(grT, nr, h = 1e-3, tau_band = 1e-2, tau_step = 1e-4) {
  H <- matrix(NA_real_, nr, nr)
  hs <- rep(h, nr)
  col <- function(i, s) {
    e <- numeric(nr)
    e[i] <- s
    a <- tryCatch(grT(e), error = function(err) rep(NA_real_, nr))
    b <- tryCatch(grT(-e), error = function(err) rep(NA_real_, nr))
    (a - b) / (2 * s)
  }
  for (i in seq_len(nr)) {
    s <- h
    ci <- col(i, s)
    k <- 0L
    while (!all(is.finite(ci)) && k < 6L) {
      s <- s / 10
      ci <- col(i, s)
      k <- k + 1L
    }
    H[, i] <- ci
    hs[i] <- s
  }
  d <- diag(H)
  redo <- which(is.finite(d) & d > 0 & 0.5 * d * hs^2 > tau_band)
  for (i in redo) {
    s <- sqrt(2 * tau_step / d[i])
    ci <- col(i, s)
    if (all(is.finite(ci))) {
      H[, i] <- ci
      hs[i] <- s
    }
  }
  list(H = dcond_sym(H), E = abs(H - t(H)) / 2, steps = hs)
}

# 2. the curvature along one direction v of the system (grT in r)
dcond_dir <- function(grT, v, Tn, lambda = NA_real_, R = 0, K = 4L,
                      fac = 8, Lmax = 10, Lmin = 1e-9) {
  # a gradient far from the optimum can be very slow (a series or an
  # inner solve that grows with the parameter): each call is cut at
  # dcond_clock$call_cap seconds and none starts after the fit's deadline
  timed <- function(r) {
    if (proc.time()[["elapsed"]] > dcond_clock$deadline) return(NA_real_)
    setTimeLimit(elapsed = dcond_clock$call_cap, transient = TRUE)
    on.exit(setTimeLimit(elapsed = Inf), add = TRUE)
    tryCatch(grT(r), error = function(e) NA_real_)
  }
  cs <- function(s) {
    a <- timed(s * v)
    b <- timed(-s * v)
    out <- sum(v * (a - b)) / (2 * s)
    if (length(out) == 1L && is.finite(out)) out else NA_real_
  }
  jit <- function(s, n) {
    vapply(seq_len(n), function(j) cs(s * (1 + 0.03 * j)), 0)
  }
  out <- list(c = NA_real_, u = NA_real_, sd = NA_real_, s = NA_real_,
              path = "none", verdict = "unmeasured")
  # the quick path: two scales that agree, jitters that agree, a small
  # rise, and an eigenvalue within 5 percent
  q1 <- jit(1e-3, 4L)
  if (all(is.finite(q1))) {
    m1 <- mean(q1)
    s1 <- stats::sd(q1)
    if (abs(m1) > 50 * (s1 + R) && 0.5 * abs(m1) * 1e-6 <= 1e-2 &&
          is.finite(lambda) && abs(lambda - m1) <= 0.05 * abs(m1)) {
      q2 <- jit(5e-4, 4L)
      if (all(is.finite(q2)) && abs(mean(q2) - m1) <= 0.01 * abs(m1)) {
        out[c("c", "u", "sd", "s", "path", "verdict")] <-
          list(m1, 4 * s1 / 2 + (4 / 3) * abs(mean(q2) - m1), s1, 1e-3,
               "quick", "resolved")
        return(out)
      }
    }
  }
  # the full path: steps from a natural move of Lmax down by `fac`; at
  # each step K jitters, whose mean is the estimate there, with
  # uncertainty u = 4 sd / sqrt(K) plus the truncation read from the next
  # smaller step (for c(s) = c0 + b s^2 the difference of two steps is
  # b s^2 (1 - 1 / fac^2)). Which step is kept, and when the scan stops,
  # is said at the choice below; it also stops below a natural move of
  # Lmin.
  tw <- fac^2 / (fac^2 - 1)
  steps <- Lmax / max(Tn, 1e-300) / fac^(0:60)
  steps <- steps[steps * Tn >= Lmin]
  ms <- sds <- us <- rep(NA_real_, length(steps))
  found <- FALSE
  moved <- FALSE
  past <- 0L
  for (i in seq_along(steps)) {
    a <- jit(steps[i], K)
    # a step below the parameters' resolution moves nothing: every
    # difference is exactly 0 after a larger step moved something, which
    # says nothing about the curvature (all zero from the first step on
    # is a direction the objective does not depend on, and is kept)
    if (any(is.finite(a) & a != 0)) moved <- TRUE
    if (all(is.finite(a)) && (any(a != 0) || !moved)) {
      ms[i] <- mean(a)
      sds[i] <- stats::sd(a)
    }
    if (i >= 2L && is.finite(ms[i - 1L]) && is.finite(ms[i])) {
      us[i - 1L] <- 4 * sds[i - 1L] / sqrt(K) + tw * abs(ms[i - 1L] - ms[i])
      # once a step has resolved the curvature to 10 percent, three
      # steps in a row that do not resolve it to 100 percent are the
      # noise regime, and the scan stops
      if (us[i - 1L] <= 0.1 * abs(ms[i - 1L])) {
        found <- TRUE
        past <- 0L
      } else if (found && us[i - 1L] > abs(ms[i - 1L])) {
        past <- past + 1L
        if (past >= 3L) break
      }
    }
  }
  if (all(is.na(us))) return(out)
  # the SMALLEST step that resolves the curvature to 10 percent: the
  # curvature at the optimum is the limit of small steps, and a larger
  # step can agree with its neighbour on a plateau of the objective far
  # from the optimum. Where no step resolves it, the step with the
  # smallest uncertainty decides whether the direction is flat
  ok <- which(is.finite(us) & us <= 0.1 * abs(ms))
  i <- if (length(ok)) max(ok) else which.min(us)
  ca <- ms[i]
  u <- us[i]
  verdict <- if (abs(ca) <= u) "flat" else
    if (is.finite(lambda) && abs(lambda - ca) <= 0.25 * abs(ca)) "resolved" else
      "below"
  out[c("c", "u", "sd", "s", "path", "verdict")] <-
    list(ca, u, sds[i], steps[i], "full", verdict)
  out
}

# 1 to 3 for one system
dcond_system <- function(gr, p0, T, H = NULL) {
  nr <- ncol(T)
  grT <- function(r) drop(crossprod(T, gr(p0 + drop(T %*% r))))
  # a second measurement at steps 7 percent longer: an eigenvalue that
  # is right only by the luck of one draw of the noise does not repeat
  H2 <- NULL
  if (is.null(H)) {
    H <- dcond_fdH(grT, nr)$H
    H2 <- dcond_fdH(grT, nr, h = 1.07e-3, tau_step = 1.07^2 * 1e-4)$H
  }
  out <- list(kappa = NA_real_, kappa_capped = NA, kappa_dir = NA_real_,
              nneg = NA_integer_, nbelow = NA_integer_, nflat = NA_integer_,
              nunmeas = NA_integer_, nfull = NA_integer_, maxerr = NA_real_,
              dirs = NULL, finite = FALSE)
  if (!all(is.finite(H))) return(out)
  out$finite <- TRUE
  ev <- eigen(dcond_sym(H), symmetric = TRUE)
  lam <- ev$values
  R <- 10 * nr * dcond_eps * max(abs(lam))
  d <- lapply(seq_len(nr), function(k) {
    v <- ev$vectors[, k]
    dcond_dir(grT, v, sqrt(sum((T %*% v)^2)), lam[k], R)
  })
  cc <- vapply(d, `[[`, 0, "c")
  vd <- vapply(d, `[[`, "", "verdict")
  lam2 <- if (!is.null(H2) && all(is.finite(H2))) {
    eigen(dcond_sym(H2), symmetric = TRUE, only.values = TRUE)$values
  }
  rep_ok <- if (is.null(H2)) rep(NA, nr) else if (is.null(lam2)) {
    rep(FALSE, nr)
  } else abs(lam2 - lam) <= 0.25 * abs(lam)
  vd[vd == "resolved" & rep_ok %in% FALSE] <- "below"
  out$kappa_capped <- !(min(abs(lam)) > 100 * R)
  out$kappa <- if (out$kappa_capped) NA_real_ else
    max(abs(lam)) / min(abs(lam))
  nf <- vd %in% c("resolved", "below")
  out$kappa_dir <- if (any(nf)) max(abs(cc[nf])) / min(abs(cc[nf])) else NA
  out$nneg <- sum(nf & cc < 0)
  out$nbelow <- sum(vd == "below")
  out$nflat <- sum(vd == "flat")
  out$nunmeas <- sum(vd == "unmeasured")
  out$nfull <- sum(vapply(d, `[[`, "", "path") == "full")
  err <- abs(lam - cc) / abs(cc)
  out$maxerr <- if (any(nf)) max(err[nf]) else NA_real_
  out$dirs <- data.frame(k = seq_len(nr), lambda = lam, c = cc,
                         u = vapply(d, `[[`, 0, "u"),
                         sd = vapply(d, `[[`, 0, "sd"),
                         s = vapply(d, `[[`, 0, "s"),
                         path = vapply(d, `[[`, "", "path"),
                         verdict = vd, R = R, repeats = rep_ok)
  attr(out$dirs, "V") <- ev$vectors
  out
}

# the curvature along each natural axis at p (the Jacobi scales)
dcond_axes <- function(gr, p, np) {
  grT <- function(r) gr(p + r)
  vapply(seq_len(np), function(i) {
    v <- numeric(np)
    v[i] <- 1
    d <- dcond_dir(grT, v, 1)
    if (is.finite(d$c) && d$verdict != "flat" && d$c != 0) abs(d$c) else
      NA_real_
  }, 0)
}

dcond_same <- function(A, B) {
  isTRUE(all.equal(unname(A), unname(B), tolerance = 0))
}

dcond_cols <- c("kappa", "kappa_capped", "kappa_dir", "kappa_ref", "nneg",
                "nbelow", "nflat", "nunmeas", "nfull", "maxerr")

# dcond_measure(): one row per system, the per-direction detail as
# attribute "detail".
dcond_measure <- function(fit, id = "fit", budget_s = 240, max_np = 60L) {
  obj <- fit$obj
  p0 <- fit$opt$par
  np <- length(p0)
  cols <- dcond_cols
  base <- data.frame(id = id, np = np, system = NA_character_,
                     built = NA, finite = NA, stringsAsFactors = FALSE)
  for (k in cols) base[[k]] <- NA_real_
  base$same_as <- NA_character_
  base$note <- NA_character_
  if (np < 1L) {
    base$note <- "no outer parameters"
    return(base)
  }
  if (np > max_np) {
    base$note <- paste0("skipped: np ", np, " > ", max_np)
    return(base)
  }
  saved <- dcond_fn("obj_state_save")(obj)
  on.exit(dcond_fn("obj_state_restore")(obj, saved), add = TRUE)
  gr <- function(p) as.numeric(obj$gr(p))
  t0 <- proc.time()[["elapsed"]]
  g0 <- tryCatch(gr(p0), error = function(e) NULL)
  tg <- max(proc.time()[["elapsed"]] - t0, 0.01)
  if (is.null(g0) || !all(is.finite(g0))) {
    base$note <- "gradient not finite at the optimum"
    return(base)
  }
  # about 8 systems x (2 np + 8 np + 40 per full direction) gradients
  if (tg * np * 150 > budget_s) {
    base$note <- sprintf("skipped: one gradient %.2fs, np %d", tg, np)
    return(base)
  }
  # no gradient of the direction scans starts after 3 budgets; a
  # direction cut short is "unmeasured", and its system "incomplete"
  dcond_clock$deadline <- proc.time()[["elapsed"]] + 3 * budget_s
  on.exit(dcond_clock$deadline <- Inf, add = TRUE)
  Had <- if (!length(obj$env$random)) {
    tryCatch(obj$he(p0), error = function(e) NULL)
  }
  u <- rep_len(fit$par_units %||% 1, np)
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
    diag(1, np)
  } else diag(u, np)
  M_des <- tryCatch(dcond_fn("reparam_basis")(fit$frame, names(p0),
                                               est = fit$estimates),
                    error = function(e) NULL)
  T_des <- if (!is.null(M_des) && all(dim(M_des) == np)) {
    matrix(as.numeric(M_des), np, np)
  }
  ax <- dcond_axes(gr, p0, np)
  T_jo <- if (any(is.finite(ax))) {
    ax[!is.finite(ax)] <- 1
    diag(1 / sqrt(ax), np)
  }
  ps <- obj$par
  T_js <- T_ws <- NULL
  if (length(ps) == np && all(is.finite(ps))) {
    axs <- dcond_axes(gr, ps, np)
    if (any(is.finite(axs))) {
      axs[!is.finite(axs)] <- 1
      T_js <- diag(1 / sqrt(axs), np)
    }
    Hs <- dcond_fdH(function(r) gr(ps + r), np)$H
    if (all(is.finite(Hs))) {
      es <- eigen(Hs, symmetric = TRUE)
      a <- pmax(abs(es$values), max(abs(es$values)) * 1e-12)
      T_ws <- es$vectors %*% diag(1 / sqrt(a), np)
    }
  }
  systems <- list(natural = diag(1, np), units = diag(u, np),
                  optimizer = T_opt, design = T_des, jacobi_opt = T_jo,
                  jacobi_start = T_js, white_start = T_ws)
  rows <- list()
  detail <- list()
  done <- character(0)
  for (nm in names(systems)) {
    T <- systems[[nm]]
    r <- base
    r$system <- nm
    if (is.null(T)) {
      r$built <- FALSE
      r$note <- "not built for this fit"
      rows[[nm]] <- r
      next
    }
    r$built <- TRUE
    same <- Filter(function(k) dcond_same(systems[[k]], T), done)
    if (length(same)) {
      r[c("finite", cols)] <- rows[[same[1L]]][c("finite", cols)]
      r$same_as <- same[1L]
      rows[[nm]] <- r
      next
    }
    m <- tryCatch(dcond_system(gr, p0, T), error = function(e) e)
    if (inherits(m, "error")) {
      r$note <- paste("error:", conditionMessage(m))
    } else {
      r$finite <- m$finite
      for (k in setdiff(cols, "kappa_ref")) r[[k]] <- m[[k]]
      if (!is.null(Had) && all(is.finite(Had))) {
        lr <- eigen(dcond_sym(crossprod(T, Had %*% T)), symmetric = TRUE,
                    only.values = TRUE)$values
        Rr <- 10 * np * dcond_eps * max(abs(lr))
        r$kappa_ref <- if (min(abs(lr)) > 100 * Rr) {
          max(abs(lr)) / min(abs(lr))
        } else NA_real_
      }
      detail[[nm]] <- m$dirs
      if (!is.null(detail[[nm]])) attr(detail[[nm]], "T") <- T
    }
    rows[[nm]] <- r
    done <- c(done, nm)
  }
  r <- base
  r$system <- "package"
  h <- tryCatch(suppressWarnings(dcond_fn("fit_outer_hessian")(fit)),
                error = function(e) NULL)
  if (!is.null(h)) {
    r$built <- TRUE
    Hp <- h$Hq %||% h$H
    Tp <- if (!is.null(h$J)) h$J else if (!is.null(h$Hq)) diag(u, np) else
      diag(1, np)
    m <- tryCatch(dcond_system(gr, p0, Tp, H = Hp), error = function(e) e)
    if (!inherits(m, "error")) {
      r$finite <- m$finite
      for (k in setdiff(cols, "kappa_ref")) r[[k]] <- m[[k]]
      r$note <- paste0(if (isTRUE(h$exact)) "ad" else "fd",
                       if (!is.null(h$J)) ", centered U" else
                         if (!is.null(h$Hq)) ", units" else "")
      detail$package <- m$dirs
      if (!is.null(detail$package)) attr(detail$package, "T") <- Tp
    } else r$note <- paste("error:", conditionMessage(m))
  } else {
    r$built <- FALSE
    r$note <- "fit_outer_hessian() failed"
  }
  rows$package <- r
  out <- do.call(rbind, rows)
  out$t_grad <- tg
  attr(out, "detail") <- detail
  out
}

# Context of a fit for the calibration table (as version 1).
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
