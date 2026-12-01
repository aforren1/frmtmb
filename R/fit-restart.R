# Restarts and stop checks for fits that can end at a lower maximum with
# nothing in the fit to mark it: a prior in conflict with the data, and a
# nonlinear body on a ridge that runs to a limit.

#' How many of its scales a coefficient's estimate must lie from the
#' location of its prior before prior_conflict_escape() restarts there.
#'
#' A normal likelihood with a free scale and a normal prior on a
#' coefficient is bimodal only when the estimate lies far beyond the
#' prior's scale: one mode near the data's value with a small residual
#' scale, one near the prior's location with the residual scale inflated.
#'
#' @noRd
prior_conflict_z <- 4

#' Restart the optimizer with each fixed coefficient that is in conflict
#' with its prior at that prior's location, and keep the better optimum.
#'
#' `y ~ x` at y about 1e6 with `normal(0, 1000)` on the slope has two
#' posterior modes: the slope near the data's 5e4 with sigma near 1e3,
#' and the slope near 4400 with sigma near 4.6e4, 470 higher in the
#' penalized log-likelihood. The default start is the least-squares
#' solution, so the fit took the lower mode in silence, where the body
#' spelling `a + b * x`, whose start is the prior's location, took the
#' higher one (dev/nlstop-prior.R, seeds 6201 to 6203). The same holds for
#' a prior on the centered intercept: `normal(0, 1e4)` on it stopped
#' 3613.6 below the mode near 0 (review of lane nlstop, MAJOR 2). A
#' coefficient is in conflict when its estimate, or the centered
#' intercept a prior reads (`offset`), lies more than `prior_conflict_z`
#' scales of a normal, Student t or logistic prior from its location. The
#' restart begins at the tape's own start with those coefficients moved,
#' a centered intercept moved so that the centered value is the location.
#'
#' It runs only where the second mode can be: the likelihood has a free
#' dispersion or scale in the outer vector (free_dispersion()). A
#' logistic GLMM of 20000 rows with five slopes in conflict paid 2.1 times
#' its fit for a restart that never won, and refit() 2.5 times (review,
#' MAJOR 1). The caller runs it on a cold start only (frm()'s own call,
#' no warm template), so refits, influence(), frm_allfit(), anova()'s ML
#' refit and the autoscale pre-fit keep the mode they are handed.
#' Nonlinear coefficients already start at their prior's location
#' (prior_nl_starts()), and a caller's `start` is kept as given.
#'
#' Returns the optimum to keep, with `prior_escape` holding the two
#' objective values when the restart won by more than nl_probe_gain().
#'
#' @noRd
prior_conflict_escape <- function(obj, opt, frame, entries, control,
                                  bounds, par_units = NULL, tally = NULL) {
  if (!length(entries) || is.function(control$optimizer) ||
        !identical(control$optimizer %||% "nlminb", "nlminb") ||
        optctrl_stops_earlier(control$optCtrl) ||
        !is.finite(opt$objective)) {
    return(opt)
  }
  pn <- names(obj$par)
  bpos <- which(pn == "beta")
  if (!length(bpos) || !free_dispersion(frame) ||
        length(bpos) != length(frame[["par_template"]][["beta"]])) {
    return(opt)
  }
  nl_pos <- nl_beta_positions(frame)
  # the centered value a prior with an offset reads, at outer vector p
  off_at <- function(e, p) {
    o <- e$offset
    (e[["shift"]] %||% 0) +
      if (is.null(o)) 0 else sum(p[bpos[o$idx]] * o$w)
  }
  hits <- list()
  for (e in entries) {
    o <- e$offset
    if (!identical(e$comp, "beta") ||
          !identical(e$scale %||% "internal", "internal") ||
          !is.null(e$link) ||
          (!is.null(o) && (!identical(o$comp, "beta") ||
                             length(o$w) != length(o$idx)))) {
      next
    }
    d <- e$dist
    if (!(d$kind %||% "") %in% c("normal", "t", "logistic")) next
    m <- prior_dist_location(d)
    s <- d$scale
    if (is.na(m) || !is.numeric(s) || length(s) != 1L || !is.finite(s) ||
          s <= 0) {
      next
    }
    for (i in setdiff(e$idx, nl_pos)) {
      v <- opt$par[[bpos[i]]] + off_at(e, opt$par)
      if (isTRUE(abs(v - m) > prior_conflict_z * s)) {
        hits[[length(hits) + 1L]] <- list(j = bpos[i], loc = m, e = e)
      }
    }
  }
  if (!length(hits)) return(opt)
  q <- obj$par
  # plain coefficients first, then each centered value from the moved q
  plain <- vapply(hits, function(h) is.null(h$e$offset), NA)
  for (h in hits[plain]) q[h$j] <- h$loc
  for (h in hits[!plain]) q[h$j] <- h$loc - off_at(h$e, q)
  q <- pmin(pmax(q, bounds$lower), bounds$upper)
  saved <- obj_state_save(obj)
  o <- tryCatch(optimize_obj(obj, control, bounds, par_units, start_par = q,
                             tally = tally),
                error = keep_missing(NULL))
  if (is.null(o) || !is.finite(o$objective) ||
        !(opt$objective - o$objective > nl_probe_gain(opt$objective))) {
    obj_settle(obj, opt, opt, saved)
    return(opt)
  }
  obj_settle(obj, opt, o, saved)
  at <- vapply(hits, `[[`, 0L, "j")
  nms <- par_template_names(frame[["par_template"]][["beta"]], "beta")
  nms <- ifelse(plain, nms[match(at, bpos)], "the centered Intercept")
  o$prior_escape <- list(from = opt$objective, to = o$objective,
                         names = nms)
  o
}

#' Does a distributional parameter that is a dispersion or a scale have a
#' coefficient in the outer vector? A probability (zi, hu, zoi, coi, a
#' mixture weight theta<k>) is not one: it does not widen the likelihood
#' around a coefficient the prior pulls away from the data, and
#' zero_inflated_poisson() took the restart on its zi alone (short check
#' of the review of lane nlstop, S2). A parameter fixed by `dpar = value`
#' has none.
#'
#' @noRd
free_dispersion <- function(frame) {
  fixed <- frame[["betad_fixed_idx"]] %||% integer(0)
  prob <- c("zi", "hu", "zoi", "coi", "theta")
  for (lp in frame[["linpreds"]]) {
    if (identical(lp[["par"]], "betad") &&
          is.null(lp[["constant"]]) &&
          !sub("[0-9]+$", "", lp[["dpar"]] %||% "") %in% prob &&
          length(setdiff(lp[["idx"]], fixed))) {
      return(TRUE)
    }
  }
  FALSE
}

#' The message of a fit that prior_conflict_escape() moved to another
#' mode, on the user's own call.
#'
#' @noRd
prior_conflict_message <- function(opt) {
  pe <- opt$prior_escape
  if (is.null(pe)) return(invisible(NULL))
  ll <- nl_ll_pair(-pe$from, -pe$to)
  frm_message(
    "The fit from the default start reached penalized log-likelihood ",
    ll[1L], ", with ", paste(unique(pe$names), collapse = ", "),
    " more than ", prior_conflict_z, " prior scales from the prior's ",
    "location. A start at that location reached ", ll[2L], ", and frm() ",
    "returns that fit: the prior and the data disagree, and the posterior ",
    "has more than one mode. Give `start` to choose your own",
    class = "frmtmb_prior_multistart")
  invisible(NULL)
}

#' The factor by which nl_limit_message() scales the coefficients along
#' the log-likelihood's flattest direction in their log magnitudes.
#'
#' A ridge that runs to a limit of a body is nearly flat over any factor:
#' on the bernoulli Michaelis-Menten row of the review's fresh set (seed
#' 55, dev/nlstop-mm55.R) Vm and K scaled together by 0.5 to 1e4 moved the
#' log-likelihood by at most 1.7e-5. A coefficient that is merely small,
#' b2 near 0 in b1 * exp(b2 * x), is moved by this factor to a value the
#' data do read.
#'
#' @noRd
nl_limit_factor <- 1000

#' Warn when a nonlinear fit that nothing else has warned about is on a
#' ridge along which its coefficients are not determined.
#'
#' A body such as `Vm * xp / (K + xp)` approaches `(Vm / K) * xp` as Vm and
#' K grow together, so the likelihood has no maximum there, only a limit,
#' and the optimizer stops anywhere along the ridge with a small gradient
#' and finite standard errors. On the review's fresh rows (bernoulli, seed
#' 55) the fit returned Vm = 1.3e4 and K = 1.8e5 at code 0 with no warning,
#' 1.7e-5 below the linear model's log-likelihood. Such ridges are
#' straight in the log magnitudes of the coefficients, (1, 1) there and (1,
#' -1) for `b1 * (1 - exp(-b2 * x))`, so the check takes the Hessian of the
#' objective over the body's nonzero coefficients in those coordinates
#' (2 k gradients), and moves along its flattest direction by
#' `nl_limit_factor` in the coefficient that moves most, both ways, each
#' move read as it lands and after one Newton step across the stiff
#' directions (4 objective evaluations and 2 gradients). If every
#' coefficient the move carries is at least one conditional standard error
#' from 0, and a move that makes some coefficient larger lowers the
#' log-likelihood by no more than `grad_tol`, the data do not determine the
#' coefficients, and it says so. On mm 55 Vm and K times 1000 raised it by
#' 1.7e-5, and divided by 1000, where the body bends within the data,
#' lowered it by 1.8e-2 (dev/nlstop-limit.R).
#'
#' Returns the warning's text, or NULL.
#'
#' @noRd
nl_limit_message <- function(fit) {
  obj <- fit$obj
  frame <- fit$frame
  if (is.null(obj) || is.null(fit$opt) || !is.finite(fit$opt$objective) ||
        isTRUE(fit$quadrature) || !is.null(fit$importance) ||
        !is.null(fit$beta_whiten) || isTRUE(fit$control$profile)) {
    return(NULL)
  }
  pn <- names(obj$par)
  bpos <- which(pn == "beta")
  if (length(bpos) != length(frame[["par_template"]][["beta"]])) return(NULL)
  nl_pos <- nl_beta_positions(frame)
  p0 <- fit$opt$par
  j <- bpos[nl_pos]
  j <- j[is.finite(p0[j]) & p0[j] != 0]
  if (!length(j)) return(NULL)
  tol <- fit$control$grad_tol %||% 1e-3
  saved <- obj_state_save(obj)
  on.exit({
    obj_state_restore(obj, saved)
    try(obj$gr(p0), silent = TRUE)
  }, add = TRUE)
  g0 <- tryCatch(drop(obj$gr(p0))[j], error = keep_missing(NULL))
  if (is.null(g0) || !all(is.finite(g0))) return(NULL)
  H <- tryCatch({
    H <- matrix(NA_real_, length(j), length(j))
    for (i in seq_along(j)) {
      h <- 1e-4 * abs(p0[j[i]])
      up <- p0
      dn <- p0
      up[j[i]] <- up[j[i]] + h
      dn[j[i]] <- dn[j[i]] - h
      H[, i] <- (drop(obj$gr(up))[j] - drop(obj$gr(dn))[j]) / (2 * h)
    }
    H
  }, error = keep_missing(NULL))
  if (is.null(H) || !all(is.finite(H))) return(NULL)
  # the Hessian in u = log|theta|: d theta = theta du
  D <- p0[j]
  Hu <- (H + t(H)) / 2 * outer(D, D) + diag(D * g0, length(j))
  e <- eigen(Hu, symmetric = TRUE)
  v <- e$vectors[, length(j)]
  big <- abs(v) >= 0.1 * max(abs(v))
  # each coefficient the move carries must be one the objective reads
  # where it is, at least one conditional standard error from 0: a prior
  # that holds `a` near 0 in `a * xs`, xs about 1e-20 (test-nl-start.R),
  # lets a 1000-fold move change nothing, and that is the prior's answer,
  # not a ridge
  if (!all(abs(D[big]) * sqrt(abs(diag(H))[big]) >= 1)) return(NULL)
  val <- function(x) {
    tryCatch(as.numeric(se_quiet(obj$fn(x))), error = function(e) NA_real_)
  }
  # the objective after a move by t along w in the log magnitudes, or
  # after one Newton step across w from there, whichever is lower: the
  # flattest direction of a ridge that bends leaves it after a 1000-fold
  # move (on a * (exp(b * x) - 1) the move lost 0.0200 where the ridge
  # itself, (1000, 1/1000), gains 0.0033; review of lane nlstop, MINOR 1),
  # and a step on the curvature at the fit comes back to it
  f <- function(w, t) {
    q <- p0
    q[j] <- p0[j] * exp(t * w)
    f1 <- val(q)
    if (length(j) < 2L) return(f1)
    N <- qr.Q(qr(matrix(w)), complete = TRUE)[, -1L, drop = FALSE]
    A <- crossprod(N, Hu %*% N)
    if (!all(eigen(A, symmetric = TRUE, only.values = TRUE)$values > 0)) {
      return(f1)
    }
    gq <- tryCatch(drop(se_quiet(obj$gr(q)))[j], error = function(e) NULL)
    if (is.null(gq) || !all(is.finite(gq))) return(f1)
    q2 <- q
    q2[j] <- q[j] * exp(-drop(N %*% solve(A, crossprod(N, q[j] * gq))))
    f2 <- val(q2)
    if (!is.finite(f1) || (is.finite(f2) && f2 < f1)) f2 else f1
  }
  w <- v / max(abs(v))
  t <- log(nl_limit_factor)
  # a move whose quadratic model is far above grad_tol is no ridge
  if (!isTRUE(0.5 * sum(w * (Hu %*% w)) * t^2 <= 1e3 * tol)) return(NULL)
  side <- c(1, -1)
  gain <- fit$opt$objective - c(f(w, t), f(w, -t))
  # a side counts where the log-likelihood does not fall by more than
  # grad_tol and some coefficient grows: moving a coefficient near 0
  # toward 0 changes nothing either, and is no ridge
  grows <- vapply(side, function(s) any(s * w[big] > 0), NA)
  ok <- is.finite(gain) & gain >= -tol & grows
  if (!any(ok)) return(NULL)
  k <- which(ok)[which.max(gain[ok])]
  best <- list(gain = gain[k], fac = exp(side[k] * t * w[big]))
  rises <- best$gain > tol
  nm <- par_template_names(frame[["par_template"]][["beta"]],
                           "beta")[match(j, bpos)]
  say <- paste0(nm[big], " x ", signif(best$fac, 2), collapse = ", ")
  paste0("The data do not determine the coefficients ",
         paste(nm[big], collapse = ", "), " of the nonlinear body: ",
         "moved together (", say, ") they ",
         if (rises) {
           paste0("raise the log-likelihood by ", signif(best$gain, 2),
                  ", so the fit is not at a maximum")
         } else {
           paste0("change the log-likelihood by ", signif(abs(best$gain), 2),
                  ", within grad_tol (", format(tol), ")")
         },
         ". The fit is on a ridge that can run to a limit of the body, ",
         "where it reduces to a simpler form (Vm * x / (K + x), as Vm and ",
         "K grow together, reaches (Vm / K) * x). The estimates are one ",
         "point on it, and their standard errors describe no maximum. Fit ",
         "the limit's form, or put a prior on one of the coefficients")
}

#' The denominators of a body: the second operand of each `/`, the base of
#' a positive literal power that is that operand, and the base of each `^`
#' with a negative literal power.
#'
#' `a / (x + b)^2` and `a * (x + b)^-2` are one model; the first was not
#' read, since `(x + b)^2` is not affine in b, and stopped 710 to 862 below
#' the maximum the second reached (review of lane nlband, finding 10).
#'
#' @noRd
nl_denoms <- function(e) {
  if (!is.call(e)) return(list())
  out <- unlist(lapply(as.list(e)[-1L], nl_denoms), recursive = FALSE)
  if (length(e) != 3L) return(out)
  f <- e[[1L]]
  num <- function(p, pos) {
    if (is.call(p) && identical(p[[1L]], as.name("-")) && length(p) == 2L) {
      return(num(p[[2L]], !pos))
    }
    is.numeric(p) && length(p) == 1L && if (pos) p > 0 else p < 0
  }
  if (identical(f, as.name("/"))) {
    d <- e[[3L]]
    while (is.call(d) && identical(d[[1L]], as.name("("))) d <- d[[2L]]
    out <- c(out, list(e[[3L]]))
    if (is.call(d) && identical(d[[1L]], as.name("^")) && length(d) == 3L &&
          num(d[[3L]], TRUE)) {
      out <- c(out, list(d[[2L]]))
    }
  }
  if (identical(f, as.name("^")) && num(e[[3L]], FALSE)) {
    out <- c(out, list(e[[2L]]))
  }
  out
}

#' Where a body has poles in one coefficient, the rest held at `tpl`.
#'
#' A denominator affine in the coefficient `c` is 0 on row i at one value,
#' its wall `c_i`: `Vm * xp / (K + xp)` has a pole at `K = -xp_i` for each
#' row. The likelihood cannot be continued across a wall, so the walls cut
#' the line of `c` into pieces, and an optimizer stays in the piece it
#' starts in. Returns, for each such denominator with two or more distinct
#' walls, the walls' range `lo`, `hi`, the distance `dist` from `c` to the
#' nearest wall, the nearest wall `below` and `above` `c` (NA where there
#' is none), each row's wall
#' (`wall_row`, NA where the row does not read `c`), the median gap
#' between adjacent walls, the gaps that nl_pole_holes() reads as holes in
#' the data, and, given the response
#' `y` of the body's rows, the gaps that nl_pole_jumps() reads; `NULL`
#' where no denominator reads `c` affinely. A denominator that is not
#' affine in `c` is not read. The two such that the bodies of the fresh
#' rows have, `EC50^h + x^h` with `x >= 0` and `1 + exp(b * x)`, are
#' positive for every real coefficient at which the body is defined, so
#' they have no wall to read.
#'
#' @noRd
nl_pole_walls <- function(frame, lp, tpl, par, at, dens, y = NULL) {
  c0 <- tpl[[par]][at]
  if (!is.finite(c0)) return(NULL)
  h <- 1e-3 * max(1, abs(c0))
  at_c <- function(v) {
    t <- tpl
    t[[par]][at] <- v
    tryCatch(suppressWarnings(nl_body_at(frame, lp, t, exprs = dens)),
             error = function(e) NULL)
  }
  d0 <- at_c(c0)
  dp <- at_c(c0 + h)
  dm <- at_c(c0 - h)
  if (is.null(d0) || is.null(dp) || is.null(dm)) return(NULL)
  out <- list()
  for (k in seq_along(dens)) {
    a <- d0[[k]]
    b <- dp[[k]]
    m <- dm[[k]]
    if (!length(a) || length(b) != length(a) || length(m) != length(a) ||
          !all(is.finite(c(a, b, m)))) {
      next
    }
    s <- (b - m) / (2 * h)
    sc <- max(abs(b - m))
    # the second difference of an affine denominator is its rounding,
    # about |value| eps on each row: on a two-fold dilution to x 5.4e5 that
    # was above 1e-8 of the step, and whether the walls were read was
    # rounding's choice (review of lane nlband, finding 11)
    tol <- 1e-8 * sc + 16 * .Machine$double.eps * pmax(abs(a), abs(b), abs(m))
    if (!(sc > 0) || any(abs(b - 2 * a + m) > tol)) next
    reads <- abs(s) > 1e-12 * max(abs(s))
    wr <- c0 - a[reads] / s[reads]
    w <- sort(unique(wr))
    if (length(w) < 2L) next
    gaps <- diff(w)
    gaps <- gaps[gaps > 1e-9 * (w[length(w)] - w[1L])]
    if (!length(gaps)) next
    yr <- if (length(y) == length(a)) y[reads]
    below <- if (any(w < c0)) max(w[w < c0]) else NA_real_
    above <- if (any(w > c0)) min(w[w > c0]) else NA_real_
    wall_row <- rep(NA_real_, length(a))
    wall_row[reads] <- wr
    out[[length(out) + 1L]] <- list(lo = w[1L], hi = w[length(w)],
                                    wall_row = wall_row,
                                    dist = min(abs(c0 - w)),
                                    below = below, above = above,
                                    gap = stats::median(gaps),
                                    mixed = any(a[reads] > 0) &&
                                      any(a[reads] < 0),
                                    holes = nl_pole_holes(w),
                                    jumps = if (!is.null(yr)) {
                                      nl_pole_jumps(wr, yr)
                                    })
  }
  if (length(out)) out
}

#' The sizes of nl_pole_holes()'s rule: the half width of the window of
#' gaps that sets a gap's local scale, the walls a hole needs on each
#' side, the odds against a hole on rows of a smooth density, and the
#' most holes one band starts in.
#'
#' Measured by dev/nlband-holes2.R on 400 draws of each design of 20 to
#' 1000 rows (100 and 20 draws at 1e4 and 1e5): with no hole in the data,
#' a start ran on at most 3.2 percent of uniform, normal, lognormal,
#' exponential and t3 draws up to 1000 rows (lognormal at 1000), and on at
#' most 10 percent at 1e4 and 1e5 rows (exponential at 1e5, 2 of 20);
#' never more than 2 starts on one draw. A hole of half width 0.3 in 400
#' uniform rows on (0, 4), the band data of the review of lane nlstop2
#' (F4), was found on 400 of 400 draws, one of half width 0.1 on 398. A
#' window of 21 gaps with 5 walls a side started on up to 75 percent of
#' the draws without a hole: the median of few gaps is noisy, and the gaps
#' of a tail grow.
#'
#' @noRd
nl_hole_window <- 20L
nl_hole_side <- 10L
nl_hole_odds <- 1000
nl_hole_max <- 2L

#' The gaps between adjacent walls `w` (sorted) that are holes in the
#' data: wider than the rows around them make likely, with rows on both
#' sides.
#'
#' A pole the optimizer cannot reach can sit in a gap of the data: `a /
#' (x + b)` on y = 1 / (x - 2) + noise, with no rows within 0.3 of 2,
#' stopped at b 0.39 with every denominator positive, 592 below the
#' maximum at b -2.00 (review of lane nlstop2, F4). Each of the n - 1 gaps
#' between rows' walls is a piece of the line with a maximum of its own,
#' so a start in each is out of reach on dense data. The maximum can be in
#' a narrow gap: y = 1 / (x - 2) + noise on 400 rows of U(0, 4), with no
#' hole, has its pole between two adjacent rows, and the fit stops 1575 to
#' 2100 short in silence on 0.83.0 and 0.84.0 (review of lane nlband, item
#' 3). This rule does not reach that, nl_pole_jumps() does; this one
#' starts only where a gap is wide enough to be a hole in the data. A gap
#' is a hole when it is wider than log2(nl_hole_odds * m) times the running
#' median of the 2 * nl_hole_window + 1 gaps around it, m gaps in all:
#' on rows of a smooth density a gap is wider than t local means with
#' probability exp(-t), so m gaps hold one wider than log(1000 m) means,
#' log2(1000 m) medians, with odds of about 1 in 1000 if the local median
#' were exact (it is a median of 41 gaps, so the rate measured at
#' nl_hole_window is higher). A hole needs `nl_hole_side` walls or more on
#' each side. Returns a matrix with columns `lo` and `hi`, the widest
#' `nl_hole_max` holes first by that ratio, or `NULL`.
#'
#' @noRd
nl_pole_holes <- function(w) {
  w <- w[c(TRUE, diff(w) > 1e-9 * (w[length(w)] - w[1L]))]
  d <- diff(w)
  m <- length(d)
  if (m <= 2L * nl_hole_side) return(NULL)
  win <- 2L * nl_hole_window + 1L
  loc <- if (m <= win) {
    rep(stats::median(d), m)
  } else {
    stats::runmed(d, win, endrule = "constant")
  }
  q <- d / loc
  i <- seq_len(m)
  hit <- which(i > nl_hole_side & i <= m - nl_hole_side &
                 q > log2(nl_hole_odds * m))
  if (!length(hit)) return(NULL)
  hit <- hit[order(-q[hit], hit)][seq_len(min(length(hit), nl_hole_max))]
  cbind(lo = w[hit], hi = w[hit + 1L])
}

#' The gaps between adjacent walls across which the response jumps much
#' further than the jumps around it make likely.
#'
#' A pole between two adjacent rows of dense data sends the body to its
#' extremes on both sides, and no gap of the walls is wide there: `a / (x +
#' b)` on y = 1 / (x - 2) + N(0, 0.2), 400 rows of U(0, 4), stopped at b
#' 0.06, 5.20 and 0.88, code 0 and no condition, 2005, 2100 and 1575 below
#' the maximum at b -2.0000 (review of lane nlband, item 3). Every gap of
#' the walls holds a maximum of its own, and the one with the pole stands
#' alone: on those rows the profile log-likelihood of the gaps beside it is
#' that of the fit clear of the poles (dev/nlpole-envelope.R), so neither
#' a coarse scan of the gaps nor a search along them finds it, and a start
#' in each of n - 1 gaps costs n - 1 runs. The response of the rows beside
#' the pole does show it. `wr` are the rows' walls and `yr` their
#' responses; rows with one wall (within 1e-9 of the range) are one group,
#' with their mean response. The jump between adjacent groups is read
#' against the running median of the 2 * nl_hole_window + 1 jumps around
#' it, and a gap is returned where it is more than log2(nl_hole_odds * m)
#' times that, m jumps in all, as nl_pole_holes() reads a gap of the
#' walls: on the review's dense rows the pole's jump is about 400 of
#' them. Returns a matrix with columns `lo` and `hi`, the `nl_hole_max`
#' largest by that ratio first, or `NULL`.
#'
#' Measured by dev/nlpole-jump.R, 200 draws of each design with a pole
#' and 400 without (50 at 1e4 rows): the pole's gap was among those
#' returned on 200 of 200 dense draws of 100 to 4000 rows, and on 184 of
#' 200 at 50 rows with noise sd 1; with no pole, a gap was returned on no
#' draw of a smooth body with normal noise (20 to 1e4 rows), on up to 20
#' percent of draws with t3 noise up to 1000 rows, on most draws with
#' Cauchy noise, and on up to 84 percent of the draws of a steep
#' exponential body at 20 to 50 rows. A returned gap costs runs, not the
#' fit: a run is kept only where its likelihood is higher.
#'
#' @noRd
nl_pole_jumps <- function(wr, yr) {
  if (!length(wr) || length(yr) != length(wr) || !all(is.finite(yr))) {
    return(NULL)
  }
  o <- order(wr)
  w <- wr[o]
  g <- cumsum(c(TRUE, diff(w) > 1e-9 * (w[length(w)] - w[1L])))
  yb <- as.numeric(rowsum(yr[o], g, reorder = FALSE)) / tabulate(g)
  wb <- w[!duplicated(g)]
  d <- abs(diff(yb))
  m <- length(d)
  if (!m) return(NULL)
  win <- 2L * nl_hole_window + 1L
  loc <- if (m <= win) {
    rep(stats::median(d), m)
  } else {
    stats::runmed(d, win, endrule = "constant")
  }
  # a local median of 0 (most responses equal) reads no jump
  q <- ifelse(loc > 0, d / loc, 0)
  hit <- which(q > log2(nl_hole_odds * m))
  if (!length(hit)) return(NULL)
  hit <- hit[order(-q[hit], hit)][seq_len(min(length(hit), nl_hole_max))]
  cbind(lo = wb[hit], hi = wb[hit + 1L])
}

#' The response a body's rows predict the location of, for
#' nl_pole_jumps(): the response of a body of `mu`, as a proportion of its
#' trials where it has them. `NULL` for a body of another parameter, or a
#' response that is not one number per row.
#'
#' @noRd
nl_pole_response <- function(frame, lp) {
  if (!identical(lp[["dpar"]], "mu")) return(NULL)
  y <- frame[["y"]][[lp[["resp"]]]]
  if (!is.numeric(y) || !is.null(dim(y))) return(NULL)
  tr <- frame[["aterm_values"]][[lp[["resp"]]]][["trials"]]
  if (length(tr) == length(y)) y <- y / tr
  y
}

#' The fractions of the way from a gap fit's coefficient to the nearest
#' wall on each side at which nl_wall_rises() reads the objective.
#'
#' @noRd
nl_wall_steps <- c(0.5, 0.9, 0.99, 0.999, 0.9999, 1 - 1e-6)

#' Is `par` not a maximum against a wall of coefficient `j`: does the
#' objective, read at points between `par[j]` and each of `walls` with the
#' rest of `par` held, fall by more than nl_probe_gain() at one of them,
#' or rise toward one wall and at no point toward the other by more than
#' its rounding (1e-10 of its value)?
#'
#' A run from a gap that ends there has not reached a maximum of the gap:
#' it is on the way to a supremum on the wall, where the row's body is
#' infinite and its density, for a family whose density is bounded, at its
#' limit. A lower point is the proof. An end that does not rise toward a
#' wall at any point, and rises toward the other, sits on it to within
#' rounding: on bernoulli data with the pole on a row a run ended 5.5e-14
#' from the row's wall, with that row's probability 1 at every point
#' between (dev/nlpole-wallsup.R, seed 3). An end level toward both walls
#' is not on either: on data the gap separates the run goes on toward a
#' at infinity, every row's probability at its outcome (review of lane
#' nlpole, fix round 1). A maximum near a wall is kept: a pole 0.003
#' below the first row above a hole, nearer that row's wall than the
#' walls' median gap (0.0060 to 0.0069), is the maximum, 1510 to 1611
#' above the fit, and the rule
#' before this one refused it (review of lane nlband, item 4); a pole
#' between two adjacent rows is always nearer a wall than that.
#'
#' A lower point proves only that `par` is not the gap's maximum, not that
#' the gap has none; a run that stopped short of an interior maximum would
#' be refused with it. No run of the lane's designs or the review's has
#' ended that way (filed in the round of 2026-11-22).
#'
#' @noRd
nl_wall_rises <- function(obj, par, j, walls) {
  saved <- obj_state_save(obj)
  on.exit({
    try(se_quiet(obj$fn(par)), silent = TRUE)
    obj_state_restore(obj, saved)
  }, add = TRUE)
  val <- function(x) {
    tryCatch(as.numeric(se_quiet(obj$fn(x))), error = function(e) NA_real_)
  }
  f0 <- val(par)
  if (!is.finite(f0)) return(TRUE)
  tol <- nl_probe_gain(f0)
  # a rise must clear the objective's rounding: 5e-14 from the wall, the
  # first point read 2.8e-14 above the end on 3 of 24 roundings of that
  # design (dev/nlpole-wallk.R)
  up_tol <- 1e-10 * max(1, abs(f0))
  ws <- walls[is.finite(walls)]
  up <- logical(length(ws))
  for (i in seq_along(ws)) {
    for (t in nl_wall_steps) {
      q <- par
      q[j] <- par[j] + t * (ws[i] - par[j])
      v <- val(q)
      if (is.finite(v) && v < f0 - tol) return(TRUE)
      # an infinite objective near the wall rises too
      if (!is.na(v) && v > f0 + up_tol) up[i] <- TRUE
    }
  }
  # level toward one wall and rising toward the other: the end sits on the
  # first. Level toward both is a likelihood at its bound away from every
  # wall, as on data the gap separates, where `a` runs off and no wall is
  # near; nl_hole_se() refuses that run
  any(up) && !all(up)
}

#' Does a band of walls hold the fit: does the denominator take both signs
#' over the rows, so that a pole lies between rows of the data, or is the
#' fit nearer a wall than the walls' median gap?
#'
#' On the fresh rows the fits held by a band (binomial seeds 11, 33 and 44)
#' sit 0.32 to 0.53 median gaps from a wall, and the fits clear of it 68 to
#' 669 (gaussian, poisson, gamma, cumulative; dev/nlstop2-polegeo.R). A fit
#' between rows' poles can sit further from a wall than one gap: the
#' pieces between the walls of K + xp on those rows are up to 10.4 median
#' gaps wide (dev/nlstop2-gaps.R). Whether `c` is between the first and
#' last wall does not decide it: the walls of `1 + b * x` with x of both
#' signs lie on both sides of every b, the fit sits in the wide piece
#' between the two groups, 7.5 to 20 gaps from a wall, and its denominator
#' is positive on every row.
#'
#' @noRd
nl_pole_pressed <- function(wl) {
  isTRUE(wl$mixed) || wl$dist < wl$gap
}

#' Optimize a nonlinear fit again from beyond the poles of its bodies.
#'
#' On the review's fresh rows (binomial `Vm * xp / (K + xp)`, xp in 0.1
#' to 5) the default fit of seed 11 stopped at code 0 with no warning at K
#' -0.1825, between the walls at -0.18 and -0.183 of rows inside the data,
#' 4.32 below the maximum at K -6.0152; seed 44 stopped at K -0.1103, 0.004
#' beside the wall of the smallest xp, 0.92 below the maximum at K
#' -6.4531 (dev/reviews/nlstop-review-pole.R). No restart the fit makes
#' crosses a wall: the sign probe starts K at -1, inside the band of walls
#' from -5 to -0.1. Where a band of walls of some coefficient holds the fit
#' (nl_pole_walls(), nl_pole_pressed()), the optimizer runs
#' from each side of the band the fit is not beyond, half the band's width
#' past its last wall, the rest of the model at the fit. A fit that is
#' clear of every band, on data with no hole, pays only the evaluations of
#' its denominators.
#'
#' A run is kept if it ends clear of the band it started beside and higher
#' than the fit by more than nl_probe_gain(); then frm() fits again from
#' its point by `run()`, as the sign probe does, and that fit must end
#' clear of the band too. A run that ends against a wall is not kept:
#' bernoulli seed 55 rises toward the wall of its largest xp, where the
#' likelihood has a supremum and no maximum.
#'
#' Whether or not a band holds the fit, the optimizer also runs from the
#' middle of each hole in the data that the fit is not in
#' (nl_pole_holes()), and of each gap across which the response jumps
#' (nl_pole_jumps(), for a body of the response's location): a fit clear
#' of every wall cannot reach a maximum with a pole between rows. It runs
#' twice, the rest of the model at the fit and at the default start
#' (nl_cold_par(); once where the two are the same). Such a run, and its
#' refit, is refused where the objective still falls toward the nearest
#' wall on either side (nl_wall_rises()), a supremum on the wall and not
#' a maximum. The refit must have a standard error of the gap's
#' coefficient below the span of the walls (nl_hole_se()), which refuses
#' a run that rises without end. Every run that beats the fit is a
#' candidate, the highest first; a candidate whose refit is refused passes
#' to the next.
#'
#' Not run under `frmtmb_control(nl_starts = FALSE)`, which turns off this
#' restart and the sign probe.
#'
#' Returns `NULL`, or a list as nl_sign_probe() returns it, with `where`
#' the start that won: its `kind` ("past" the band or in a "hole"), the
#' coefficient's `name`, and for a hole its walls `lo` and `hi`; and
#' `refused`, the first hole refit that the standard error refused, for
#' nl_pole_refused_message(). Where every candidate is refused and one by
#' its standard error, `fit` is `NULL` and `refused` is set. `wall` is the
#' highest gap run or refit that beat the fit and ended against a row's
#' pole (nl_wall_rises()), for nl_pole_wall_warning(); where nothing else
#' is set, `fit` is `NULL` and `wall` is.
#'
#' @noRd
nl_pole_escape <- function(run, frame, fit) {
  obj <- fit$obj
  ctl <- fit$control
  if (isFALSE(ctl$nl_starts) ||
        is.null(obj) || is.null(fit$opt) || !is.finite(fit$opt$objective) ||
        isTRUE(fit$quadrature) || !is.null(fit$importance) ||
        !is.null(fit$beta_whiten) || isTRUE(ctl$profile) ||
        is.function(ctl$optimizer) ||
        !identical(ctl$optimizer %||% "nlminb", "nlminb") ||
        optctrl_stops_earlier(ctl$optCtrl)) {
    return(NULL)
  }
  pn <- names(obj$par)
  est <- fit$estimates
  starts <- list()
  checks <- list()
  cold <- NULL
  for (lp in frame[["linpreds"]]) {
    if (is.null(lp[["nl_body"]])) next
    dens <- nl_denoms(lp[["nl_body"]])
    if (!length(dens)) next
    bc <- nl_body_coefs(frame, lp)
    y <- nl_pole_response(frame, lp)
    for (par in names(bc$coefs)) {
      pos <- which(pn == par)
      if (length(pos) != length(frame[["par_template"]][[par]])) return(NULL)
      for (at in bc$coefs[[par]]) {
        wls <- nl_pole_walls(frame, lp, est, par, at, dens, y)
        c0 <- est[[par]][at]
        for (wl in wls) {
          ck <- list(lp = lp, par = par, at = at, dens = dens, kind = "past")
          if (nl_pole_pressed(wl)) {
            half <- (wl$hi - wl$lo) / 2
            to <- c(if (c0 >= wl$lo) wl$lo - half,
                    if (c0 <= wl$hi) wl$hi + half)
            for (v in to) {
              starts[[length(starts) + 1L]] <- list(j = pos[at], v = v)
              checks[[length(checks) + 1L]] <- ck
            }
          }
          hs <- rbind(wl$holes, wl$jumps)
          if (NROW(hs)) hs <- hs[!duplicated(hs), , drop = FALSE]
          # the rest of the model at the fit, and at the default start:
          # from a fit on a ridge to a limit of the body (Vm 3e8 in Vm * x
          # / (K + x)) the run from the hole ended at log-likelihood
          # -5.5e9, where a start at Vm 0 to 100 reached the hole's
          # maximum (dev/nlband-dbg2.R), and from a student fit with log
          # nu at its limit, 19.7, the kept fit was 16 to 44 below the
          # hole's maximum (review of lane nlband, item 2)
          if (NROW(hs) && is.null(cold)) cold <- nl_cold_par(frame, pn)
          from <- list(NULL)
          q <- cold
          if (length(q)) q[pos[at]] <- fit$opt$par[pos[at]]
          if (length(q) && !identical(unname(q), unname(fit$opt$par))) {
            from <- c(from, list(q))
          }
          for (h in seq_len(NROW(hs))) {
            lo <- unname(hs[h, "lo"])
            hi <- unname(hs[h, "hi"])
            if (c0 > lo && c0 < hi) next
            ck$kind <- "hole"
            ck$j <- pos[at]
            ck$lo <- lo
            ck$hi <- hi
            ck$span <- wl$hi - wl$lo
            for (q in from) {
              starts[[length(starts) + 1L]] <- list(j = pos[at],
                                                    v = (lo + hi) / 2,
                                                    from = q)
              checks[[length(checks) + 1L]] <- ck
            }
          }
        }
      }
    }
  }
  if (!length(starts)) return(NULL)
  pu <- fit$par_units
  bounds <- fit_outer_box(fit)
  saved <- obj_state_save(obj)
  ob_fit <- obj$env$.frmtmb_opt_basis
  # a basis from nl_basis_descent() holds at the first fit's stop only
  if (isTRUE(ob_fit$nl)) {
    obj$env$.frmtmb_opt_basis <- opt_basis(frame, obj, ctl$optimizer)
  }
  tpl_at <- function(par_vec) {
    st <- list()
    for (cp in unique(pn)) {
      v <- est[[cp]]
      pos <- seq_along(v)
      if (cp == "betad" && length(frame[["betad_fixed_idx"]])) {
        pos <- setdiff(pos, frame[["betad_fixed_idx"]])
      }
      v[pos] <- unname(par_vec[pn == cp])
      st[[cp]] <- unname(v)
    }
    st
  }
  # an end against a wall of the band it started beside; from a gap, the
  # denominator takes both signs by design, and the end can be nearer a
  # row's wall than the median gap, as a pole between adjacent rows always
  # is, so an end there counts only where the objective still falls
  # toward the wall
  pressed_at <- function(ck, end, ob, par) {
    wl <- nl_pole_walls(frame, ck$lp, end, ck$par, ck$at, ck$dens)
    if (!identical(ck$kind, "hole")) {
      return(any(vapply(wl, nl_pole_pressed, NA)))
    }
    for (x in wl) {
      r <- nl_wall_rises(ob, par, ck$j, c(x$below, x$above))
      if (isTRUE(r)) return(r)
    }
    FALSE
  }
  name_of <- function(ck) {
    par_template_names(frame[["par_template"]][[ck$par]], ck$par)[ck$at]
  }
  ll0 <- as.numeric(logLik_penalized(fit))
  # the highest gap run or refit that ends against a row's pole: the gap
  # has a supremum there and no maximum, which nl_pole_wall_warning() says
  # where it is above the fit returned
  wall <- NULL
  on_wall <- function(w, ck, ll1, at) {
    if (!identical(ck$kind, "hole") || (!is.null(w) && ll1 <= w$ll1)) {
      return(w)
    }
    list(why = "wall", ll0 = ll0, ll1 = ll1, at = at, name = name_of(ck),
         lo = ck$lo, hi = ck$hi)
  }
  # every run that beats the fit, best first: a refit that is refused
  # passes the turn to the next (short check of lane nlband, item 2)
  runs <- list()
  for (i in seq_along(starts)) {
    p <- starts[[i]]$from %||% fit$opt$par
    p[starts[[i]]$j] <- starts[[i]]$v
    p <- pmin(pmax(p, bounds$lower), bounds$upper)
    o <- tryCatch(suppressWarnings(optimize_obj(obj, ctl, bounds, pu,
                                                start_par = p)),
                  error = function(e) NULL)
    # the run's code is not read: the refit below reports its own, and a
    # run along a ridge to a limit of the body ends at code 7 or 8 where
    # the refit from its point ends at 0 (bernoulli seed 55 from K = -2.5)
    if (is.null(o) || !is.finite(o$objective) ||
          !(fit$opt$objective - o$objective >
              nl_probe_gain(fit$opt$objective))) {
      next
    }
    if (isTRUE(pressed_at(checks[[i]], tpl_at(o$par), obj, o$par))) {
      wall <- on_wall(wall, checks[[i]], -o$objective,
                      o$par[[checks[[i]]$j %||% 1L]])
      next
    }
    runs[[length(runs) + 1L]] <- list(o = o, ck = checks[[i]])
  }
  obj$env$.frmtmb_opt_basis <- ob_fit
  obj_settle(obj, fit$opt, fit$opt, saved)
  if (!length(runs)) {
    return(if (!is.null(wall)) list(fit = NULL, wall = wall))
  }
  runs <- runs[order(vapply(runs, function(x) x$o$objective, 0))]
  refused <- NULL
  for (x in runs) {
    ck <- x$ck
    r <- nl_refit_held(run, tpl_at(x$o$par))
    if (is.null(r$fit)) next
    if (isTRUE(pressed_at(ck, r$fit$estimates, r$fit$obj, r$fit$opt$par))) {
      ll1 <- suppressWarnings(as.numeric(logLik_penalized(r$fit)))
      if (is.finite(ll1) && ll1 - ll0 > nl_probe_gain(ll0)) {
        wall <- on_wall(wall, ck, ll1, r$fit$opt$par[[ck$j %||% 1L]])
      }
      next
    }
    ll1 <- suppressWarnings(as.numeric(logLik_penalized(r$fit)))
    if (!is.finite(ll1) || !(ll1 - ll0 > nl_probe_gain(ll0))) next
    if (identical(ck$kind, "hole")) {
      s <- nl_hole_se(r$fit, ck)
      if (!isTRUE(s < ck$span)) {
        if (is.null(refused)) {
          refused <- list(ll0 = ll0, ll1 = ll1, se = s, span = ck$span,
                          name = name_of(ck), lo = ck$lo, hi = ck$hi)
        }
        next
      }
    }
    # whether the gain over the fit it beat rests on one or two rows (the
    # user's decision of 2026-11-24: keep such a maximum, and say so)
    carried <- if (identical(ck$kind, "hole")) {
      tryCatch(nl_pole_carried(fit, r$fit, ck$lp[["resp"]], ck, frame),
               error = function(e) NULL)
    }
    return(list(fit = r$fit, held = r$held, ll0 = ll0, ll1 = ll1,
                where = list(kind = ck$kind, name = name_of(ck),
                             lo = ck$lo, hi = ck$hi),
                refused = refused, wall = wall, carried = carried))
  }
  if (is.null(refused) && is.null(wall)) return(NULL)
  list(fit = NULL, refused = refused, wall = wall)
}

#' The outer parameter vector, named as `pn`, at the cold start
#' make_start() builds with no `start` and no prior: the start a default
#' fit takes, with each intercept at the family's initializer. `NULL`
#' where it cannot be built or does not match `pn`.
#'
#' @noRd
nl_cold_par <- function(frame, pn) {
  st <- tryCatch(
    suppressWarnings(suppressMessages(make_start(frame, NULL))),
    error = function(e) NULL)
  if (is.null(st)) return(NULL)
  q <- rep(NA_real_, length(pn))
  for (cp in unique(pn)) {
    v <- st[[cp]]
    pos <- seq_along(v)
    if (cp == "betad" && length(frame[["betad_fixed_idx"]])) {
      pos <- setdiff(pos, frame[["betad_fixed_idx"]])
    }
    if (length(pos) != sum(pn == cp)) return(NULL)
    q[pn == cp] <- unname(v[pos])
  }
  if (anyNA(q)) return(NULL)
  stats::setNames(q, pn)
}

#' The standard error of the hole's coefficient in a hole fit, from the
#' standard-error check's own analysis of the fit (se_fit_analysis()), or
#' NaN. nl_pole_escape() keeps the fit only where it is below the span of
#' the walls, so that the data place the pole among the rows' poles.
#'
#' A run from a hole can rise without end. On bernoulli data that the
#' hole separates (y = 1 for x > 2 on the band data), the run and its
#' refit ended at log-likelihood -5e-268 with a = 1221, code 0 and no
#' warning, and the escape returned it (review of lane nlband, item 1).
#' Neither the limit check nor the standard-error check marks that fit:
#' nl_limit_message() returns NULL with and without its gate, and the
#' analysis keeps every standard error, 8.6e133 for a and 1.4e131 for b
#' (dev/nlband-dbg3.R). That is a supremum, not a maximum. The bound is
#' the span of the walls, about 4 on the band data, not half the hole's
#' width: at half the width the rule refused 5 of 101 maxima in a sweep
#' of noisy data, each 0.056 to 1.462 above the fit returned, with
#' standard errors up to 1.4 half widths (short check of lane nlband,
#' item 2); the separated fits sit 1e130 spans above it.
#'
#' @noRd
nl_hole_se <- function(fit, ck) {
  an <- tryCatch(se_fit_analysis(fit, force = TRUE),
                 error = function(e) NULL)
  V <- an$shown
  if (!is.matrix(V) || NROW(V) < ck$j) return(NaN)
  sqrt(V[ck$j, ck$j])
}

#' Each row's log-likelihood contribution to response `resp` of `fit`, at
#' the estimates `est`: the composition the objective runs (row_lpdf()
#' with the addition terms, times the case weights), on doubles, as the
#' pointwise log-density of frmtmb.sample reads it. `NULL` where a row is
#' not a unit of the likelihood (a residual covariance, a joint density of
#' several responses, a family's own grouped likelihood, imputed values)
#' or the values are not finite.
#'
#' @noRd
nl_row_loglik_at <- function(fit, resp, est = fit$estimates) {
  frame <- fit$frame
  rspec <- fit$spec$responses[[resp]]
  st <- rspec$family[["structure"]]
  if (is.null(rspec) || length(fit$spec$responses) != 1L ||
        length(frame[["mi_map"]] %||% list()) ||
        !is.null((frame[["autocor"]] %||% list())[[resp]]) ||
        !is.null(st[["loglik"]]) || !is.null(st[["loglik_row"]]) ||
        !is.null(st[["loglik_group"]])) {
    return(NULL)
  }
  fit$estimates <- est
  out <- tryCatch({
    dpv <- arma_cond_dpars(fit, with_cs_offsets(fit, NULL, eval_dpars(fit)))
    yv <- frame[["y"]][[resp]]
    av <- frame[["aterm_values"]][[resp]] %||% list()
    ll <- suppressWarnings(row_lpdf(rspec$family, yv, yv, dpv[[resp]], av,
                                    fit_extras(fit, resp)))
    (av[["weights"]] %||% 1) * as.numeric(ll)
  }, error = function(e) NULL)
  if (!length(out) || !all(is.finite(out))) return(NULL)
  out
}

#' nl_row_loglik_at() at the fit's estimates, `NULL` unless the
#' contributions sum to logLik() (1e-8 of it).
#'
#' @noRd
nl_row_loglik <- function(fit, resp) {
  out <- nl_row_loglik_at(fit, resp)
  tot <- suppressWarnings(as.numeric(stats::logLik(fit)))
  if (is.null(out) || !is.finite(tot) ||
        abs(sum(out) - tot) > 1e-8 * max(1, abs(tot))) {
    return(NULL)
  }
  out
}

#' The estimates of `fit` with its outer parameter vector replaced by
#' `par`.
#'
#' @noRd
nl_par_est <- function(fit, par) {
  est <- fit$estimates
  pn <- names(fit$opt$par)
  for (cp in unique(pn)) {
    v <- est[[cp]]
    pos <- seq_along(v)
    if (cp == "betad" && length(fit$frame[["betad_fixed_idx"]])) {
      pos <- setdiff(pos, fit$frame[["betad_fixed_idx"]])
    }
    v[pos] <- unname(par[pn == cp])
    est[[cp]] <- v
  }
  est
}

#' The fit made again without the rows not in `keep`, on doubles
#' (nl_row_loglik_at()), from `fit`'s estimates, in the optimizer's box:
#' the highest log-likelihood of the rows `keep` the optimizer reaches,
#' with the point it reaches it at as attribute `par`. The optimizer runs
#' once more from its own end: on 4 of 12 fits with outlying rows one run
#' stopped 12 to 84 below the best of a run with restarts (second short
#' check of lane nlpole, finding 3).
#'
#' @noRd
nl_rows_refit <- function(fit, resp, keep, j = NULL, piece = NULL) {
  p0 <- fit$opt$par
  f <- function(p) {
    l <- nl_row_loglik_at(fit, resp, nl_par_est(fit, p))
    v <- if (is.null(l)) Inf else -sum(l[keep])
    if (is.finite(v)) v else Inf
  }
  best <- list(ll = -f(p0), par = p0)
  bx <- fit_outer_box(fit)
  lo <- rep_len(bx$lower, length(p0))
  hi <- rep_len(bx$upper, length(p0))
  # the pole's coefficient stays in the piece between the kept rows'
  # walls it is in: a refit that crossed one would compare another
  # maximum (the fit it beat reached the pole's gap on edge k6 seed 2)
  if (!is.null(j) && length(piece) == 2L) {
    fin <- piece[is.finite(piece)]
    in_by <- 1e-6 * if (length(fin) == 2L) diff(piece) else
      max(1, abs(fin))
    if (is.finite(piece[1L])) lo[j] <- max(lo[j], piece[1L] + in_by)
    if (is.finite(piece[2L])) hi[j] <- min(hi[j], piece[2L] - in_by)
  }
  for (k in 1:2) {
    o <- tryCatch(stats::nlminb(best$par, f, lower = lo, upper = hi),
                  error = function(e) NULL)
    if (is.null(o) || !is.finite(o$objective) || !(-o$objective > best$ll)) {
      break
    }
    best <- list(ll = -o$objective, par = o$par)
  }
  structure(best$ll, par = best$par)
}

#' The piece of the line of coefficient `c` that holds `c0`, between the
#' walls of the rows `keep` (`wl` from nl_pole_walls()): `c(lo, hi)`,
#' `-Inf` or `Inf` where no kept row's wall is on that side.
#'
#' @noRd
nl_kept_piece <- function(wl, c0, keep) {
  w <- unlist(lapply(wl, function(x) x$wall_row[keep]))
  w <- w[is.finite(w)]
  c(if (any(w < c0)) max(w[w < c0]) else -Inf,
    if (any(w > c0)) min(w[w > c0]) else Inf)
}

#' Is the gain of a kept gap fit `fit1` over the fit it beat, `fit0`,
#' carried by one or two rows: with them left out, both fits made again
#' from where they stand (nl_rows_refit(), each coefficient of the pole
#' in its own piece between the kept rows' walls), does `fit1` lead
#' `fit0` by no more than nl_probe_gain()?
#'
#' The first row is the row of the largest gain, per row, in
#' log-likelihood (nl_row_loglik()). The second is the row of the largest
#' gain of the refit of `fit1` without the first over that of `fit0`: with
#' two outlying rows side by side, the pole fits one, and without it the
#' refit moves the pole beside the other, which the second-largest gain at
#' the kept fit did not name (second short check of lane nlpole, finding
#' 1). Where, with the rows left out, the piece of `fit0` holds the kept
#' coefficient, or the two refits end at one point, the two fits are one
#' and the comparison says nothing, so the gain is not read as carried:
#' on 15 rows the fit beaten was a pole fit in the next gap, both refits
#' met, and a lead of -6e-14 had called a true pole carried (same check,
#' finding 2).
#'
#' A share of the gain is not that test: on a true pole under a poisson
#' log link the rows beside the pole carry 0.41 to 0.84 of it, since no
#' smooth fit reaches their counts, and with a gain at the level of the
#' noise some rows lose, so the share ran from 0.19 to 26.8; a rule that
#' read the share warned on 11 of 12 and 19 of 21 such true poles, and
#' named rows 6.6 to 16.7 median gaps from the pole (short check of lane
#' nlpole, finding 1).
#'
#' Returns `NULL`, or `list(rows, gain, lead, n, beside)`: the rows, the
#' gain, the lead without them, the number of rows, and those of the rows
#' beside the pole (nl_rows_beside()). Not read for a model with a
#' group-level term (the rows are not independent given the fixed
#' coefficients).
#'
#' @noRd
nl_pole_carried <- function(fit0, fit1, resp, ck, frame) {
  if (length(fit0$estimates[["b"]]) || length(fit1$estimates[["b"]])) {
    return(NULL)
  }
  l0 <- nl_row_loglik(fit0, resp)
  l1 <- nl_row_loglik(fit1, resp)
  if (is.null(l0) || is.null(l1) || length(l0) != length(l1)) return(NULL)
  d <- l1 - l0
  g <- sum(d)
  if (!(g > nl_probe_gain(sum(l0)))) return(NULL)
  wl <- nl_pole_walls(frame, ck$lp, fit1$estimates, ck$par, ck$at, ck$dens)
  wl0 <- nl_pole_walls(frame, ck$lp, fit0$estimates, ck$par, ck$at, ck$dens)
  c1 <- fit1$estimates[[ck$par]][ck$at]
  c0 <- fit0$estimates[[ck$par]][ck$at]
  s <- which.max(d)
  for (r in 1:2) {
    keep <- setdiff(seq_along(d), s)
    p0 <- nl_kept_piece(wl0, c0, keep)
    # one piece holds both fits: the refits compare a fit with itself
    if (c1 > p0[1L] && c1 < p0[2L]) return(NULL)
    r1 <- nl_rows_refit(fit1, resp, keep, ck$j, nl_kept_piece(wl, c1, keep))
    r0 <- nl_rows_refit(fit0, resp, keep, ck$j, p0)
    if (isTRUE(all(abs(attr(r1, "par") - attr(r0, "par")) <=
                     1e-6 * (1 + abs(attr(r0, "par")))))) {
      return(NULL)
    }
    lead <- as.vector(r1 - r0)
    if (is.finite(lead) && !(lead > nl_probe_gain(sum(l0[keep])))) {
      return(list(rows = s, gain = g, lead = lead, n = length(d),
                  beside = nl_rows_beside(wl, c1, s, d)))
    }
    if (r == 2L) break
    # the second row: where the refit without the first gains most
    a1 <- nl_row_loglik_at(fit1, resp, nl_par_est(fit1, attr(r1, "par")))
    a0 <- nl_row_loglik_at(fit0, resp, nl_par_est(fit0, attr(r0, "par")))
    if (is.null(a1) || is.null(a0)) break
    dd <- a1 - a0
    dd[s] <- -Inf
    s <- c(s, which.max(dd))
  }
  NULL
}

#' The rows of `rows` that the kept fit gains on (`d`, each row's
#' log-likelihood at the kept fit less that at the fit it beat, above 0)
#' and whose wall borders the gap that the coefficient `at` sits in
#' (`wl` from nl_pole_walls()): no wall of a row outside `rows` lies
#' between that row's wall and `at`.
#'
#' The carried warning says that the pole sits where it fits a row only
#' for these rows. A choice between two starts that one row flips is
#' measured; that the pole fits the row is not, and it is false where the
#' row is far from the pole. On the loose-hole design (60 rows, a weak
#' pole in a hole) 6 of 12 warnings named a row that borders the gap,
#' the pole beside it; the other 6 named rows 2 to 5 rows' walls away
#' (fix round 3 of lane nlpole, `dev/nlpole-probe10.R`). The other named
#' row does not block: on two outlying rows side by side, the inner one
#' would hide the outer one, which the pole moves to once the inner one
#' is left out (third short check of lane nlpole, L1). A border alone is
#' not enough: where the kept pole fits only the first of two rows, the
#' second is named because the refit without the first moves the pole
#' onto it, but at the kept fit it ranks 399 or 400 of 400 by gain, at
#' -6 to -49 (fourth short check of lane nlpole, finding 1).
#'
#' @noRd
nl_rows_beside <- function(wl, at, rows, d) {
  rows[d[rows] > 0 & vapply(rows, function(i) {
    any(vapply(wl, function(x) {
      w <- x$wall_row
      if (i > length(w) || !is.finite(w[i])) return(FALSE)
      o <- setdiff(rows, i)
      w[o[o <= length(w)]] <- NA
      lo <- min(w[i], at)
      hi <- max(w[i], at)
      !any(is.finite(w) & w > lo & w < hi)
    }, NA))
  }, NA)]
}

#' The sentence of nl_pole_message() and nl_pole_warning() that says
#' where the start that won began.
#'
#' @noRd
nl_pole_from <- function(pe) {
  w <- pe$where
  if (!identical(w$kind, "hole")) return("A start beyond the poles")
  paste0("A start with ", w$name, " between ", signif(w$lo, 4), " and ",
         signif(w$hi, 4), ", a gap that the rows' poles leave,")
}

#' The message of a default fit that nl_pole_escape() moved past the poles
#' of a body.
#'
#' @noRd
nl_pole_message <- function(pe) {
  ll <- nl_ll_pair(pe$ll0, pe$ll1)
  llw <- if (fit_penalized(pe$fit)) "penalized log-likelihood" else
    "log-likelihood"
  frm_message(
    "The fit of the nonlinear model reached ", llw, " ", ll[1L],
    nl_pole_where(pe), " ", nl_pole_from(pe), " reached ", ll[2L],
    ", optimizer return code ", format(pe$fit$opt$convergence),
    ", and frm() returns that fit. Give `start` to choose your own",
    class = "frmtmb_nl_pole_start")
  invisible(NULL)
}

#' Where the fit that nl_pole_escape() beat sits against the poles.
#'
#' @noRd
nl_pole_where <- function(pe) {
  if (identical(pe$where$kind, "hole")) {
    return(paste0(". The body has a pole (a denominator at 0) at one ",
                  "value of ", pe$where$name, " for each row of the data, ",
                  "and the optimizer cannot cross one."))
  }
  paste0(" with a pole of the body (a denominator at 0) among or beside ",
         "the rows of the data, where the optimizer cannot cross it.")
}

#' The warning on a fit from the caller's start that nl_pole_escape() beat.
#'
#' @noRd
nl_pole_warning <- function(pe, fit) {
  ll <- nl_ll_pair(pe$ll0, pe$ll1)
  llw <- if (fit_penalized(fit)) "penalized log-likelihood" else
    "log-likelihood"
  frm_warning(
    "The fit from the given start reached ", llw, " ", ll[1L],
    nl_pole_where(pe), " ", nl_pole_from(pe), " reached ", ll[2L],
    ", so the fit is not at the maximum. Give a `start` ",
    if (identical(pe$where$kind, "hole")) "in that gap" else
      "on the other side of the poles",
    call. = FALSE, class = "frmtmb_nl_pole")
  invisible(NULL)
}

#' A fit from `st` by `run()`, its warnings held: `list(fit, held)`, with
#' `fit` `NULL` where it stops.
#'
#' @noRd
nl_refit_held <- function(run, st) {
  held <- new.env(parent = emptyenv())
  held$w <- list()
  # a boundary message describes the refit itself, which may be the fit
  # returned: student() on the band data, seed 2, kept nu at its limit
  # with no word of it (short check of lane nlband, item 1)
  r <- tryCatch(
    withCallingHandlers(run(st, FALSE),
                        warning = function(w) {
                          held$w[[length(held$w) + 1L]] <- w
                          invokeRestart("muffleWarning")
                        },
                        message = function(m) {
                          # and the verdict that a "false convergence (8)"
                          # stop is the maximum: a kept pole fit at code 1
                          # gave its code with no word why (review of lane
                          # nlpole, finding 6)
                          if (inherits(m, c("frmtmb_boundary_fit",
                                            "frmtmb_converged_at_max"))) {
                            held$w[[length(held$w) + 1L]] <- m
                          }
                          invokeRestart("muffleMessage")
                        }),
    error = function(e) NULL)
  list(fit = r, held = held$w)
}

#' The message that nl_pole_escape() refused a higher hole fit, because
#' the data do not place its pole: the standard error of the coefficient
#' is not below the span of the walls.
#'
#' @noRd
nl_pole_refused_message <- function(pe) {
  rf <- pe$refused
  if (is.null(rf)) return(invisible(NULL))
  ll <- nl_ll_pair(rf$ll0, rf$ll1)
  frm_message(
    "A start with ", rf$name, " between ", signif(rf$lo, 4), " and ",
    signif(rf$hi, 4), ", a gap that the rows' poles leave, reached ",
    "log-likelihood ", ll[2L], " against ", ll[1L], ", but frm() does not ",
    "return that fit: the standard error of ", rf$name, " there, ",
    signif(rf$se, 3), ", is not below the span of the poles, ",
    signif(rf$span, 3), ", so the data do not place the pole (on data ",
    "the gap separates, the likelihood rises without end). Give `start` ",
    "in that gap to see the fit",
    class = "frmtmb_nl_pole_refused")
  invisible(NULL)
}

#' The warning that the gain of a kept gap fit over the fit it beat is
#' carried by one or two rows (nl_pole_carried()): leaving them out
#' flips the choice between the two starts, or leaves it open.
#'
#' Under `c + a / (x + b)` with one row moved by 40 noise sd, the start
#' from that row's jump reached the maximum that puts the pole beside it,
#' 176 above the smooth fit, with `a` 2.5e-5 and its standard error 4.9e-5
#' (review of lane nlpole, finding 2). The user chose on 2026-11-24 to
#' keep such a maximum and to warn, and on 2026-11-30 to keep the warning
#' on a weak pole whose gain is at the level of the noise, where the
#' choice is as fragile as it says, but to say only what is measured: the
#' text says that the pole sits where it fits a row, a spike, only for a
#' row that borders the pole's gap and that the kept fit gains on
#' (nl_rows_beside()). The lead is that of
#' the refits, which can stop short: on loose60 seed 517 they said -0.0475
#' where the exact profile gives +0.0007 (third short check of lane
#' nlpole, L2), so the text says "as far as the refits reached".
#'
#' @noRd
nl_pole_carried_warning <- function(pe) {
  cr <- pe$carried
  if (is.null(cr) || is.null(pe$fit)) return(invisible(NULL))
  dat <- pe$fit$data
  name_of <- function(i) {
    if (NROW(dat) == cr$n && !is.null(rownames(dat))) {
      rownames(dat)[i]
    } else {
      as.character(i)
    }
  }
  one <- length(cr$rows) == 1L
  by <- length(cr$beside) == 1L
  frm_warning(
    "The fit's gain over the fit without a pole in that gap, ",
    signif(cr$gain, 4), " in log-likelihood, is carried by ",
    if (one) "one row" else "two rows", " (",
    paste(name_of(cr$rows), collapse = " and "),
    "): fitted again without ", if (one) "it" else "them",
    ", as far as the refits reached, the fit with the pole ",
    if (cr$lead < 0) {
      paste0("trails the other by ", signif(-cr$lead, 3))
    } else {
      paste0("leads the other by only ", signif(cr$lead, 3))
    },
    ", so leaving out ", if (one) "that row" else "those rows",
    if (cr$lead < 0) " flips" else " leaves open",
    " the choice between the two starts. ",
    if (length(cr$beside)) {
      paste0("The pole sits beside ", if (by) "row " else "rows ",
             paste(name_of(cr$beside), collapse = " and "),
             ", where it fits ", if (by) "that row" else "those rows",
             ", and the standard errors at such a spike are not reliable")
    } else {
      "The standard errors do not reflect that choice"
    },
    ". Check ", if (one) "the row" else "the rows",
    ", or give `start` to fit from elsewhere",
    call. = FALSE, class = "frmtmb_nl_pole_carried")
  invisible(NULL)
}

#' The warning that the likelihood has no maximum where a gap run of
#' nl_pole_escape() went: it rises toward the pole of a row, where the
#' body is infinite, to a supremum above the fit frm() returns, whose
#' log-likelihood is `ll_ret`.
#'
#' A bounded density reaches its limit at a row's pole when that row's
#' outcome is at the end the pole sends it to: binomial data with the
#' pole on a row of 20 successes in 20 (review of lane nlpole, finding 3,
#' seed 5) rise to -519.4 at that row's wall, and the fit returned was
#' -1319.4, said only in a message. As under separation, the maximum
#' likelihood estimate does not exist, so it is a warning.
#'
#' @noRd
nl_pole_wall_warning <- function(pe, ll_ret) {
  wl <- pe$wall
  if (is.null(wl) || !is.finite(ll_ret) ||
        !(wl$ll1 - ll_ret > nl_probe_gain(ll_ret))) {
    return(invisible(NULL))
  }
  ll <- nl_ll_pair(ll_ret, wl$ll1)
  frm_warning(
    "The likelihood has no maximum where the fit can go: a start with ",
    wl$name, " between ", signif(wl$lo, 4), " and ", signif(wl$hi, 4),
    ", a gap that the rows' poles leave, reached log-likelihood ", ll[2L],
    " against ", ll[1L], " for the fit returned, and ends with ", wl$name,
    " at ", signif(wl$at, 8), ", against the pole of a row: the likelihood ",
    "rises toward that pole, where the body is infinite, so the gap has a ",
    "supremum and no maximum, and the maximum likelihood estimate does not ",
    "exist. The fit returned is a local maximum below it. Remove or merge ",
    "the row the pole sits on, set a prior that keeps ", wl$name,
    " off it, or give `start` in that gap to see the fit",
    call. = FALSE, class = "frmtmb_nl_pole_wall")
  invisible(NULL)
}
