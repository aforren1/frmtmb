# The maximum of a `us()` block of three or more terms whose covariance
# is singular there.

#' Refit a fit whose `us()` block of three or more terms stopped near a
#' singular covariance, in coordinates where the singular covariance is an
#' ordinary point.
#'
#' In `theta`, a row of the unit-diagonal Cholesky factor runs out to
#' infinity as its term becomes a combination of the terms before it, and
#' the row's direction, which the likelihood still reads, is a ratio of
#' two numbers that both run out. The optimizer then follows a valley that
#' narrows with the square of the distance: on `y ~ z + z2 + (1 + z + z2 |
#' g)` with both slopes proportional to the intercept, 12 of 15 singular
#' fits stopped 2e-5 to 1e-3 below the maximum, 3 of them with code 0.
#' In the entries of the scaled factor `diag(sd) L` the same limit is a
#' diagonal entry of 0, and the direction is an ordinary coordinate.
#'
#' The diagonal entry cannot be 0 on the density's tape, so it is bounded
#' below by a share of its row's sd, and the share is lowered in stages
#' (`us_edge_shares`): from the first stage's maximum the next is close,
#' where a run straight to the last stalled 9.8e-4 short on one seed.
#' A stage is kept only while it gains and the objective there repeats to
#' `us_edge_noise` under a move of one unit in the last place, since two
#' rows near their limits multiply the digits lost. The rows at their
#' bound are then moved out along themselves until that gains nothing the
#' boundary check reads (se_row_at_edge()).
#'
#' Returns the optimum to report, with the objective's state left at it and
#' `us_edge = c(gain, left)`: what it gained, and what it is still short
#' of. An optimizer or a stopping rule of the user's own is not moved from
#' where it stopped, only measured, since the boundary check trusts a row
#' far out only on a fit known to be at its maximum: with `optimizer =
#' "optim"` fits up to 8.9e-4 short passed as boundary fits without a
#' warning. NULL where there is nothing to measure or no way to.
#'
#' @noRd
us_edge_refit <- function(fit, control, bounds, par_units = NULL,
                          tally = NULL) {
  opt <- fit$opt
  if (isTRUE(fit$quadrature) || !is.finite(opt$objective) ||
        !is.null(opt$prefit_point)) {
    return(NULL)
  }
  own <- is.function(control$optimizer) ||
    !identical(control$optimizer %||% "nlminb", "nlminb") ||
    optctrl_stops_earlier(control$optCtrl)
  if (own) control$optCtrl <- list(iter.max = 1000, eval.max = 1000)
  bks <- us_edge_blocks(fit, bounds)
  if (!length(bks)) return(NULL)
  obj <- fit$obj
  fn <- function(p) {
    v <- tryCatch(se_quiet(as.numeric(obj$fn(p))),
                  error = keep_missing(NA_real_))
    if (is.finite(v)) v else Inf
  }
  saved <- obj_state_save(obj)
  # `par` with its rows at `share`, where that is below `than`
  moved_out <- function(par, share, than) {
    at <- us_edge_collapse(par, bks, share)
    f <- fn(at)
    if (f < than && us_edge_spread(fn, at) <= us_edge_noise) {
      list(par = at, objective = f)
    }
  }
  climb <- function(par) {
    b <- list(par = par, objective = fn(par))
    # the last stage's point, which is worse than `b` by what its bound
    # costs, 4.9e-4 at 1 / 200, and can still hold the better directions
    stage <- par
    for (share in us_edge_shares) {
      # the stage before, moved out to this bound as it is: its rows'
      # directions are good to 1e-7, where the run below can leave them
      # 5e-5 short. The run starts there only past a leftover, since one
      # that starts with its rows on the bound leaves the other parameters
      # where they are, 7e-5 short on one fit
      out <- NULL
      if (share < us_edge_shares[1L]) {
        out <- moved_out(stage, share, b$objective)
        if (!is.null(out) &&
              !identical(us_edge_collapse(stage, bks), stage)) {
          b <- out
        }
      }
      o <- tryCatch(us_edge_run(obj, b$par, bks, share, control, bounds,
                                par_units, tally),
                    error = keep_missing(NULL))
      ok <- !is.null(o) && is.finite(o$objective)
      if (ok && o$objective < b$objective &&
            us_edge_spread(fn, o$par) <= us_edge_noise) {
        b <- o
      }
      if (!is.null(out) && out$objective < b$objective) b <- out
      if (!ok) break
      stage <- o$par
    }
    moved_out(stage, us_edge_out, b$objective) %||% b
  }
  # With two rows far out the objective is rounding: at 1200 and 1e4 it
  # read 0.02 below the minimum, and a Poisson fit with a row at 1e16, 29
  # below, was reported over every start that had found the maximum. Such
  # a stop is replaced by the same rows where the objective still repeats,
  # but not beside a column far from zero: pulled back, a year's slope
  # ended 1e-3 to 6e-3 short
  best <- opt
  for (share in if (!any(vapply(bks, `[[`, NA, "far"))) {
    c(us_edge_out, rev(us_edge_shares))
  }) {
    if (us_edge_spread(fn, best$par) <= conv_at_max_tol) break
    best$par <- us_edge_collapse(opt$par, bks, share)
    best$objective <- fn(best$par)
  }
  if (us_edge_spread(fn, best$par) > conv_at_max_tol) {
    obj_settle(obj, opt, opt, saved)
    return(NULL)
  }
  from0 <- best$objective
  # a run that starts with two rows on the bound can stall there, 0.011
  # short on a Poisson fit, so the climb then starts well inside it: at
  # once from a replaced stop, else where the climb from the stop itself
  # gains next to nothing
  inside <- list(us_edge_collapse(opt$par, bks, us_edge_near))
  replaced <- !identical(best$par, opt$par)
  pinned <- us_edge_pinned(opt$par, bks)
  for (pass in seq_len(us_edge_passes)) {
    from <- best$objective
    first <- pass == 1L
    for (par in c(if (first && replaced) inside,
                  us_edge_starts(best$par, bks))) {
      b <- climb(par)
      if (b$objective < from) {
        best <- b
        break
      }
    }
    if (first && !replaced && pinned &&
          !(from - best$objective > us_edge_again)) {
      b <- climb(inside[[1L]])
      if (b$objective < best$objective) best <- b
    }
    if (!(from - best$objective > us_edge_again)) break
  }
  best <- us_edge_push(fn, best, bks)
  gain <- from0 - best$objective
  if (own && from0 != opt$objective) gain <- Inf
  if (own || identical(best$par, opt$par)) {
    obj_settle(obj, opt, opt, saved)
    opt$us_edge <- c(gain = 0, left = gain)
    return(opt)
  }
  names(best$par) <- names(opt$par)
  obj_settle(obj, opt, best, saved)
  best$us_edge <- c(gain = gain, left = 0)
  best
}

#' Is the fit known to be at the maximum beside its singular covariance
#' (us_edge_refit())?
#'
#' @noRd
us_edge_at_max <- function(fit) {
  isTRUE(fit$opt$us_edge[["left"]] <= conv_at_max_tol)
}

#' The outer positions and the least units of the sds on the log scale
#' (`list(pos, d, floor, far)`, us_edge_run()) of each free `us()` block of
#' three or more terms with a Cholesky row whose own share of its term's
#' sd is below `us_edge_near`. A block of two terms has one correlation
#' and no direction to lose. `far` marks a block with a column far from
#' zero (outer_re_basis()), whose rows are far out at an ordinary maximum.
#'
#' @noRd
us_edge_blocks <- function(fit, bounds) {
  th <- fit$estimates[["theta"]]
  pos <- which(names(fit$opt$par) == "theta")
  if (!length(th) || length(pos) != length(th)) return(list())
  np <- length(fit$opt$par)
  boxed <- is.finite(rep_len(bounds$lower %||% -Inf, np)) |
    is.finite(rep_len(bounds$upper %||% Inf, np))
  out <- list()
  U <- tryCatch(outer_re_basis(fit), error = keep_missing(NULL))
  far <- unlist(lapply(attr(U, "blocks"), `[[`, "pos"))
  seen <- integer(0)
  for (bk in fit$frame[["re_blocks"]] %||% list()) {
    d <- bk[["dim"]]
    ti <- bk[["theta_idx"]]
    if (!identical(bk[["covstruct"]], "us") || !isTRUE(d >= 3L) ||
          length(ti) != d + d * (d - 1L) / 2L || anyNA(ti) ||
          any(ti %in% seen) || any(boxed[pos[ti]])) {
      next
    }
    share <- diag(us_chol_L(fit$opt$par[pos[ti[-seq_len(d)]]], d))
    if (!all(is.finite(share)) || min(share) >= us_edge_near) next
    seen <- c(seen, ti)
    sc <- vapply(ti[seq_len(d)], function(k) {
      as.numeric(tryCatch(se_sd_scale(fit, k),
                          error = keep_missing(NA_real_)))
    }, 0)
    low <- log(se_sd_escape_frac * sc)
    low[!is.finite(low)] <- -Inf
    out[[length(out) + 1L]] <- list(pos = pos[ti], d = d, floor = low,
                                    far = any(pos[ti] %in% far))
  }
  out
}

#' Does a block have two rows at or past the first stage's bound?
#'
#' @noRd
us_edge_pinned <- function(par, bks) {
  any(vapply(bks, function(b) {
    L <- us_chol_L(par[b$pos[-seq_len(b$d)]], b$d)
    sum(diag(L) <= us_edge_shares[1L]) > 1L
  }, NA))
}

#' The starts of us_edge_refit(), the next one used only where the one
#' before gained nothing. Where the diagonal of a column before the last
#' is near 0 and so is the rest of that column, the component has
#' collapsed, and by symmetry the likelihood has next to no slope along
#' what is left of it: a run from a leftover of 0.9 percent stalled 8.9e-5
#' short. So the first start has the leftover at 0.
#'
#' @noRd
us_edge_starts <- function(par, bks) {
  cut <- us_edge_collapse(par, bks)
  if (identical(cut, par)) list(par) else list(cut, par)
}

#' `par` with each collapsed component's leftover at 0 and, given `share`,
#' the rows near their limit at that share of their sd. A stage ends with
#' a leftover in proportion to its bound, which the next stage starts
#' without where that is higher: from (200, 200, 1.9) a run to 1 / 2000
#' kept the 1.9 and stopped 1.5e-4 short.
#'
#' @noRd
us_edge_collapse <- function(par, bks, share = NULL) {
  for (b in bks) {
    cor <- b$pos[-seq_len(b$d)]
    L <- us_chol_L(par[cor], b$d)
    low <- lower.tri(L)
    at <- which(low, arr.ind = TRUE)
    near <- diag(L) < us_edge_near
    par[cor[at[, 2L] > 1L & near[at[, 2L]] &
              abs(L[low]) < us_edge_near]] <- 0
    if (is.null(share)) next
    for (i in which(near)) {
      j <- cor[at[, 1L] == i]
      par[j] <- par[j] * sqrt(1 / share^2 - 1) / sqrt(sum(par[j]^2))
    }
  }
  par
}

#' One run of the optimizer with each block's `theta` replaced by the
#' entries of its scaled Cholesky factor, in units of the sds at the start,
#' with every diagonal entry at least `share` of its start's sd.
#'
#' The unit of an sd near 0 is `se_sd_escape_frac` of its term's scale
#' instead. In `theta` the likelihood is flat toward an sd of 0, but in
#' these entries the row is an ordinary point with a slope: a Poisson fit
#' kept an sd of exp(-123) with the maximum 1.7e-3 higher at exp(-5.5).
#'
#' @noRd
us_edge_run <- function(obj, par, bks, share, control, bounds, par_units,
                        tally) {
  np <- length(par)
  lower <- rep_len(bounds$lower %||% -Inf, np)
  upper <- rep_len(bounds$upper %||% Inf, np)
  units <- rep_len(par_units %||% 1, np)
  x0 <- as.numeric(par)
  for (b in seq_along(bks)) {
    d <- bks[[b]]$d
    lt <- lower.tri(diag(d), diag = TRUE)
    L <- us_chol_L(x0[bks[[b]]$pos[-seq_len(d)]], d)
    lsd <- x0[bks[[b]]$pos[seq_len(d)]]
    unit <- pmax(lsd, bks[[b]]$floor)
    L <- L * exp(lsd - unit)
    diag(L) <- pmax(diag(L), share)
    lo <- matrix(-Inf, d, d)
    diag(lo) <- share
    bks[[b]]$lt <- lt
    bks[[b]]$unit <- unit
    x0[bks[[b]]$pos] <- L[lt]
    lower[bks[[b]]$pos] <- lo[lt]
    units[bks[[b]]$pos] <- 1
  }
  back <- function(x) {
    for (b in bks) {
      L <- matrix(0, b$d, b$d)
      L[b$lt] <- x[b$pos]
      U <- L / diag(L)
      x[b$pos] <- c(b$unit + log(rowSums(L^2)) / 2, U[lower.tri(U)])
    }
    x
  }
  grad <- function(x) {
    g <- as.numeric(obj$gr(back(x)))
    for (b in bks) {
      L <- matrix(0, b$d, b$d)
      L[b$lt] <- x[b$pos]
      gc <- matrix(0, b$d, b$d)
      gc[lower.tri(gc)] <- g[b$pos[-seq_len(b$d)]]
      dL <- diag(L)
      G <- L * (g[b$pos[seq_len(b$d)]] / rowSums(L^2)) + gc / dL
      diag(G) <- diag(G) - rowSums(gc * L) / dL^2
      g[b$pos] <- G[b$lt]
    }
    g
  }
  ctl <- control$optCtrl %||% list()
  # at the default 1e-10 a run on an objective of 4800 stopped 2e-5 short,
  # where the objective itself repeats to 1e-9
  ctl$rel.tol <- min(ctl[["rel.tol"]] %||% 1, us_edge_rel_tol)
  o <- run_optimizer("nlminb", x0, function(x) as.numeric(obj$fn(back(x))),
                     grad, lower, upper, ctl, units, tally)
  o$par <- back(o$par)
  o
}

#' Move each row near its limit out along itself, by doubling, while that
#' gains more than half of what the boundary check lets a doubling change
#' and the objective still repeats to `us_edge_noise`.
#'
#' The check looks only past the clamp (se_edge_cor()), and a row at its
#' limit can stop short of it, where the rest of the way is worth less than
#' the rounding: left at 64 it was no boundary, and no standard error could
#' be computed beside it. Asking for a gain there is a coin toss (34 of 80
#' refits of one fit, its data moved by rounding, stayed inside), so such a
#' row is first put past the clamp wherever that costs no more than the
#' check's own tolerance.
#'
#' @noRd
us_edge_push <- function(fn, opt, bks) {
  for (b in bks) {
    off <- which(lower.tri(diag(b$d)), arr.ind = TRUE)[, 1L]
    for (i in seq_len(b$d)[-1L]) {
      j <- b$pos[b$d + which(off == i)]
      big <- max(abs(opt$par[j]))
      if (big >= se_row_back_min && big <= se_cor_clamp_theta()) {
        q <- opt$par
        q[j] <- q[j] * us_edge_past * se_cor_clamp_theta() / big
        f <- fn(q)
        if (f <= opt$objective + se_edge_tol &&
              us_edge_spread(fn, q) <= se_edge_tol) {
          opt$par <- q
          opt$objective <- f
        }
      }
      for (k in 1:6) {
        if (!(1 / sqrt(1 + sum(opt$par[j]^2)) < us_edge_near)) break
        q <- opt$par
        q[j] <- 2 * q[j]
        f <- fn(q)
        if (!(f < opt$objective - se_edge_tol / 2) ||
              us_edge_spread(fn, q) > us_edge_noise) {
          break
        }
        opt$par <- q
        opt$objective <- f
      }
    }
  }
  opt
}

#' The range of the objective over moves of `p` by a unit in the last
#' place, with fixed signs so that a fit repeats.
#'
#' @noRd
us_edge_spread <- function(fn, p) {
  s <- .Machine$double.eps * c(-1, 1)
  v <- vapply(1:6, function(k) {
    fn(p * (1 + s[1L + (bitwAnd(seq_along(p) * k, 3L) > 1L)]))
  }, 0)
  if (all(is.finite(v))) max(v) - min(v) else Inf
}

#' The constants of us_edge_refit(): the share of its sd below which a
#' row's own part is near 0, the bounds on that share stage by stage, the
#' share the last stage is moved out to (a run there is stopped by
#' rounding, up to 5e-5 short), the largest spread of the objective at
#' which a point is still read, how far past the clamp a row at its limit
#' is put (us_edge_push()), and the passes, each after one that gained
#' more than `us_edge_again`. A pass left up to 4 percent of what it
#' gained on 55 fits, so one that gained 5.1e-3 ended 1.1e-4 short with
#' nothing to say so.
#'
#' @noRd
us_edge_near <- 0.05
#' @noRd
us_edge_shares <- c(1 / 200, 1 / 1000)
#' @noRd
us_edge_out <- 1 / 2000
#' @noRd
us_edge_noise <- 2.5e-7
#' @noRd
us_edge_past <- 1.5
#' @noRd
us_edge_rel_tol <- 1e-13
#' @noRd
us_edge_passes <- 3L
#' @noRd
us_edge_again <- 1e-4
