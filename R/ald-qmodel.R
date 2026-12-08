# The global search of an asym_laplace() response with a quantile model
# of one term on the logit link (`quantile ~ z`) and a constant sigma.

#' The direction of a quantile model with one slope, `quantile ~ z`, on
#' the rows of a block: the linear predictor is `c0 + g u_i` whatever the
#' two columns of the design are, as long as the constant lies in their
#' span. In the search's coordinates `qa` and `qb`, the linear predictor
#' at the least and the largest `u`, row `i` reads
#' `(1 - lam_i) qa + lam_i qb` with `lam_i` in `[0, 1]`. Returns `lam`,
#' the maps between the model's two coefficients and `(qa, qb)`, and
#' `eta_of()`, or NULL when the model is not of that form (another link,
#' an offset, a random effect, a nonlinear body, another number of
#' columns, or one value of `u` on the rows read).
#'
#' @noRd
ald_qmodel_dir <- function(lq, pq, blk) {
  if (is.null(lq) || !is.null(lq[["Z"]]) || !is.null(lq[["nl_body"]]) ||
        !is.null(lq[["offset"]]) || !identical(lq[["par"]], "betad") ||
        !identical(lq[["link"]][["name"]] %||% "", "logit") ||
        NCOL(lq[["X"]]) != 2L || length(pq) != 2L || anyNA(pq)) {
    return(NULL)
  }
  Xq <- as.matrix(lq[["X"]])
  if (nrow(Xq) != blk[["n"]]) return(NULL)
  Q <- Xq[blk[["rows"]], , drop = FALSE]
  if (qr(Q)$rank < 2L) return(NULL)
  av <- qr.solve(Q, rep(1, nrow(Q)))
  if (max(abs(drop(Q %*% av) - 1)) > 1e-10) return(NULL)
  cv <- c(-av[2L], av[1L])
  u <- drop(Q %*% cv)
  lo <- min(u)
  span <- max(u) - lo
  if (!(span > 0)) return(NULL)
  A <- cbind(av, cv)
  list(lam = (u - lo) / span,
       ab_of = function(beta) {
         cg <- solve(A, beta)
         unname(c(cg[1L] + cg[2L] * lo, cg[1L] + cg[2L] * (lo + span)))
       },
       beta_of = function(qa, qb) {
         g <- (qb - qa) / span
         unname((qa - g * lo) * av + g * cv)
       })
}

#' `log p + log(1 - p)` at `p = plogis(e)`, without rounding at either
#' end.
#'
#' @noRd
ald_qm_h <- function(e) {
  a <- abs(e)
  -a - 2 * log1p(exp(-a))
}

#' The largest `|plogis''|`, at `e = log(2 + sqrt(3))` and its negative.
#'
#' @noRd
ald_qm_m2 <- 1 / (6 * sqrt(3))
ald_qm_e2 <- log(2 + sqrt(3))

#' The half-width, in the linear predictor, of the first box the search
#' bounds directly; beyond it the bounds of ald_qm_cone_ub() take over.
#' Toward the corners where every quantile goes to 0 or 1 the profile
#' tends to a finite limit, and a diagonal strip's bound exceeds that
#' limit by about `2 W exp(-A)` at a base `A` out (each row's log term
#' bounded by its linear predictor). `A = log(2 W)` keeps that excess
#' below 1; the box also takes in the local run's point. With a fixed
#' half-width of 3 a strip next to the box never closed where the limit
#' was within some tens of the highest point (log-normal and chi-square
#' errors, 200 rows), and at 1.5 and 2 not even on gaussian errors.
#'
#' @noRd
ald_qm_half <- function(W, qa0, qb0) {
  max(log(2 * W), 1 + max(abs(c(qa0, qb0))))
}

#' The least of `sum alpha_i r_i^+ + beta_i r_i^-` over the location
#' (`alpha`, `beta` >= 0), by ald_vertex_try() warm from the last basis.
#' The weights can differ by many orders of magnitude far in the tails,
#' so the quantile and its complement go in apart and each basic row's
#' vertex test is relative to its own interval. A test passed with a
#' violation `v_j` (rounding) bounds the shortfall of the value by
#' `S v_j / min(p_j, q_j)`, so `S_lo` is a proved lower value; `S` is
#' the value at the vertex found, which a point of the likelihood
#' reaches.
#'
#' @noRd
ald_qm_lp <- function(st, alpha, beta) {
  we <- alpha + beta
  m <- max(we)
  if (!(m > 0)) return(list(S = 0, S_lo = 0))
  pos <- we > 0
  idx <- if (all(pos)) seq_len(st$n) else which(pos)
  if (length(idx) <= ncol(st$X)) return(list(S = 0, S_lo = 0))
  full <- length(idx) == st$n
  if (!full) {
    we <- we[idx]
    alpha <- alpha[idx]
    beta <- beta[idx]
  }
  wn <- we / m
  pe <- alpha / we
  qe <- beta / we
  hh <- if (length(st$h0)) {
    if (full) st$h0 else match(st$h0, idx)
  }
  if (anyNA(hh)) hh <- NULL
  st$evals <- st$evals + 1L
  v <- ald_vertex_try(if (full) st$X else st$X[idx, , drop = FALSE],
                      if (full) st$y else st$y[idx], wn, pe, st$b0, hh,
                      q = qe, mtol = 1e-10 * pmin(pe, qe))
  if (is.null(v)) return(NULL)
  st$h0 <- idx[v$h]
  st$b0 <- v$b
  r <- v$r
  S <- sum(alpha * pmax(r, 0) + beta * pmax(-r, 0))
  ph <- pe[v$h]
  qh <- qe[v$h]
  viol <- pmax(0, v$s - ph, -qh - v$s)
  S_lo <- S
  if (any(viol > 0)) {
    fac <- sum(viol[viol > 0] / pmin(ph, qh)[viol > 0])
    S_lo <- if (is.finite(fac)) S * max(0, 1 - fac) else 0
  }
  list(S = max(S, 0), S_lo = max(S_lo, 0), b = v$b, h = idx[v$h])
}

#' The profile log-likelihood at `(qa, qb)`, with sigma and the location
#' at their exact optimum: `sum w log p (1 - p) - W log(S / W) - W`.
#'
#' @noRd
ald_qm_prof <- function(st, qa, qb) {
  e <- (1 - st$lam) * qa + st$lam * qb
  v <- ald_qm_lp(st, st$w * stats::plogis(e), st$w * stats::plogis(-e))
  if (is.null(v) || !(v$S > 0)) return(NULL)
  list(value = sum(st$w * ald_qm_h(e)) - st$W * log(v$S / st$W) - st$W,
       qa = qa, qb = qb, S = v$S, b = v$b, h = v$h)
}

#' A concave minorant of `plogis` on each row's interval `[e1, e2]`,
#' nonnegative there: `plogis` itself where it is concave (`e1 >= 0`,
#' `ex`), the tangent at the center where it is convex (moved toward
#' `e1` so that it stays nonnegative), and across 0 the Taylor line less
#' `max|plogis''| h^2 / 2` (0 where that goes below 0). Returns
#' `cbind(t, f0, d, ex)`, the minorant `f0 + d (e - t)` where `ex` is 0.
#'
#' @noRd
ald_qm_minor <- function(e1, e2) {
  n <- length(e1)
  t <- (e1 + e2) / 2
  f0 <- numeric(n)
  d <- numeric(n)
  cv <- e2 <= 0
  ex <- !cv & e1 >= 0
  mx <- !cv & !ex
  if (any(cv)) {
    tt <- pmin(t[cv], e1[cv] + 1)
    t[cv] <- tt
    fc <- stats::plogis(tt)
    f0[cv] <- fc
    # 1 - fc is exact enough at tt <= 0
    d[cv] <- fc * (1 - fc)
  }
  if (any(mx)) {
    l <- e1[mx]
    u <- e2[mx]
    g2 <- function(e) {
      f <- stats::plogis(e)
      f * stats::plogis(-e) * abs(1 - 2 * f)
    }
    # |plogis''| rises in |e| up to ald_qm_e2 and falls after it
    M2 <- ifelse((l <= ald_qm_e2 & u >= ald_qm_e2) |
                   (l <= -ald_qm_e2 & u >= -ald_qm_e2),
                 ald_qm_m2, pmax(g2(l), g2(u)))
    m <- t[mx]
    h <- (u - l) / 2
    fm <- stats::plogis(m)
    dm <- fm * stats::plogis(-m)
    f00 <- fm - M2 * h^2 / 2
    ok <- f00 + dm * (l - m) >= 0
    f0[mx] <- f00 * ok
    d[mx] <- dm * ok
  }
  cbind(t, f0, d, ex)
}

#' ald_qm_minor()'s minorants at `e`.
#'
#' @noRd
ald_qm_minor_at <- function(mn, e) {
  v <- mn[, 2L] + mn[, 3L] * (e - mn[, 1L])
  ex <- mn[, 4L] > 0
  v[ex] <- stats::plogis(e[ex])
  v
}

#' Each row's linear predictor at the vertices `V` (a matrix of `(qa,
#' qb)` rows), and its least and largest value over them.
#'
#' @noRd
ald_qm_rows <- function(st, V) {
  E <- outer(1 - st$lam, V[, 1L]) + outer(st$lam, V[, 2L])
  lo <- E[, 1L]
  hi <- E[, 1L]
  for (k in seq_len(ncol(E))[-1L]) {
    lo <- pmin(lo, E[, k])
    hi <- pmax(hi, E[, k])
  }
  list(E = E, lo = lo, hi = hi)
}

#' An upper bound of the profile on the convex polygon with vertices
#' `V`. First the interval bound: `S(p)`, a minimum of functions linear
#' in the vector `p`, is at least the least sum with each row's weight on
#' its positive residual at its least `p` and on its negative residual at
#' its least `1 - p` (one linear program); the log term is concave, so
#' below its tangent plane at the center (read at the vertices) and below
#' the sum of each row's largest value. That bound is first order in the
#' box's width. When it does not reach `cut`, the sandwich: with each
#' `p_i` above a concave minorant and below a convex majorant of `plogis`
#' (ald_qm_minor()), the least sum at those weights is a minimum of
#' functions concave in `(qa, qb)`, so concave, and least at a vertex; the
#' tangent plane less `W log` of it is convex, so largest at a vertex
#' too. One linear program per vertex; its gap is second order (0.06 at
#' a width of 0.1 and 2.1 at 0.5, against 5.2 and 27 for the interval
#' bound, on 200 rows of y = 1 + x / 2 + N(0, 1) with quantile ~ z). It
#' stops at the first vertex above `cut` and then keeps the interval
#' bound.
#'
#' @noRd
ald_qm_box_ub <- function(st, V, cut = -Inf, parent_ub = Inf) {
  R <- ald_qm_rows(st, V)
  w <- st$w
  W <- st$W
  cen <- colMeans(V)
  ec <- (1 - st$lam) * cen[1L] + st$lam * cen[2L]
  hp <- w * (1 - 2 * stats::plogis(ec))
  gt <- sum(w * ald_qm_h(ec)) + sum(hp * (1 - st$lam)) * (V[, 1L] - cen[1L]) +
    sum(hp * st$lam) * (V[, 2L] - cen[2L])
  width <- max(R$hi - R$lo)
  interval <- function() {
    gpart <- min(sum(w * ald_qm_h(pmin(pmax(0, R$lo), R$hi))), max(gt))
    v1 <- ald_qm_lp(st, w * stats::plogis(R$lo), w * stats::plogis(-R$hi))
    if (is.null(v1) || !(v1$S_lo > 0)) return(Inf)
    gpart - W * log(v1$S_lo / W) - W
  }
  # the sandwich's bound, or Inf where it stops above `cut` (a partial
  # maximum bounds nothing) or a linear program fails
  sandwich <- function() {
    mn <- ald_qm_minor(R$lo, R$hi)
    # 1 - plogis(e) is plogis(-e): its minorant is the majorant's
    # complement
    mj <- ald_qm_minor(-R$hi, -R$lo)
    u2 <- -Inf
    # the vertex with the highest tangent plane first: where the box
    # stays open, it is the likeliest to show it in one linear program
    for (k in order(-gt)) {
      e <- R$E[, k]
      al <- w * ald_qm_minor_at(mn, e)
      be <- w * ald_qm_minor_at(mj, -e)
      if (any(al < 0) || any(be < 0)) return(Inf)
      v <- ald_qm_lp(st, al, be)
      if (is.null(v) || !(v$S_lo > 0)) return(Inf)
      u2 <- max(u2, gt[k] - W * log(v$S_lo / W) - W)
      if (u2 > cut) return(Inf)
    }
    u2
  }
  # past a width of 6 the minorants are 0 on most rows
  if (width > 6) return(min(parent_ub, interval()))
  # on a box no wider than ald_qm_narrow the interval bound closed 15 of
  # 509 boxes the sandwich closed, so the sandwich goes first there; the
  # box always keeps the bound of the box it was cut from (`parent_ub`),
  # which holds on it too
  if (width > ald_qm_narrow) {
    u1 <- min(parent_ub, interval())
    if (u1 <= cut) return(u1)
    return(min(u1, sandwich()))
  }
  u2 <- sandwich()
  if (u2 <= cut) return(min(parent_ub, u2))
  # where the sandwich cannot close the box (far in the tails, where a
  # linear program at its weights can fail), the interval bound still
  # tightens as the box shrinks
  min(parent_ub, u2, interval())
}

#' The width, in the linear predictor, at or below which
#' ald_qm_box_ub() reads the sandwich alone.
#'
#' @noRd
ald_qm_narrow <- 1

#' An upper bound of the profile on `K + cone(G)`: the polygon `K` (its
#' vertices `V`) moved along nonnegative combinations of the directions
#' in `G` (one or two), a region that reaches infinity.
#'
#' Along a direction `g` row `i`'s linear predictor moves at the rate
#' `delta_i`. Since `plogis(e - c) >= exp(-c) plogis(e)` for `c >= 0`,
#' `p_i` falls no faster than `exp(-delta_i^- t)` from its least value on
#' `K`, and `1 - p_i` no faster than `exp(-delta_i^+ t)`; keeping only the
#' terms whose rates are at most `theta_g` (the others are >= 0), `S` is
#' at least `exp(-sum theta_g t_g)` times one linear program on `K`. The
#' log term of a row is at most its linear predictor where that only
#' falls and is below 0 on `K`, minus it where it only rises and is above
#' 0, else its largest value on the row's range. `theta_g` is the rate at
#' which those row bounds fall, so the bound does not rise along the
#' cone and its value on `K` holds on the whole region. Inf where the
#' kept terms let `S` reach 0.
#'
#' @noRd
ald_qm_cone_ub <- function(st, V, G) {
  R <- ald_qm_rows(st, V)
  w <- st$w
  W <- st$W
  lam <- st$lam
  D <- matrix(vapply(G, function(g) (1 - lam) * g[1L] + lam * g[2L],
                     numeric(st$n)), st$n)
  fall <- rowSums(D > 0) == 0
  rise <- rowSums(D < 0) == 0
  etaf <- fall & !rise & R$hi <= 0
  netf <- rise & !fall & R$lo >= 0
  rlo <- ifelse(rise, R$lo, -Inf)
  rhi <- ifelse(fall, R$hi, Inf)
  cc <- ald_qm_h(pmin(pmax(0, rlo), rhi))
  cc[etaf] <- R$hi[etaf]
  cc[netf] <- -R$lo[netf]
  sl <- D * 0
  sl[etaf, ] <- D[etaf, ]
  sl[netf, ] <- -D[netf, ]
  th <- vapply(seq_len(ncol(D)), function(k) -sum(w * sl[, k]) / W, 0)
  if (any(th < 0)) return(Inf)
  dm <- pmax(-D, 0)
  dp <- pmax(D, 0)
  kp <- rowSums(sweep(dm, 2L, th, ">")) == 0
  km <- rowSums(sweep(dp, 2L, th, ">")) == 0
  v <- ald_qm_lp(st, w * stats::plogis(R$lo) * kp,
                 w * stats::plogis(-R$hi) * km)
  if (is.null(v) || !(v$S_lo > 0)) return(Inf)
  sum(w * cc) - W * log(v$S_lo / W) - W
}

#' The fixed cost of one of the search's linear programs, in rows: the
#' work cap counts linear programs times `(rows + ald_qm_lp_rows)`, so
#' that it bounds the time at a few rows as at many (a linear program
#' took 0.8 ms at 12 rows and 33.7 ms at 20000, about the time of 500
#' more rows).
#'
#' @noRd
ald_qm_lp_rows <- 500

#' Whether the profile still rises from the best point `b` toward an end
#' where every quantile goes to 0 (-1) or 1 (1): `b` lies beyond the
#' box toward that end and the point twice as far out along the diagonal
#' is not lower. The likelihood then has no maximum, its highest value
#' the limit at that end, as ald_case_search() says of a constant
#' quantile; 0 otherwise.
#'
#' @noRd
ald_qm_nomax <- function(st, b) {
  A <- st$A
  end <- if (b$qa < -A && b$qb < -A) -1L else
    if (b$qa > A && b$qb > A) 1L else 0L
  if (end == 0L) return(0L)
  d <- max(abs(c(b$qa, b$qb)))
  far <- ald_qm_prof(st, b$qa + end * d, b$qb + end * d)
  if (!is.null(far) && far$value >= b$value - 1e-12 * abs(b$value)) {
    end
  } else 0L
}

#' The vertices of the convex hull of the points `P` (rows).
#'
#' @noRd
ald_qm_hull <- function(P) {
  P <- unique(P)
  if (nrow(P) <= 2L) return(P)
  P[grDevices::chull(P), , drop = FALSE]
}

#' The highest maximum over a quantile model `quantile ~ z` (logit link)
#' with a constant sigma, by branch and bound in `(qa, qb)`
#' (ald_qmodel_dir()) from the local run's point `(qa0, qb0)` and
#' location `b0`.
#'
#' With sigma and the location profiled the log-likelihood is
#' `sum w log p_i (1 - p_i) - W log(S(p) / W) - W`, `S` the least check
#' sum with a quantile per row, a minimum of functions linear in the
#' vector of quantiles. The plane is covered by a box of half-width
#' ald_qm_half() and the regions beyond it, each a base polygon moved
#' along a cone of one or two directions: four strips off the box's
#' sides; toward `p = 0` and `p = 1` on every row, where the profile
#' tends to a finite limit along the diagonal, strips along the diagonal
#' and two tails beside them; and two sectors where the quantile turns
#' into a step in `z`. A box is bounded by ald_qm_box_ub(), a region
#' reaching infinity by ald_qm_cone_ub(). The region with the highest
#' bound is split until every bound is within `tol` of the best point
#' read: a box in two, a strip at the middle of its base (a diagonal
#' strip only so, since its limit along the diagonal is finite) or into
#' a box near the base and the same strip farther out, a tail into a
#' diagonal strip and a farther tail, a sector into two or into a box and
#' a farther sector. A box that stays open is read at its center, and a
#' center that raises the best point is polished to its local maximum.
#' A search past the work cap (linear programs times rows,
#' ald_scale_work_limit()) is not proved. Returns `value`, `qa`, `qb`,
#' `S`, `b`, `h` of the best point, `proved`, `capped` and `evals`.
#'
#' @noRd
ald_qmodel_search <- function(blk, dir, qa0, qb0, b0, tol) {
  st <- new.env(parent = emptyenv())
  st$X <- blk[["X"]]
  st$y <- blk[["y"]]
  st$w <- blk[["w"]]
  st$W <- sum(st$w)
  st$lam <- dir$lam
  st$n <- length(st$y)
  st$b0 <- b0
  st$h0 <- NULL
  st$evals <- 0L
  cap <- ald_scale_work_limit()
  acc <- new.env(parent = emptyenv())
  acc$best <- ald_qm_prof(st, qa0, qb0)
  # the regions in slots that are filled once and cleared when split:
  # dropping one from a list copied the whole list, which made a search
  # of 125,000 linear programs at 200 rows take 450 s (3.6 ms each)
  acc$regs <- vector("list", 64L)
  acc$ubs <- rep(-Inf, 64L)
  acc$ends <- integer(64L)
  acc$nreg <- 0L
  acc$lastpol <- -Inf
  # a search that is not proved still returns the best point it read,
  # which the fit moves to when it is higher than the local run's
  fail <- function(capped = FALSE) {
    b <- acc$best
    c(list(proved = FALSE, capped = capped, evals = st$evals),
      if (!is.null(b)) {
        list(value = b$value, qa = b$qa, qb = b$qb, S = b$S, b = b$b,
             h = b$h, nomax = ald_qm_nomax(st, b))
      })
  }
  if (is.null(acc$best)) return(fail())
  add <- function(V, G, kind, warm = NULL, parent_ub = Inf) {
    if (!is.null(warm)) {
      st$b0 <- warm$b
      st$h0 <- warm$h
    }
    ub <- if (length(G)) {
      ald_qm_cone_ub(st, V, G)
    } else ald_qm_box_ub(st, V, acc$best$value + tol, parent_ub)
    # a bound that is not a number proves nothing
    if (is.na(ub)) ub <- Inf
    # the corner a region reaches: -1 where every quantile goes to 0
    # along it, 1 where every one goes to 1 (a diagonal strip or a tail)
    g1 <- if (length(G)) G[[1L]] else c(0, 0)
    end <- if (g1[1L] == g1[2L] && g1[1L] != 0) as.integer(sign(g1[1L])) else
      0L
    if (ub > acc$best$value + tol) {
      # an open box is read at its center, an open diagonal strip twice as
      # far out as its base, where the profile nears its limit
      at <- if (!length(G)) colMeans(V) else if (end != 0L) {
        colMeans(V) + max(abs(V)) * g1
      }
      pv <- if (!is.null(at)) ald_qm_prof(st, at[1L], at[2L])
      if (!is.null(pv) && pv$value > acc$best$value) acc$best <- pv
    }
    k <- acc$nreg + 1L
    if (k > length(acc$ubs)) {
      m <- length(acc$ubs)
      acc$regs <- c(acc$regs, vector("list", m))
      acc$ubs <- c(acc$ubs, rep(-Inf, m))
      acc$ends <- c(acc$ends, integer(m))
    }
    acc$nreg <- k
    acc$ubs[k] <- ub
    acc$ends[k] <- end
    acc$regs[[k]] <- list(V = V, G = G, kind = kind, ub = ub, end = end,
                          warm = list(b = st$b0, h = st$h0))
  }
  box <- function(a1, a2, b1, b2) {
    matrix(c(a1, a1, a2, a2, b1, b2, b2, b1), 4L)
  }
  bbox <- function(P) {
    box(min(P[, 1L]), max(P[, 1L]), min(P[, 2L]), max(P[, 2L]))
  }
  A <- ald_qm_half(st$W, qa0, qb0)
  st$A <- A
  Dm <- 2 * A
  add(box(-A, A, -A, A), list(), "box")
  add(rbind(c(-A, -A), c(-A, A)), list(c(-1, 0)), "strip")
  add(rbind(c(A, -A), c(A, A)), list(c(1, 0)), "strip")
  add(rbind(c(-A, -A), c(A, -A)), list(c(0, -1)), "strip")
  add(rbind(c(-A, A), c(A, A)), list(c(0, 1)), "strip")
  add(rbind(c(-A - Dm, -A), c(-A, -A)), list(c(-1, -1)), "strip")
  add(rbind(c(-A, -A - Dm), c(-A, -A)), list(c(-1, -1)), "strip")
  add(rbind(c(-A - Dm, -A)), list(c(-1, -1), c(-1, 0)), "tail")
  add(rbind(c(-A, -A - Dm)), list(c(-1, -1), c(0, -1)), "tail")
  add(rbind(c(A, A), c(A + Dm, A)), list(c(1, 1)), "strip")
  add(rbind(c(A, A), c(A, A + Dm)), list(c(1, 1)), "strip")
  add(rbind(c(A + Dm, A)), list(c(1, 1), c(1, 0)), "tail")
  add(rbind(c(A, A + Dm)), list(c(1, 1), c(0, 1)), "tail")
  add(rbind(c(-A, A)), list(c(-1, 0), c(0, 1)), "sector")
  add(rbind(c(A, -A)), list(c(1, 0), c(0, -1)), "sector")
  repeat {
    j <- which.max(acc$ubs)
    if (!(acc$ubs[j] > acc$best$value + tol)) break
    if (st$evals * (st$n + ald_qm_lp_rows) > cap) {
      return(fail(capped = TRUE))
    }
    # every region still open reaches the same corner, and the profile
    # still rises toward it from the best point, which lies beyond the
    # box: the likelihood's highest value is that corner's limit, which
    # no point reaches (ald_qm_nomax())
    if (acc$regs[[j]]$end != 0L &&
          !identical(acc$nomax_read, acc$best$value)) {
      ends <- acc$ends[acc$ubs > acc$best$value + tol]
      if (all(ends == ends[1L])) {
        acc$nomax_read <- acc$best$value
        if (identical(ald_qm_nomax(st, acc$best), ends[1L])) return(fail())
      }
    }
    best <- acc$best
    if (!isTRUE(best$polished) && best$value > acc$lastpol + tol) {
      fv <- function(x) {
        pv <- ald_qm_prof(st, x[1L], x[2L])
        if (is.null(pv)) -1e300 else pv$value
      }
      o <- stats::optim(c(best$qa, best$qb), fv, method = "Nelder-Mead",
                        control = list(fnscale = -1, reltol = 1e-13,
                                       maxit = 300L))
      pv <- ald_qm_prof(st, o$par[1L], o$par[2L])
      if (!is.null(pv) && pv$value > best$value) best <- pv
      best$polished <- TRUE
      acc$best <- best
      acc$lastpol <- best$value
      next
    }
    rg <- acc$regs[[j]]
    acc$regs[j] <- list(NULL)
    acc$ubs[j] <- -Inf
    V <- rg$V
    G <- rg$G
    if (rg$kind == "box") {
      a1 <- min(V[, 1L]); a2 <- max(V[, 1L])
      b1 <- min(V[, 2L]); b2 <- max(V[, 2L])
      if (a2 - a1 >= b2 - b1) {
        am <- (a1 + a2) / 2
        add(box(a1, am, b1, b2), G, "box", rg$warm, rg$ub)
        add(box(am, a2, b1, b2), G, "box", rg$warm, rg$ub)
      } else {
        bm <- (b1 + b2) / 2
        add(box(a1, a2, b1, bm), G, "box", rg$warm, rg$ub)
        add(box(a1, a2, bm, b2), G, "box", rg$warm, rg$ub)
      }
    } else if (rg$kind == "strip") {
      g <- G[[1L]]
      R <- ald_qm_rows(st, V)
      # along the diagonal the profile tends to a finite limit, which the
      # strip's bound approaches as its base narrows (the box's half-width
      # keeps the rest of its excess below 1): moving the base out would
      # put boxes deep in the corner, where they close slowly
      if (nrow(V) == 2L && (rg$end != 0L || (rg$split_base %||% TRUE)) &&
            max(R$hi - R$lo) > 1e-6) {
        mid <- colMeans(V)
        for (half in list(rbind(V[1L, ], mid), rbind(mid, V[2L, ]))) {
          add(half, G, "strip", rg$warm)
          acc$regs[[acc$nreg]]$split_base <- FALSE
        }
      } else {
        stp <- max(2, max(abs(V)))
        Vf <- sweep(V, 2L, stp * g, "+")
        add(bbox(rbind(V, Vf)), list(), "box", rg$warm)
        add(Vf, G, "strip", rg$warm)
      }
    } else if (rg$kind == "tail") {
      P0 <- V[1L, ]
      stp <- max(2, max(abs(V)))
      P1 <- P0 + stp * G[[2L]]
      add(rbind(P0, P1), list(G[[1L]]), "strip", rg$warm)
      add(rbind(P1), G, "tail", rg$warm)
    } else {
      g1 <- G[[1L]]
      g2 <- G[[2L]]
      cosang <- sum(g1 * g2) / sqrt(sum(g1^2) * sum(g2^2))
      if ((rg$split_angle %||% TRUE) && cosang < 1 - 1e-6) {
        gm <- g1 / sqrt(sum(g1^2)) + g2 / sqrt(sum(g2^2))
        gm <- gm / sqrt(sum(gm^2))
        for (gg in list(list(g1, gm), list(gm, g2))) {
          add(V, gg, "sector", rg$warm)
          acc$regs[[acc$nreg]]$split_angle <- FALSE
        }
      } else {
        stp <- max(2, max(abs(V)))
        V1 <- sweep(V, 2L, stp * g1, "+")
        V2 <- sweep(V, 2L, stp * g2, "+")
        add(bbox(rbind(V, V1, V2)), list(), "box", rg$warm)
        add(ald_qm_hull(rbind(V1, V2)), G, "sector", rg$warm)
      }
    }
  }
  b <- acc$best
  list(proved = TRUE, capped = FALSE, evals = st$evals, value = b$value,
       qa = b$qa, qb = b$qb, S = b$S, b = b$b, h = b$h,
       nomax = ald_qm_nomax(st, b))
}
