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

#' `plogis(e)` and `plogis(-e)`, each to full relative accuracy, from one
#' exponential (the exponentials were a quarter of the search's time).
#'
#' @noRd
ald_qm_pq <- function(e) {
  x <- exp(-abs(e))
  big <- 1 / (1 + x)
  small <- x * big
  neg <- e < 0
  list(p = big * (!neg) + small * neg, q = small * (!neg) + big * neg)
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
                      q = qe, mtol = 1e-10, rel = TRUE)
  if (is.null(v)) return(NULL)
  st$h0 <- idx[v$h]
  st$b0 <- v$b
  S <- v$S * m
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
  pq <- ald_qm_pq(e)
  v <- ald_qm_lp(st, st$w * pq$p, st$w * pq$q)
  if (is.null(v) || !(v$S > 0)) return(NULL)
  list(value = sum(st$w * ald_qm_h(e)) - st$W * log(v$S / st$W) - st$W,
       qa = qa, qb = qb, S = v$S, b = v$b, h = v$h)
}

#' Each row's least and largest linear predictor over the points `V` (a
#' matrix of `(qa, qb)` rows).
#'
#' @noRd
ald_qm_rows <- function(st, V) {
  E <- lapply(seq_len(nrow(V)), function(k) {
    V[k, 1L] + st$lam * (V[k, 2L] - V[k, 1L])
  })
  list(lo = do.call(pmin, E), hi = do.call(pmax, E))
}

#' The largest value on `[-1, 1]^2` of the quadratic
#' `k + a s + b t + c s t - A s^2 - C t^2`: at a corner, at a stationary
#' point of an edge or at the stationary point inside.
#'
#' @noRd
ald_qm_quad_max <- function(k, a, b, c, A, C) {
  s <- c(-1, 1, 1, -1)
  t <- c(-1, -1, 1, 1)
  e <- c(-1, 1)
  if (A > 0) {
    s <- c(s, pmin(pmax((a + c * e) / (2 * A), -1), 1))
    t <- c(t, e)
  }
  if (C > 0) {
    s <- c(s, e)
    t <- c(t, pmin(pmax((b + c * e) / (2 * C), -1), 1))
  }
  det <- 4 * A * C - c^2
  if (A > 0 && det > 0) {
    s0 <- (2 * C * a + c * b) / det
    t0 <- (2 * A * b + c * a) / det
    if (abs(s0) <= 1 && abs(t0) <= 1) {
      s <- c(s, s0)
      t <- c(t, t0)
    }
  }
  max(k + a * s + b * t + c * s * t - A * s^2 - C * t^2)
}

#' An upper bound of the profile on the parallelogram with vertices `V`
#' (in order around it), and a value the profile reaches at its center.
#'
#' The interval bound: `S(p)`, a minimum of functions linear in the vector
#' `p`, is at least the least sum with each row's weight on its positive
#' residual at its least `p` and on its negative residual at its least
#' `1 - p` (one linear program); the log term is concave, so below its
#' tangent plane at the center and below the sum of each row's largest
#' value. That bound is first order in the box's width.
#'
#' The sandwich is second order. Write a point as the center plus
#' `s u + t v`, `s` and `t` in `[-1, 1]`, so that row `i`'s linear
#' predictor moves by `d_i = s du_i + t dv_i`. With `p_i` and `1 - p_i`
#' each above a concave quadratic in `d_i` (ald_qm_minor()), the least sum
#' `S_lb` at those weights is a minimum of functions concave in `(s, t)`,
#' so concave; `-W log S_lb` is then convex, so below the bilinear
#' interpolation of its values at the four vertices, one linear program
#' each. The log term has second derivative `-2 p (1 - p)`, so it lies
#' below its tangent plane less a quadratic. The largest value of the
#' whole, a quadratic, is read exactly (ald_qm_quad_max()). It stops at
#' the first vertex above `cut` and then keeps the interval bound.
#'
#' Returns `ub` and, where the box stays above `cut`, `at`: the profile
#' at the center with the location of the last linear program, below the
#' profile's own value there.
#'
#' @noRd
ald_qm_box_ub <- function(st, V, cut = -Inf, parent_ub = Inf) {
  lam <- st$lam
  w <- st$w
  W <- st$W
  cen <- colMeans(V)
  u <- (V[2L, ] - V[1L, ]) / 2
  v <- (V[3L, ] - V[2L, ]) / 2
  ec <- cen[1L] + lam * (cen[2L] - cen[1L])
  du <- u[1L] + lam * (u[2L] - u[1L])
  dv <- v[1L] + lam * (v[2L] - v[1L])
  hw <- abs(du) + abs(dv)
  width <- 2 * max(hw)
  pq <- ald_qm_pq(ec)
  H <- sum(w * ald_qm_h(ec))
  wd <- w * (pq$q - pq$p)
  gu <- sum(wd * du)
  gv <- sum(wd * dv)
  ss <- c(-1, 1, 1, -1)
  tt <- c(-1, -1, 1, 1)
  interval <- function() {
    al <- be <- rep(Inf, st$n)
    for (k in 1:4) {
      pk <- ald_qm_pq(ec + ss[k] * du + tt[k] * dv)
      tilt <- exp(-(ss[k] * gu + tt[k] * gv) / W)
      al <- pmin(al, pk$p * tilt)
      be <- pmin(be, pk$q * tilt)
    }
    v1 <- ald_qm_lp(st, w * al, w * be)
    if (is.null(v1) || !(v1$S_lo > 0)) return(Inf)
    H - W * log(v1$S_lo / W) - W
  }
  # the sandwich's bound, or Inf where it stops above `cut` (a partial
  # maximum bounds nothing) or a linear program fails
  sandwich <- function() {
    mn <- ald_qm_minor(pq$p, pq$q, ec, hw)
    # p (1 - p) falls by at most the factor 1 - hw across the row's range
    k2 <- w * pq$p * pq$q * pmax(0, 1 - hw)
    A <- sum(k2 * du^2)
    B <- 2 * sum(k2 * du * dv)
    C <- sum(k2 * dv^2)
    top <- H + ss * gu + tt * gv - A - B * ss * tt - C
    U <- numeric(4L)
    # the vertex with the highest log term first: where the box stays
    # open, it is the likeliest to show it in one linear program
    for (k in (which.max(top) + 0:3 - 1L) %% 4L + 1L) {
      d <- ss[k] * du + tt[k] * dv
      vk <- ald_qm_lp(st, w * (mn$p0 + d * (mn$p1 - mn$p2 * d)),
                      w * (mn$q0 - d * (mn$q1 + mn$q2 * d)))
      if (is.null(vk) || !(vk$S_lo > 0)) return(Inf)
      U[k] <- -W * log(vk$S_lo / W) - W
      if (top[k] + U[k] > cut) return(Inf)
    }
    ald_qm_quad_max(H + mean(U), gu + sum(ss * U) / 4, gv + sum(tt * U) / 4,
                    sum(ss * tt * U) / 4 - B, A, C)
  }
  # a narrow box closes by the sandwich if at all, so that goes first
  # there; the box always keeps the bound of the box it was cut from
  # (`parent_ub`), which holds on it too
  ub <- parent_ub
  if (width > ald_qm_narrow) {
    ub <- min(ub, interval())
    if (ub > cut && width <= 6) ub <- min(ub, sandwich())
  } else {
    ub <- min(ub, sandwich())
    # where the sandwich cannot close the box (far in the tails, where a
    # linear program at its weights can fail), the interval bound still
    # tightens as the box shrinks
    if (ub > cut) ub <- min(ub, interval())
  }
  if (!(ub > cut)) return(list(ub = ub))
  r <- st$y - drop(st$X %*% st$b0)
  neg <- r < 0
  up <- w * pq$p * r * (!neg)
  dn <- -w * pq$q * r * neg
  # how far the rows' tilted weights move along a side, over the terms of
  # the sum
  reach <- function(d, g) {
    sum(up * (pq$q * d - g / W)^2 + dn * (pq$p * d + g / W)^2)
  }
  list(ub = ub, at = H - W * log((sum(up) + sum(dn)) / W) - W,
       turn = reach(du, gu) < reach(dv, gv))
}

#' Concave quadratics below `plogis(e + d)` and `plogis(-e - d)` for
#' `|d| <= hw`, nonnegative there: `p0 + p1 d - p2 d^2` and
#' `q0 - q1 d - q2 d^2`, from `p = plogis(e)` and `q = 1 - p`. By Taylor
#' at `d = 0`: the second derivative is `p q (q - p)` and the third at
#' most `p q` at the row's own point, itself at most `exp(hw)` times its
#' value at the center. Where `hw` is above 1/2 the quadratic could go
#' below 0, so such a row takes its least value on the range.
#'
#' @noRd
ald_qm_minor <- function(p, q, e, hw) {
  pq <- p * q
  m3 <- hw * (1 + hw * (1 + hw)) / 3
  mn <- list(p0 = p, p1 = pq, p2 = pq * pmax(0, p - q + m3) / 2,
             q0 = q, q1 = pq, q2 = pq * pmax(0, q - p + m3) / 2)
  if (length(far <- which(hw > 0.5))) {
    mn$p0[far] <- stats::plogis(e[far] - hw[far])
    mn$q0[far] <- stats::plogis(-e[far] - hw[far])
    mn$p1[far] <- mn$p2[far] <- mn$q1[far] <- mn$q2[far] <- 0
  }
  mn
}

#' The width, in the linear predictor, at or below which
#' ald_qm_box_ub() reads the sandwich first.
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
#' with its weights took 0.45 ms at 200 rows and about 15 ms at 20000).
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
#' `A = log(2 W)` and the regions beyond it, each a base polygon moved
#' along a cone of one or two directions: four strips off the box's
#' sides; toward `p = 0` and `p = 1` on every row, where the profile
#' tends to a finite limit along the diagonal, strips along the diagonal
#' and two tails beside them; and two sectors where the quantile turns
#' into a step in `z`. A box is bounded by ald_qm_box_ub(), a region
#' reaching infinity by ald_qm_cone_ub(). A diagonal strip's bound is
#' above its limit by about `2 W exp(-a)` at a base `a` out (each row's
#' log term bounded by its linear predictor), so `A` keeps that excess
#' below 1 at first. The region with the highest bound is split until
#' every bound is within `tol` of the best point read: a box in two, a
#' strip at the middle of its base or into a box near the base and the
#' same strip farther out (a diagonal strip so only once its base is so
#' narrow that the excess is what keeps it open), a tail into a diagonal
#' strip and a farther tail, a sector into two or into a box and a
#' farther sector. A center of an open box that raises the best point is
#' polished to its local maximum.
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
    bx <- if (!length(G)) ald_qm_box_ub(st, V, acc$best$value + tol, parent_ub)
    ub <- if (length(G)) ald_qm_cone_ub(st, V, G) else bx$ub
    # a bound that is not a number proves nothing
    if (is.na(ub)) ub <- Inf
    # the corner a region reaches: -1 where every quantile goes to 0
    # along it, 1 where every one goes to 1 (a diagonal strip or a tail)
    g1 <- if (length(G)) G[[1L]] else c(0, 0)
    end <- if (g1[1L] == g1[2L] && g1[1L] != 0) as.integer(sign(g1[1L])) else
      0L
    if (ub > acc$best$value + tol) {
      # an open box is read at its center where that is seen to be above
      # the best point, an open diagonal strip twice as far out as its
      # base, where the profile nears its limit
      at <- if (!length(G)) {
        if (isTRUE(bx$at > acc$best$value)) colMeans(V)
      } else if (end != 0L) {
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
                          turn = isTRUE(bx$turn),
                          warm = list(b = st$b0, h = st$h0))
  }
  box <- function(a1, a2, b1, b2) {
    matrix(c(a1, a1, a2, a2, b1, b2, b2, b1), 4L)
  }
  bbox <- function(P) {
    box(min(P[, 1L]), max(P[, 1L]), min(P[, 2L]), max(P[, 2L]))
  }
  A <- log(2 * st$W)
  st$A <- A
  Dm <- 2 * A
  # the first box is a parallelogram around the square, with sides along
  # the level and the slope of the linear predictor about its mean: the
  # profile's level sets are near ellipses along those, long in the slope,
  # which boxes along qa and qb cover badly
  lb <- sum(st$w * st$lam) / st$W
  mg <- function(m, g) c(m - lb * g, m + (1 - lb) * g)
  add(rbind(mg(-A, -Dm), mg(A, -Dm), mg(A, Dm), mg(-A, Dm)), list(), "box")
  acc$regs[[1L]]$first <- TRUE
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
    # the profile still rises toward a corner from the best point, which
    # lies beyond the box: the regions reaching that corner cannot close,
    # so the others go first, and when none of them is open the
    # likelihood's highest value is that corner's limit, which no point
    # reaches (ald_qm_nomax())
    if (acc$regs[[j]]$end != 0L) {
      if (!identical(acc$nomax_read, acc$best$value)) {
        acc$nomax_read <- acc$best$value
        acc$nomax_end <- ald_qm_nomax(st, acc$best)
      }
      if (identical(acc$nomax_end, acc$regs[[j]]$end)) {
        other <- which(acc$ubs > acc$best$value + tol &
                         acc$ends != acc$nomax_end)
        if (!length(other)) return(fail())
        j <- other[which.max(acc$ubs[other])]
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
      if (rg$turn) V <- V[c(2L, 3L, 4L, 1L), ]
      m1 <- (V[1L, ] + V[2L, ]) / 2
      m2 <- (V[3L, ] + V[4L, ]) / 2
      for (half in list(rbind(V[1L, ], m1, m2, V[4L, ]),
                        rbind(m1, V[2L, ], V[3L, ], m2))) {
        # the first box's corners reach past the square, into the regions
        # the strips and sectors cover
        if (isTRUE(rg$first) && any(colSums(half >= A) == 4L |
                                      colSums(half <= -A) == 4L)) next
        add(half, G, "box", rg$warm, rg$ub)
        acc$regs[[acc$nreg]]$first <- rg$first
      }
    } else if (rg$kind == "strip") {
      g <- G[[1L]]
      R <- ald_qm_rows(st, V)
      wide <- max(R$hi - R$lo)
      # along the diagonal the profile tends to a finite limit, which the
      # strip's bound nears as its base narrows and as it moves out: the
      # one that leaves more is taken, since boxes deep in the corner
      # close slowly
      cut_base <- if (rg$end != 0L) wide > 2 * exp(-min(abs(V))) else
        rg$split_base %||% TRUE
      if (cut_base && wide > 1e-6) {
        mid <- colMeans(V)
        for (half in list(rbind(V[1L, ], mid), rbind(mid, V[2L, ]))) {
          add(half, G, "strip", rg$warm)
          acc$regs[[acc$nreg]]$split_base <- FALSE
        }
      } else {
        stp <- max(2, max(abs(V)))
        Vf <- sweep(V, 2L, stp * g, "+")
        add(rbind(V[1L, ], V[2L, ], Vf[2L, ], Vf[1L, ]), list(), "box",
            rg$warm)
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
