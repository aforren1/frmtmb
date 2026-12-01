# Lane aldglobal: prototype of the search over a scale model (sigma ~ z,
# one slope) with a fixed or an estimated constant quantile. Sourced by
# dev/aldglobal-proto-run.R; the functions are put in frmtmb's namespace
# so that they reach ald_vertex_try().

# The highest maximum over g of the profile at a FIXED quantile p, where
# log sigma_i = c + g z_i (z centered) and c and the location are
# profiled: the least log S(p, g), S the weighted LP minimum at weights
# w exp(-g z). Branch and bound on g, the bound by the tangent of each
# weight at the interval's centre.
ald_scale_search <- function(blk, z, p, g0, b0, tol, h0 = NULL,
                             max_evals = 4000L) {
  X <- blk[["X"]]
  y <- blk[["y"]]
  w <- blk[["w"]]
  W <- sum(w)
  lwb <- log(w)
  zmax <- max(abs(z))
  acc <- new.env(parent = emptyenv())
  acc$evals <- 0L
  acc$best <- NULL
  lp <- function(lw, bb = NULL, hb = NULL) {
    m <- max(lw)
    om <- exp(lw - m)
    idx <- which(om > 0)
    if (length(idx) < ncol(X)) return(list(logS = -Inf))
    hh <- if (length(hb)) match(hb, idx)
    if (anyNA(hh)) hh <- NULL
    acc$evals <- acc$evals + 1L
    v <- ald_vertex_try(X[idx, , drop = FALSE], y[idx], om[idx],
                        rep(p, length(idx)), bb %||% b0, hh)
    if (is.null(v)) return(NULL)
    r <- y - drop(X %*% v$b)
    S <- sum(om * r * (p - (r < 0)))
    list(logS = if (S > 0) log(S) + m else -Inf, b = v$b, h = idx[v$h])
  }
  at <- function(g, bb = NULL, hb = NULL) {
    v <- lp(lwb - g * z, bb, hb)
    if (is.null(v)) return(NULL)
    if (is.null(acc$best) || v$logS < acc$best$logS) {
      acc$best <- list(g = g, b = v$b, h = v$h, logS = v$logS)
    }
    v
  }
  fail <- function(why) list(proved = FALSE, evals = acc$evals, why = why)
  if (is.null(at(g0, b0, h0))) return(fail("lp"))
  ltol <- tol / W
  # for g beyond G, the rows on the far side of z alone, at weights
  # w exp(-G z), bound S from below
  ends <- c(NA_real_, NA_real_)
  for (side in c(-1, 1)) {
    rows <- if (side > 0) z < 0 else z > 0
    d <- 1
    ok <- FALSE
    for (k in 1:40) {
      G <- g0 + side * d
      v <- lp(ifelse(rows, lwb - G * z, -Inf))
      if (is.null(v)) return(fail("lp"))
      if (v$logS >= acc$best$logS - ltol) {
        ok <- TRUE
        break
      }
      d <- 2 * d
    }
    if (!ok) return(fail("tail"))
    ends[(side + 3) / 2] <- G
  }
  # the least log S on [ga, gb]: each weight is above its tangent at the
  # centre, so S is above an LP whose weights are linear in g, which is
  # concave in g and least at an end
  boxb <- function(bx) {
    gm <- (bx$ga + bx$gb) / 2
    h <- (bx$gb - bx$ga) / 2
    bx$gm <- gm
    if (h * zmax > 0.5) {
      bx$lb <- -Inf
      return(bx)
    }
    ta <- lp(lwb - gm * z + log1p(h * z), bx$b0, bx$h0)
    if (is.null(ta)) return(NULL)
    tb <- lp(lwb - gm * z + log1p(-h * z), ta$b, ta$h)
    if (is.null(tb)) return(NULL)
    bx$lb <- min(ta$logS, tb$logS)
    bx$b0 <- tb$b
    bx$h0 <- tb$h
    bx
  }
  boxes <- list(boxb(list(ga = ends[1], gb = ends[2], b0 = b0, h0 = h0)))
  proved <- FALSE
  repeat {
    lbs <- vapply(boxes, `[[`, 0, "lb")
    open <- which(lbs < acc$best$logS - ltol)
    if (!length(open)) {
      proved <- TRUE
      break
    }
    if (acc$evals > max_evals) break
    j <- open[which.min(lbs[open])]
    bx <- boxes[[j]]
    boxes <- boxes[-j]
    for (kd in list(modifyList(bx, list(gb = bx$gm)),
                    modifyList(bx, list(ga = bx$gm)))) {
      kd <- boxb(kd)
      if (is.null(kd)) return(fail("lp"))
      if (is.null(at(kd$gm, kd$b0, kd$h0))) return(fail("lp"))
      boxes[[length(boxes) + 1L]] <- kd
    }
  }
  lbs <- vapply(boxes, `[[`, 0, "lb")
  c(acc$best, list(proved = proved, evals = acc$evals,
                   lower = min(c(lbs, acc$best$logS)), ends = ends))
}

ald_chord_bound <- function(a, b, Sa, Sb, W) {
  prof_bound <- function(p, c0, c1) {
    W * (log(p) + log1p(-p) - log(c0 + c1 * p) + log(W) - 1)
  }
  if (a == 0) return(c(W * (log(b / Sb) + log(W) - 1), (a + b) / 2))
  if (b == 1) return(c(W * (log((1 - a) / Sa) + log(W) - 1), (a + b) / 2))
  c1 <- (Sb - Sa) / (b - a)
  c0 <- Sa - c1 * a
  cand <- c(a, b)
  disc <- c0 * (c0 + c1)
  if (c1 == 0) {
    cand <- c(cand, 0.5)
  } else if (disc >= 0) {
    cand <- c(cand, (-c0 + c(-1, 1) * sqrt(disc)) / c1)
  }
  cand <- cand[cand >= a & cand <= b]
  v <- prof_bound(cand, c0, c1)
  k <- which.max(v)
  at_p <- cand[k]
  if (at_p <= a + 1e-3 * (b - a) || at_p >= b - 1e-3 * (b - a)) {
    at_p <- (a + b) / 2
  }
  c(v[k], at_p)
}

# The quantile search of ald_quantile_search() with S(p) the least S over
# the scale model's g (ald_scale_search()): a minimum over (g, b) of
# functions linear in p, so concave in p as the LP minimum is.
ald_quantile_search2 <- function(blk, z, p_fit, g_fit, b_fit, tol,
                                 max_evals = 60000L) {
  W <- sum(blk[["w"]])
  acc <- new.env(parent = emptyenv())
  acc$pts <- list()
  acc$evals <- 0L
  pvec <- function() vapply(acc$pts, `[[`, 0, "p")
  tin <- tol / 4
  at <- function(p) {
    nb <- if (length(acc$pts)) acc$pts[[which.min(abs(pvec() - p))]]
    s <- ald_scale_search(blk, z, p, nb$g %||% g_fit, nb$b %||% b_fit, tin,
                          nb$h)
    acc$evals <- acc$evals + s$evals
    if (!isTRUE(s$proved)) return(NULL)
    pt <- list(p = p, S = exp(s$logS), S_lo = exp(s$logS - tin / W),
               g = s$g, b = s$b, h = s$h,
               value = W * (log(p) + log1p(-p) - s$logS + log(W) - 1))
    acc$pts[[length(acc$pts) + 1L]] <- pt
    pt
  }
  grid <- sort(unique(c(seq_len(15L) / 16, p_fit)))
  for (p in grid) {
    if (is.null(at(p))) return(list(proved = FALSE, evals = acc$evals))
  }
  bounds_now <- function() {
    o <- order(pvec())
    ps <- c(0, pvec()[o], 1)
    Ss <- c(0, vapply(acc$pts, `[[`, 0, "S_lo")[o], 0)
    m <- length(ps) - 1L
    out <- vapply(seq_len(m), function(j) {
      ald_chord_bound(ps[j], ps[j + 1L], Ss[j], Ss[j + 1L], W)
    }, numeric(2))
    list(ub = out[1L, ], split = out[2L, ], width = diff(ps))
  }
  repeat {
    best <- max(vapply(acc$pts, `[[`, 0, "value"))
    bn <- bounds_now()
    open <- which(bn$ub > best + tol & bn$width > 1e-12)
    if (!length(open) || acc$evals > max_evals) break
    j <- open[which.max(bn$ub[open])]
    if (is.null(at(bn$split[j]))) {
      return(list(proved = FALSE, evals = acc$evals))
    }
  }
  vals <- vapply(acc$pts, `[[`, 0, "value")
  top <- acc$pts[[which.max(vals)]]
  bn <- bounds_now()
  c(top, list(proved = all(bn$ub <= max(vals) + tol), evals = acc$evals,
              npts = length(acc$pts)))
}

ald_sigma_search <- function(blk, z, p_fix, p_fit, g_fit, b_fit, tol) {
  if (!is.null(p_fix)) {
    s <- ald_scale_search(blk, z, p_fix, g_fit, b_fit, tol)
    W <- sum(blk[["w"]])
    if (!is.null(s$logS)) {
      s$value <- W * (log(p_fix) + log1p(-p_fix) - s$logS + log(W) - 1)
      s$p <- p_fix
    }
    return(s)
  }
  ald_quantile_search2(blk, z, p_fit, g_fit, b_fit, tol)
}
