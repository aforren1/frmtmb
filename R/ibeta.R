# The log of the regularized incomplete beta, both tails, for the tape.
#
# RTMB::pbeta() is not used. Its third derivatives, which a Laplace fit
# needs, are NaN at ordinary points; all its derivatives are NaN at
# x = a / (a + b); and its derivative in a shape is exactly 0 at an
# integer shape.
#
# At a fixed x the log of int_0^x t^(a - 1) (1 - t)^(b - 1) dt is a
# cumulant generating function in (a, b): its derivatives of order k are
# the joint cumulants of order k of (log t, log(1 - t)) under the beta
# cut to (0, x). One quadrature on doubles therefore gives every
# derivative in the shapes, and those in x follow from them in closed
# form. They reach the tape as RTMB::ADjoint() atomics, one per
# derivative order, each atomic's reverse pass reading the next, as the
# COM-Poisson sums do (families-compois.R).
#
# Each row is a node of its own: one node over all rows would make every
# random effect depend on every other.

#' The atomics of the incomplete beta and the cache of their evaluations,
#' as `compois_cache` for the COM-Poisson sums.
#'
#' @noRd
ibeta_cache <- new.env(parent = emptyenv())

# 24 nodes a panel, at least two panels, on the range where the integrand
# is above e^-42 of its peak: the log of a tail holds 2.3e-13 over shapes
# from 1e-3 to 1e7, as it does at 32 nodes; 16 nodes lost 1.9e-11
ibeta_gl <- gl_unit(24L)
ibeta_drop <- 42

# the probability below which a tail is read from the quadrature
ibeta_small <- 1e-260

# the number of derivatives in (a, b) of orders 1 to k
ibeta_len <- c(2L, 5L, 9L, 14L)

# where those of (b, a) sit in those of (a, b)
ibeta_swap <- list(2:1, c(2:1, 5:3), c(2:1, 5:3, 9:6),
                   c(2:1, 5:3, 9:6, 14:10))

#' The log of the lower tail at `order = 0`, and otherwise the log of the
#' density of `logit(t)` at `x` over that tail (`lr`) and the joint
#' cumulants to `order` of `(log t, log(1 - t))` on `(0, x)` (`kap`): by
#' order, and within an order by the count of `log(1 - t)`. `y` is
#' `1 - x`. Meant for the smaller tail.
#'
#' `lr` is formed here because the two logs it is the difference of are
#' each about -3600 at `(1e-4; 400, 1)`, which cost it 4e-13.
#'
#' In `u = logit(t)` the integrand `t^a (1 - t)^b` is log-concave, so its
#' range is one interval about `top`, its largest point. The logs are
#' taken relative to `top`: at shapes of 1e7 the exponent
#' `a log t + b log(1 - t)` is the difference of terms of 1e7, and
#' formed directly it left 1e-9 of noise in every weight. Below
#' `u = -38 - log(b)`, `log(1 - t)` is 0 to rounding and the integrand
#' is `exp(a u)`, which is integrated exactly: a small `a` puts the range
#' at `42 / a`.
#'
#' @noRd
ibeta_tail <- function(x, y, a, b, order) {
  s <- a + b
  # the smaller of x and y holds the point: a shape of 1e7 times the
  # log of a rounded 1 - 1e-8 is off by 1e-9
  if (x <= y) {
    lx <- log(x)
    ly <- log1p(-x)
  } else {
    lx <- log1p(-y)
    ly <- log(y)
  }
  u1 <- lx - ly
  mode <- log(a) - log(b)
  if (u1 <= mode) {
    top <- u1
    t0 <- x
    q0 <- y
    lt0 <- lx
    lq0 <- ly
  } else {
    top <- mode
    t0 <- a / s
    q0 <- b / s
    lt0 <- if (a <= b) log(t0) else log1p(-q0)
    lq0 <- if (a <= b) log1p(-t0) else log(q0)
  }
  far <- sqrt(2 * ibeta_drop * s / a / b)
  dl <- far + ibeta_drop / a
  slope <- a - s * t0
  if (slope > 0) dl <- min(dl, ibeta_drop / slope)
  flat <- -38 - max(0, log(b))
  # Newton on a concave function from outside its root stays outside
  if (top - dl > flat) for (i in 1:6) {
    g <- a * log1p(q0 * expm1(dl)) + b * log1p(t0 * expm1(-dl))
    step <- (g - ibeta_drop) / (a - s * t0 / (t0 + q0 * exp(dl)))
    dl <- dl - step
    if (step < 0.08 * dl) break
  }
  left <- top - dl
  exact <- left < flat
  if (exact) left <- min(flat, u1)
  right <- if (u1 > mode) min(u1, mode + far + ibeta_drop / b) else u1
  W <- s1 <- s2 <- W0 <- 0
  nodes <- right > left
  if (nodes) {
    np <- max(2, ceiling((right - left) / 5))
    h <- (right - left) / np
    v <- rep(seq_len(np) - 1, each = length(ibeta_gl$x)) + ibeta_gl$x
    if (right - left < 20) {
      du <- (left - top) + h * v
      d <- -log1p(q0 * expm1(-du))
      e <- -log1p(t0 * expm1(du))
    } else {
      # expm1() overflows on a long range, whose shapes are small enough
      # for the logs themselves
      u <- left + h * v
      d <- stats::plogis(u, log.p = TRUE) - lt0
      e <- stats::plogis(-u, log.p = TRUE) - lq0
    }
    w <- h * ibeta_gl$w * exp(a * d + b * e)
    W <- sum(w)
    s1 <- sum(w * d)
    s2 <- sum(w * e)
  }
  if (exact) {
    # u = left - E / a with E a unit exponential
    r <- 1 / a
    q <- left - lt0
    W0 <- exp(a * q - b * lq0) * r
    W <- W + W0
    s1 <- s1 + W0 * (q - r)
    s2 <- s2 - W0 * lq0
  }
  if (order < 1L) {
    # the density read at the smaller of t0 and its complement, which
    # holds more digits
    return(lt0 + lq0 + log(W) + if (t0 <= q0) {
      stats::dbeta(t0, a, b, log = TRUE)
    } else {
      stats::dbeta(q0, b, a, log = TRUE)
    })
  }
  lr <- a * (lx - lt0) + b * (ly - lq0) - log(W)
  m1 <- s1 / W
  m2 <- s2 / W
  kap <- c(m1 + lt0, m2 + lq0)
  if (order < 2L) return(list(lr = lr, kap = kap))
  m <- 0
  if (nodes) {
    d <- d - m1
    e <- e - m2
    wd <- w * d
    we <- w * e
    d2 <- d * d
    e2 <- e * e
    m <- c(sum(w * d2), sum(wd * e), sum(w * e2),
           if (order > 2L) {
             c(sum(wd * d2), sum(we * d2), sum(wd * e2), sum(we * e2))
           },
           if (order > 3L) {
             c(sum(w * d2 * d2), sum(wd * d2 * e), sum(w * d2 * e2),
               sum(wd * e2 * e), sum(w * e2 * e2))
           })
  }
  if (exact) {
    q <- q - m1
    f <- -lq0 - m2
    p1 <- q - r
    p2 <- q^2 - 2 * r * p1
    p3 <- q^3 - 3 * r * p2
    p4 <- q^4 - 4 * r * p3
    m <- m + W0 * c(p2, p1 * f, f^2,
                    if (order > 2L) c(p3, p2 * f, p1 * f^2, f^3),
                    if (order > 3L) c(p4, p3 * f, p2 * f^2, p1 * f^3, f^4))
  }
  m <- m / W
  if (order > 3L) {
    m[8:12] <- m[8:12] - c(3 * m[1L]^2, 3 * m[1L] * m[2L],
                           m[1L] * m[3L] + 2 * m[2L]^2,
                           3 * m[3L] * m[2L], 3 * m[3L]^2)
  }
  list(lr = lr, kap = c(kap, m))
}

# the powers of 1 / x and their coefficients in the large-x series of
# psigamma(x, j), j = 0 to 3; the log of psigamma(x, 0) apart
ibeta_psi_pow <- lapply(0:3, function(j) j + c(if (j) 0, 1, 2, 4, 6, 8))
ibeta_psi_coef <- local({
  k <- c(2, 4, 6, 8)
  bern <- c(1 / 6, -1 / 30, 1 / 42, -1 / 30)
  lapply(0:3, function(j) {
    (-1)^(j + 1) * c(if (j) factorial(j - 1), factorial(j) / 2,
                     bern * factorial(k + j - 1) / factorial(k))
  })
})

#' `psigamma(x, j) - psigamma(x + h, j)` for `j` from 0 to `order - 1`.
#'
#' A large shape multiplies this in a derivative by the shape's log, so
#' it needs relative precision. Formed as a difference at `x = 1e13` and
#' `h = 6` it has none: a count model whose shape ran off read a
#' gradient of 0.5 where it is 1e-13.
#'
#' @noRd
ibeta_psi_diff <- function(x, h, order) {
  if (x < 30) {
    k <- seq_len(order) - 1L
    return(psigamma(x, k) - psigamma(x + h, k))
  }
  l <- log1p(h / x)
  out <- numeric(order)
  for (j in seq_len(order)) {
    p <- ibeta_psi_pow[[j]]
    out[j] <- -sum(ibeta_psi_coef[[j]] * x^-p * expm1(-p * l))
  }
  out[1L] <- out[1L] - l
  out
}

#' The cumulants of `(log t, log(1 - t))` under the whole beta, in the
#' order of `ibeta_tail()`.
#'
#' @noRd
ibeta_whole <- function(a, b, order) {
  A <- ibeta_psi_diff(a, b, order)
  B <- ibeta_psi_diff(b, a, order)
  out <- c(A[1L], B[1L])
  if (order < 2L) return(out)
  S <- psigamma(a + b, seq_len(order) - 1L)
  for (j in 2:order) out <- c(out, A[j], rep(-S[j], j - 1L), B[j])
  out
}

#' The derivatives of `log(1 - P)` from `k`, those of `log P`, by the
#' chain rule through `log(1 - exp(.))`, whose derivatives are
#' polynomials in its first, `z = -P / (1 - P)`. A large tail read this
#' way keeps the relative precision of the small one.
#'
#' @noRd
ibeta_complement <- function(k, z, order) {
  a <- k[1L]
  b <- k[2L]
  out <- z * c(a, b)
  if (order < 2L) return(out)
  z2 <- z * (1 - z)
  s <- k[3L]
  g <- k[4L]
  v <- k[5L]
  out <- c(out, z2 * c(a * a, a * b, b * b) + z * k[3:5])
  if (order < 3L) return(out)
  z3 <- z2 * (1 - 2 * z)
  out <- c(out, z3 * c(a^3, a^2 * b, a * b^2, b^3) +
             z2 * c(3 * a * s, 2 * a * g + b * s, 2 * b * g + a * v,
                    3 * b * v) + z * k[6:9])
  if (order < 4L) return(out)
  z4 <- z2 * (1 - 6 * z + 6 * z^2)
  c(out, z4 * c(a^4, a^3 * b, a^2 * b^2, a * b^3, b^4) +
      z3 * c(6 * a^2 * s, 3 * a^2 * g + 3 * a * b * s,
             a^2 * v + b^2 * s + 4 * a * b * g,
             3 * b^2 * g + 3 * a * b * v, 6 * b^2 * v) +
      z2 * c(3 * s^2 + 4 * a * k[6L], 3 * s * g + 3 * a * k[7L] + b * k[6L],
             s * v + 2 * g^2 + 2 * a * k[8L] + 2 * b * k[7L],
             3 * v * g + 3 * b * k[8L] + a * k[9L],
             3 * v^2 + 4 * b * k[9L]) + z * k[10:14])
}

#' The derivatives of one tail in `(u, a, b)`, `u = logit(x)`, from `k`,
#' those in `(a, b)`: by order, within an order by the count of `u` and
#' then of `b`.
#'
#' The derivative in `u` is `r = +-exp(g)`, with `g` the `lr` of
#' `ibeta_tail()` for this tail, so the others are those of an
#' exponential, and the derivatives of `g` are ones already formed. `u`
#' and not `x`, because they are then bounded at both ends. `whole` is
#' `ibeta_whole()`.
#'
#' @noRd
ibeta_with_u <- function(x, y, a, b, k, whole, g, sgn, order) {
  s <- a + b
  r <- sgn * exp(g)
  K <- k + whole
  out <- c(k[1:2], r)
  if (order < 2L) return(out)
  xy <- x * y
  # from the smaller of the two, as in ibeta_tail()
  ga <- (if (x <= y) log(x) else log1p(-y)) - K[1L]
  gb <- (if (x <= y) log1p(-x) else log(y)) - K[2L]
  gu <- a * y - b * x - r
  fua <- r * ga
  fub <- r * gb
  fuu <- r * gu
  out <- c(out, k[3:5], fua, fub, fuu)
  if (order < 3L) return(out)
  gaa <- -K[3L]
  gab <- -K[4L]
  gbb <- -K[5L]
  gua <- y - fua
  gub <- -x - fub
  guu <- -s * xy - fuu
  uaa <- r * (ga * ga + gaa)
  uab <- r * (ga * gb + gab)
  ubb <- r * (gb * gb + gbb)
  uua <- r * (gu * ga + gua)
  uub <- r * (gu * gb + gub)
  uuu <- r * (gu * gu + guu)
  out <- c(out, k[6:9], uaa, uab, ubb, uua, uub, uuu)
  if (order < 4L) return(out)
  third <- function(p, q, w, pq, pw, qw, pqw) {
    r * (p * q * w + p * qw + q * pw + w * pq + pqw)
  }
  c(out, k[10:14],
    third(ga, ga, ga, gaa, gaa, gaa, -K[6L]),
    third(ga, ga, gb, gaa, gab, gab, -K[7L]),
    third(ga, gb, gb, gab, gab, gbb, -K[8L]),
    third(gb, gb, gb, gbb, gbb, gbb, -K[9L]),
    third(gu, ga, ga, gua, gua, gaa, -uaa),
    third(gu, ga, gb, gua, gub, gab, -uab),
    third(gu, gb, gb, gub, gub, gbb, -ubb),
    third(gu, gu, ga, guu, gua, gua, -xy - uua),
    third(gu, gu, gb, guu, gub, gub, -xy - uub),
    third(gu, gu, gu, guu, guu, guu, -s * xy * (y - x) - uuu))
}

#' Both tails on doubles, vectorized. `stats::pbeta()` gives the
#' probabilities, read at the smaller of `x` and `y`, and the quadrature
#' the ones near its underflow. `log.p = TRUE` is not used there: at
#' `(0.99; 1e5, 7)`, where the log is -970, it is 7.9e-4 off, and further
#' out it is `-Inf` with a warning.
#'
#' @noRd
ibeta_values <- function(x, y, a, b) {
  n <- max(length(x), length(y), length(a), length(b))
  x <- rep_len(x, n)
  y <- rep_len(y, n)
  a <- rep_len(a, n)
  b <- rep_len(b, n)
  lo <- x <= y
  p <- ifelse(lo, a, b)
  q <- ifelse(lo, b, a)
  z <- pmin(x, y)
  zc <- pmax(x, y)
  P <- stats::pbeta(z, p, q)
  Q <- stats::pbeta(z, p, q, lower.tail = FALSE)
  l <- ifelse(P < 0.5, log(P), log1p(-Q))
  u <- ifelse(P < 0.5, log1p(-P), log(Q))
  ok <- z > 0 & is.finite(p) & is.finite(q) & p > 0 & q > 0
  for (i in which(ok & P < ibeta_small)) {
    l[i] <- ibeta_tail(z[i], zc[i], p[i], q[i], 0L)
  }
  for (i in which(ok & Q < ibeta_small)) {
    u[i] <- ibeta_tail(zc[i], z[i], q[i], p[i], 0L)
  }
  list(lF = ifelse(lo, l, u), lS = ifelse(lo, u, l))
}

#' One row on doubles: the value and the derivatives to `order` of the
#' lower tail, then the same of the upper, as a list of two. `with_u`
#' adds the derivatives in `logit(x)`.
#'
#' @noRd
ibeta_row <- function(x, y, a, b, order, with_u) {
  ok <- is.finite(a) && is.finite(b) && a > 0 && b > 0 && !is.na(x) &&
    !is.na(y)
  if (!ok) {
    v <- rep(NaN, 1L + if (order > 0L) {
      if (with_u) c(3L, 9L, 19L, 34L)[order] else ibeta_len[order]
    } else 0L)
    return(list(v, v))
  }
  # ibeta_values() for one row, written out: this runs at every node of
  # every sweep
  if (x <= y) {
    P <- stats::pbeta(x, a, b)
    Q <- stats::pbeta(x, a, b, lower.tail = FALSE)
  } else {
    Q <- stats::pbeta(y, b, a)
    P <- stats::pbeta(y, b, a, lower.tail = FALSE)
  }
  if (P < 0.5) {
    lF <- log(P)
    lS <- log1p(-P)
  } else {
    lF <- log1p(-Q)
    lS <- log(Q)
  }
  inside <- x > 0 && y > 0
  if (inside && P < ibeta_small) lF <- ibeta_tail(x, y, a, b, 0L)
  if (inside && Q < ibeta_small) lS <- ibeta_tail(y, x, b, a, 0L)
  if (order < 1L) return(list(lF, lS))
  # at an end of the support the tails are 0 and 1 at every shape
  if (!inside) {
    z <- numeric(if (with_u) c(3L, 9L, 19L, 34L)[order] else ibeta_len[order])
    return(list(c(lF, z), c(lS, z)))
  }
  low <- lF <= lS
  whole <- ibeta_whole(a, b, order)
  if (low) {
    tail <- ibeta_tail(x, y, a, b, order)
    k <- tail$kap - whole
  } else {
    tail <- ibeta_tail(y, x, b, a, order)
    k <- tail$kap[ibeta_swap[[order]]] - whole
  }
  gap <- -abs(lF - lS)
  o <- ibeta_complement(k, -exp(gap), order)
  kF <- if (low) k else o
  kS <- if (low) o else k
  if (with_u) {
    kF <- ibeta_with_u(x, y, a, b, kF, whole,
                       if (low) tail$lr else tail$lr + gap, 1, order)
    kS <- ibeta_with_u(x, y, a, b, kS, whole,
                       if (low) tail$lr + gap else tail$lr, -1, order)
  }
  list(c(lF, kF), c(lS, kS))
}

#' Where the derivatives of order `k` sit in a row of `ibeta_row()`, and
#' where, within order `k + 1`, each one's derivatives in `a`, `b` and
#' `u` sit.
#'
#' @noRd
ibeta_index <- function(k, with_u) {
  entries <- function(k) {
    nu <- if (with_u) 0:k else 0L
    do.call(rbind, lapply(nu, function(i) cbind(i, 0:(k - i))))
  }
  here <- entries(k)
  above <- entries(k + 1L)
  before <- sum(vapply(seq_len(k) - 1L, function(j) nrow(entries(j)), 0L))
  at <- function(u, b) match(paste(u, b), paste(above[, 1L], above[, 2L]))
  list(pos = before + seq_len(nrow(here)), n_above = nrow(above),
       a = at(here[, 1L], here[, 2L]),
       b = at(here[, 1L], here[, 2L] + 1L),
       u = if (with_u) at(here[, 1L] + 1L, here[, 2L]))
}

#' Order `k` of both tails of one node at `z = (a, b, x, y, id)`, from
#' the node's slot when the same input was evaluated there before. As
#' `cmp_level()`, it computes as many orders at once as any call has
#' asked for in the last 1e5. A value alone needs no quadrature and a
#' line search asks for many, so it computes no more.
#'
#' @noRd
ibeta_level <- function(z, k, with_u, pos) {
  cache <- ibeta_cache
  if (k > 0L) {
    if (k >= cache$asked || cache$age > 1e5) {
      cache$asked <- k
      cache$age <- 0
    } else {
      cache$age <- cache$age + 1
    }
  }
  slots <- cmp_slots(cache)
  key <- as.character(z[5L])
  input <- z[1:4]
  e <- slots[[key]]
  if (is.null(e) || e$order < k || !identical(e$x, input)) {
    order <- if (k > 0L) as.integer(cache$asked) else 0L
    e <- list(x = input, order = order,
              v = ibeta_row(z[3L], z[4L], z[1L], z[2L], order, with_u))
    assign(key, e, envir = slots)
  }
  c(e$v[[1L]][pos], e$v[[2L]][pos])
}
ibeta_cache$asked <- 1
ibeta_cache$age <- 0

#' The atomic of order `k`, built on first use and kept for the session.
#' `x` and `y = 1 - x` move together, so the whole derivative in `x` is
#' given to `x` and none to `y`.
#'
#' @noRd
ibeta_atomic <- function(k, with_u) {
  nm <- paste0(if (with_u) "ibeta_u" else "ibeta", k)
  above <- paste0(if (with_u) "ibeta_u" else "ibeta", k + 1L)
  if (is.null(ibeta_cache[[nm]])) {
    force(with_u)
    ix <- ibeta_index(k, with_u)
    both <- function(i) c(i, ix$n_above + i)
    ia <- both(ix$a)
    ib <- both(ix$b)
    iu <- if (with_u) both(ix$u)
    f <- function(z) ibeta_level(z, k, with_u, ix$pos)
    df <- function(x, y, dy) {
      if (k >= 4L) {
        frm_stop("Derivatives of the incomplete beta stop at the fourth ",
                 "order", call. = FALSE)
      }
      # the lookup first: this runs at every node of a reverse sweep
      D <- (ibeta_cache[[above]] %||% ibeta_atomic(k + 1L, with_u))(x)
      c(sum(dy * D[ia]), sum(dy * D[ib]),
        if (with_u) sum(dy * D[iu]) / (x[3L] * x[4L]) else 0 * x[3L],
        0 * x[4:5])
    }
    assign(nm, RTMB::ADjoint(f, df, name = nm), envir = ibeta_cache)
  }
  ibeta_cache[[nm]]
}

#' Both tails of the regularized incomplete beta: `lF = log I_x(a, b)`
#' and `lS = log(1 - I_x(a, b)) = log I_y(b, a)`, where `y = 1 - x` is
#' passed in because a caller often holds it more exactly than `1 - x`
#' would (`z^2 / (nu + z^2)` beside `nu / (nu + z^2)`). Any argument can
#' be on the tape, with derivatives to the fourth order.
#'
#' @noRd
log_ibeta_two <- function(x, y, a, b) {
  taped <- function(v) inherits(v, "advector")
  with_u <- taped(x) || taped(y)
  if (!(with_u || taped(a) || taped(b))) return(ibeta_values(x, y, a, b))
  n <- max(length(x), length(y), length(a), length(b))
  # c() dispatches on its first argument, so that one is on the tape
  v <- cmp_by_row(ibeta_atomic(0L, with_u),
                  list(RTMB::AD(cdf_rows(a, n)), cdf_rows(b, n),
                       cdf_rows(x, n), cdf_rows(y, n),
                       cmp_ids(n, ibeta_cache)))
  i <- 2L * seq_len(n)
  list(lF = v[i - 1L], lS = v[i])
}
