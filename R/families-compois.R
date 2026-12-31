# The Conway-Maxwell-Poisson normalizing constant and its tail sums,
# frmtmb's own. Both COM-Poisson families read these instead of
# RTMB::dcompois() and dcompois2(), whose constant is a Laplace
# approximation where the mode passes 100 (up to 1.05e-4 too large on
# the log scale, with a step where the mode crosses 100) and whose
# series stops at 1e4 terms on each side of the mode.
#
# Every quantity is a sum of the weights w_j = lambda^j / (j!)^nu over a
# range of counts. In the natural parameters (log lambda, nu) the
# statistic of a count is t(j) = (j, -lgamma(j + 1)), so the log of a
# sum over a range is a cumulant generating function: its derivatives
# of order k are the joint cumulants of order k of t under the
# distribution restricted to that range. The value and every derivative
# are therefore sums of the same kind, computed on doubles in R, and
# reach the tape as RTMB::ADjoint() atomics, one per derivative order,
# each atomic's reverse pass reading the next. That gives exact
# derivatives to fourth order, which a Laplace fit (third) and its
# Hessian need.
#
# Each row is an atomic node of its own. An atomic's outputs depend on
# all its inputs as far as the tape can tell, so one node over all rows
# made every random effect depend on every other: the Hessian of a
# random intercept per observation went from 1500 nonzeros to 1125750
# at 1500 rows, and the time of an objective from 0.1 to 1.6 seconds
# and more.

#' The cache of the COM-Poisson atomics and of their evaluations.
#'
#' An atomic's reverse pass reads the derivatives of the same row at the
#' same input as the forward pass before it, so each row's sums are
#' computed once and kept, keyed by the row's input. The value depends
#' on that input alone.
#'
#' @noRd
compois_cache <- new.env(parent = emptyenv())

#' `lgamma(1:512)`, the log factorials the sums read most.
#'
#' @noRd
cmp_lfact <- lgamma(1:512)

#' Log weights at `j`, `nu log(mu^j exp(-mu) / j!)` with `log(mu) = lmu`.
#' This is `j log(lambda) - nu lgamma(j + 1) - nu mu`; `dgamma()`, whose
#' density at `mu` with shape `j + 1` is that Poisson mass at any real
#' `j`, forms it without the cancellation of `j log(lambda)` against `nu
#' lgamma(j + 1)`, so a weight keeps its relative precision at a large
#' mode. Below a mode of 30 there is little to cancel, and there the sum
#' is written out, a tenth of the time: `lgj` is `lgamma(j + 1)`. It has
#' to be below a mode of 1 in any case: `mu = exp(lmu)` underflows to 0
#' from `lmu = -745` (a mean of 0.1 at `nu = 1e-4` has `lmu = -745.1`),
#' where `dgamma()` is a point mass.
#'
#' @noRd
cmp_lw <- function(j, mu, nu, lmu, lgj = lgamma(j + 1)) {
  if (mu < 30) nu * (j * lmu - lgj - mu) else
    nu * stats::dgamma(mu, j + 1, log = TRUE)
}

#' The counts outside which the weights of the whole support are below
#' `exp(-50)` of the largest, as `c(lowest, highest)`.
#'
#' A Poisson log mass at `j` is at most `-mu D(j / mu)`, with
#' `D(r) = r log(r) - r + 1`, and at the mode at least that less 1, so
#' the ends solve `nu mu D(r) = 50 + nu`. Above the mode
#' `D(1 + x) >= x^2 / (2 + 2 x / 3)` puts the first guess past the root,
#' and Newton steps on the convex `D` come down to it without passing
#' it; below, `D(1 - x) >= x^2 / 2`. Where the rate is below 1 a weight
#' is at most `lambda^j` too, which is the nearer end where `nu` is small.
#' `exp(-50)` leaves the fourth moments their digits: the slowest
#' decay is a geometric one, whose terms past `exp(-50)` hold 5e-17 of
#' its fourth moment. Two counts more keep the digits of a second
#' statistic that is 0 at the counts 0 and 1, where all the mass is at 0.
#'
#' @noRd
cmp_support <- function(llam, lmu, mu, nu) {
  need <- 50 + nu
  top <- if (llam < 0) -need / llam else Inf
  bot <- 0
  if (mu > 1e-100) {
    q <- need / (nu * mu)
    r <- 1 + q / 3 + sqrt(q * (q / 9 + 2))
    for (i in 1:3) {
      lr <- log(r)
      r <- (r - 1 + q) / lr
    }
    top <- min(top, mu * r)
    bot <- max(0, floor(mu * (1 - sqrt(2 * q))))
  }
  c(bot, ceiling(top) + 2)
}

#' How far a sum over counts must reach from its start `s`, the largest
#' weight of its range, in one direction (`dir` +1 up, -1 down) and no
#' further than `lim`, so that the weights it leaves out total at most
#' `tol` of the weight at `s`.
#'
#' The ratio of neighboring weights falls away from the mode, so past a
#' count `J` the omitted weights are bounded by a geometric series at
#' the ratio `r` of the step out of `J`: `w_J r / (1 - r)` (Shmueli et al.
#' 2005, Appendix B). The bound is multiplied by
#' `(1 + (|J - s| + 1 / (1 - r)) / den)^4`, which covers the fourth
#' central moments the derivatives read when `den` is the spread of the
#' range. `J` starts from Newton steps toward the count where the weight
#' falls to `tol` and is pushed out until the bound holds.
#'
#' @noRd
cmp_reach <- function(s, lim, mu, lmu, nu, sig, den, dir, tol) {
  if (if (dir > 0) s >= lim else s <= lim) return(s)
  ltol <- log(tol)
  hs <- nu * (s * lmu - lgamma(s + 1))
  g <- function(x) nu * (x * lmu - lgamma(x + 1)) - hs
  # from beyond the continuous mode, which lies within half a count of
  # mu - 1/2, so that each Newton step on the concave log weight lands
  # past the target and the next comes back toward it
  if (dir > 0) {
    xm <- max(s, mu)
    x <- xm + 1 + sqrt(-2 * ltol) * sig
    for (i in 1:30) {
      gp <- nu * (lmu - digamma(x + 1))
      xn <- max(x + (g(x) - ltol) / max(-gp, 1e-300), xm + 1)
      done <- abs(xn - x) < 0.5
      x <- xn
      if (done) break
    }
    J <- min(ceiling(min(x, 4e15)), lim)
  } else {
    xm <- min(s, mu - 1)
    x <- max(xm - 1 - sqrt(-2 * ltol) * sig, lim)
    for (i in 1:30) {
      if (x <= lim) break
      gp <- nu * (lmu - digamma(x + 1))
      xn <- max(x - (g(x) - ltol) / max(gp, 1e-300), lim)
      done <- abs(xn - x) < 0.5
      x <- xn
      if (done) break
    }
    J <- max(floor(x), lim)
  }
  ws <- cmp_lw(s, mu, nu, lmu)
  repeat {
    if (if (dir > 0) J >= lim else J <= lim) break
    lr <- if (dir > 0) nu * (lmu - log(J + 1)) else nu * (log(J) - lmu)
    om <- -expm1(lr)
    lb <- cmp_lw(J, mu, nu, lmu) - ws + lr - log(om) +
      4 * log1p((abs(J - s) + 1 / om) / den)
    if (is.na(lb) || (lr < 0 && lb <= ltol)) break
    step <- ceiling(abs(J - s) / 2) + 1
    J <- if (dir > 0) min(J + step, lim) else max(J - step, lim)
  }
  J
}

#' `log(exp(a) + exp(b))`, `-Inf` where both are.
#'
#' @noRd
cmp_lse <- function(a, b) {
  m <- max(a, b)
  if (is.finite(m)) m + log1p(exp(-abs(a - b))) else m
}

#' The 16-point Gauss rule for a sum over the counts `0..N-1`, `N = 2^m`:
#' nodes `x` and weights `w` with `sum(w * f(x)) = sum(f(0:(N - 1)))` for
#' every polynomial `f` up to degree 31. The nodes are the eigenvalues of
#' the Jacobi matrix of the discrete Chebyshev polynomials (Golub and
#' Welsch 1969). Built on first use and kept for the session.
#'
#' @noRd
cmp_rule <- function(m, cache = compois_cache) {
  nm <- paste0("rule", m)
  if (is.null(cache[[nm]])) {
    N <- 2^m
    k <- 1:15
    J <- matrix(0, 16L, 16L)
    J[cbind(k, k + 1L)] <- J[cbind(k + 1L, k)] <-
      k / 2 * sqrt((N - k) * (N + k) / (4 * k^2 - 1))
    e <- eigen(J, symmetric = TRUE)
    assign(nm, list(x = e$values + (N - 1) / 2, w = N * e$vectors[1L, ]^2),
           envir = cache)
  }
  cache[[nm]]
}

#' Where to read the weights to sum them over the counts `lo..hi`: every
#' count, or past 512 of them the nodes of `cmp_rule()` on panels, as the
#' counts `j` and what each stands for, `w`.
#'
#' A panel is no longer than its distance to -1, where the log weight has
#' its nearest singularity, and than a drop of the weight by about `e^8`,
#' by its slope at the near end or its curvature. The rule is then exact
#' to rounding, and the number of nodes grows with the log of the number
#' of counts. Panels of 32 counts or fewer are taken in full.
#'
#' @noRd
cmp_grid <- function(lo, hi, lmu, nu) {
  if (hi - lo < 512) return(list(j = lo:hi, w = 1))
  j <- w <- list()
  x <- lo
  while (x <= hi) {
    i <- length(j) + 1L
    len <- min(x + 1, 8 / (nu * abs(lmu - log(x + 1))), 2 * sqrt((x + 1) / nu))
    m <- floor(log2(min(len, hi - x + 1)))
    if (m > 5) {
      r <- cmp_rule(m)
      j[[i]] <- x + r$x
      w[[i]] <- r$w
      x <- x + 2^m
    } else {
      j[[i]] <- x:min(x + 31, hi)
      w[[i]] <- rep(1, length(j[[i]]))
      x <- x + 32
    }
  }
  list(j = unlist(j), w = unlist(w))
}

#' The sum of the weights at the counts `j`, each standing for `w`
#' counts, with the joint cumulants of `(j, -lgamma(j + 1))` under them:
#' `ls`, the log of the sum of `exp(-nu mu) lambda^j / (j!)^nu`; `m`, the
#' means less the statistic at `mode`; and `k`, the cumulants of orders 2
#' to `order` as a list indexed by order, entry `c + 1` of order k with
#' `c` factors of the second statistic. `count_only = TRUE` gives the
#' count's own mean, variance and third cumulant in `k[[1]]`.
#'
#' `s` is the count with the largest weight. `keep = TRUE` returns the
#' counts and their weights over that of `s` too, as `j` and `e`, where
#' one count can hold more than `exp(-1)` of the mass: `cmp_row()` reads
#' the mass of the others from them.
#'
#' @noRd
cmp_sum <- function(j, w, s, mode, mu, lmu, nu, order,
                    count_only = FALSE, keep = FALSE) {
  second <- order > 0L && !count_only
  lgj <- if (second || mu < 30) {
    if (length(w) == 1L && j[length(j)] < 512) cmp_lfact[j + 1] else
      lgamma(j + 1)
  }
  ms <- cmp_lw(s, mu, nu, lmu)
  e <- w * exp(cmp_lw(j, mu, nu, lmu, lgj) - ms)
  S <- sum(e)
  out <- list(ls = ms + log(S))
  if (keep && S < 2.8) {
    out$j <- j
    out$e <- e
  }
  if (order < 1L) return(out)
  x <- j - mode
  m1 <- sum(e * x) / S
  x <- x - m1
  xx <- e * x * x
  if (count_only) {
    out$k <- list(c(m1 + mode, sum(xx) / S, sum(xx * x) / S))
    return(out)
  }
  y <- lgamma(mode + 1) - lgj
  m2 <- sum(e * y) / S
  out$m <- c(m1, m2)
  if (order < 2L) return(out)
  y <- y - m2
  xy <- e * x * y
  yy <- e * y * y
  v <- c(sum(xx), sum(xy), sum(yy)) / S
  out$k <- list(NULL, v)
  if (order > 2L) {
    out$k[[3L]] <- c(sum(xx * x), sum(xx * y), sum(yy * x), sum(yy * y)) / S
  }
  if (order > 3L) {
    x2 <- x * x
    y2 <- y * y
    out$k[[4L]] <- c(sum(xx * x2), sum(xy * x2), sum(xx * y2), sum(xy * y2),
                     sum(yy * y2)) / S -
      c(3 * v[1L] * v[1L], 3 * v[1L] * v[2L], v[1L] * v[3L] + 2 * v[2L]^2,
        3 * v[3L] * v[2L], 3 * v[3L] * v[3L])
  }
  out
}

#' `cmp_sum()` over the whole support.
#'
#' Where the weights have died out before the count 0, the sum is the
#' trapezoidal rule at step 1 of a smooth function on the line, and so is
#' the sum of every `h`-th term, times `h`. For a spread of `sig` counts
#' the two differ by `2 exp(-2 (pi sig / h)^2)` of the sum (Trefethen and
#' Weideman 2014), 2e-22 at `sig / h = 1.6`, the least allowed here. That
#' holds the number of terms to about 70 at any spread. A support that
#' reaches 0 has a corner there, and is summed on `cmp_grid()`.
#'
#' @noRd
cmp_all <- function(llam, lmu, mu, nu, order, count_only = FALSE,
                    keep = FALSE) {
  mode <- floor(mu)
  r <- cmp_support(llam, lmu, mu, nu)
  if (r[1L] > 0) {
    h <- max(1, floor(sqrt(mu / nu) / 1.6))
    g <- list(j = mode + h * (-((mode - r[1L]) %/% h):((r[2L] - mode) %/% h)),
              w = h)
  } else g <- cmp_grid(0, r[2L], lmu, nu)
  cmp_sum(g$j, g$w, mode, mode, mu, lmu, nu, order, count_only, keep)
}

#' `cmp_all()` with its terms, kept for the next row at the same
#' `(llam, nu)`: the CDF and the survivor of one row, the reverse pass of
#' the rate solve and the mass at its solution, and the rows of one group
#' or one factor level all read the same sums. The slot is a hash of the
#' two numbers and the sums are checked against them with
#' `identical()`, so a collision costs a recomputation, never a wrong
#' value.
#'
#' @noRd
cmp_all_kept <- function(llam, lmu, mu, nu, order, cache = compois_cache) {
  if (is.null(cache$all)) {
    cache$all <- new.env(hash = TRUE, parent = emptyenv(), size = 2^12)
  }
  key <- as.character(floor((abs(llam) * 1048583 + nu * 786433) %% 16384))
  at <- c(llam, nu)
  e <- cache$all[[key]]
  if (is.null(e) || e$order < order || !identical(e$at, at)) {
    e <- list(at = at, order = order,
              sum = cmp_all(llam, lmu, mu, nu, order, keep = TRUE))
    assign(key, e, envir = cache$all)
  }
  e$sum
}

#' The COM-Poisson sums of one row, on doubles.
#'
#' The weights are `lambda^j / (j!)^nu` with `log(lambda) = llam`, and
#' the range is the counts `lo..hi` (`hi < 0` for no top). `kind = 0`
#' gives the log probability of the range, `kind = 1` the log of the sum
#' over the whole support, the log normalizing constant. With
#' `order > 0` the derivatives in `(llam, nu)` follow, order k a vector
#' of k + 1 (entry `c + 1` differentiated `c` times in `nu`): for
#' `kind = 1` the cumulants of the whole distribution, for `kind = 0`
#' those of the range less the whole distribution's.
#'
#' The range is summed from its largest weight outward until the bound of
#' `cmp_reach()` puts what it leaves out below `2^-60` of that weight, so
#' the value is exact to rounding. Where the range holds most of the
#' mass, the counts below and above it are summed too, and the value is
#' read from them, so a probability near 1 keeps the digits of its log.
#' A mode above `1e9` is `NaN` with `limit = TRUE`. A range with no whole
#' count in it has probability 0.
#'
#' @noRd
cmp_row <- function(llam, nu, lo, hi, kind, order = 0L, tol = 2^-60) {
  out <- list(val = NaN, der = lapply(seq_len(order),
                                      function(k) rep(NaN, k + 1L)),
              limit = FALSE)
  if (!(is.finite(llam) && is.finite(nu) && nu > 0 && is.finite(lo) &&
        lo >= 0 && !is.na(hi))) {
    return(out)
  }
  lo <- ceiling(lo)
  if (hi >= 0) {
    hi <- floor(hi)
    if (hi < lo) {
      out$val <- -Inf
      out$der <- lapply(out$der, function(v) 0 * v)
      return(out)
    }
  }
  lmu <- llam / nu
  mu <- exp(lmu)
  if (!(mu <= 1e9)) {
    out$limit <- TRUE
    return(out)
  }
  mode <- floor(mu)
  if (kind == 0 && lo == 0 && hi < 0) {
    out$val <- 0
    out$der <- lapply(out$der, function(v) 0 * v)
    return(out)
  }
  all <- cmp_all_kept(llam, lmu, mu, nu, order)
  if (kind == 1) {
    out$val <- all$ls + nu * mu
    if (order > 0L) {
      out$der <- all$k %||% list()
      out$der[[1L]] <- all$m + c(mode, -lgamma(mode + 1))
    }
    return(out)
  }
  # the counts a..b, summed out from the largest weight among them
  piece <- function(a, b, order) {
    s <- min(max(mode, a), b)
    sig <- 1 / sqrt(nu * trigamma(mode + 1))
    den <- if (s == mode) 1 + sig else 1
    g <- cmp_grid(cmp_reach(s, a, mu, lmu, nu, sig, den, -1, tol),
                  cmp_reach(s, b, mu, lmu, nu, sig, den, 1, tol), lmu, nu)
    cmp_sum(g$j, g$w, s, mode, mu, lmu, nu, order)
  }
  one <- lo == hi
  if (hi < 0) hi <- Inf
  r <- if (one) {
    list(ls = cmp_lw(lo, mu, nu, lmu),
         m = c(lo - mode, lgamma(mode + 1) - lgamma(lo + 1)))
  } else piece(lo, hi, order)
  out$val <- r$ls - all$ls
  if (out$val > -1) {
    rest <- if (one && !is.null(all$e)) {
      sum(all$e[all$j != lo]) * exp(cmp_lw(mode, mu, nu, lmu) - r$ls)
    } else {
      (if (lo > 0) exp(piece(0, lo - 1, 0L)$ls - r$ls) else 0) +
        (if (hi < Inf) exp(piece(hi + 1, Inf, 0L)$ls - r$ls) else 0)
    }
    out$val <- -log1p(rest)
  }
  if (order > 0L) out$der[[1L]] <- r$m - all$m
  for (k in seq_len(order)[-1L]) {
    out$der[[k]] <- if (one) -all$k[[k]] else r$k[[k]] - all$k[[k]]
  }
  out
}

#' `cmp_row()` over rows, on doubles: the values, the derivatives of
#' orders 1 to `order` as matrices of k + 1 columns, and which rows
#' passed the sums' limit.
#'
#' @noRd
cmp_sums <- function(llam, nu, lo, hi, kind, order = 0L) {
  n <- max(length(llam), length(nu), length(lo), length(hi), length(kind))
  llam <- rep_len(as.numeric(llam), n)
  nu <- rep_len(as.numeric(nu), n)
  lo <- rep_len(as.numeric(lo), n)
  hi <- rep_len(as.numeric(hi), n)
  kind <- rep_len(as.numeric(kind), n)
  val <- numeric(n)
  der <- lapply(seq_len(order), function(k) matrix(NaN, n, k + 1L))
  limit <- logical(n)
  for (i in seq_len(n)) {
    r <- cmp_row(llam[i], nu[i], lo[i], hi[i], kind[i], order)
    val[i] <- r$val
    for (k in seq_len(order)) der[[k]][i, ] <- r$der[[k]]
    limit[i] <- r$limit
  }
  list(val = val, der = der, limit = limit)
}

#' Warn, once per call, of rows past the COM-Poisson sums' limit.
#'
#' @noRd
cmp_limit_warning <- function(limit) {
  if (any(limit)) {
    frm_warning(sum(limit), " COM-Poisson row(s) are past the limit of ",
                "the sums, a mode of 1e9, and have a log-likelihood of NaN",
                call. = FALSE)
  }
}

#' Fresh ids for `n` nodes. Every node on a tape carries one as data, and
#' its cached sums sit in the slot of that id, checked against the input
#' with `identical()`: two nodes that share an id cost a recomputation,
#' never a wrong value. The counter wraps at 2e5, and the slots are
#' emptied then, which bounds the cache.
#'
#' @noRd
cmp_ids <- function(n, cache = compois_cache) {
  start <- cache$next_id %||% 0
  if (start + n > 2e5) {
    start <- 0
    cache$slots <- NULL
  }
  cache$next_id <- start + n
  start + seq_len(n)
}

#' The slot of id `id`, in an environment keyed by the id's digits.
#'
#' @noRd
cmp_slots <- function(cache = compois_cache) {
  s <- cache$slots
  if (is.null(s)) {
    s <- new.env(hash = TRUE, parent = emptyenv())
    cache$slots <- s
  }
  s
}

#' The value (`k = 0`) or the derivatives of order `k` of one row's sums
#' at the packed input `x` (`llam`, `nu`, `lo`, `hi`, `kind`, node id),
#' from the node's slot when the same input was evaluated there before,
#' so the result depends on the input alone. One order more than asked
#' is computed, because the reverse pass that follows a forward pass
#' reads it at the same input; and as many as any call has asked for in
#' the last 1e5 rows computed, because a Laplace fit asks for the
#' Hessian and its derivative at every inner step, and each order
#' computed late is another pass over the terms.
#'
#' @noRd
cmp_level <- function(x, k) {
  asked <- compois_cache$asked %||% 0L
  if (k >= asked) {
    compois_cache$asked <- asked <- k
    compois_cache$age <- 0L
  }
  slots <- cmp_slots()
  key <- as.character(x[6L])
  e <- slots[[key]]
  if (is.null(e) || e$order < k || !identical(e$x, x)) {
    compois_cache$age <- compois_cache$age + 1L
    if (compois_cache$age > 1e5) {
      compois_cache$asked <- asked <- k
      compois_cache$age <- 0L
    }
    ord <- min(4L, max(k + 1L, asked))
    r <- cmp_row(x[1L], x[2L], x[3L], x[4L], x[5L], ord)
    e <- list(x = x, order = ord, val = r$val, der = r$der)
    assign(key, e, envir = slots)
  }
  if (k == 0L) e$val else e$der[[k]]
}

#' The reverse pass of the atomic of order `k`: the adjoint in `llam`
#' and `nu` from the atomic of order `k + 1`, whose entry `c` is the
#' derivative of entry `c` in `llam` and of entry `c - 1` in `nu`. The
#' bounds, the kind and the id are data and have none. Built from
#' atomics and arithmetic only, so that RTMB tapes it for the next order.
#'
#' @noRd
cmp_level_df <- function(k) {
  above <- paste0("level", k + 1L)
  i <- seq_len(k + 1L)
  function(x, y, dy) {
    if (k >= 4L) {
      frm_stop("Derivatives of the COM-Poisson sums stop at the fourth ",
               "order", call. = FALSE)
    }
    # the lookup first: this runs at every node of a reverse sweep
    D <- (compois_cache[[above]] %||% cmp_atomic(k + 1L))(x)
    c(sum(dy * D[i]), sum(dy * D[i + 1L]), 0 * x[3:6])
  }
}

#' The atomic of order `k` for one row, built on first use and kept for
#' the session.
#'
#' @noRd
cmp_atomic <- function(k) {
  nm <- paste0("level", k)
  if (is.null(compois_cache[[nm]])) {
    assign(nm, RTMB::ADjoint(function(x) cmp_level(x, k), cmp_level_df(k),
                             name = paste0("compois_", nm)),
           envir = compois_cache)
  }
  compois_cache[[nm]]
}

#' One atomic node per row: `f` of the row's packed input, `c()` of the
#' results.
#'
#' @noRd
cmp_by_row <- function(f, cols) {
  n <- length(cols[[1L]])
  out <- vector("list", n)
  for (i in seq_len(n)) {
    out[[i]] <- f(do.call(c, lapply(cols, function(v) v[i])))
  }
  do.call(c, out)
}

#' The value of `cmp_row()` at one row per entry, on the tape when `llam`
#' or `nu` is on it and on doubles otherwise. `lo`, `hi` and `kind` are
#' data.
#'
#' @noRd
cmp_eval <- function(llam, nu, lo, hi, kind) {
  n <- max(length(llam), length(nu), length(lo), length(hi))
  dat <- function(v) rep_len(as.numeric(v), n)
  if (!inherits(llam, "advector") && !inherits(nu, "advector")) {
    r <- cmp_sums(dat(llam), dat(nu), dat(lo), dat(hi), dat(kind))
    cmp_limit_warning(r$limit)
    return(r$val)
  }
  nu <- cdf_rows(nu, n)
  # on the tape both, so that c() dispatches to RTMB's method
  llam <- cdf_rows(llam, n) + 0 * nu
  cmp_by_row(cmp_atomic(0L),
             list(llam, nu, dat(lo), dat(hi), dat(kind), cmp_ids(n)))
}

#' The COM-Poisson log mass at the count `y` from the log rate `llam`
#' and the dispersion `nu`. A count that is not a whole number has mass
#' 0, with one warning per call.
#'
#' @noRd
cmp_lpmf <- function(y, llam, nu) {
  frac <- is.finite(y) & y != floor(y)
  if (any(frac)) {
    frm_warning(sum(frac), " COM-Poisson count(s) are not whole numbers ",
                "and have probability 0", call. = FALSE)
  }
  cmp_eval(llam, nu, y, y, 0)
}

#' The COM-Poisson log normalizing constant `log sum lambda^j / (j!)^nu`.
#'
#' @noRd
cmp_logz <- function(llam, nu) cmp_eval(llam, nu, 0, -1, 1)

#' The COM-Poisson log CDF and log survivor at `q` (data), each summed
#' over its own range, so either keeps its digits where it is the small
#' tail. `q` is read as `floor(q)`, as for any count distribution. A row
#' below the support has `log F = -Inf`, `log S = 0`.
#'
#' @noRd
cmp_cdf_log <- function(q, llam, nu) {
  n <- max(length(q), length(llam), length(nu))
  q <- rep_len(q, n)
  below <- q < 0
  qc <- floor(pmax(q, 0))
  llam <- cdf_rows(llam, n)
  nu <- cdf_rows(nu, n)
  v <- cmp_eval(c(llam, llam), c(nu, nu), c(numeric(n), qc + 1),
                c(qc, rep(-1, n)), 0)
  i <- seq_len(n)
  cdf_edges(list(lF = v[i], lS = v[n + i]), below)
}

#' The largest mean the sums reach: the mean at a mode of 1e9 is
#' `1e9 - (1 - 1 / nu) / 2` to within `1e-9` (Gaunt et al. 2019), so a
#' mean more than one count below it has its mode below 1e9.
#'
#' @noRd
cmp_mean_limit <- function(nu) 1e9 - (1 - 1 / nu) / 2 - 1

#' The log rate `llam` that puts the COM-Poisson mean at `exp(lmean)`,
#' on doubles, for one row.
#'
#' `E[Y]` increases with `llam`, so the solve keeps a bracket of the
#' root, and its steps are Newton's on `log E[Y]`, whose derivative in
#' `llam` is `Var(Y) / E[Y]`, with the second-order term the third
#' cumulant gives (Chebyshev's method). They are held to `max(nu, 1/2)`
#' (a change of at most a factor `e` in a large mode) and replaced by the
#' bracket's midpoint where they leave it. It always starts from the same
#' first guess, so the result is a function of `(lmean, nu)` alone. The
#' error after a step is about its cube, on the scale where the cumulants
#' change, `1 / sd(Y)`, so a step below `3e-6` of that is the last. Where
#' `nu` is large and the mean near a whole number, `E[Y]` is a staircase
#' in `llam`, flat to double precision over a long stretch: the solve
#' stops where the mean equals its target in doubles, which fixes the
#' rate only to that precision. `NaN` where it does not converge in 500
#' steps, a parameter is off the support, or the mean is past the
#' largest the sums reach (`limit = TRUE`).
#'
#' @noRd
cmp_solve1 <- function(lmean, nu) {
  if (!(is.finite(lmean) && is.finite(nu) && nu > 0)) {
    return(list(llam = NaN, limit = FALSE))
  }
  m <- exp(lmean)
  if (!(m <= cmp_mean_limit(nu))) return(list(llam = NaN, limit = TRUE))
  # the large-mode mean is about mu - (1 - 1/nu) / 2 -
  # (1 - 1/nu^2) / (24 mu) (Gaunt et al. 2019); a small mean is about
  # lambda whatever nu; and where nu is so small that the first does not
  # hold, the weights are about geometric, of mean lambda / (1 - lambda)
  mu0 <- m + (1 - 1 / nu) / 2 + (1 - 1 / nu^2) / (24 * m)
  x <- if (m < 1) lmean else if (mu0 > m / 2) nu * log(mu0) else
    log(m / (1 + m))
  lim <- max(nu, 0.5)
  xmax <- nu * log(1e9)
  a <- -Inf
  b <- Inf
  for (it in 1:500) {
    mu <- exp(x / nu)
    # a mode past the sums' limit is a rate too large
    k <- if (mu <= 1e9) {
      cmp_all(x, x / nu, mu, nu, 1L, count_only = TRUE)$k[[1L]]
    } else rep(Inf, 3L)
    E <- k[1L]
    f <- log(E) - lmean
    if (f == 0) return(list(llam = x, limit = FALSE))
    if (f < 0) a <- x else b <- x
    d1 <- k[2L] / E
    d <- -f / d1
    if (!is.finite(d)) d <- -sign(f) * Inf
    curve <- (k[3L] / E - d1^2) / (2 * d1) * d
    step <- if (is.finite(curve) && abs(curve) < 0.5) d * (1 - curve) else d
    if (is.finite(d) && abs(d) * max(1, sqrt(k[2L])) < 3e-6) {
      return(list(llam = x + step, limit = FALSE))
    }
    step <- max(min(step, lim), -lim)
    xn <- x + step
    if (!(xn > a && xn < b) && is.finite(a) && is.finite(b)) {
      xn <- (a + b) / 2
    }
    # the support ends where the mode passes 1e9
    if (xn > xmax) xn <- if (is.finite(a)) (max(a, x) + xmax) / 2 else xmax
    tiny <- 1e-12 * max(1, abs(xn))
    done <- abs(xn - x) <= tiny || (b - a) <= tiny
    x <- xn
    if (done) return(list(llam = x, limit = FALSE))
  }
  list(llam = NaN, limit = FALSE)
}

#' `cmp_solve1()` over rows, with one warning for rows past the limit.
#'
#' @noRd
cmp_solve <- function(lmean, nu) {
  n <- max(length(lmean), length(nu))
  lmean <- rep_len(as.numeric(lmean), n)
  nu <- rep_len(as.numeric(nu), n)
  out <- numeric(n)
  limit <- logical(n)
  for (i in seq_len(n)) {
    r <- cmp_solve1(lmean[i], nu[i])
    out[i] <- r$llam
    limit[i] <- r$limit
  }
  cmp_limit_warning(limit)
  out
}

#' `cmp_solve1()` for the tape, one atomic node per row: the log rate at
#' `(lmean, nu)`, whose derivatives come from the implicit function
#' `E[Y](llam, nu) = exp(lmean)`: `exp(lmean) / Var(Y)` in `lmean` and
#' `-Cov(Y, -lgamma(Y + 1)) / Var(Y)` in `nu`, both read from the
#' atomic of order 2 at the solution, so the higher orders follow.
#'
#' @noRd
cmp_loglambda <- function(lmean, nu) {
  n <- max(length(lmean), length(nu))
  if (!inherits(lmean, "advector") && !inherits(nu, "advector")) {
    return(cmp_solve(lmean, nu))
  }
  if (is.null(compois_cache$solve)) {
    # input: lmean, nu, the node's id, and the id of the order-2 node its
    # reverse pass reads
    assign("solve", RTMB::ADjoint(
      function(x) {
        slots <- cmp_slots()
        key <- as.character(x[3L])
        e <- slots[[key]]
        if (is.null(e) || !identical(e$x, x[1:2])) {
          e <- list(x = x[1:2], llam = cmp_solve1(x[1L], x[2L])$llam)
          assign(key, e, envir = slots)
        }
        e$llam
      },
      function(x, y, dy) {
        nu <- x[2L]
        K <- cmp_atomic(2L)(c(y, nu, 0 * nu, 0 * nu - 1, 0 * nu + 1,
                              0 * nu + x[4L]))
        c(dy * exp(x[1L]) / K[1L], -dy * K[2L] / K[1L], 0 * x[3:4])
      }, name = "compois_loglambda"), envir = compois_cache)
  }
  nu <- cdf_rows(nu, n)
  cmp_by_row(compois_cache$solve, list(cdf_rows(lmean, n) + 0 * nu, nu,
                                       cmp_ids(n), cmp_ids(n)))
}

#' The response check of both COM-Poisson families: counts, and below
#' the largest mode the sums reach, so that a fit past it stops at once
#' and says why rather than in the optimizer.
#'
#' @noRd
cmp_valid_y <- function(name) {
  force(name)
  check <- count_y(name)
  function(y, aterms) {
    check(y, aterms)
    if (any(y >= 1e9)) {
      frm_stop(name, ": counts must be below 1e9, the largest mode the ",
               "COM-Poisson sums reach", call. = FALSE)
    }
  }
}
