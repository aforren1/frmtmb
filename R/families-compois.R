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

#' Log weights of the counts `j`, `nu * log dpois(j, mu)` with
#' `log(mu) = lmu`. This is `j log(lambda) - nu lgamma(j + 1) - nu mu`;
#' `dpois()` forms it without the cancellation of `j log(lambda)` against
#' `nu lgamma(j + 1)`, so a weight keeps its relative precision at a
#' large mode. Below a mode of 1 the two terms have one sign and do not
#' cancel, and there the sum is written out: `mu = exp(lmu)` underflows
#' to 0 from `lmu = -745` (a mean of 0.1 at `nu = 1e-4` has
#' `lmu = -745.1`), where `dpois(j, 0)` is a point mass at 0.
#'
#' @noRd
cmp_lw <- function(j, mu, nu, lmu) {
  if (mu < 1) nu * (j * lmu - lgamma(j + 1) - mu) else
    nu * stats::dpois(j, mu, log = TRUE)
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

#' The (a, b) pairs of the central moments of orders 2 to 4, `a` factors
#' of the count and `b` of `-lgamma(count + 1)`, in the column order of
#' `cmp_row()`'s derivatives.
#'
#' @noRd
cmp_ab <- list(c(2, 0), c(1, 1), c(0, 2),
               c(3, 0), c(2, 1), c(1, 2), c(0, 3),
               c(4, 0), c(3, 1), c(2, 2), c(1, 3), c(0, 4))

#' Sums over one block of terms of the weights `e` times the products
#' `e1^a e2^b` of `cmp_ab` up to order `order`.
#'
#' @noRd
cmp_products <- function(e, e1, e2, order) {
  m <- c(3L, 7L, 12L)[order - 1L]
  pa <- list(e)
  for (a in seq_len(order)) pa[[a + 1L]] <- pa[[a]] * e1
  vapply(cmp_ab[seq_len(m)], function(v) {
    w <- pa[[v[1L] + 1L]]
    for (i in seq_len(v[2L])) w <- w * e2
    sum(w)
  }, 0)
}

#' Joint cumulants of orders 2 to `order` from the central moments `mom`
#' (in `cmp_ab` order, already divided by the total weight), as a list
#' indexed by order.
#'
#' @noRd
cmp_kappa <- function(mom, order) {
  out <- list()
  if (order >= 2L) out[[2L]] <- mom[1:3]
  if (order >= 3L) out[[3L]] <- mom[4:7]
  if (order >= 4L) {
    m20 <- mom[1L]
    m11 <- mom[2L]
    m02 <- mom[3L]
    out[[4L]] <- c(mom[8L] - 3 * m20^2, mom[9L] - 3 * m20 * m11,
                   mom[10L] - m20 * m02 - 2 * m11^2, mom[11L] - 3 * m02 * m11,
                   mom[12L] - 3 * m02^2)
  }
  out
}

#' The COM-Poisson sums of one row, on doubles.
#'
#' The weights are `lambda^j / (j!)^nu` with `log(lambda) = llam`, and
#' the range is the counts `lo..hi` (`hi < 0` for no top). `kind = 0`
#' gives the log probability of the range, `kind = 1` the log of its
#' sum, which over `0..Inf` is the log normalizing constant. With
#' `order > 0` the derivatives in `(llam, nu)` follow, order k a vector
#' of k + 1 (entry `c + 1` differentiated `c` times in `nu`): for
#' `kind = 1` the cumulants of the range, for `kind = 0` those less the
#' whole distribution's. `count_only = TRUE`, for the whole support,
#' gives the mean and variance of the count alone (entry 1 of orders 1
#' and 2), which is what the mean form's rate solve reads.
#'
#' The range and the counts below and above it are summed apart, each
#' from its largest weight outward until the bound of `cmp_reach()` puts
#' what it leaves out below `2^-60` of that weight, so the value is
#' exact to rounding and a small probability keeps its digits on either
#' side of the mode. The terms are taken `block` at a time, so memory
#' does not grow with the spread; past `cap` terms, or a mode above
#' `1e9`, the row is `NaN` with `limit = TRUE`. A range with no whole
#' count in it has probability 0.
#'
#' @noRd
cmp_row <- function(llam, nu, lo, hi, kind, order = 0L, count_only = FALSE,
                    tol = 2^-60, cap = 2^24, block = 2^16) {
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
  sig <- 1 / sqrt(nu * trigamma(mode + 1))
  # the pieces: the range itself, the counts below it, the counts above
  a <- c(lo, if (lo > 0) 0, if (hi >= 0) hi + 1)
  b <- c(if (hi < 0) Inf else hi, if (lo > 0) lo - 1, if (hi >= 0) Inf)
  np <- length(a)
  s <- pmin(pmax(mode, a), b)
  L <- R <- s
  for (p in seq_len(np)) {
    den <- if (s[p] == mode) 1 + sig else 1
    L[p] <- cmp_reach(s[p], a[p], mu, lmu, nu, sig, den, -1, tol)
    R[p] <- cmp_reach(s[p], b[p], mu, lmu, nu, sig, den, 1, tol)
  }
  if (sum(R - L + 1) > cap) {
    out$limit <- TRUE
    return(out)
  }
  ms <- vapply(seq_len(np), function(p) cmp_lw(s[p], mu, nu, lmu), 0)
  lg0 <- lgamma(mode + 1)
  need_all <- kind == 0 && np > 1L
  first <- order >= 1L
  second <- !count_only
  # the terms of piece p from count j0, at most `block` of them
  terms <- function(p, j0) {
    j <- seq(j0, min(j0 + block - 1, R[p]))
    e <- exp(cmp_lw(j, mu, nu, lmu) - ms[p])
    list(e = e, d1 = j - mode,
         d2 = if (first && second) lg0 - lgamma(j + 1) else 0)
  }
  starts <- lapply(seq_len(np), function(p) seq(L[p], R[p], by = block))
  hold <- sum(R - L + 1) <= block
  kept <- vector("list", np)
  S0 <- S1 <- S2 <- numeric(np)
  for (p in seq_len(np)) {
    for (j0 in starts[[p]]) {
      t <- terms(p, j0)
      if (hold) kept[[p]] <- t
      S0[p] <- S0[p] + sum(t$e)
      if (first && (p == 1L || need_all)) {
        S1[p] <- S1[p] + sum(t$e * t$d1)
        if (second) S2[p] <- S2[p] + sum(t$e * t$d2)
      }
    }
  }
  ls <- ms + log(S0)
  lin <- ls[1L]
  lout <- -Inf
  for (p in seq_len(np)[-1L]) lout <- cmp_lse(lout, ls[p])
  out$val <- if (kind == 0) {
    if (is.finite(lout)) {
      d <- lout - lin
      -(max(d, 0) + log1p(exp(-abs(d))))
    } else 0
  } else lin + nu * mu
  if (!first) return(out)
  get <- function(p, j0) if (hold) kept[[p]] else terms(p, j0)
  m_in <- c(S1[1L], S2[1L]) / S0[1L]
  if (count_only) {
    out$der[[1L]] <- c(m_in[1L] + mode, NaN)
    if (order >= 2L) {
      v <- 0
      for (j0 in starts[[1L]]) {
        t <- get(1L, j0)
        e1 <- t$d1 - m_in[1L]
        v <- v + sum(t$e * e1 * e1)
      }
      out$der[[2L]] <- c(v / S0[1L], NaN, NaN)
    }
    return(out)
  }
  # the whole support's weights per piece, and its means
  if (need_all) {
    lall <- cmp_lse(lin, lout)
    W <- exp(ls - lall)
    m_all <- c(sum(W * S1 / S0), sum(W * S2 / S0))
  }
  k_in <- k_all <- list()
  if (order >= 2L) {
    mom_in <- mom_all <- 0
    for (p in seq_len(np)) {
      if (p > 1L && !need_all) break
      for (j0 in starts[[p]]) {
        t <- get(p, j0)
        if (p == 1L) {
          mom_in <- mom_in + cmp_products(t$e, t$d1 - m_in[1L],
                                          t$d2 - m_in[2L], order) / S0[1L]
        }
        if (need_all) {
          mom_all <- mom_all + W[p] / S0[p] *
            cmp_products(t$e, t$d1 - m_all[1L], t$d2 - m_all[2L], order)
        }
      }
    }
    k_in <- cmp_kappa(mom_in, order)
    if (need_all) k_all <- cmp_kappa(mom_all, order)
  }
  for (k in seq_len(order)) {
    out$der[[k]] <- if (k == 1L) {
      if (kind == 0) {
        if (need_all) m_in - m_all else c(0, 0)
      } else c(m_in[1L] + mode, m_in[2L] - lg0)
    } else if (kind == 0) {
      if (need_all) k_in[[k]] - k_all[[k]] else 0 * k_in[[k]]
    } else k_in[[k]]
  }
  out
}

#' `cmp_row()` over rows, on doubles: the values, the derivatives of
#' orders 1 to `order` as matrices of k + 1 columns, and which rows
#' passed the sums' limit.
#'
#' @noRd
cmp_sums <- function(llam, nu, lo, hi, kind, order = 0L,
                     count_only = FALSE) {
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
    r <- cmp_row(llam[i], nu[i], lo[i], hi[i], kind[i], order, count_only)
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
                "the sums (a mode above 1e9, or more than 2^24 terms, at a ",
                "dispersion near 1e-6 or below) and have a log-likelihood ",
                "of NaN", call. = FALSE)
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
#' the last 1e5 calls, because a Laplace fit asks for the Hessian and
#' its derivative at every inner step, and each order computed late is
#' another pass over the terms.
#'
#' @noRd
cmp_level <- function(x, k) {
  asked <- compois_cache$asked %||% 0L
  age <- compois_cache$age %||% 0L
  if (k >= asked || age > 1e5) {
    asked <- k
    age <- 0L
  } else {
    age <- age + 1L
  }
  compois_cache$asked <- asked
  compois_cache$age <- age
  slots <- cmp_slots()
  key <- as.character(x[6L])
  input <- x[1:5]
  e <- slots[[key]]
  if (is.null(e) || e$order < k || !identical(e$x, input)) {
    ord <- min(4L, max(k + 1L, asked))
    r <- cmp_row(x[1L], x[2L], x[3L], x[4L], x[5L], ord)
    e <- list(x = input, order = ord, val = r$val, der = r$der)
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
  force(k)
  function(x, y, dy) {
    if (k >= 4L) {
      frm_stop("Derivatives of the COM-Poisson sums stop at the fourth ",
               "order", call. = FALSE)
    }
    D <- cmp_atomic(k + 1L)(x)
    dl <- 0
    dn <- 0
    for (c in 0:k) {
      dl <- dl + dy[c + 1L] * D[c + 1L]
      dn <- dn + dy[c + 1L] * D[c + 2L]
    }
    c(dl, dn, 0 * x[3:6])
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
#' `llam` is `Var(Y) / E[Y]`, held to `max(nu, 1/2)` (a change of at most
#' a factor `e` in a large mode) and replaced by the bracket's midpoint
#' where they leave it. It always starts from the same first guess, so
#' the result is a function of `(lmean, nu)` alone. A step below `1e-12`
#' of `llam` is the last: the error after it is about its square. Where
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
  # the large-mode mean is about mode - (1 - 1/nu) / 2; a small mean is
  # about lambda whatever nu; and where nu is so small that the first
  # does not hold, the weights are about geometric, of mean
  # lambda / (1 - lambda)
  mu0 <- m + (1 - 1 / nu) / 2
  x <- if (m < 1) lmean else if (mu0 > m / 2) nu * log(mu0) else
    log(m / (1 + m))
  lim <- max(nu, 0.5)
  xmax <- nu * log(1e9)
  a <- -Inf
  b <- Inf
  for (it in 1:500) {
    r <- cmp_row(x, nu, 0, -1, 1, 2L, count_only = TRUE)
    E <- r$der[[1L]][1L]
    V <- r$der[[2L]][1L]
    # a sum past its term cap (a mode far above the mean) is NaN: a rate
    # too large
    f <- log(E) - lmean
    if (is.na(f)) f <- Inf
    if (f == 0) return(list(llam = x, limit = FALSE))
    if (f < 0) a <- x else b <- x
    step <- -f * E / V
    if (!is.finite(step)) step <- -sign(f) * Inf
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
