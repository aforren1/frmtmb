# The Conway-Maxwell-Poisson normalizing constant and its tail sums,
# frmtmb's own. Both COM-Poisson families read these instead of
# RTMB::dcompois() and dcompois2(), whose constant is a Laplace
# approximation where the mode passes 100 (up to 1.9e-6 too large on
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

#' The cache of the COM-Poisson atomics and of their last evaluations.
#'
#' An atomic's reverse pass reads the derivatives of the same rows at
#' the same input as the forward pass just before it, so the sums are
#' computed once for both and kept here for the most recent inputs.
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
  n <- max(length(j), length(mu), length(nu), length(lmu))
  j <- rep_len(j, n)
  mu <- rep_len(mu, n)
  nu <- rep_len(nu, n)
  lmu <- rep_len(lmu, n)
  out <- numeric(n)
  lo <- mu < 1
  i <- which(lo)
  out[i] <- nu[i] * (j[i] * lmu[i] - lgamma(j[i] + 1) - mu[i])
  i <- which(!lo)
  out[i] <- nu[i] * stats::dpois(j[i], mu[i], log = TRUE)
  out
}

#' How far a sum over counts must reach from its start `s`, the largest
#' weight of its range, in one direction (`dir` +1 up, -1 down) and no
#' further than `lim`, so that the weights it leaves out total at most
#' `tol` of the weight at `s`.
#'
#' The ratio of neighbouring weights falls away from the mode, so past a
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
  out <- s
  act <- which(if (dir > 0) s < lim else s > lim)
  if (!length(act)) return(out)
  s <- s[act]
  lim <- lim[act]
  mu <- mu[act]
  lmu <- lmu[act]
  nu <- nu[act]
  ltol <- log(tol)
  hs <- nu * (s * lmu - lgamma(s + 1))
  g <- function(x) nu * (x * lmu - lgamma(x + 1)) - hs
  # from beyond the continuous mode, which lies within half a count of
  # mu - 1/2, so that each Newton step on the concave log weight lands
  # past the target and the next comes back toward it
  if (dir > 0) {
    xm <- pmax(s, mu)
    x <- xm + 1 + sqrt(-2 * ltol) * sig[act]
    for (i in 1:12) {
      gp <- nu * (lmu - digamma(x + 1))
      x <- pmax(x + (g(x) - ltol) / pmax(-gp, 1e-300), xm + 1)
    }
    J <- pmin(ceiling(pmin(x, 4e15)), lim)
  } else {
    xm <- pmin(s, mu - 1)
    x <- pmax(xm - 1 - sqrt(-2 * ltol) * sig[act], lim)
    for (i in 1:12) {
      inside <- x > lim
      gp <- nu * (lmu - digamma(x + 1))
      x <- ifelse(inside, pmax(x - (g(x) - ltol) / pmax(gp, 1e-300), lim), x)
    }
    J <- pmax(floor(x), lim)
  }
  repeat {
    open <- if (dir > 0) J < lim else J > lim
    lr <- if (dir > 0) nu * (lmu - log(J + 1)) else nu * (log(J) - lmu)
    om <- -expm1(lr)
    lb <- cmp_lw(J, mu, nu, lmu) - cmp_lw(s, mu, nu, lmu) + lr - log(om) +
      4 * log1p((abs(J - s) + 1 / om) / den[act])
    bad <- open & !(lr < 0 & lb <= ltol)
    bad[is.na(bad)] <- FALSE
    if (!any(bad)) break
    step <- ceiling(abs(J[bad] - s[bad]) / 2) + 1
    J[bad] <- if (dir > 0) pmin(J[bad] + step, lim[bad]) else
      pmax(J[bad] - step, lim[bad])
  }
  out[act] <- J
  out
}

#' Joint cumulants of orders 1 to `order` of the statistic
#' `(d1, d2)` under the weights `p` (summing to one within each group
#' `grp` of `ng`). Order k is a matrix with k + 1 columns, column `c`
#' the cumulant with `k - c` factors of `d1` and `c` of `d2`. Moments are
#' taken about each group's mean, in a second pass, so a group far from
#' the reference keeps its higher cumulants.
#'
#' @noRd
cmp_cumulants <- function(p, d1, d2, grp, ng, order) {
  gs <- function(v) {
    out <- matrix(0, ng, NCOL(v))
    r <- rowsum(as.matrix(v), grp, reorder = TRUE)
    out[as.integer(rownames(r)), ] <- r
    out
  }
  m <- gs(cbind(p * d1, p * d2))
  out <- list(m)
  if (order < 2L) return(out)
  e1 <- d1 - m[grp, 1L]
  e2 <- d2 - m[grp, 2L]
  # powers by products: `^` on a vector costs a pow() call per element
  p1 <- list(p, p * e1)
  for (a in seq_len(order - 1L) + 1L) p1[[a + 1L]] <- p1[[a]] * e1
  ab <- unlist(lapply(2:order, function(k) {
    lapply(0:k, function(c) c(k - c, c))
  }), recursive = FALSE)
  pw <- function(a, b) {
    v <- p1[[a + 1L]]
    for (i in seq_len(b)) v <- v * e2
    v
  }
  mom <- gs(do.call(cbind, lapply(ab, function(v) pw(v[1L], v[2L]))))
  col <- function(a, b) mom[, which(vapply(ab, function(v) v[1L] == a &&
                                             v[2L] == b, TRUE))]
  out[[2L]] <- cbind(col(2, 0), col(1, 1), col(0, 2))
  if (order >= 3L) {
    out[[3L]] <- cbind(col(3, 0), col(2, 1), col(1, 2), col(0, 3))
  }
  if (order >= 4L) {
    m20 <- col(2, 0)
    m11 <- col(1, 1)
    m02 <- col(0, 2)
    out[[4L]] <- cbind(col(4, 0) - 3 * m20^2,
                       col(3, 1) - 3 * m20 * m11,
                       col(2, 2) - m20 * m02 - 2 * m11^2,
                       col(1, 3) - 3 * m02 * m11,
                       col(0, 4) - 3 * m02^2)
  }
  out
}

#' The COM-Poisson sums, on doubles, one row each.
#'
#' Per row the weights are `lambda^j / (j!)^nu` with
#' `log(lambda) = llam`, and the range is the counts `lo..hi` (`hi < 0`
#' for no top). `kind = 0` gives the log probability of the range,
#' `kind = 1` the log of its sum, which over `0..Inf` is the log
#' normalizing constant. With `order > 0` the derivatives in
#' `(llam, nu)` follow, order k a matrix of k + 1 columns (column `c`
#' differentiated `c` times in `nu`): for `kind = 1` the cumulants of
#' the range, for `kind = 0` those less the whole distribution's.
#'
#' Each sum starts at the largest weight of its range and runs outward
#' until the bound of `cmp_reach()` puts what it leaves out below
#' `2^-60` of that weight, so the value is exact to rounding and has no
#' limit on the number of terms but `cap` per row (`NaN` beyond, and for
#' a mode above `1e9` or a parameter off the support). A range is
#' summed apart from its complement, so a small probability keeps its
#' digits on either side of the mode.
#'
#' `count_only = TRUE` gives, for ranges that are the whole support, the
#' mean and variance of the count alone (column 1 of orders 1 and 2),
#' which is what the mean form's rate solve reads.
#'
#' @noRd
cmp_sums <- function(llam, nu, lo, hi, kind, order = 0L, tol = 2^-60,
                     cap = 2^24, chunk = 2^21, count_only = FALSE) {
  n <- length(llam)
  val <- rep(NaN, n)
  der <- lapply(seq_len(order), function(k) matrix(NaN, n, k + 1L))
  lmu <- llam / nu
  mu <- exp(lmu)
  ok <- is.finite(llam) & is.finite(nu) & nu > 0 & is.finite(mu) &
    mu <= 1e9 & is.finite(lo) & lo >= 0 & (hi < 0 | hi >= lo)
  ok[is.na(ok)] <- FALSE
  rows <- which(ok)
  if (!length(rows)) return(list(val = val, der = der))
  mode <- floor(mu)
  sig <- 1 / sqrt(nu * trigamma(mode + 1))
  # pieces: the range itself, the counts below it, the counts above it
  pr <- c(rows, rows[lo[rows] > 0], rows[hi[rows] >= 0])
  pa <- c(lo[rows], numeric(sum(lo[rows] > 0)), hi[rows[hi[rows] >= 0]] + 1)
  pb <- c(ifelse(hi[rows] < 0, Inf, hi[rows]), lo[rows[lo[rows] > 0]] - 1,
          rep(Inf, sum(hi[rows] >= 0)))
  ptype <- rep(0:2, c(length(rows), sum(lo[rows] > 0), sum(hi[rows] >= 0)))
  ps <- pmin(pmax(mode[pr], pa), pb)
  den <- ifelse(ps == mode[pr], 1 + sig[pr], 1)
  pL <- cmp_reach(ps, pa, mu[pr], lmu[pr], nu[pr], sig[pr], den, -1, tol)
  pR <- cmp_reach(ps, pb, mu[pr], lmu[pr], nu[pr], sig[pr], den, 1, tol)
  cnt <- pR - pL + 1
  tot <- rowsum(cnt, pr, reorder = TRUE)
  big <- as.integer(rownames(tot))[tot[, 1L] > cap]
  keep <- !(pr %in% big)
  ord <- order(pr[keep])
  P <- list(r = pr[keep][ord], s = ps[keep][ord], L = pL[keep][ord],
            cnt = cnt[keep][ord], type = ptype[keep][ord])
  P$ins <- P$type == 0L
  rows <- setdiff(rows, big)
  if (!length(rows)) return(list(val = val, der = der))
  # rows in chunks of about `chunk` terms, so that a broad distribution
  # does not hold every row's terms at once
  rt <- rowsum(P$cnt, P$r, reorder = TRUE)
  rr <- as.integer(rownames(rt))
  brk <- cumsum(rt[, 1L]) %/% chunk
  for (b in unique(brk)) {
    cr <- rr[brk == b]
    sel <- P$r %in% cr
    res <- cmp_chunk(lapply(P, `[`, sel), llam, nu, mu, mode, kind, order,
                     count_only)
    val[res$rows] <- res$val
    for (k in seq_len(order)) der[[k]][res$rows, ] <- res$der[[k]]
  }
  list(val = val, der = der)
}

#' `log(exp(a) + exp(b))`, elementwise, `-Inf` where both are.
#'
#' @noRd
cmp_lse <- function(a, b) {
  m <- pmax(a, b)
  ifelse(is.finite(m), m + log1p(exp(-abs(a - b))), m)
}

#' `cmp_sums()` for the pieces `P` of a set of rows: the terms, the
#' log sums and the cumulants.
#'
#' @noRd
cmp_chunk <- function(P, llam, nu, mu, mode, kind, order,
                      count_only = FALSE) {
  np <- length(P$r)
  rows <- unique(P$r)
  ri <- match(P$r, rows)
  nr <- length(rows)
  pid <- rep.int(seq_len(np), P$cnt)
  j <- sequence(P$cnt, from = P$L)
  pnu <- nu[P$r]
  pmu <- mu[P$r]
  plmu <- llam[P$r] / pnu
  ms <- cmp_lw(P$s, pmu, pnu, plmu)
  e <- exp(cmp_lw(j, pmu[pid], pnu[pid], plmu[pid]) - ms[pid])
  sp <- rowsum(e, pid, reorder = TRUE)[, 1L]
  ls <- ms + log(sp)
  # each row has its range and at most one piece below and one above
  lin <- lout <- rep(-Inf, nr)
  lin[ri[P$ins]] <- ls[P$ins]
  for (t in 1:2) {
    i <- which(P$type == t)
    lout[ri[i]] <- cmp_lse(lout[ri[i]], ls[i])
  }
  rk <- kind[rows]
  d <- lout - lin
  lp <- -(pmax(d, 0) + log1p(exp(-abs(d))))
  lp[!is.finite(lout)] <- 0
  val <- ifelse(rk == 0, lp, lin + nu[rows] * mu[rows])
  der <- list()
  if (count_only && order >= 1L) {
    # the mean and variance of the count alone, for a range that is the
    # whole support: all the rate solve reads, without an lgamma() per
    # term; the other statistic's columns are NaN
    tr <- ri[pid]
    pinw <- e / sp[pid]
    d1 <- j - mode[rows][tr]
    m1 <- rowsum(pinw * d1, tr, reorder = TRUE)[, 1L]
    der[[1L]] <- cbind(m1 + mode[rows], NaN)
    if (order >= 2L) {
      e1 <- d1 - m1[tr]
      der[[2L]] <- cbind(rowsum(pinw * e1 * e1, tr, reorder = TRUE)[, 1L],
                         NaN, NaN)
    }
    return(list(rows = rows, val = val, der = der))
  }
  if (order >= 1L) {
    tr <- ri[pid]
    m0 <- mode[rows]
    d1 <- j - m0[tr]
    d2 <- lgamma(m0 + 1)[tr] - lgamma(j + 1)
    insT <- P$ins[pid]
    # weights within the range, and over the whole support
    pinw <- e[insT] / sp[pid[insT]]
    kin <- cmp_cumulants(pinw, d1[insT], d2[insT], tr[insT], nr, order)
    # the whole support's, which only a log probability reads
    kall <- if (all(rk == 1)) {
      lapply(kin, function(v) 0 * v)
    } else if (all(P$ins)) {
      kin
    } else {
      lall <- cmp_lse(lin, lout)
      pall <- e * exp(ms[pid] - lall[tr])
      cmp_cumulants(pall, d1, d2, tr, nr, order)
    }
    for (k in seq_len(order)) {
      if (k == 1L) {
        abs1 <- cbind(kin[[1L]][, 1L] + m0, kin[[1L]][, 2L] - lgamma(m0 + 1))
        der[[1L]] <- ifelse(rk == 0, 1, 0) * (kin[[1L]] - kall[[1L]]) +
          ifelse(rk == 0, 0, 1) * abs1
      } else {
        der[[k]] <- kin[[k]] - ifelse(rk == 0, 1, 0) * kall[[k]]
      }
    }
  }
  list(rows = rows, val = val, der = der)
}

#' The packed input of the atomics, one vector because
#' [RTMB::ADjoint()] takes a function of a single vector: per row
#' `llam`, `nu`, `lo`, `hi`, `kind` of `cmp_sums()`.
#'
#' @noRd
cmp_unpack <- function(x) {
  n <- length(x) %/% 5L
  i <- seq_len(n)
  list(n = n, llam = x[i], nu = x[n + i], lo = x[2L * n + i],
       hi = x[3L * n + i], kind = x[4L * n + i])
}

#' The value (`k = 0`) or the derivatives of order `k` of `cmp_sums()`
#' at the packed input `x`, flattened by column. One order more than
#' asked is computed and kept, because the reverse pass that follows a
#' forward pass reads it at the same input; and as many as the last 8
#' calls asked for, because a Laplace fit asks for the Hessian and its
#' derivative at every inner step, and each order computed late is
#' another pass over the terms. On the random-effects model of 400
#' counts near 20 that cut the passes from 52 to 23 per 5 objective and
#' gradient pairs; a fit without random effects asks for order 1 only.
#'
#' @noRd
cmp_level <- function(x, k) {
  compois_cache$asked <- c(k, utils::head(compois_cache$asked, 7L))
  hit <- NULL
  for (e in compois_cache$recent) {
    if (e$order >= k && identical(e$x, x)) {
      hit <- e
      break
    }
  }
  if (is.null(hit)) {
    p <- cmp_unpack(x)
    ord <- min(4L, max(k + 1L, compois_cache$asked))
    r <- cmp_sums(p$llam, p$nu, p$lo, p$hi, p$kind, ord)
    hit <- list(x = x, order = ord, val = r$val, der = r$der)
    compois_cache$recent <- c(list(hit),
                              utils::head(compois_cache$recent, 3L))
  }
  if (k == 0L) hit$val else as.vector(hit$der[[k]])
}

#' The reverse pass of the atomic of order `k`: the adjoint in `llam`
#' and `nu` from the atomic of order `k + 1`, whose column `c` is the
#' derivative of column `c` in `llam` and of column `c - 1` in `nu`. The
#' bounds and the kind are data and have none. Built from atomics and
#' arithmetic only, so that RTMB tapes it for the next order.
#'
#' @noRd
cmp_level_df <- function(k) {
  force(k)
  function(x, y, dy) {
    if (k >= 4L) {
      frm_stop("Derivatives of the COM-Poisson sums stop at the fourth ",
               "order", call. = FALSE)
    }
    n <- length(x) %/% 5L
    i <- seq_len(n)
    D <- cmp_atomic(k + 1L)(x)
    dl <- 0
    dn <- 0
    for (c in 0:k) {
      dyc <- dy[c * n + i]
      dl <- dl + dyc * D[c * n + i]
      dn <- dn + dyc * D[(c + 1L) * n + i]
    }
    c(dl, dn, 0 * x[2L * n + seq_len(3L * n)])
  }
}

#' The atomic of order `k`, built on first use and kept for the session.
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

#' `cmp_sums()`'s value at one row per entry, on the tape when `llam` or
#' `nu` is on it and on doubles otherwise. `lo`, `hi` and `kind` are
#' data.
#'
#' @noRd
cmp_eval <- function(llam, nu, lo, hi, kind) {
  n <- max(length(llam), length(nu), length(lo), length(hi))
  dat <- function(v) rep_len(as.numeric(v), n)
  if (!inherits(llam, "advector") && !inherits(nu, "advector")) {
    return(cmp_sums(dat(llam), dat(nu), dat(lo), dat(hi), dat(kind))$val)
  }
  nu <- cdf_rows(nu, n)
  # on the tape both, so that c() dispatches to RTMB's method
  cmp_atomic(0L)(c(cdf_rows(llam, n) + 0 * nu, nu, dat(lo), dat(hi),
                   dat(kind)))
}

#' The COM-Poisson log mass at the count `y` from the log rate `llam`
#' and the dispersion `nu`.
#'
#' @noRd
cmp_lpmf <- function(y, llam, nu) cmp_eval(llam, nu, y, y, 0)

#' The COM-Poisson log normalizing constant `log sum lambda^j / (j!)^nu`.
#'
#' @noRd
cmp_logz <- function(llam, nu) cmp_eval(llam, nu, 0, -1, 1)

#' The COM-Poisson log CDF and log survivor at the count `q` (data), each
#' summed over its own range, so either keeps its digits where it is the
#' small tail. A row below the support has `log F = -Inf`, `log S = 0`.
#'
#' @noRd
cmp_cdf_log <- function(q, llam, nu) {
  n <- max(length(q), length(llam), length(nu))
  q <- rep_len(q, n)
  below <- q < 0
  qc <- pmax(q, 0)
  llam <- cdf_rows(llam, n)
  nu <- cdf_rows(nu, n)
  v <- cmp_eval(c(llam, llam), c(nu, nu), c(numeric(n), qc + 1),
                c(qc, rep(-1, n)), 0)
  i <- seq_len(n)
  cdf_edges(list(lF = v[i], lS = v[n + i]), below)
}

#' The log rate `llam` that puts the COM-Poisson mean at `exp(lmean)`,
#' on doubles. `E[Y]` increases with `llam`, so each row keeps a bracket
#' of the root, and steps are Newton's on `log E[Y]`, whose derivative in
#' `llam` is `Var(Y) / E[Y]`, held to `max(nu, 1/2)` (a change of at most
#' a factor `e` in a large mode) and replaced by the bracket's midpoint
#' where they leave it. That matters where `nu` is large and the mean
#' near a whole number: `E[Y]` is then a staircase in `llam`, flat to
#' double precision over a long stretch, where a Newton step is as large
#' as its limit. A step below `1e-12` of `llam` is the last: the error
#' after it is about its square. `NaN` where it does not converge in 500
#' steps or a parameter is off the support. `start`, a log rate per row
#' where finite, replaces the first guess: a fit asks for the solution
#' again at parameters a little away from the last.
#'
#' @noRd
cmp_solve <- function(lmean, nu, start = NULL) {
  n <- length(lmean)
  m <- exp(lmean)
  ok <- is.finite(lmean) & is.finite(nu) & nu > 0
  ok[is.na(ok)] <- FALSE
  out <- rep(NaN, n)
  if (!any(ok)) return(out)
  lmean <- lmean[ok]
  nu <- nu[ok]
  m <- m[ok]
  # the large-mode mean is about mode - (1 - 1/nu) / 2; a small mean is
  # about lambda whatever nu; and where nu is so small that the first
  # does not hold, the weights are about geometric, of mean
  # lambda / (1 - lambda)
  mu0 <- m + (1 - 1 / nu) / 2
  x <- ifelse(m < 1, lmean, ifelse(mu0 > m / 2, nu * log(pmax(mu0, 1e-300)),
                                    log(m / (1 + m))))
  if (length(start) == n) {
    s <- start[ok]
    use <- is.finite(s) & s / nu <= log(1e9)
    x[use] <- s[use]
  }
  lim <- pmax(nu, 0.5)
  lo <- rep(-Inf, length(x))
  hi <- rep(Inf, length(x))
  act <- seq_along(x)
  for (it in 1:500) {
    na <- length(act)
    r <- cmp_sums(x[act], nu[act], numeric(na), rep(-1, na), rep(1, na), 2L,
                  count_only = TRUE)
    E <- r$der[[1L]][, 1L]
    V <- r$der[[2L]][, 1L]
    # a sum past its term cap (a mode far above the mean) is NaN: a rate
    # too large
    f <- log(E) - lmean[act]
    f[is.na(f)] <- Inf
    lo[act[f < 0]] <- x[act[f < 0]]
    hi[act[f > 0]] <- x[act[f > 0]]
    step <- -f * E / V
    step[!is.finite(step)] <- -sign(f[!is.finite(step)]) * Inf
    step <- pmax(pmin(step, lim[act]), -lim[act])
    xn <- x[act] + step
    a <- lo[act]
    b <- hi[act]
    out_b <- !(xn > a & xn < b)
    both <- out_b & is.finite(a) & is.finite(b)
    xn[both] <- (a[both] + b[both]) / 2
    # the support ends where the mode passes 1e9
    for (h in 1:60) {
      off <- !is.finite(xn / nu[act]) | xn / nu[act] > log(1e9)
      if (!any(off)) break
      xn[off] <- (x[act][off] + xn[off]) / 2
    }
    step <- xn - x[act]
    x[act] <- xn
    tiny <- 1e-12 * pmax(1, abs(xn))
    done <- f == 0 | abs(step) <= tiny | (b - a) <= tiny
    act <- act[!done]
    if (!length(act)) break
  }
  x[act] <- NaN
  out[ok] <- x
  out
}

#' `cmp_solve()` for the tape: the log rate at `(lmean, nu)`, whose
#' derivatives come from the implicit function `E[Y](llam, nu) =
#' exp(lmean)`: `exp(lmean) / Var(Y)` in `lmean` and
#' `-Cov(Y, -lgamma(Y + 1)) / Var(Y)` in `nu`, both read from the
#' atomic of order 2 at the solution, so the higher orders follow. The
#' last solution is kept: a reverse pass asks for it again, and the next
#' forward pass starts from it on the rows whose parameters moved little.
#'
#' @noRd
cmp_loglambda <- function(lmean, nu) {
  n <- max(length(lmean), length(nu))
  if (!inherits(lmean, "advector") && !inherits(nu, "advector")) {
    return(cmp_solve(rep_len(as.numeric(lmean), n),
                     rep_len(as.numeric(nu), n)))
  }
  if (is.null(compois_cache$solve)) {
    assign("solve", RTMB::ADjoint(
      function(x) {
        last <- compois_cache$solve_last
        if (identical(last$x, x)) return(last$y)
        n <- length(x) %/% 2L
        i <- seq_len(n)
        start <- NULL
        if (length(last$x) == length(x)) {
          near <- abs(x[i] - last$x[i]) < 0.5 &
            abs(log(x[n + i] / last$x[n + i])) < 0.5
          start <- ifelse(near %in% TRUE, last$y, NaN)
        }
        y <- cmp_solve(x[i], x[n + i], start)
        assign("solve_last", list(x = x, y = y), envir = compois_cache)
        y
      },
      function(x, y, dy) {
        n <- length(x) %/% 2L
        i <- seq_len(n)
        nu <- x[n + i]
        K <- cmp_atomic(2L)(c(y, nu, 0 * nu, 0 * nu - 1, 0 * nu + 1))
        c(dy * exp(x[i]) / K[i], -dy * K[n + i] / K[i])
      }, name = "compois_loglambda"), envir = compois_cache)
  }
  nu <- cdf_rows(nu, n)
  compois_cache$solve(c(cdf_rows(lmean, n) + 0 * nu, nu))
}
