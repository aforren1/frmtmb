# rel085 key-table copy (lane aldglobal) of dev/reviews/aldglobal-review-common.R.
# Edits to the lane script (paths, libraries and the lib: line only;
# every computation, seed and design is unchanged):
#   - lane_lib: rellib-r24 (was wt-aldglobal-lib); lane .libPaths = c(rellib-r24, user lib) (was lane, rellib-r23, user lib); base unchanged
# ----- original script follows -----
# Review of lane aldglobal (round of 2026-11-22): shared setup and an
# independent global reference for asym_laplace() with sigma ~ z.
#   lib_arg "lane" (wt-aldglobal-lib) or "base" (rellib-r23)
base_lib <- "C:/Users/adf44/source/r/rellib-r23"
user_lib <- "C:/Users/adf44/AppData/Local/R/win-library/4.6"
lane_lib <- "C:/Users/adf44/source/r/rellib-r24"
if (!exists("lib_arg")) lib_arg <- "lane"
.libPaths(if (identical(lib_arg, "base")) c(base_lib, user_lib) else
  c(lane_lib, user_lib))
suppressMessages(library(frmtmb))
suppressMessages(library(quantreg))
options(frmtmb.notices = FALSE, width = 160)
cat("lib:", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
`%||%` <- function(a, b) if (is.null(a)) b else a

cap <- function(expr) {
  wc <- character(); wm <- character()
  v <- withCallingHandlers(tryCatch(expr, error = function(e) e),
    warning = function(z) {
      wc <<- c(wc, class(z)[1]); wm <<- c(wm, conditionMessage(z))
      invokeRestart("muffleWarning")
    },
    message = function(z) invokeRestart("muffleMessage"))
  list(v = v, wc = wc, wm = wm)
}

# The least weighted check sum at weights exp(lw), and its log, by
# quantreg's exact simplex (Barrodale-Roberts), with the weights scaled
# to a maximum of 1 so the Fortran sees no overflow.
ref_logT <- function(X, y, lw, p) {
  m <- max(lw)
  ww <- exp(lw - m)
  keep <- ww > 0
  b <- tryCatch(suppressWarnings(quantreg::rq.wfit(X[keep, , drop = FALSE],
    y[keep], tau = p, weights = ww[keep], method = "br"))$coefficients,
    error = function(e) NULL)
  if (is.null(b)) return(NA_real_)
  r <- y - drop(X %*% b)
  log(sum(ww * r * (p - (r < 0)))) + m
}

# The highest profile log-likelihood over the slope g, fixed quantile p:
# LL(g) = W log p(1-p) - W log(T(g) / W) - g sum(w z) - W, with T the
# least sum at weights w exp(-g z) (z not centered: the term g sum w z
# is kept). A dense grid, then optimize() around the 8 best grid peaks.
ref_fixed <- function(X, y, z, w, p, L = NULL, ngrid = 3001) {
  W <- sum(w)
  swz <- sum(w * z)
  L <- L %||% (8 / stats::sd(z))
  ll <- function(g) {
    W * (log(p) + log1p(-p)) - W * (ref_logT(X, y, log(w) - g * z, p) -
                                      log(W)) - g * swz - W
  }
  gs <- seq(-L, L, length.out = ngrid)
  v <- vapply(gs, ll, 0)
  v[!is.finite(v)] <- -Inf
  step <- gs[2] - gs[1]
  pk <- which(v >= c(-Inf, v[-length(v)]) & v >= c(v[-1], -Inf))
  pk <- pk[order(-v[pk])][seq_len(min(8, length(pk)))]
  best <- max(v); gbest <- gs[which.max(v)]
  for (k in pk) {
    o <- stats::optimize(function(g) { u <- ll(g); if (is.finite(u)) u else -1e300 }, c(gs[k] - step, gs[k] + step), maximum = TRUE,
                         tol = 1e-12)
    if (o$objective > best) { best <- o$objective; gbest <- o$maximum }
  }
  list(ll = best, g = gbest, edge = abs(gbest) > 0.98 * L)
}

# The highest profile over the quantile at a fixed g, exactly: the
# quantile process at weights w exp(-g z) (rq.fit.br, tau = -1); on each
# interval of p the solution b is fixed and the sum is linear in p.
ref_inner_p <- function(X, y, lw, p_lo = 0, p_hi = 1) {
  m <- max(lw)
  ww <- exp(lw - m)
  keep <- ww > 1e-300
  Xk <- X[keep, , drop = FALSE] * ww[keep]
  yk <- y[keep] * ww[keep]
  # rq.fit.br(tau = -1) names the solution rows by the columns
  colnames(Xk) <- paste0("b", seq_len(ncol(Xk)))
  pr <- tryCatch(suppressWarnings(quantreg::rq.fit.br(Xk, yk, tau = -1)),
                 error = function(e) NULL)
  if (is.null(pr)) return(list(h = NA_real_, p = NA_real_))
  taus <- pr$sol[1L, ]
  B <- pr$sol[-(1:3), , drop = FALSE]
  R <- y - X %*% B
  # S(p) = c1 p + c0 on each interval
  c1 <- colSums(ww * R)
  c0 <- -colSums(ww * R * (R < 0))
  lo <- pmax(taus, p_lo, 1e-12)
  hi <- pmin(c(taus[-1L], 1), p_hi, 1 - 1e-12)
  best <- -Inf; pb <- NA
  for (j in which(hi > lo)) {
    cand <- c(lo[j], hi[j])
    a <- c0[j]; cc <- c1[j]
    if (cc != 0) {
      disc <- a * (a + cc)
      if (disc >= 0) cand <- c(cand, (-a + c(-1, 1) * sqrt(disc)) / cc)
    } else cand <- c(cand, 0.5)
    cand <- cand[cand >= lo[j] & cand <= hi[j]]
    S <- a + cc * cand
    ok <- S > 0
    if (!any(ok)) next
    v <- log(cand[ok]) + log1p(-cand[ok]) - log(S[ok])
    if (max(v) > best) { best <- max(v); pb <- cand[ok][which.max(v)] }
  }
  list(h = best - m, p = pb)  # max over p of log p(1-p) - log T
}

ref_est <- function(X, y, z, w, L = NULL, ngrid = 801, p_lo = 0, p_hi = 1) {
  W <- sum(w)
  swz <- sum(w * z)
  L <- L %||% (8 / stats::sd(z))
  ll <- function(g) {
    h <- ref_inner_p(X, y, log(w) - g * z, p_lo, p_hi)$h
    W * h + W * log(W) - g * swz - W
  }
  gs <- seq(-L, L, length.out = ngrid)
  v <- vapply(gs, ll, 0)
  v[!is.finite(v)] <- -Inf
  step <- gs[2] - gs[1]
  pk <- which(v >= c(-Inf, v[-length(v)]) & v >= c(v[-1], -Inf))
  pk <- pk[order(-v[pk])][seq_len(min(8, length(pk)))]
  best <- max(v); gbest <- gs[which.max(v)]
  for (k in pk) {
    o <- stats::optimize(function(g) { u <- ll(g); if (is.finite(u)) u else -1e300 }, c(gs[k] - step, gs[k] + step), maximum = TRUE,
                         tol = 1e-12)
    if (o$objective > best) { best <- o$objective; gbest <- o$maximum }
  }
  list(ll = best, g = gbest, edge = abs(gbest) > 0.98 * L)
}

# One fit and its verdict against the reference `ref` (list with ll).
judge <- function(tag, r, ref, tol = 1e-6) {
  f <- r$v
  if (inherits(f, "error")) {
    cat(sprintf("%-28s ERROR %s\n", tag, conditionMessage(f)))
    return(invisible(NULL))
  }
  ll <- as.numeric(logLik(f))
  cert <- f$opt$ald_cert
  gap <- ref$ll - ll
  cls <- paste(unique(sub("^frmtmb_", "", r$wc)), collapse = ",")
  glob <- isTRUE(cert$global)
  bad <- glob && gap > tol
  cat(sprintf(paste0("%-28s code %d global %-5s ll %.8f ref %.8f gap %+.3e",
                     " refedge %-5s %s| %s\n"),
              tag, f$opt$convergence, glob, ll, ref$ll, gap,
              isTRUE(ref$edge), if (bad) "PROVED-BELOW-REF " else "",
              cls))
  invisible(data.frame(tag = tag, code = f$opt$convergence, global = glob,
                       gap = gap, bad = bad, local = "ald_local" %in%
                         sub("^frmtmb_", "", r$wc)))
}
