# rel085 key-table copy (lane aldglobal) of dev/reviews/aldglobal-review-scale.R.
# Edits to the lane script (paths, libraries and the lib: line only;
# every computation, seed and design is unchanged):
#   - source(): dev/reviews/aldglobal-review-common.R -> dev/rel085-kt/aldglobal-aldglobal-review-common.R
# ----- original script follows -----
# Review of lane aldglobal: is every "proved global" sigma ~ z fit at the
# highest maximum? Reference: dev/reviews/aldglobal-review-common.R
# (dense grid in g with an exact LP inside; exact quantile process over p).
#   Rscript dev/reviews/aldglobal-review-scale.R <lane|base> <cases> <seeds>
a <- commandArgs(TRUE)
lib_arg <- a[1]
cases <- strsplit(a[2], ",")[[1]]
seeds <- eval(parse(text = a[3]))
source("dev/rel085-kt/aldglobal-aldglobal-review-common.R")

mk <- function(cs, s) {
  set.seed(7000 + s)
  n <- 200; p <- 0.2; est <- FALSE; w <- NULL; off <- NULL
  zf <- function(n) stats::rnorm(n)
  k <- 1.2
  if (cs %in% c("heavy", "heavyE")) zf <- function(n) stats::rt(n, 1.5)
  if (cs %in% c("ties", "tiesE")) zf <- function(n) round(stats::rnorm(n))
  if (cs %in% c("bin", "binE")) zf <- function(n) stats::rbinom(n, 1, 0.3)
  if (cs %in% c("tiny", "tinyE")) n <- 9
  if (cs %in% c("tiny5")) n <- 6
  if (cs %in% c("big", "bigE")) n <- 5000
  if (cs %in% c("p02")) p <- 0.02
  if (cs %in% c("p98")) p <- 0.98
  if (cs %in% c("scaled")) zf <- function(n) 1000 * stats::rnorm(n)
  if (grepl("E$", cs)) est <- TRUE
  x <- stats::rnorm(n)
  z <- zf(n)
  if (cs %in% c("coll", "collE")) z <- x
  sdv <- exp(k * z / max(1, stats::sd(z)))
  if (cs %in% c("scaled")) sdv <- exp(k * z / 1000)
  y <- 1 + 0.5 * x + sdv * stats::rnorm(n)
  if (cs %in% c("mix", "mixE")) {
    # two groups with very different spreads and a shifted location
    gidx <- stats::rbinom(n, 1, 0.5)
    y <- 1 + 0.5 * x + ifelse(gidx == 1, 0.05, 3) * stats::rexp(n) *
      sign(z + 0.3)
  }
  if (cs %in% c("yties", "ytiesE")) y <- round(y)
  if (cs %in% c("wts", "wtsE")) w <- stats::rexp(n) + 0.05
  if (cs %in% c("wtsint", "wtsintE")) w <- sample(1:5, n, TRUE)
  if (cs %in% c("offmu")) off <- stats::rnorm(n)
  d <- data.frame(x = x, z = z, y = y)
  if (!is.null(off)) { d$o <- off; d$y <- d$y + off }
  d$w <- w %||% rep(1, n)
  rhs_mu <- if (is.null(off)) "y ~ x" else "y ~ x + offset(o)"
  lhs <- if (is.null(w)) rhs_mu else sub("^y", "y | weights(w)", rhs_mu)
  fo <- if (est) bf(as.formula(lhs), sigma ~ z) else
    bf(as.formula(lhs), sigma ~ z, quantile = p)
  list(d = d, fo = fo, p = p, est = est, off = off %||% 0)
}

res <- NULL
for (cs in cases) for (s in seeds) {
  m <- mk(cs, s)
  t0 <- proc.time()[["elapsed"]]
  r <- cap(frm(m$fo, family = asym_laplace(), data = m$d))
  tf <- proc.time()[["elapsed"]] - t0
  X <- cbind(1, m$d$x)
  yy <- m$d$y - m$off
  t1 <- proc.time()[["elapsed"]]
  ref <- if (m$est) ref_est(X, yy, m$d$z, m$d$w,
                            ngrid = if (nrow(m$d) > 1000) 201 else 801) else
    ref_fixed(X, yy, m$d$z, m$d$w, m$p)
  tr <- proc.time()[["elapsed"]] - t1
  out <- judge(sprintf("%s s%d fit%.1fs ref%.0fs", cs, s, tf, tr), r, ref)
  if (!is.null(out)) {
    srch <- tryCatch(r$v$opt$ald_cert$search, error = function(e) NULL)
    if (!is.null(srch)) cat("   search: evals", srch$evals %||% NA,
                            "proved", srch$proved %||% NA, "\n")
    if (!r$v$opt$ald_cert$global %||% FALSE) {
      cat("   local why:", r$v$opt$ald_cert$local %||% r$v$opt$ald_cert$why %||% "?", "\n")
    }
    res <- rbind(res, cbind(out, case = cs, time = tf))
  }
}
for (k in split(res, res$case)) {
  cat(sprintf(paste0("SUMMARY %-8s n %d | global %d | proved-below-ref %d | ",
                     "max gap among global %.3e | local %d | short&local %d",
                     " | median fit time %.2f\n"),
              k$case[1], nrow(k), sum(k$global), sum(k$bad),
              if (any(k$global)) max(k$gap[k$global]) else NA,
              sum(!k$global), sum(!k$global & k$gap > 1e-6),
              stats::median(k$time)))
}
cat("DONE\n")
