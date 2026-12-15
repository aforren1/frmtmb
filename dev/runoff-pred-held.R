# Review fix M2: at draw 0 of each run-off fixture on the lane build, how
# far each fitted() prediction really moves as the run-off goes to its
# limit, against its standard error with the run-off held (the delta method by hand over
# cov_fixed_prop, which holds the run-off; on a kept row it is the SE
# this build gives). The path is the profile: each
# run-off direction's leading parameter is moved by t (and all of them
# together), the other parameters re-optimized, on the side where the
# objective does not rise; only steps whose objective is within 1e-6 of
# the estimate's count. A straight line leaves ordbeta's curved valley
# (its objective rose from 53 to 6139 at t = 40).
#
# Usage: Rscript dev/runoff-pred-held.R
.libPaths(c("C:/Users/adf44/source/r/wt-runoff-lib",
            "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), "RTMB",
    format(packageVersion("RTMB")), "brms", format(packageVersion("brms")),
    "lib:", find.package("frmtmb"), "\n")
source("dev/runoff-fixtures.R")
ns <- asNamespace("frmtmb")
fx <- c(runoff_fixtures, list(
  ordbeta_no1 = local({
    set.seed(3)
    x <- rnorm(200)
    y <- stats::plogis(0.3 + 0.5 * x + rnorm(200, 0, 0.8))
    y[1:20] <- 0
    function(k) {
      frm(y ~ x, family = ordbeta(),
          data = data.frame(y = y, x = x * (1 + 2e-15 * k)))
    }
  })))
q3 <- function(ft, what) {
  if (length(dim(ft)) == 3L) ft[, what, ] else matrix(ft[, what], ncol = 1L)
}
fit_at <- function(f, q) {
  f2 <- f
  f2$opt$par <- q
  f2$estimates <- ns$nl_par_est(f, q)
  f2$cache <- new.env()
  q3(suppressWarnings(suppressMessages(fitted(f2))), "Estimate")
}
# optional: one fixture and draw, as Rscript dev/runoff-pred-held.R <fixture> <k>
ca <- commandArgs(trailingOnly = TRUE)
kk <- if (length(ca) >= 2L) as.integer(ca[2]) else 0L
if (length(ca)) fx <- fx[ca[1]]
for (nm in names(fx)) {
  f <- suppressWarnings(suppressMessages(fx[[nm]](kk)))
  cat(nm, "draw", kk, "level", f$cert$level, "reasons", names(f$cert$reasons), "\n")
  s <- ns$sdr_of(f)
  print(s$se_lost); print(s$se_null); print(signif(f$opt$par, 4))
  N <- f$cache$se_runoff_null
  if (is.null(N) || !NCOL(N)) next
  ft <- suppressWarnings(fitted(f))
  P0 <- q3(ft, "Estimate"); seA <- q3(ft, "Est.Error")
  p <- f$opt$par
  # the delta method by hand over what predictions read (the run-off
  # held), central differences of the estimates
  V <- ns$sdr_of(f)$cov_fixed_prop
  V[!is.finite(V)] <- 0
  G <- sapply(seq_along(p), function(i) {
    h <- 1e-5 * max(1, abs(p[i]))
    a <- p; a[i] <- a[i] + h; b <- p; b[i] <- b[i] - h
    as.vector((fit_at(f, a) - fit_at(f, b)) / (2 * h))
  })
  seH <- matrix(sqrt(pmax(rowSums((G %*% V) * G), 0)), nrow(P0))
  cat(sprintf("  %s: held SE by hand against this build, kept rows: max |rel| %.3g\n", nm,
              max(abs(seH[is.finite(seA)] / seA[is.finite(seA)] - 1))))
  fn <- function(q) as.numeric(f$obj$fn(q))
  gr <- function(q) as.numeric(f$obj$gr(q))
  f0 <- fn(p)
  lead <- apply(N, 2L, function(v) which.max(abs(v)))
  dirs <- c(as.list(seq_along(lead)), if (length(lead) > 1L) list(seq_along(lead)))
  mv <- matrix(0, nrow(P0), ncol(P0))
  for (d in dirs) {
    j <- lead[d]
    free <- setdiff(seq_along(p), j)
    prof <- function(val, start) {
      g <- function(z) { q <- start; q[free] <- z; q[j] <- val; fn(q) }
      h <- function(z) { q <- start; q[free] <- z; q[j] <- val; gr(q)[free] }
      o <- suppressWarnings(nlminb(start[free], g, h))
      q <- start; q[free] <- o$par; q[j] <- val
      q
    }
    sg <- sapply(j, function(jj) {
      up <- prof(p[j] + 5 * (j == jj) * 1, p); dn <- prof(p[j] - 5 * (j == jj), p)
      if (fn(up) <= fn(dn)) 1 else -1
    })
    st <- p; reach <- 0
    for (t in c(0.5, 1, 2, 5, 10, 20, 40)) {
      q <- prof(p[j] + sg * t, st)
      fq <- fn(q)
      if (!is.finite(fq) || fq > f0 + 1e-6) break
      P <- tryCatch(fit_at(f, q), error = function(e) NULL)
      if (is.null(P)) break
      mv <- pmax(mv, abs(P - P0), na.rm = TRUE)
      st <- q; reach <- t
    }
    cat(sprintf("  %s leads %s sides %s: flat reach t = %g (objective %.8g against %.8g)\n",
                nm, paste(names(p)[j], collapse = "+"), paste(sg, collapse = ","),
                reach, fn(st), f0))
  }
  invisible(fn(p))
  mx <- function(v, w) if (any(w)) signif(max(v[w], na.rm = TRUE), 3) else NA
  mn <- function(v, w) if (any(w)) signif(min(v[w], na.rm = TRUE), 3) else NA
  for (c in seq_len(ncol(P0))) {
    nan <- !is.finite(seA[, c])
    r <- mv[, c] / seH[, c]
    cat(sprintf("  %-18s cat %d: P max %.3g | NaN %3d: move max %s, move/se.held min %s max %s | kept %3d: move max %s, move/se max %s\n",
                nm, c, max(P0[, c]), sum(nan), mx(mv[, c], nan), mn(r, nan), mx(r, nan),
                sum(!nan), mx(mv[, c], !nan), mx(r, !nan)))
  }
}
cat("HELD DONE\n")
