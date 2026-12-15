# Review probe of lane runoff. Usage: runoff-rev-probe.R <after|base>
arm <- commandArgs(TRUE)[[1]]
.libPaths(c(if (arm == "after") "C:/Users/adf44/source/r/wt-runoff-rev-lib",
            "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("arm:", arm, "frmtmb", format(packageVersion("frmtmb")),
    "RTMB", format(packageVersion("RTMB")), "brms",
    format(packageVersion("brms")), "lib:", find.package("frmtmb"), "\n")
source("dev/runoff-fixtures.R")
ns <- asNamespace("frmtmb")
cap <- function(expr) {
  w <- list()
  v <- withCallingHandlers(tryCatch(expr, error = function(e) e),
    warning = function(x) {
      w[[length(w) + 1L]] <<- x; invokeRestart("muffleWarning")
    }, message = function(x) invokeRestart("muffleMessage"))
  list(value = v, w = w)
}
wcls <- function(w) paste(vapply(w, function(x) {
  r <- tryCatch(paste(ns$cert_reason(x), collapse = "+"),
                error = function(e) NA)
  paste0(class(x)[1], "/", r)
}, ""), collapse = ";")
lostf <- function(fit) {
  l <- ns$sdr_of(fit)$se_lost
  if (!length(l)) return("-")
  paste(names(l), l, sep = "=", collapse = ",")
}
rs <- function(fit) paste(names(fit$cert$reasons), collapse = ",")
`%||%` <- function(a, b) if (is.null(a)) b else a
# the rule's own metric: per run-off-marked column, ch / ref per row
rec <- new.env(); rec$r <- NULL
orig <- ns$jc_nonest_null
wrap <- function(jc, G, pos) {
  N <- jc$null; fl <- jc$flat
  ro <- attr(N, "runoff")
  if (arm == "after" && !is.null(N) && NCOL(N) && length(ro) == NCOL(N) &&
      any(ro) && length(pos)) {
    G2 <- as.matrix(G); n <- NROW(G2)
    fc <- intersect(fl$cols %||% integer(0), seq_len(NCOL(N)))
    oc <- setdiff(seq_len(NCOL(N)), fc)
    s <- if (length(fl$dscale) == NROW(N)) fl$dscale else
      1 / (jc$units %||% rep(1, NROW(N)))
    s[!is.finite(s) | !(s > 0)] <- 1
    Gq <- G2 / rep(s[pos], each = n)
    kp <- which((rowSums(abs(N) > 0) == 0)[pos])
    ref <- if (!length(kp)) rep(0, n) else sqrt(rowSums(Gq[, kp, drop = FALSE]^2))
    cols <- oc[ro[oc] %in% TRUE]
    if (length(cols)) {
      ch <- abs(G2 %*% N[pos, cols, drop = FALSE])
      rec$r <- c(rec$r, apply(ch, 1, max) / ref)
    }
  }
  orig(jc, G, pos)
}
if (arm == "after") assignInNamespace("jc_nonest_null", wrap, "frmtmb")
gap <- function(lbl) {
  r <- rec$r
  if (is.null(r)) { cat(lbl, "no run-off column read\n"); return() }
  lo <- r[r <= 1e-3]; hi <- r[r > 1e-3]
  cat(sprintf("%s ratio ch/ref: kept n=%d max %.3g | lost n=%d min %.3g\n", lbl,
              length(lo), if (length(lo)) max(lo) else NA,
              length(hi), if (length(hi)) min(hi) else NA))
}
cat("\n== S3. the rule's metric on fitted(), draw 0 ==\n")
fx <- c(runoff_fixtures, list(ordbeta_no1 = function(k) {
  set.seed(3); x <- rnorm(200)
  y <- stats::plogis(0.3 + 0.5 * x + rnorm(200, 0, 0.8)); y[1:20] <- 0
  frm(y ~ x, family = ordbeta(), data = data.frame(y = y, x = x * (1 + 2e-15 * k)))
}))
if (FALSE) {
for (nm in names(fx)) {
  f <- cap(fx[[nm]](0))$value; rec$r <- NULL
  ft <- fitted(f)
  dm <- dim(ft)
  if (length(dm) == 3L) {
    # per category: fitted() calls jc_nonest once per category or once?
    gap(nm)
  } else gap(nm)
}

}
cat("\n== S2. what predictions read holds every run-off direction, 20 draws ==\n")
for (nm in names(fx)) {
  worst <- 0; worstroot <- 0
  for (k in 0:19) {
    f <- cap(fx[[nm]](k))$value
    sdr <- ns$sdr_of(f)
    N <- f$cache$se_runoff_null
    if (is.null(N)) next
    P <- sdr$cov_fixed_prop; if (is.null(P)) { cat(nm, "draw", k, "no cov_fixed_prop, level", f$cert$level, "\n"); next }
    ok <- is.finite(diag(P))
    P[!ok, ] <- 0; P[, !ok] <- 0
    dmax <- max(diag(P)[ok & !(ns$outer_par_names(f) %in% f$cache$se_runoff_named)])
    v <- colSums(N * (P %*% N)) / colSums(N^2)
    worst <- max(worst, max(v) / dmax)
    R <- sdr$cov_fixed_root
    if (!is.null(R)) {
      Rf <- R; Rf[!is.finite(Rf)] <- 0
      worstroot <- max(worstroot, max(colSums((t(Rf) %*% N)^2)) / dmax)
    }
  }
  cat(sprintf("%-18s max N'VN / max kept var: prop %.3g  root %.3g\n", nm, worst, worstroot))
}

cat("\n== S1. thres probit draw 0: newdata beyond the run-off threshold ==\n")
f <- cap(fx$thres_probit(0))$value
s <- summary(f)$fixed
I <- s[grep("^Intercept", rownames(s)), "Estimate"]; b <- s["x", "Estimate"]
print(signif(c(I, b = b), 5))
nd <- data.frame(x = c(0, 3, 6, 8, 9, 10, 12, 15, 20))
rec$r <- NULL; ftw <- cap(fitted(f, newdata = nd))
ft <- ftw$value
eta <- b * nd$x
lim3 <- 1 - pnorm(I[2] - eta)
out <- data.frame(x = nd$x, eta = round(eta, 2),
                  P3 = signif(ft[, "Estimate", 3], 4), P3se = signif(ft[, "Est.Error", 3], 3),
                  P3_limit = signif(lim3, 4),
                  P5 = signif(ft[, "Estimate", 5], 4), P5se = signif(ft[, "Est.Error", 5], 3))
print(out)
cat("warnings:", wcls(ftw$w), "\n")
gap("newdata")

cat("\n== S4. separation beside a measured limit (mvbind bernoulli + poisson) ==\n")
set.seed(11)
dm <- data.frame(x = rnorm(120), g = factor(rep(c("a", "b"), each = 60)))
dm$yb <- as.integer(dm$x > 0)
dm$yp <- ifelse(dm$g == "a", 0L, rpois(120, 3))
r <- cap(frm(bf(yb ~ x, family = bernoulli()) + bf(yp ~ 0 + g, family = poisson()),
             data = dm))
f <- r$value
if (inherits(f, "error")) cat("ERROR", conditionMessage(f), "\n") else {
  sdr <- ns$sdr_of(f)
  cat(f$cert$level, rs(f), "| lost:", lostf(f), "\n")
  cat("se_null cols", NCOL(sdr$se_null), "limit attr:",
      paste(attr(sdr$se_null, "limit"), collapse = ","), "\n")
  ft <- cap(fitted(f, resp = "yp"))
  cat("fitted yp NaN:", sum(!is.finite(ft$value[, "Est.Error"])), "of",
      NROW(ft$value), "|", wcls(ft$w), "\n")
}
cat("PROBE DONE\n")
