# Review of lane gpdraw: gp_field_newton() takes the curvature W by a
# second difference with step 1e-3 * max(1, |eta|). Where |eta| is small
# and sigma large, rounding of the log density can swamp h^2 W. A gaussian
# fit is equivariant in the response's scale: predict() of c * y must be c
# times predict() of y, draw for draw up to the optimizer. Data: d1 of the
# lane's probe with y centered, times c, rows 5 and 15. Also a case built
# so |eta| < 1 at rows while sigma is large: the field crosses zero there.
# Args: arm
args <- commandArgs(TRUE)
arm <- args[1]
libs <- c("C:/Users/adf44/source/r/rellib-r27",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (arm == "lane") libs <- c("C:/Users/adf44/source/r/wt-gpdraw-lib", libs)
.libPaths(libs)
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")),
    as.character(packageVersion("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
quiet <- function(expr) suppressWarnings(suppressMessages(expr))
set.seed(9200)
n <- 30
d <- data.frame(x = sort(stats::runif(n, 0, 10)))
d$y <- 2 * sin(d$x) + stats::rnorm(n, 0, 0.2)
d$g <- factor(rep(1:5, length.out = n))
u <- stats::rnorm(5, 0, 0.5)
d$y <- d$y + u[d$g]
d$y <- d$y - mean(d$y)
nd <- d[c(5L, 15L), c("x", "g")]
ref <- list()
for (rt in c("ml", "reml")) {
  for (cc in c(1, 1e4, 1e6, 1e-4)) {
    dd <- d
    dd$y <- d$y * cc
    fit <- quiet(frm(bf(y ~ gp(x) + (1 | g)), data = dd, family = gaussian(),
                     REML = rt == "reml"))
    # how many rows have |eta| < 1 at the fit, where h = 1e-3
    eta <- as.numeric(ns$eval_dpars(fit)[[1]]$mu)
    set.seed(1)
    p <- quiet(predict(fit, newdata = nd, summary = FALSE, ndraws = 2000))
    sdp <- apply(p, 2, stats::sd) / cc
    if (cc == 1) ref[[rt]] <- sdp
    cat(sprintf(paste0("SCALE %s %s c %g | sd/c %s | ratio to c=1 %s | ",
                       "min|eta| %.3g sigma %.3g\n"),
                arm, rt, cc, paste(sprintf("%.4f", sdp), collapse = " "),
                paste(sprintf("%.4f", sdp / ref[[rt]]), collapse = " "),
                min(abs(eta)), exp(fit$estimates$betad[1])))
  }
}
# a large-noise field whose mean crosses zero at many rows: eta small,
# sigma 1e4, the field's sd near 1e3
set.seed(7)
n <- 40
d2 <- data.frame(x = sort(stats::runif(n, 0, 10)))
d2$y <- 1e3 * sin(d2$x) * 0 + stats::rnorm(n, 0, 1e4)
d2$g <- factor(rep(1:4, length.out = n))
for (rt in c("ml", "reml")) {
  fit <- quiet(frm(bf(y ~ gp(x) + (1 | g)), data = d2, family = gaussian(),
                   REML = rt == "reml"))
  eta <- as.numeric(ns$eval_dpars(fit)[[1]]$mu)
  nt <- ns$gp_field_newton_plan(fit)
  zn <- if (!is.null(nt)) ns$gp_field_newton(fit, nt)
  # W from the second difference against its exact value 1 / sigma^2
  sig <- exp(fit$estimates$betad[1])
  # the lane's second difference on the package's own row density
  h <- 1e-3 * pmax(1, abs(eta))
  dp <- ns$eval_dpars(fit)[[1]]
  ll <- function(k) {
    dp$mu <- eta + k * h
    as.numeric(ns$row_lpdf(nt$fam, nt$y, nt$y, dp, nt$av,
                           ns$fit_extras(fit, nt$resp)))
  }
  w <- -(ll(1) - 2 * ll(0) + ll(-1)) / h^2
  rel <- abs(w * sig^2 - 1)
  cat(sprintf(paste0("NOISE %s %s | sigma %.4g min|eta| %.3g max|eta| %.3g | ",
                     "newton %s | W by 2nd diff / exact: max rel err %.3g, ",
                     "rows over 10%% %d of %d, min W*sigma^2 %.3g\n"),
              arm, rt, sig, min(abs(eta)),
              max(abs(eta)), if (is.null(zn)) "NULL" else "ok", max(rel),
              sum(rel > 0.1), length(rel), min(w * sig^2)))
  set.seed(1)
  p <- quiet(predict(fit, newdata = d2[c(5L, 20L), c("x", "g")],
                     summary = FALSE, ndraws = 2000))
  cat(sprintf("NOISE %s %s | predict sd %s (sigma %.4g)\n", arm, rt,
              paste(sprintf("%.1f", apply(p, 2, stats::sd)), collapse = " "),
              sig))
}
cat("DONE\n")
