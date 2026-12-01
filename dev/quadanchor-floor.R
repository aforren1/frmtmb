# Lane quadanchor: does a bounded skew-normal argument let a rule tape at
# a run-off alpha? Replaces RTMBdist's dskewnorm() in this process: W > 0
# reads pnorm() at W * tanh(w / W); W < 0 reads it at max(w, W) and
# continues below W with the tail's two leading terms (as the probit's
# logit_eta does); W = 0 keeps RTMBdist's own. Then scans alpha along
# the fit's run-off ray as dev/quadanchor-diag.R does.
#   Rscript dev/quadanchor-floor.R <lib|base> [case] [k] [W]
a <- commandArgs(TRUE)
lib <- "C:/Users/adf44/source/r/wt-quadanchor-lib"
.libPaths(c(if (a[1] == "lib") lib, "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
case <- if (length(a) > 1) a[2] else "symsmall"
k <- if (length(a) > 2) as.integer(a[3]) else 0L
W <- if (length(a) > 3) as.numeric(a[4]) else 1e9
src <- readLines("dev/quadanchor-probe.R")
eval(parse(text = src[grep("^sn <- ", src):(grep("^m <- make", src) - 1L)]))
m <- make(case)
d <- m$d
d$y <- d$y * (1 + 2e-15 * k)
f <- suppressWarnings(frm(m$fo, family = skew_normal(), data = d,
                          quadrature = TRUE, start = list(betad = m$start)))
ax <- case == "alphax"
par <- f$opt$par
cat("estimate:", format(par, digits = 6), "\n")
if (W != 0) {
  rns <- asNamespace("RTMBdist")
  unlockBinding("dskewnorm", rns)
  assign("dskewnorm", function(x, xi = 0, omega = 1, alpha = 0,
                               log = FALSE) {
    z <- (x - xi) / omega
    w <- alpha * z
    lp <- if (W > 0) RTMB::pnorm(W * tanh(w / W), log.p = TRUE) else {
      cap <- -W
      e <- w + 0.5 * ((-cap - w) + abs(-cap - w))
      RTMB::pnorm(e, log.p = TRUE) - 0.5 * (w - e) * (w + e) -
        log1p((e - w) / cap)
    }
    ld <- RTMB::dnorm(z, log = TRUE) + (log(2) - log(omega) + lp)
    if (log) ld else exp(ld)
  }, envir = rns)
  cat("dskewnorm replaced, W =", W, "\n")
}
frame <- f$frame
nll <- ns$build_objective(frame)
est <- f$estimates
lap <- RTMB::MakeADFun(nll, est, random = "b", map = frame$map,
                       silent = TRUE)
ia <- which(names(par) == "betad")[-1]
for (s in c(1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8)) {
  p2 <- par
  p2[ia] <- par[ia] / max(abs(par[ia])) * s
  lv2 <- try(lap$fn(p2), silent = TRUE)
  pl2 <- lap$env$parList(p2)
  q2 <- try(RTMB::MakeADFun(nll, pl2, random = "b", map = frame$map,
                            integrate = ns$quad_gk_integrate(),
                            silent = TRUE), silent = TRUE)
  v2 <- if (inherits(q2, "try-error")) NA else try(q2$fn(q2$par),
                                                   silent = TRUE)
  g2 <- if (inherits(q2, "try-error")) NA else
    try(q2$gr(q2$par), silent = TRUE)
  cat(sprintf("alpha %.0e rule %s exact %.6f grad %s\n", s,
              format(-as.numeric(v2), digits = 10), exact_ll(p2, d, ax),
              paste(format(as.numeric(g2), digits = 3), collapse = " ")))
}
