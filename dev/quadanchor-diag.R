# Lane quadanchor: why a rule taped at a run-off alpha is not finite.
# Fits SYMSMALL (k = 0) with quadrature = TRUE, then at the estimate:
# the Laplace inner solve, a rule taped at the estimate (as tape_at()
# does), its value and gradient, and the same with alpha capped.
#   Rscript dev/quadanchor-diag.R <lib|base> [case] [k]
a <- commandArgs(TRUE)
lib <- "C:/Users/adf44/source/r/wt-quadanchor-lib"
.libPaths(c(if (a[1] == "lib") lib, "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
case <- if (length(a) > 1) a[2] else "symsmall"
k <- if (length(a) > 2) as.integer(a[3]) else 0L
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
cat("rule ll", -f$opt$objective, "exact", exact_ll(par, d, ax), "\n")
frame <- f$frame
nll <- ns$build_objective(frame)
est <- f$estimates
cat("estimates b range:", range(est$b), "\n")
lap <- RTMB::MakeADFun(nll, est, random = "b", map = frame$map,
                       silent = TRUE)
lv <- try(lap$fn(par))
cat("laplace fn at estimate:", lv, "\n")
pl <- lap$env$parList(par)
cat("laplace modes:", format(pl$b, digits = 5), "\n")
cat("laplace -ll", lv, " -> ll", -lv, "\n")
q <- RTMB::MakeADFun(nll, pl, random = "b", map = frame$map,
                     integrate = ns$quad_gk_integrate(), silent = TRUE)
qv <- try(q$fn(q$par))
cat("rule taped at estimate: fn", qv, "\n")
qg <- try(q$gr(q$par))
cat("gradient:", format(qg, digits = 4), "\n")
# per group: the rule's contribution, by taping each group alone
cat("exact per group, rule per group (rule from a data subset):\n")
# smaller alpha along the same direction: where does the rule stop taping
ia <- which(names(par) == "betad")[-1]
for (s in c(1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7)) {
  p2 <- par
  p2[ia] <- par[ia] / max(abs(par[ia])) * s
  pl2 <- lap$env$parList(p2)
  lv2 <- try(lap$fn(p2), silent = TRUE)
  pl2 <- lap$env$parList(p2)
  q2 <- try(RTMB::MakeADFun(nll, pl2, random = "b", map = frame$map,
                            integrate = ns$quad_gk_integrate(),
                            silent = TRUE), silent = TRUE)
  v2 <- if (inherits(q2, "try-error")) NA else try(q2$fn(q2$par),
                                                   silent = TRUE)
  g2 <- if (inherits(q2, "try-error")) NA else
    try(max(abs(q2$gr(q2$par))), silent = TRUE)
  cat(sprintf("alpha %.0e laplace %s rule %s maxgrad %s exact %.6f\n", s,
              format(-as.numeric(lv2), digits = 10),
              format(-as.numeric(v2), digits = 10),
              format(as.numeric(g2), digits = 4), exact_ll(p2, d, ax)))
}
