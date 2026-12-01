# Lane quadanchor, item 5277: why the standard-error check calls
# (Intercept) and x flat beside run-off alphas. Fits a case of
# dev/quadanchor-probe.R; at the estimate reads the SE verdicts, the
# frozen tape's Hessian (the fit's own, anchored at alpha's stall), and
# the Hessian of a rule anchored at the estimate with alpha pulled back
# to 1e4 along its ray (where a rule tapes and reads the exact value).
#   Rscript dev/quadanchor-flat.R <lib|base> <case> <k>
a <- commandArgs(TRUE)
lib <- "C:/Users/adf44/source/r/wt-quadanchor-lib"
.libPaths(c(if (a[1] == "lib") lib, "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
case <- a[2]
k <- as.integer(a[3])
src <- readLines("dev/quadanchor-probe.R")
eval(parse(text = src[grep("^sn <- ", src):(grep("^m <- make", src) - 1L)]))
m <- make(case)
d <- m$d
d$y <- d$y * (1 + 2e-15 * k)
w <- character()
f <- withCallingHandlers(
  frm(m$fo, family = skew_normal(), data = d, quadrature = TRUE,
      start = list(betad = m$start)),
  warning = function(x) {
    w <<- c(w, substr(conditionMessage(x), 1, 150))
    invokeRestart("muffleWarning")
  }, message = function(x) invokeRestart("muffleMessage"))
cat("lib:", dirname(find.package("frmtmb")), "\n")
for (x in w) cat("WARN", x, "\n")
p <- f$opt$par
cat("estimate:", format(p, digits = 5), "\n")
cat("tape anchored at:", format(f$obj$par, digits = 5), "\n")
sdr <- suppressWarnings(ns$sdr_of(f))
cat("se_lost:", paste(names(sdr$se_lost), sdr$se_lost, sep = "=",
                      collapse = " "), "\n")
cat("rule at the estimate:", ns$quad_reanchored_fn(f)(p), "\n")
hs <- function(fn, gr, at) {
  H <- stats::optimHess(at, fn, gr)
  e <- eigen(H, symmetric = TRUE)
  cat("  diag:", format(diag(H), digits = 3), "\n")
  cat("  eigen:", format(e$values, digits = 3), "\n")
}
cat("frozen tape's Hessian at the estimate:\n")
hs(f$obj$fn, f$obj$gr, p)
ia <- which(names(p) == "betad")[-1]
for (s in c(1e3, 1e4)) {
  p2 <- p
  p2[ia] <- p[ia] / max(abs(p[ia])) * s
  o <- attr(ns$quad_reanchored_fn(f), "obj_at")(p2)
  cat(sprintf("rule anchored at alpha scaled to %.0e: value %.8f exact %.6f\n",
              s, o$fn(p2), -exact_ll(p2, d, case == "alphax")))
  hs(o$fn, o$gr, p2)
}
