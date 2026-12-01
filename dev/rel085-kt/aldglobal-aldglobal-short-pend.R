# rel085 key-table copy (lane aldglobal) of dev/reviews/aldglobal-short-pend.R.
# Edits to the lane script (paths, libraries and the lib: line only;
# every computation, seed and design is unchanged):
#   - source(): dev/reviews/aldglobal-review-common.R -> dev/rel085-kt/aldglobal-aldglobal-review-common.R
#   - readLines(): dev/reviews/aldglobal-review-scale.R -> dev/rel085-kt/aldglobal-aldglobal-review-scale.R (its mk() lines are unchanged)
# ----- original script follows -----
# Short review of aldglobal fix round 1: a fit with an estimated quantile
# whose profile rises toward p = 0 or 1 has no maximum (tinyE seed 3:
# -11.0855 at 1 - 1e-2, -10.99510 at 1 - 1e-10). Is any such fit called
# global (code 0) on the final build? Tiny data, sigma ~ z and a constant
# sigma, many seeds; the fitted quantile and, for each global fit with
# the quantile within 1e-3 of an end, the profile toward that end.
#   Rscript dev/reviews/aldglobal-short-pend.R <lane|base> <seeds>
a <- commandArgs(TRUE)
lib_arg <- a[1]
seeds <- eval(parse(text = a[2]))
source("dev/rel085-kt/aldglobal-aldglobal-review-common.R")
src <- readLines("dev/rel085-kt/aldglobal-aldglobal-review-scale.R")
i0 <- grep("^mk <- function", src); i1 <- grep("^res <- NULL", src) - 1
eval(parse(text = src[i0:i1]))
tab <- NULL
for (kind in c("scale", "const")) for (s in seeds) {
  m <- mk("tinyE", s)
  fo <- if (kind == "scale") m$fo else bf(y ~ x)
  r <- cap(frm(fo, family = asym_laplace(), data = m$d))
  f <- r$v
  if (inherits(f, "error")) next
  q <- frmtmb:::eval_dpars(f)[[1L]]$quantile[1L]
  glob <- isTRUE(f$opt$ald_cert$global)
  X <- cbind(1, m$d$x); y <- m$d$y; z <- m$d$z; w <- m$d$w; W <- sum(w)
  end_rise <- NA
  if (glob && min(q, 1 - q) < 1e-3) {
    prof <- function(p) {
      if (kind == "const") {
        return(W * (log(p) + log1p(-p)) - W * (ref_logT(X, y, log(w), p) -
                                                 log(W)) - W)
      }
      stats::optimize(function(g) {
        W * (log(p) + log1p(-p)) - W * (ref_logT(X, y, log(w) - g * z, p) -
                                          log(W)) - g * sum(w * z) - W
      }, c(-6, 6), maximum = TRUE, tol = 1e-10)$objective
    }
    ends <- if (q > 0.5) 1 - c(1e-3, 1e-6, 1e-9) else c(1e-3, 1e-6, 1e-9)
    pv <- vapply(ends, prof, 0)
    end_rise <- all(diff(pv) > 0)
    cat(sprintf("   profile toward the end: %s\n",
                paste(sprintf("%.8f", pv), collapse = " ")))
  }
  cat(sprintf("%-5s s%2d code %d global %-5s quantile %.10f ll %.8f end-rise %s | %s\n",
              kind, s, f$opt$convergence, glob, q, as.numeric(logLik(f)),
              end_rise, paste(unique(sub("^frmtmb_", "", r$wc)), collapse = ",")))
  tab <- rbind(tab, data.frame(kind = kind, glob = glob,
                               nearend = min(q, 1 - q) < 1e-3,
                               rise = isTRUE(end_rise)))
}
for (k in split(tab, tab$kind)) {
  cat(sprintf("SUMMARY %s: n %d | global %d | global with quantile within 1e-3 of an end %d | of them profile still rising %d\n",
              k$kind[1], nrow(k), sum(k$glob), sum(k$glob & k$nearend),
              sum(k$glob & k$rise)))
}
cat("DONE\n")
