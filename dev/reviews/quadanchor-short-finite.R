# Short check of lane quadanchor, fix round 1: does frmtmb_quad_runoff
# fire on fits that reached a finite maximum? Skew normals with (1 | g)
# whose true alpha is moderate, started at alpha's stall as in the sweep.
# For each fit that warns run-off: the exact marginal log-likelihood at
# the estimate (quadanchor-review-exact.R, method B), the exact maximum
# at the half-normal limit of the estimate's sign (other parameters
# re-optimized), and the exact gain from re-optimizing the other
# parameters at the reported alpha. A warned fit above the limit and
# stationary is a false warning.
#   Rscript quadanchor-short-finite.R <alphas> <seeds> <out.rds>
a <- commandArgs(TRUE)
.libPaths(c("C:/Users/adf44/source/r/wt-quadanchor-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "\n")
src <- readLines("quadanchor-review-exact.R")
eval(parse(text = src[seq_len(grep("^if \\(mode == \"fits\"\\)", src) - 1L)]
           [-(1:grep("^mode <- ", src))]))
sn <- function(n, alpha) {
  dl <- alpha / sqrt(1 + alpha^2)
  dl * (abs(stats::rnorm(n)) - sqrt(2 / pi)) +
    sqrt(1 - dl^2) * stats::rnorm(n)
}
alphas <- eval(parse(text = a[1]))
seeds <- eval(parse(text = a[2]))
fo <- bf(y ~ x + (1 | g), sigma ~ 1, alpha ~ 1)
out <- list()
for (al in alphas) for (s in seeds) {
  set.seed(7000 + 100 * al + s)
  d <- data.frame(x = stats::rnorm(60), g = factor(rep(1:15, each = 4)))
  d$y <- 0.5 * d$x + stats::rnorm(15, 0, 0.8)[d$g] + sn(60, al)
  w <- character()
  t0 <- proc.time()[["elapsed"]]
  f <- withCallingHandlers(
    frm(fo, family = skew_normal(), data = d, quadrature = TRUE,
        start = list(betad = c(0, 0))),
    warning = function(x) {
      w <<- c(w, class(x)[1])
      invokeRestart("muffleWarning")
    }, message = function(x) invokeRestart("muffleMessage"))
  tm <- proc.time()[["elapsed"]] - t0
  p <- f$opt$par
  ia <- length(p) - 1L
  ro <- "frmtmb_quad_runoff" %in% w
  ex <- exact(p, d, "B")
  lim <- NA_real_
  cgain <- NA_real_
  if (ro) {
    free <- setdiff(seq_along(p), ia)
    sgn <- sign(p[[ia]])
    fl <- function(q) {
      pp <- p
      pp[free] <- q
      -exact(pp, d, "A", alpha = sgn * Inf)
    }
    lim <- -stats::optim(p[free], fl, method = "Nelder-Mead",
                         control = list(reltol = 1e-12, maxit = 2000))$value
    fc <- function(q) {
      pp <- p
      pp[free] <- q
      -exact(pp, d, "B")
    }
    cgain <- -stats::optim(p[free], fc, method = "Nelder-Mead",
                           control = list(reltol = 1e-12,
                                          maxit = 2000))$value - ex
  }
  esc <- f$opt$stationary_escape
  cat(sprintf(paste0("FIN alpha_true %g seed %d alpha %.5g ll %.6f exact %.6f",
                     " limit %.6f above_limit %.2e cond_gain %.2e code %d",
                     " runoff %s pulled %s kept %s time %.1f warn %s\n"),
              al, s, p[[ia]], as.numeric(logLik(f)), ex, lim, ex - lim,
              cgain, f$opt$convergence, ro,
              format(esc[["pulled"]] %||% NA), format(esc[["kept_pulled"]] %||% NA),
              tm, if (length(w)) paste(unique(w), collapse = ",") else "none"))
  out[[length(out) + 1L]] <- list(al = al, s = s, par = p, w = w, ex = ex,
                                  lim = lim, cgain = cgain)
  saveRDS(out, a[3])
}
cat("END\n")
