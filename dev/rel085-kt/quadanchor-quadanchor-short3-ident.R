# rel085 key-table copy (lane quadanchor) of dev/reviews/quadanchor-short3-ident.R.
# Edits to the lane script (paths, libraries and the lib: line only;
# every computation, seed and design is unchanged):
#   - lib arm: c(rellib-r24, user lib) (was wt-quadanchor-lib, rellib-r23, user lib); base arm: c(rellib-r23, user lib) (unchanged)
# ----- original script follows -----
# Short check 3 of lane quadanchor: quadrature fits that never run off,
# a broad set, on one library. Saves estimates, logLik, warnings and
# time per fit so that quadanchor-short3-identcmp.R can test identical()
# against the other arm (quad_keep_best() now tapes a rule at each
# non-stationary candidate and prefers one a rule tapes at).
#   Rscript quadanchor-short3-ident.R <lib|base> <out.rds>
a <- commandArgs(TRUE)
lib <- "C:/Users/adf44/source/r/rellib-r24"
.libPaths(c(if (a[1] == "lib") lib else "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "version",
    format(packageVersion("frmtmb")), "\n")
fams <- list(
  poisson = function(eta, n) stats::rpois(n, exp(eta)),
  bernoulli = function(eta, n) stats::rbinom(n, 1, stats::plogis(eta)),
  binomial = function(eta, n) stats::rbinom(n, 6, stats::plogis(eta)),
  gaussian = function(eta, n) eta + stats::rnorm(n),
  negbinomial = function(eta, n) stats::rnbinom(n, size = 2, mu = exp(eta)),
  gamma = function(eta, n) stats::rgamma(n, shape = 3, rate = 3 / exp(eta))
)
famobj <- function(nm) {
  switch(nm, poisson = poisson(), bernoulli = bernoulli(),
         binomial = binomial(), gaussian = gaussian(),
         negbinomial = negbinomial(), gamma = Gamma(link = "log"))
}
layouts <- list(g20x5 = c(20, 5), g50x2 = c(50, 2), g8x25 = c(8, 25))
out <- list()
for (fn in names(fams)) for (lay in names(layouts)) {
  for (sdg in c(0, 0.05, 0.5, 1.5)) for (s in 1:2) {
    ng <- layouts[[lay]][1]
    m <- layouts[[lay]][2]
    n <- ng * m
    set.seed(1000 * s + round(100 * sdg) + 7 * ng)
    d <- data.frame(x = stats::rnorm(n), g = factor(rep(seq_len(ng),
                                                        each = m)))
    eta <- 0.2 + 0.5 * d$x + stats::rnorm(ng, 0, sdg)[d$g]
    d$y <- fams[[fn]](eta, n)
    if (fn == "binomial") d$tr <- 6L
    fo <- if (fn == "binomial") y | trials(tr) ~ x + (1 | g) else
      y ~ x + (1 | g)
    w <- character()
    t0 <- proc.time()[["elapsed"]]
    f <- tryCatch(withCallingHandlers(
      frm(fo, family = famobj(fn), data = d, quadrature = TRUE),
      warning = function(x) {
        w <<- c(w, class(x)[1])
        invokeRestart("muffleWarning")
      }, message = function(x) invokeRestart("muffleMessage")),
      error = function(e) e)
    tm <- proc.time()[["elapsed"]] - t0
    key <- paste(fn, lay, sdg, s)
    if (inherits(f, "error")) {
      out[[key]] <- list(err = conditionMessage(f), time = tm)
      cat(sprintf("IDENT %-34s ERROR %s\n", key,
                  substr(conditionMessage(f), 1, 70)))
      next
    }
    out[[key]] <- list(par = f$opt$par, ll = as.numeric(logLik(f)),
                       obj = f$opt$objective, code = f$opt$convergence,
                       w = w, time = tm)
    cat(sprintf("IDENT %-34s ll %.10f code %d time %.2f warn %s\n", key,
                out[[key]]$ll, f$opt$convergence, tm,
                if (length(w)) paste(unique(w), collapse = ",") else "none"))
  }
}
saveRDS(out, a[2])
cat("END\n")
