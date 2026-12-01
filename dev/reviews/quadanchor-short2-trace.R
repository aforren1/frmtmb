# Short check 2 of lane quadanchor: trace one stall ending (WEAK layout,
# true alpha 10, seed 4, start at alpha's stall) with verbose = TRUE, the
# escape's return and quad_settle()'s input and output.
#   Rscript quadanchor-short2-trace.R <lib|base> <alpha_true> <seed>
a <- commandArgs(TRUE)
lib <- "C:/Users/adf44/source/r/wt-quadanchor-lib"
.libPaths(c(if (a[1] == "lib") lib, "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
wrap <- function(name, show) {
  orig <- get(name, ns)
  unlockBinding(name, ns)
  assign(name, function(...) {
    r <- orig(...)
    show(list(...), r)
    r
  }, ns)
}
apar <- function(p) format(p[[length(p) - 1L]], digits = 6)
wrap("escape_stationary", function(args, r) {
  cat(sprintf("ESCAPE in alpha %s obj %.6f -> out alpha %s obj %.6f code %d score-fn %s esc %s\n",
              apar(args[[2]]$par), args[[2]]$objective, apar(r$par),
              r$objective, r$convergence, is.function(args$score),
              paste(names(r$stationary_escape),
                    format(r$stationary_escape, digits = 4), collapse = " ")))
})
wrap("quad_settle", function(args, r) {
  cat(sprintf("SETTLE in alpha %s obj %.6f -> out alpha %s obj %.6f code %d info %s\n",
              apar(args[[2]]$par), args[[2]]$objective, apar(r$opt$par),
              r$opt$objective, r$opt$convergence %||% NA,
              paste(names(r$info)[vapply(r$info, is.numeric, NA)],
                    vapply(r$info[vapply(r$info, is.numeric, NA)],
                           function(v) format(v[1], digits = 4), ""),
                    collapse = " ")))
})
sn <- function(n, alpha) {
  dl <- alpha / sqrt(1 + alpha^2)
  dl * (abs(stats::rnorm(n)) - sqrt(2 / pi)) +
    sqrt(1 - dl^2) * stats::rnorm(n)
}
al <- as.numeric(a[2])
s <- as.integer(a[3])
set.seed(9000 + 100 * al + s)
d <- data.frame(x = stats::rnorm(50), g = factor(rep(1:10, each = 5)))
d$y <- 0.5 * d$x + stats::rnorm(10, 0, 1.5)[d$g] + sn(50, al)
f <- suppressWarnings(frm(bf(y ~ x + (1 | g), sigma ~ 1, alpha ~ 1),
                          family = skew_normal(), data = d,
                          quadrature = TRUE, start = list(betad = c(0, 0)),
                          verbose = TRUE))
cat(sprintf("FINAL alpha %s ll %.6f code %d\n", apar(f$opt$par),
            as.numeric(logLik(f)), f$opt$convergence))
cat("END\n")
