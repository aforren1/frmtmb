# Short check 2 of lane quadanchor: three draws of quadanchor-short2-finite.R
# (WEAK's layout) ended with alpha at its stationary point, 0. Is that the
# lane's or 0.84.0's? Same data, one library per process; also the fit
# from the default start and the exact value at both ends.
#   Rscript quadanchor-short2-stall2.R <lib|base> (full warning text)
a <- commandArgs(TRUE)
lib <- "C:/Users/adf44/source/r/wt-quadanchor-lib"
.libPaths(c(if (a[1] == "lib") lib, "C:/Users/adf44/source/r/rellib-r23",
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
fo <- bf(y ~ x + (1 | g), sigma ~ 1, alpha ~ 1)
for (cs in list(c(10, 4), c(30, 2), c(30, 4))) {
  al <- cs[1]
  s <- cs[2]
  set.seed(9000 + 100 * al + s)
  d <- data.frame(x = stats::rnorm(50), g = factor(rep(1:10, each = 5)))
  d$y <- 0.5 * d$x + stats::rnorm(10, 0, 1.5)[d$g] + sn(50, al)
  for (st in c("stall", "default")) {
    w <- character()
    f <- withCallingHandlers(
      if (st == "stall") {
        frm(fo, family = skew_normal(), data = d, quadrature = TRUE,
            start = list(betad = c(0, 0)))
      } else {
        frm(fo, family = skew_normal(), data = d, quadrature = TRUE)
      },
      warning = function(x) {
        w <<- c(w, paste0(class(x)[1], ": ", substr(conditionMessage(x), 1,
                                                    600)))
        invokeRestart("muffleWarning")
      }, message = function(x) invokeRestart("muffleMessage"))
    p <- f$opt$par
    esc <- f$opt$stationary_escape
    cat(sprintf("STALL alpha_true %g seed %d start %-7s alpha %.5g ll %.6f exact %.6f code %d esc %s\n",
                al, s, st, p[[length(p) - 1L]], as.numeric(logLik(f)),
                exact(p, d, "B"), f$opt$convergence,
                if (is.null(esc)) "none" else
                  paste(names(esc), format(esc, digits = 3), collapse = " ")))
    for (x in w) cat("  WARN", x, "\n")
  }
}
cat("END\n")
