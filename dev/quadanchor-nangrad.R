# Lane quadanchor, item 5285: where the frozen rule's gradient is NaN.
# Fits SYMSMALL k (quadrature = TRUE); its tape is the rule anchored at
# alpha's stall (the estimate cannot be anchored). Reads the value and
# gradient of that tape along alpha's ray from the estimate.
#   Rscript dev/quadanchor-nangrad.R <lib|base> [case] [k]
a <- commandArgs(TRUE)
lib <- "C:/Users/adf44/source/r/wt-quadanchor-lib"
.libPaths(c(if (a[1] == "lib") lib, "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
case <- if (length(a) > 1) a[2] else "symsmall"
k <- if (length(a) > 2) as.integer(a[3]) else 0L
src <- readLines("dev/quadanchor-probe.R")
eval(parse(text = src[grep("^sn <- ", src):(grep("^m <- make", src) - 1L)]))
m <- make(case)
d <- m$d
d$y <- d$y * (1 + 2e-15 * k)
f <- suppressWarnings(frm(m$fo, family = skew_normal(), data = d,
                          quadrature = TRUE, start = list(betad = m$start)))
par <- f$opt$par
cat("lib:", dirname(find.package("frmtmb")), "\n")
cat("estimate:", format(par, digits = 6), "\n")
cat("tape anchored at:", format(f$obj$par, digits = 6), "\n")
ia <- which(names(par) == "betad")[-1]
for (s in c(1e2, 1e3, 1e4, 3e4, 1e5, 3e5, 1e6, 3e6, 1e7, 3e7)) {
  p2 <- par
  p2[ia] <- par[ia] / max(abs(par[ia])) * s
  v <- f$obj$fn(p2)
  g <- f$obj$gr(p2)
  cat(sprintf("alpha %.0e value %.8f grad %s\n", s, v,
              paste(format(as.numeric(g), digits = 3), collapse = " ")))
}
