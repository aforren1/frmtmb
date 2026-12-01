# Lane quadanchor, fix round 2: the rule taped at a pulled-back estimate,
# its value and gradient there and a short way off in each coordinate.
#   Rscript dev/quadanchor-gradat.R <case> <k>
a <- commandArgs(TRUE)
.libPaths(c("C:/Users/adf44/source/r/wt-quadanchor-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
src <- readLines("dev/quadanchor-probe.R")
eval(parse(text = src[grep("^sn <- ", src):(grep("^m <- make", src) - 1L)]))
m <- make(a[1])
d <- m$d
d$y <- d$y * (1 + 2e-15 * as.integer(a[2]))
f <- suppressWarnings(frm(m$fo, family = skew_normal(), data = d,
                          quadrature = TRUE, start = list(betad = m$start)))
p <- f$opt$par
o <- f$obj
cat("tape anchored at estimate:", isTRUE(all.equal(unname(o$par), unname(p))), "\n")
cat("value", o$fn(p), "grad", format(o$gr(p), digits = 4), "\n")
for (j in seq_along(p)) for (s in c(1e-4, 1e-2)) {
  q <- p
  q[j] <- q[j] + s * max(1, abs(q[j]))
  g <- o$gr(q)
  cat(sprintf("coord %d +%g: value %s grad finite %s\n", j, s,
              format(o$fn(q)), all(is.finite(g))))
}
