# Lane slopecenter, fix round 4 (G3): where the first fitted() spends its
# time at 6000 rows (the third re-review's cost designs), by Rprof, for
# the default and autoscale = FALSE. Prints the elapsed time of frm(),
# summary() and fitted(), and the top functions of fitted() by total time.
# Usage: Rscript dev/slopecenter-prof4.R <lib|none> [tag]
setwd("C:/Users/adf44/source/r/frmtmb-wt-slopecenter")
a <- commandArgs(TRUE)
.libPaths(c(if (a[1] != "none") a[1], "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "\n")
mkd <- function(seed, c0, s, ng) {
  set.seed(seed)
  g <- factor(rep(seq_len(ng), each = 15))
  n <- length(g)
  z <- rnorm(n)
  eta <- 0.5 + rnorm(ng, 0, 0.5)[g] + rnorm(ng, 0, 0.5)[g] * z + 0.3 * z
  data.frame(g = g, x = c0 + s * z, y = eta + rnorm(n))
}
el <- function(expr) {
  t0 <- proc.time()[["elapsed"]]
  force(expr)
  proc.time()[["elapsed"]] - t0
}
pf <- tempfile(fileext = ".out")
for (des in list(list("age n6000", 40, 10, 400),
                 list("year n6000", 2000, 3, 400))) {
  d <- mkd(1, des[[2]], des[[3]], des[[4]])
  for (au in list(NULL, FALSE)) {
    ctl <- frmtmb_control(autoscale = au)
    t1 <- el(f <- suppressWarnings(frm(y ~ x + (1 + x | g), data = d,
                                       control = ctl)))
    t2 <- el(suppressWarnings(summary(f)))
    Rprof(pf, interval = 0.01)
    t3 <- el(suppressWarnings(fitted(f)))
    Rprof(NULL)
    cat(sprintf("%-10s autoscale %-5s frm %.2f | summary %.2f | fitted %.2f\n",
                des[[1]], format(au %||% "NULL"), t1, t2, t3))
    sp <- summaryRprof(pf)$by.total
    sp <- sp[!grepl("^\"(force|el|withCallingHandlers|suppressWarnings|tryCatch|doTryCatch|tryCatchList|tryCatchOne|fitted|<Anonymous>|eval|do.call)\"$", rownames(sp)), ]
    print(utils::head(sp[, c("total.time", "self.time")], 22))
  }
}
