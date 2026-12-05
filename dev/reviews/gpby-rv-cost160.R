# Review of lane gpby: dev/gpby-r87-cost-joint.R at n 160. What the joint sweep
# (gp_marginal_joint()) costs. One process, the lane build; per row two
# arms, "lane" (the build) and "off" (gp_marginal_joint() replaced by a
# function returning no cell, which is the base build's start), each run
# twice in rotated order, the faster of the two runs kept. Also prints
# both arms' logLik (on the rows the fix does not move they must agree).
# Data: dev/gpby-r87-scope.R's classes and rows.
#   Rscript dev/gpby-r87-cost-joint.R <classes comma> <seeds R expr>
args <- commandArgs(TRUE)
.libPaths(c("C:/Users/adf44/source/r/wt-gpby-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb at", find.package("frmtmb"), "\n")
ns <- asNamespace("frmtmb")
put <- function(nm, f) {
  unlockBinding(nm, ns); assign(nm, f, envir = ns); lockBinding(nm, ns)
}
real <- ns$gp_marginal_joint
stopifnot(is.function(real))
off <- function(s, gpi, phis, prs, scales, lrs) list()
classes <- strsplit(args[1], ",")[[1]]
seeds <- eval(parse(text = args[2]))
curves <- list(mix = function(x) 2 * sin(3 * x) + 0.5 * x,
               wig = function(x) sin(7 * x) + 0.2 * x,
               two = function(x) sin(x) + 0.4 * sin(10 * x),
               smooth = function(x) sin(x),
               step = function(x) 2 * (x > 5) - 1)
mk <- function(cl, x, f, n) {
  z <- rnorm(n)
  e <- 0.02 * rnorm(n)
  switch(cl,
    byc = {
      g <- factor(sample(c("a", "b"), n, TRUE))
      list(d = data.frame(x = x, z = z, g = g, y = f(x) + e),
           fo = bf(y ~ g + gp(x, by = g)), fam = gaussian())
    },
    by = {
      g <- factor(sample(c("a", "b"), n, TRUE))
      list(d = data.frame(x = x, z = z, g = g, y = f(x) + e),
           fo = bf(y ~ g + gp(x, by = g), sigma ~ z), fam = gaussian())
    },
    twoc = {
      x2 <- round(runif(n, 0, 10), 4)
      list(d = data.frame(x = x, x2 = x2, z = z,
                          y = f(x) + 0.5 * cos(x2) + e),
           fo = bf(y ~ gp(x) + gp(x2)), fam = gaussian())
    },
    byp = {
      g <- factor(sample(c("a", "b"), n, TRUE))
      list(d = data.frame(x = x, z = z, g = g,
                          y = rpois(n, exp(f(x) / 2 + 1))),
           fo = bf(y ~ g + gp(x, by = g)), fam = poisson())
    })
}
fit1 <- function(m) {
  t0 <- proc.time()[[3]]
  f <- suppressWarnings(suppressMessages(frm(m$fo, data = m$d,
                                             family = m$fam)))
  list(el = proc.time()[[3]] - t0, ll = as.numeric(logLik(f)))
}
row <- 0L
for (cl in classes) for (seed in seeds) for (cn in names(curves)) {
  for (n in c(160L)) {
    set.seed(74000 + seed * 31 + n)
    x <- sort(round(runif(n, 0, 10), 4))
    m <- mk(cl, x, curves[[cn]], n)
    row <- row + 1L
    arms <- if (row %% 2L) c("lane", "off", "off", "lane") else
      c("off", "lane", "lane", "off")
    res <- list(lane = list(), off = list())
    for (a in arms) {
      put("gp_marginal_joint", if (a == "lane") real else off)
      res[[a]][[length(res[[a]]) + 1L]] <- fit1(m)
      put("gp_marginal_joint", real)
    }
    tl <- min(vapply(res$lane, `[[`, 0, "el"))
    to <- min(vapply(res$off, `[[`, 0, "el"))
    cat(sprintf("COSTJ %s %s %d %d | lane %.2f off %.2f | ll lane %.6f off %.6f\n",
                cl, cn, n, seed, tl, to, res$lane[[1]]$ll, res$off[[1]]$ll))
    flush.console()
  }
}
cat("DONE\n")
