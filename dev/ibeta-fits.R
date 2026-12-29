# Fits that read the incomplete beta, on one build.
#   Rscript dev/ibeta-fits.R <lib> <case>
ar <- commandArgs(TRUE)
.libPaths(c(ar[1], "C:/Users/adf44/source/r/rellib-r32", "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
set.seed(11); n <- 200L; G <- 20L; N <- 8L * n
g <- rep(1:G, length.out = N); x <- rnorm(N); re <- rnorm(G, 0, .5)[g]
keep <- function(y, ok) { k <- which(ok)[1:n]; data.frame(y = y[k], x = x[k], g = factor(g[k])) }
cs <- switch(ar[2],
  student = { y <- .5*x + re + rt(N, 5); list(bf(y | trunc(lb = -1) ~ x + (1 | g)), keep(y, y > -1), student()) },
  negbin = { y <- rnbinom(N, mu = exp(1 + .4*x + re), size = 2); list(bf(y | trunc(lb = 2) ~ x + (1 | g)), keep(y, y > 2), negbinomial()) },
  xbeta = { z <- rbeta(N, plogis(.5*x + re)*4, plogis(-.5*x - re)*4); y <- pmin(pmax(1.2*z - .1, 0), 1); list(bf(y ~ x + (1 | g)), keep(y, TRUE | y >= 0), xbeta()) },
  xbeta_fixed = { z <- rbeta(N, plogis(.5*x)*4, plogis(-.5*x)*4); y <- pmin(pmax(1.2*z - .1, 0), 1); list(bf(y ~ x), data.frame(y, x), xbeta()) },
  beta_fixed = { y <- rbeta(N, plogis(.5*x)*8, plogis(-.5*x)*8); k <- y > .1; list(bf(y | trunc(lb = .1) ~ x), data.frame(y = y[k], x = x[k]), Beta()) })
t <- system.time(f <- frm(cs[[1]], data = cs[[2]], family = cs[[3]]))[[3]]
cat(sprintf("%-12s %-7s %6.1f s logLik %.8f est %s se %s\n", ar[2], basename(ar[1]), t, as.numeric(logLik(f)), paste(format(fixef(f)[,1], digits = 7), collapse = " "), paste(format(fixef(f)[,2], digits = 6), collapse = " ")))
