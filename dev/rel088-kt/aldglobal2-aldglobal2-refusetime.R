# Lane aldglobal2, fix round (HIGH 1): how long a refused quadrature
# attempt costs before the default fit falls back to the Laplace
# approximation. The review's mm() model (120 rows, seed 20261207,
# smoothing 0.5) and its nested model at 2000 rows (seed 20261210,
# default smoothing): the default call, quadrature = FALSE and
# quadrature = TRUE (an error), each timed, interleaved in one process
# (two rounds, the minimum kept).
#   Rscript dev/aldglobal2-refusetime.R <base|lane>
lib_arg <- commandArgs(TRUE)[1]
source("dev/rel088-kt/aldglobal2-aldglobal2-common.R")
set.seed(20261207)
n <- 120
d1 <- data.frame(x = rnorm(n), z = rnorm(n), g = factor(rep(1:24, each = 5)),
                 h = factor(rep(1:6, length.out = n)),
                 g2 = factor(sample(1:24, n, TRUE)))
d1$y <- 1 + 0.5 * d1$x + rnorm(24, 0, 0.7)[d1$g] + rnorm(n)
set.seed(20261210)
n2 <- 2000
G <- n2 / 10
d2 <- data.frame(x = rnorm(n2), g = factor(rep(seq_len(G), each = 10)),
                 k = factor(rep(1:2, length.out = n2)))
d2$y <- 1 + 0.5 * d2$x + rnorm(G, 0, 0.7)[d2$g] + rnorm(n2)
cases <- list(
  mm = list(fo = bf(y ~ x + (1 | mm(g, g2)), quantile = 0.5), d = d1,
            fam = quantile_elf(smoothing = 0.5)),
  nest2000 = list(fo = bf(y ~ x + (1 | g / k), quantile = 0.5), d = d2,
                  fam = quantile_elf()))
for (nm in names(cases)) {
  cs <- cases[[nm]]
  res <- list()
  for (rd in 1:2) for (arm in c("default", "laplace", "quadrature")) {
    t0 <- proc.time()
    r <- cap(switch(arm,
      default = frm(cs$fo, family = cs$fam, data = cs$d),
      laplace = frm(cs$fo, family = cs$fam, data = cs$d, quadrature = FALSE),
      quadrature = frm(cs$fo, family = cs$fam, data = cs$d,
                       quadrature = TRUE)))
    tt <- (proc.time() - t0)[["elapsed"]]
    f <- r$v
    out <- if (inherits(f, "error")) {
      paste0("ERROR [", paste(class(f), collapse = ","), "] ",
             substr(gsub("\\s+", " ", conditionMessage(f)), 1, 110))
    } else {
      sprintf("ll %.10f code %d quad %s | %s", as.numeric(logLik(f)),
              f$opt$convergence, isTRUE(f$quadrature),
              paste(unique(sub("^frmtmb_", "", r$wc)), collapse = ","))
    }
    key <- arm
    res[[key]] <- c(res[[key]], tt)
    cat(sprintf("REFUSE %s %-8s round %d %-10s %.2f s | %s\n", lib_arg, nm,
                rd, arm, tt, out))
  }
  cat(sprintf("REFUSE %s %-8s minimum: default %.2f s, laplace %.2f s, quadrature (refused) %.2f s\n",
              lib_arg, nm, min(res$default), min(res$laplace),
              min(res$quadrature)))
}
cat("DONE\n")
