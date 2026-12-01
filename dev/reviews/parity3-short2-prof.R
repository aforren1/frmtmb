# Second short check of lane parity3: where the time of coef() goes on a
# whitened REML fit just below joint_root_limit() (3990 levels, the
# parity3-short2-bigwhite.R design), by Rprof.
.libPaths(c("C:/Users/adf44/source/r/wt-parity3-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
set.seed(7)
L <- 3990L
n <- 3L * L
g <- factor(rep(seq_len(L), each = 3L))
x <- runif(n, 0, 10)
y <- 1 + 0.3 * x - 0.02 * x^2 + rnorm(L, 0, 0.7)[g] + rnorm(n)
dd <- data.frame(y, x, g)
fit <- suppressWarnings(frm(bf(y ~ poly(x, 7, raw = TRUE) + (1 | g)),
                            family = gaussian(), data = dd, REML = TRUE))
pf <- "C:/Users/adf44/source/r/frmtmb-wt-parity3/dev/reviews/parity3-short2-prof.out"
t0 <- proc.time()[[3]]
Rprof(pf, interval = 0.02)
cf <- coef(fit)
Rprof(NULL)
cat("coef() elapsed", proc.time()[[3]] - t0, "s\n")
s <- summaryRprof(pf)
print(head(s$by.total[, c("total.time", "total.pct", "self.time")], 25))
print(head(s$by.self[, c("self.time", "self.pct")], 10))
unlink(pf)
