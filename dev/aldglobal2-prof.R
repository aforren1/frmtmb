# Lane aldglobal2: Rprof of the prototype search on design E.
#   Rscript dev/aldglobal2-prof.R <seed> <n>
lib_arg <- "lane"
source("dev/aldglobal2-common.R")
source("dev/aldglobal2-qsearch.R")
a <- commandArgs(TRUE)
s <- as.integer(a[1]); n <- as.integer(a[2])
d <- make_E(s, n)
f <- frm(bf(y ~ x, quantile ~ z), family = asym_laplace(), data = d)
q <- as.numeric(ns$eval_dpars(f, b = NULL)$y$quantile)
eta <- qlogis(q)
lam <- (d$z - min(d$z)) / diff(range(d$z))
st <- qs_state(cbind(1, d$x), d$y, rep(1, n), lam, unname(f$opt$par[1:2]))
a0 <- eta[which.min(d$z)]; b0 <- eta[which.max(d$z)]
Rprof("dev/aldglobal2-out/prof.out", interval = 0.005)
t0 <- proc.time()[["elapsed"]]
sr <- qs_search(st, a0, b0, A = 3)
cat("time", proc.time()[["elapsed"]] - t0, "evals", sr$evals, "\n")
Rprof(NULL)
sp <- summaryRprof("dev/aldglobal2-out/prof.out")
print(head(sp$by.self, 15))
print(head(sp$by.total, 25))
