# Lane aldglobal2, item 1: the quantile model's search from the worktree's
# R/ald-*.R (sourced over the installed namespace, so no install is
# needed), on design E at n rows, timed in one process.
#   Rscript dev/aldglobal2-qmtime.R <n> <seeds>
lib_arg <- "lane"
a <- commandArgs(TRUE)
n <- as.integer(a[1])
seeds <- eval(parse(text = a[2]))
source("dev/aldglobal2-common.R")
wt <- new.env(parent = ns)
for (f in c("R/ald-fixed.R", "R/ald-qmodel.R")) sys.source(f, envir = wt)
for (s in seeds) {
  d <- make_E(s, n)
  f <- suppressWarnings(frm(bf(y ~ x, quantile ~ z), family = asym_laplace(),
                            data = d))
  q <- as.numeric(ns$eval_dpars(f, b = NULL)$y$quantile)
  eta <- qlogis(q)
  blk <- list(X = cbind(1, d$x), y = d$y, w = rep(1, n))
  dir <- list(lam = (d$z - min(d$z)) / diff(range(d$z)))
  pf <- paste0("dev/aldglobal2-out/qmprof-", n, "-", s, ".out"); Rprof(pf, interval = 0.01)
  t0 <- proc.time()
  sr <- wt$ald_qmodel_search(blk, dir, eta[which.min(d$z)],
                             eta[which.max(d$z)], unname(f$opt$par[1:2]),
                             2e-5)
  tt <- proc.time() - t0
  Rprof(NULL)
  sp <- summaryRprof(pf)
  print(head(sp$by.self, 15)); print(head(sp$by.total[grepl("ald|^\"which|plogis|order", rownames(sp$by.total)), ], 15))
  cat(sprintf("E n %d seed %d: elapsed %.2f cpu %.2f evals %d proved %s value %.10f\n",
              n, s, tt[["elapsed"]], tt[["user.self"]] + tt[["sys.self"]],
              sr$evals, sr$proved, sr$value %||% NA))
}
cat("DONE\n")
