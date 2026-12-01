# Lane aldglobal: where the scale model's search spends its time (Rprof
# on one design-D fit of dev/aldglobal-cost.R at n rows).
#   Rscript dev/aldglobal-prof.R <n>  (log prof-<n>.txt)
lib_arg <- "lane"
n <- as.integer(commandArgs(TRUE)[1])
source("dev/aldglobal-common.R")
set.seed(4001)
d <- data.frame(x = rnorm(n), z = rnorm(n))
d$y <- 1 + 0.5 * d$x + exp(0.4 * d$z) * rnorm(n)
fo <- bf(y ~ x, sigma ~ z)
invisible(cap(frm(fo, family = asym_laplace(), data = d)))
# count the pivots per linear program
cnt <- new.env()
cnt$calls <- 0L
cnt$iter <- 0L
orig <- ns$ald_vertex
wrap <- function(...) {
  v <- orig(...)
  cnt$calls <- cnt$calls + 1L
  if (!is.null(v)) cnt$iter <- cnt$iter + v$iter
  v
}
assignInNamespace("ald_vertex", wrap, "frmtmb")
pf <- "dev/aldglobal-out/prof.out"
Rprof(pf, interval = 0.005)
r <- cap(frm(fo, family = asym_laplace(), data = d))
Rprof(NULL)
cat(sprintf("ald_vertex calls %d, pivots %d (%.1f per call)\n", cnt$calls,
            cnt$iter, cnt$iter / max(cnt$calls, 1)))
s <- summaryRprof(pf)
print(head(s$by.self, 20))
print(head(s$by.total, 25))
