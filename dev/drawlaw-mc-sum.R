# Lane drawlaw: dev/drawlaw-mixcov.R's lane arm (the pool) against its
# base arm (rellib-r23), per design: fits fired on both and fits fired on
# neither. For the fired: means of the 90% and 98% coverage of the true
# predictive law, the 98% width, the predictive means' error against the
# truth, the count with Pareto k above 0.7 (or too few), and the first
# predict()'s time; for the unfired, how many are equal to 1e-9.
# Usage: Rscript dev/drawlaw-mc-sum.R <design> [...]
for (des in commandArgs(TRUE)) {
  b <- utils::read.delim(sprintf("dev/drawlaw-out/mc-%s-base.tsv", des))
  l <- utils::read.delim(sprintf("dev/drawlaw-out/mc-%s-lane.tsv", des))
  m <- merge(b, l, by = "seed", suffixes = c(".b", ".l"))
  cat(sprintf("\n== %s: %d seeds with both arms; verdicts differ on %d\n",
              des, nrow(m), sum(m$fire.b != m$fire.l)))
  f <- function(x) if (all(is.na(x))) "    -" else sprintf("%.4f", mean(x))
  hik <- function(k) {
    kk <- suppressWarnings(as.numeric(sub("[.]$", "", k)))
    sum(k == "too few" | (!is.na(kk) & kk > 0.7))
  }
  j <- m$fire.b & m$fire.l
  cat(sprintf(paste("  fired n %2d | cov90 base %s lane %s | cov98 base %s",
                    "lane %s | w98 base %s lane %s | mae base %s lane %s",
                    "| k>0.7 base %d lane %d | first predict base %.1f s",
                    "lane %.1f s\n"),
              sum(j), f(m$cov90.b[j]), f(m$cov90.l[j]), f(m$cov98.b[j]),
              f(m$cov98.l[j]), f(m$w98.b[j]), f(m$w98.l[j]),
              f(m$mae_pred.b[j]), f(m$mae_pred.l[j]), hik(m$k.b[j]),
              hik(m$k.l[j]), sum(m$t_first.b[j]), sum(m$t_first.l[j])))
  better <- sum(m$mae_pred.l[j] < m$mae_pred.b[j])
  cat(sprintf("  fired: lane mae lower on %d of %d\n", better, sum(j)))
  u <- !m$fire.b & !m$fire.l
  same <- sum(abs(m$mae_pred.b[u] - m$mae_pred.l[u]) <= 1e-9 *
                pmax(1, abs(m$mae_pred.b[u])))
  cat(sprintf("  neither n %2d: %d with mae equal to 1e-9 base/lane\n",
              sum(u), same))
}
