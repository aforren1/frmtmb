# Where ranef() spends its time on a centered fit of 3000 groups (the
# release review's part D design, dev/reviews/rel085-review-probe.R):
# sdr_joint_of() alone, then ranef() under Rprof, then the top of the
# profile by total time.
#   Rscript dev/rel085-ranef-prof.R [lib]
args <- commandArgs(trailingOnly = TRUE)
LIB <- if (length(args)) args[1] else "C:/Users/adf44/source/r/rellib-r24"
.libPaths(c(LIB, "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", format(packageVersion("frmtmb")), dirname(find.package("frmtmb")),
    "\n")
ns <- asNamespace("frmtmb")
set.seed(1)
n_g <- 3000
per <- 4
g <- factor(rep(seq_len(n_g), each = per))
z <- stats::rnorm(n_g * per)
eta <- 0.5 + stats::rnorm(n_g, 0, 0.5)[g] +
  stats::rnorm(n_g, 0, 0.5)[g] * z + 0.3 * z
d <- data.frame(g = g, x = 2000 + z, y = eta + stats::rnorm(n_g * per))
fd <- suppressMessages(frm(y ~ x + (1 + x | g), data = d))
t0 <- system.time(sdr <- ns$sdr_joint_of(fd))[["elapsed"]]
cat(sprintf("sdr_joint_of(): %.2f s\n", t0))
t1 <- system.time(ctx <- ns$re_cov_ctx(fd))[["elapsed"]]
cat(sprintf("re_cov_ctx(): %.2f s, route %s\n", t1, ctx$route))
pf <- "C:/Users/adf44/source/r/frmtmb-wt-rel085/dev/rel085-log/ranef-prof.out"
Rprof(pf, interval = 0.02)
t2 <- system.time(r <- ranef(fd))[["elapsed"]]
Rprof(NULL)
cat(sprintf("ranef() after them: %.2f s\n", t2))
s <- summaryRprof(pf)
print(utils::head(s$by.total[, c("total.time", "total.pct")], 40))
t3 <- system.time(r2 <- coef(fd))[["elapsed"]]
cat(sprintf("coef(): %.2f s\n", t3))
cat("PROF END\n")
