# Where the first emmeans() goes on a centered fit of 3000 groups (the
# release review's part H design): Rprof over the call, the top of the
# profile by total time, and whether joint_reader_check() ran.
#   Rscript dev/rel085-emm-prof.R [lib]
args <- commandArgs(trailingOnly = TRUE)
LIB <- if (length(args)) args[1] else "C:/Users/adf44/source/r/rellib-r24"
.libPaths(c(LIB, "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", format(packageVersion("frmtmb")), dirname(find.package("frmtmb")),
    "\n")
set.seed(1)
n_g <- 3000
per <- 4
g <- factor(rep(seq_len(n_g), each = per))
z <- stats::rnorm(n_g * per)
eta <- 0.5 + stats::rnorm(n_g, 0, 0.5)[g] +
  stats::rnorm(n_g, 0, 0.5)[g] * z + 0.3 * z
d <- data.frame(g = g, x = 2000 + z, y = eta + stats::rnorm(n_g * per))
fe <- suppressMessages(frm(y ~ x + (1 + x | g), data = d))
pf <- "C:/Users/adf44/source/r/frmtmb-wt-rel085/dev/rel085-log/emm-prof.out"
Rprof(pf, interval = 0.02)
t1 <- system.time(e <- summary(emmeans::emmeans(fe, ~ x)))[["elapsed"]]
Rprof(NULL)
cat(sprintf("first emmeans(): %.2f s; joint checked %s\n", t1,
            isTRUE(fe$cache$joint_checked)))
s <- summaryRprof(pf)
tt <- s$by.total
keep <- grepl("^\"(emm_basis|emm_basis_grid|get_joint_cov|joint_precision|sdr_joint_of|centered_joint|joint_reader_check|solve_joint_precision|joint_probe|jc_quad|joint_cov_repair|cov_held_as_factor)", rownames(tt))
print(tt[keep, c("total.time", "total.pct")])
t2 <- system.time(e2 <- summary(emmeans::emmeans(fe, ~ x)))[["elapsed"]]
cat(sprintf("second emmeans(): %.2f s; SE equal %s\n", t2, identical(e$SE, e2$SE)))
cat("PROF END\n")
