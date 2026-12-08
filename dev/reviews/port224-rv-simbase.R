# Reviewer: sim_trunc_inverse() at fractional count bounds on rellib-r27
# (0.87.1), to see whether the fourth changed site was wrong before.
# Seed 11, N = 20000, as port224-rv-sim.R.
.libPaths(c("C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib:", dirname(system.file(package = "frmtmb")), "frmtmb",
    format(packageVersion("frmtmb")), "\n")
set.seed(11)
N <- 20000
for (nm in c("poisson", "negbinomial", "binomial")) {
  fam <- frmtmb::brmsfamily(nm)
  dp0 <- switch(nm, poisson = list(mu = 3), negbinomial = list(mu = 3, shape = 2),
                binomial = list(mu = 0.3))
  av0 <- if (nm == "binomial") list(trials = 12) else list()
  for (bd in list(c(2.5, 6.5), c(1.999999, 5.000001))) {
    dp <- lapply(dp0, rep, N)
    av <- c(lapply(av0, rep, N), list(trunc_lb = rep(bd[1], N), trunc_ub = rep(bd[2], N)))
    y <- tryCatch(frmtmb:::sim_trunc_inverse(fam, dp, av, N, seq_len(N),
                                              rep(bd[1], N), rep(bd[2], N)),
                  error = function(e) conditionMessage(e))
    if (is.character(y)) { cat(nm, bd, "ERROR", y, "\n"); next }
    tab <- table(factor(y, levels = 0:8))
    cat(sprintf("%-12s [%s, %s]: ", nm, format(bd[1]), format(bd[2])),
        paste(names(tab), tab, sep = ":", collapse = " "), "\n")
  }
}
