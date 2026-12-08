# Lane routeb: the objective each library's default maximizes on the
# prior cases (dev/routeb-designs.R "prior"), beside logLik and the log
# posterior dev/routeb-ms.R computes (before the log sd Jacobian was
# added there), to see which value a prior's fit
# maximizes. Usage: Rscript dev/routeb-priorobj.R <lib|r28|r27> <seeds>
a <- commandArgs(TRUE)
.libPaths(c(if (a[1] == "lib") "C:/Users/adf44/source/r/wt-routeb-lib",
            if (a[1] == "r27") "C:/Users/adf44/source/r/rellib-r27" else
              "C:/Users/adf44/source/r/rellib-r28",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("arm", a[1], "frmtmb", as.character(packageVersion("frmtmb")), "\n")
source("dev/routeb-designs.R")
for (seed in eval(parse(text = a[2]))) {
  d <- prior_data(seed)
  f <- suppressWarnings(suppressMessages(frm(y ~ x + (1 + x | g), data = d,
                                              prior = prior_of(seed))))
  vc <- VarCorr(f)$g$sd
  lp <- as.numeric(logLik(f)) + prior_logdens(seed, fixef(f)["x", "Estimate"],
                                              vc["x", "Estimate"])
  cat(sprintf("seed %d -objective %.9f logLik %.9f lp %.9f sd_x %.6g b_x %.6g\n",
              seed, -f$opt$objective, as.numeric(logLik(f)), lp,
              vc["x", "Estimate"], fixef(f)["x", "Estimate"]))
}
