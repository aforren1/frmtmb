# Reviewer: item 4 on the 7 seed-9002 draws that carry no nl_limit verdict.
# Why did their flat verdict go? Traces every cert_signal() of the fit.
# Usage: Rscript dev/certlow-rev-p4.R <rev|base>
a <- commandArgs(trailingOnly = TRUE)
.libPaths(c(if (a[1] == "rev") "C:/Users/adf44/source/r/wt-certlow-rev-lib",
            "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("arm", a[1], "frmtmb", format(packageVersion("frmtmb")),
    dirname(find.package("frmtmb")), "RTMB", format(packageVersion("RTMB")),
    "brms", format(packageVersion("brms")), "\n")
ns <- asNamespace("frmtmb")
suppressMessages(trace("cert_signal", where = ns, print = FALSE,
  tracer = quote(cat("   signal", reason, "pars [",
                     paste(if (exists("pars")) pars, collapse = ","), "]\n"))))
fm <- bf(y | trials(nt) ~ Vm * xp / (K + xp), Vm + K ~ 1, nl = TRUE)
ctl <- frmtmb_control(nl_starts = FALSE)
set.seed(9002)
xp <- runif(200, 0.1, 5)
d0 <- data.frame(xp = xp, nt = 10L)
d0$y <- rbinom(200, 10, plogis(-0.5 * xp / (-6 + xp)))
for (k in c(1, 2, 6, 11)) {
  d <- d0
  d$xp <- d0$xp * (1 + 2e-15 * k)
  cat("== k", k, "\n")
  f <- suppressMessages(suppressWarnings(
    frm(fm, family = binomial(), data = d, control = ctl)))
  fl <- f$cert$evidence$flat
  cat("  level", f$cert$level, "reasons", paste(names(f$cert$reasons), collapse = ";"),
      "| code", f$opt$convergence, "| flat run", fl$run, "flat", fl$flat,
      "ratio", signif(fl$ratio, 3), "coords", fl$coords,
      "| cert_named", paste(f$cache$cert_named, collapse = ","),
      "| se_lost", paste(names(f$cert$evidence$se_lost), f$cert$evidence$se_lost, sep = "=", collapse = ","),
      "| est", paste(signif(f$opt$par, 4), collapse = ","), "\n")
}
cat("REV-P4 DONE\n")
