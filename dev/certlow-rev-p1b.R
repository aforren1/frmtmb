# Reviewer: item 1 on a nonlinear ridge that runs to a linear limit
# (test-fit-restart.R's Michaelis-Menten fit, seed 9002). The same stop,
# reported by an optimizer as code 0, on both builds: does the M'HM
# re-read clear the flat natural reading?
# Usage: Rscript dev/certlow-rev-p1b.R <rev|base>
a <- commandArgs(trailingOnly = TRUE)
.libPaths(c(if (a[1] == "rev") "C:/Users/adf44/source/r/wt-certlow-rev-lib",
            "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("arm", a[1], "frmtmb", format(packageVersion("frmtmb")),
    dirname(find.package("frmtmb")), "RTMB", format(packageVersion("RTMB")),
    "brms", format(packageVersion("brms")), "\n")
ns <- asNamespace("frmtmb")
code0 <- function(par, fn, gr, lower, upper, control) {
  o <- stats::nlminb(par, fn, gr, control = list(iter.max = 1000, eval.max = 2000))
  list(par = o$par, objective = o$objective, convergence = 0L,
       message = "relative convergence (4)")
}
fm <- bf(y | trials(nt) ~ Vm * xp / (K + xp), Vm + K ~ 1, nl = TRUE)
set.seed(9002)
xp <- runif(200, 0.1, 5)
d0 <- data.frame(xp = xp, nt = 10L)
d0$y <- rbinom(200, 10, plogis(-0.5 * xp / (-6 + xp)))
for (k in 0:19) {
  d <- d0
  d$xp <- d0$xp * (1 + 2e-15 * k)
  for (opt in c("default", "code0")) {
    ctl <- if (opt == "code0") frmtmb_control(nl_starts = FALSE, optimizer = code0,
                                              restarts = 0) else
      frmtmb_control(nl_starts = FALSE)
    f <- suppressMessages(suppressWarnings(frm(fm, family = binomial(), data = d,
                                               control = ctl)))
    fl <- f$cert$evidence$flat
    se <- tryCatch(suppressWarnings(sqrt(diag(vcov(f)))), error = function(e) NA)
    cat(sprintf("k %2d %-7s level %-12s reasons %-22s code %s grad %.2g | flat %s ratio %.3g coords %s | est %s | se %s\n",
                k, opt, f$cert$level, paste(names(f$cert$reasons), collapse = ";"),
                f$opt$convergence, f$cert$evidence$max_grad, fl$flat, fl$ratio,
                fl$coords, paste(signif(f$opt$par, 3), collapse = ","),
                paste(signif(se, 3), collapse = ",")))
  }
}
cat("REV-P1B DONE\n")
