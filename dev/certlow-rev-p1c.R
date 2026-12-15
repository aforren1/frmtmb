# Reviewer: item 1. The ridge stop of certlow-rev-p1b.R (Vm and K run off
# together toward the linear limit), given as start and reported as code 0
# without a step, nl_starts off, restarts 0. Level and SEs on each build.
# Usage: Rscript dev/certlow-rev-p1c.R <rev|base>
a <- commandArgs(trailingOnly = TRUE)
.libPaths(c(if (a[1] == "rev") "C:/Users/adf44/source/r/wt-certlow-rev-lib",
            "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("arm", a[1], "frmtmb", format(packageVersion("frmtmb")),
    dirname(find.package("frmtmb")), "RTMB", format(packageVersion("RTMB")),
    "brms", format(packageVersion("brms")), "\n")
stay <- function(par, fn, gr, lower, upper, control) {
  list(par = par, objective = fn(par), convergence = 0L,
       message = "relative convergence (4)")
}
fm <- bf(y | trials(nt) ~ Vm * xp / (K + xp), Vm + K ~ 1, nl = TRUE)
set.seed(9002)
xp <- runif(200, 0.1, 5)
d0 <- data.frame(xp = xp, nt = 10L)
d0$y <- rbinom(200, 10, plogis(-0.5 * xp / (-6 + xp)))
for (k in c(1, 2, 6, 11)) {
  d <- d0
  d$xp <- d0$xp * (1 + 2e-15 * k)
  f0 <- suppressMessages(suppressWarnings(frm(fm, family = binomial(), data = d,
    control = frmtmb_control(nl_starts = FALSE))))
  st <- list(beta = unname(f0$opt$par))
  for (s in c(1, 10)) {
    st$beta <- unname(f0$opt$par) * s
    f <- suppressMessages(suppressWarnings(frm(fm, family = binomial(), data = d,
      start = st, control = frmtmb_control(nl_starts = FALSE, optimizer = stay,
                                           restarts = 0))))
    fl <- f$cert$evidence$flat
    se <- tryCatch(suppressWarnings(sqrt(diag(vcov(f)))), error = function(e) NA)
    cat(sprintf("k %2d x%-3s level %-12s reasons %-22s code %s grad %.2g | flat %s natural/design ratio %.3g coords %s | est %s | se %s\n",
                k, s, f$cert$level, paste(names(f$cert$reasons), collapse = ";"),
                f$opt$convergence, f$cert$evidence$max_grad, fl$flat, fl$ratio,
                fl$coords, paste(signif(f$opt$par, 3), collapse = ","),
                paste(signif(se, 3), collapse = ",")))
  }
}
cat("REV-P1C DONE\n")
