# Reviewer (re-review): does a fit run inside another collector read that
# collector's verdicts (cert_named_live() reads the whole stack)? An
# aliased nl pair, alone and inside cert_collect() after a verdict that
# names the same outer parameters.
# Usage: Rscript dev/certlow-rev-p7.R <rev|base>
a <- commandArgs(trailingOnly = TRUE)
.libPaths(c(if (a[1] == "rev") "C:/Users/adf44/source/r/wt-certlow-rev-lib",
            "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
set.seed(1)
d <- data.frame(x = rnorm(60))
d$y <- 1 + 0.5 * d$x + rnorm(60, sd = 0.3)
fo <- bf(y ~ a + exp(b), a ~ 1 + x, b ~ 1, nl = TRUE)
show <- function(lab, f) {
  cat(sprintf("%-8s level %-12s reasons %-20s se_lost %s\n", lab,
              f$cert$level, paste(names(f$cert$reasons), collapse = ";"),
              paste(names(f$cert$evidence$se_lost), f$cert$evidence$se_lost,
                    sep = "=", collapse = ",")))
}
f0 <- suppressWarnings(frm(fo, data = d, family = gaussian()))
show("alone", f0)
on <- ns$outer_par_names(f0)
cat("outer names:", on, "\n")
got <- suppressWarnings(ns$cert_collect({
  ns$cert_signal("outer verdict", "boundary", pars = on)
  frm(fo, data = d, family = gaussian())
}))
show("nested", got$value)
cat("stack depth after:", length(ns$cert_live$stack), "\n")
cat("REV-P7 DONE\n")
