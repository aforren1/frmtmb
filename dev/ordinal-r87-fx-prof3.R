# Lane ordinal, fix round 1 (review finding 2): where a random-effect
# ordinal fit spends the extra time. The review's case: cumulative
# ("probit") with (1 | grp), n 5000, 5 categories (its seed and data).
# For one build, the objective's fn and gr cost at the start, and the
# same with probit's log odds swapped for 0.86.0's (arm "after" only),
# which separates the link's cost from the density's structure.
# Usage: Rscript dev/ordinal-r87-fx-prof3.R before|after
arm <- commandArgs(TRUE)[1]
.libPaths(c(if (arm == "after") "C:/Users/adf44/source/r/wt-ordinal-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("arm:", arm, "lib: frmtmb", find.package("frmtmb"), "\n")
set.seed(20261204)
n <- 5000
d <- data.frame(x = rnorm(n), z = rnorm(n),
                g = factor(sample(c("a", "b"), n, TRUE)),
                grp = factor(sample(1:100, n, TRUE)))
re <- rnorm(100, 0, 0.7)
u <- rlogis(n) + 0.8 * d$x + re[as.integer(d$grp)]
d$y <- 1L + (u > -1.5) + (u > -0.3) + (u > 0.8) + (u > 2)
old_probit <- function(eta) {
  cap <- 1000
  e <- eta - 0.5 * ((eta - cap) + abs(eta - cap))
  e <- e + 0.5 * ((-cap - e) + abs(-cap - e))
  RTMB::pnorm(e, log.p = TRUE) - RTMB::pnorm(-e, log.p = TRUE) +
    0.5 * (eta - e) * (eta + e) * e / cap
}
run <- function(lab, fam) {
  o <- suppressWarnings(suppressMessages(
    frm(bf(y ~ x + (1 | grp)), data = d, family = fam,
        dry_run = "objective")))
  p <- o$obj$par
  for (r in 1:2) {
    tf <- system.time(for (i in 1:20) o$obj$fn(p))[["elapsed"]] / 20
    tg <- system.time(for (i in 1:20) o$obj$gr(p))[["elapsed"]] / 20
    cat(sprintf("PROF3 %-28s run %d fn %.4f s gr %.4f s\n", lab, r, tf, tg))
  }
}
for (lk in c("probit", "logit", "cloglog", "cauchit")) {
  run(paste("cumulative", lk), cumulative(lk))
}
if (arm == "after") {
  ns <- asNamespace("frmtmb")
  L <- ns$frmtmb_links
  L$probit$logit_eta <- old_probit
  unlockBinding("frmtmb_links", ns)
  assign("frmtmb_links", L, envir = ns)
  run("cumulative probit, old q", cumulative("probit"))
}
cat("PROF3 DONE", arm, "\n")
