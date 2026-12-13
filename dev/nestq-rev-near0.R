# Reviewer of lane nestq: the design-search fits (dev/nestq-design2.R's
# sim()) that base ended silent at a small alpha and the lane ends warned
# (class frmtmb_warning) at another small alpha. Per build (argument
# "lane" or "base"): the alpha = 0 nested-quadrature fit, its full warning
# text, the end point, the reviewer's integral there; and the default
# start and the Laplace fit from alpha = 0 for comparison. Saves the ends.
arg <- commandArgs(trailingOnly = TRUE)[1]
.libPaths(c(if (identical(arg, "lane")) "C:/Users/adf44/source/r/wt-nestq-lib",
            "C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
source("dev/nestq-rev-common.R")
sim2 <- function(seed, ng, nt, sa, sb, al) {
  set.seed(seed)
  n <- ng * nt
  d <- data.frame(ga = factor(rep(seq_len(ng), each = nt)),
                  gb = factor(rep(c("i", "ii"), length.out = n)),
                  x = rnorm(n))
  ab <- interaction(d$ga, d$gb, drop = TRUE)
  d$y <- 0.2 + 0.5 * d$x + rnorm(ng, 0, sa)[d$ga] +
    rnorm(nlevels(ab), 0, sb)[ab] + RTMBdist::rskewnorm2(n, 0, 1, al)
  d
}
designs <- list(c(6, 4, 2, 3), c(8, 4, 2, 3), c(8, 4, 3, 4), c(6, 4, 5, 2))
ends <- list()
for (dz in designs) {
  lab <- sprintf("ng=%d nt=%d al=%d seed %d", dz[1], dz[2], dz[3], dz[4])
  d <- sim2(dz[4], dz[1], dz[2], 0.7, 0.6, dz[3])
  for (arm in c("q_alpha0", "q_default", "laplace_alpha0")) {
    st <- if (arm == "q_default") NULL else start0(d)
    r <- fit_w(d, st, quadrature = arm != "laplace_alpha0")
    f <- r$fit
    p <- f$opt$par
    ex <- my_nll(p, d)
    cat(sprintf("\n%s %s: %.1fs alpha %.6g objective %.8f integral %.8f (integral - obj %+.2e) code %d rounds %s\n",
                lab, arm, r$sec, p[[4]], f$opt$objective, ex, ex - f$opt$objective,
                f$opt$convergence, f$quad_nested$rounds %||% NA))
    for (w in r$warn) cat("  warning", w, "\n")
    ends[[paste(lab, arm)]] <- list(par = p, integral = ex)
  }
}
saveRDS(ends, paste0("dev/nestq-rev-near0-", arg, ".rds"))
cat("done\n")
