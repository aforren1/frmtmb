# Review of the flat fix, item 1: can a flat direction shared by an
# explained and an unexplained parameter hide in the held reading?
# Case A: d-alias-ri-reml's construction (g2 a relabeled g, REML; only
# sd_g^2 + sd_g2^2 is identified), fitted from the default start and from
# starts with one log sd far below the other. From a start with sd_g2
# near 0 the fit can end at the arc's end, where an edge verdict names
# sd_g2; the flat test then holds it and reads sd_g alone.
#   Rscript dev/rel089-flatfix/review/probe1.R
.libPaths(c("C:/Users/adf44/source/r/rellib-r30",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")), "\n")
source("dev/fitcorpus/lib.R")
cs <- fc_load_cases("d-alias-ri-reml")[[1]]
show <- function(lab, fit, cap) {
  se <- suppressWarnings(sqrt(diag(vcov(fit, full = TRUE))))
  th <- fit$opt$par[names(fit$opt$par) == "theta"]
  fl <- fit$cert$evidence$flat
  cat(sprintf("%-22s level=%-13s sd=(%s) sum sq=%.6f nll=%.8f\n", lab,
              fit$cert$level, paste(signif(exp(th), 5), collapse = ", "),
              sum(exp(2 * th)), fit$opt$objective))
  cat("   reasons:", paste(names(fit$cert$reasons), vapply(fit$cert$reasons,
      function(r) paste(r$pars, collapse = "+"), ""), sep = "=", collapse = "; "), "\n")
  cat("   flat: run", fl$run, "ratio", signif(fl$ratio, 3), "coords", fl$coords,
      "pars", paste(fl$pars, collapse = "+"), "\n")
  cat("   explained positions:", paste(ns$cert_flat_explained(fit), collapse = ","),
      " se_lost:", paste(names(ns$sdr_of(fit)$se_lost), ns$sdr_of(fit)$se_lost,
                          sep = ":", collapse = " "), "\n")
  cat("   SE:", paste(names(se), signif(se, 4), collapse = "  "), "\n")
  cat("   warnings:", length(cap$wmsg), paste(substr(cap$wmsg, 1, 110), collapse = " | "), "\n")
  cat("   messages:", length(cap$mmsg), paste(substr(cap$mmsg, 1, 110), collapse = " | "), "\n")
  # the full Hessian's reading, nothing held
  H <- ns$cert_flat_hessian(fit$obj, fit$opt$par)$H
  r <- ns$cert_flat_read(H)
  cat("   full reading (nothing held): ratio", signif(r$ratio, 3), "\n")
}
for (k in 0:2) {
  d <- fc_draw_data(cs, k)
  cat("== draw", k, "\n")
  c0 <- fc_capture(frm(y ~ x + (1 | g) + (1 | g2), data = d, REML = TRUE))
  show("default start", c0$value, c0)
  st <- par_template(y ~ x + (1 | g) + (1 | g2), data = d)
  for (lo in c(-4, -8, -12)) {
    s <- st
    s$theta <- c(log(0.7), lo)
    c1 <- fc_capture(frm(y ~ x + (1 | g) + (1 | g2), data = d, REML = TRUE,
                         start = s))
    if (inherits(c1$value, "error")) {
      cat("start theta2", lo, "ERROR", conditionMessage(c1$value), "\n")
      next
    }
    show(paste("start theta2", lo), c1$value, c1)
  }
}
# the same data with g2 dropped: the model at the arc's end (sd_g2 = 0)
d <- fc_draw_data(cs, 0)
c2 <- fc_capture(frm(y ~ x + (1 | g), data = d, REML = TRUE))
se <- sqrt(diag(vcov(c2$value, full = TRUE)))
cat("== one term: sd_g", signif(exp(c2$value$opt$par[names(c2$value$opt$par) == "theta"]), 5),
    "SE", paste(names(se), signif(se, 4), collapse = "  "), "\n")
cat("PROBE1 DONE\n")
