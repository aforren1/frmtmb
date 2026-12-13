# Review of the flat fix, item 2: does the re-read (SE tier-4 eigenvalues,
# reparam_basis() coordinates, "kept by tiers 3/4") clear a true alias?
# Two aliased group terms (g2 a relabeled g; only sd_g^2 + sd_g2^2 is
# identified), the construction of test-se-lost-re-predict.R, ML seeds 1
# to 8 and REML seeds 1 to 5, beside the near aliases of that file. Per
# fit: the SE check's tier and lost parameters, the flat reading, the
# level, and whether the two log sds keep finite SEs with no verdict.
#   Rscript dev/rel089-flatfix/review/probe2.R
.libPaths(c("C:/Users/adf44/source/r/rellib-r30",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")), "\n")
source("dev/fitcorpus/lib.R")
alias_data <- function(seed, g2 = "alias") {
  set.seed(seed)
  n <- 300L
  d <- data.frame(x = stats::rnorm(n), g = factor(rep(1:30, length.out = n)))
  gi <- as.integer(d$g)
  if (g2 == "one_row") gi[1] <- 2L
  if (g2 == "merge2") gi[gi == 30L] <- 29L
  if (g2 == "five_rows") {
    gi[c(1, 50, 100, 150, 200)] <- gi[c(2, 51, 101, 151, 201)]
  }
  d$g2 <- factor(paste0("h", gi))
  d$y <- 1 + 0.5 * d$x + stats::rnorm(30L, 0, 0.7)[d$g] +
    stats::rnorm(n, 0, 0.5)
  d
}
row <- function(lab, cap) {
  fit <- cap$value
  if (!inherits(fit, "frmtmb_fit")) {
    cat(sprintf("%-26s ERROR\n", lab)); return(invisible())
  }
  an <- fit$cache$se_fit_an
  fl <- fit$cert$evidence$flat
  se <- suppressWarnings(sqrt(diag(vcov(fit, full = TRUE))))
  th <- se[names(se) %in% c("theta", "sd_g__Intercept", "sd_g2__Intercept") |
             grepl("^sd_", names(se))]
  g <- max(abs(fit$obj$gr(fit$opt$par)))
  cat(sprintf("%-26s lvl %-12s tier %-2s lost %-28s flat run %-5s ratio %-10.3g coords %-7s sdSE %-22s grad %.2g warn %d reasons %s\n",
              lab, fit$cert$level, an$tier %||% "NA",
              paste(names(an$lost), an$lost, sep = ":", collapse = ","),
              fl$run, fl$ratio, fl$coords %||% NA,
              paste(signif(th, 3), collapse = ","), g, length(cap$wmsg),
              paste(names(fit$cert$reasons), vapply(fit$cert$reasons, function(r) paste(r$pars, collapse = "+"), ""), sep = "=", collapse = ";")))
}
`%||%` <- function(a, b) if (is.null(a)) b else a
for (reml in c(FALSE, TRUE)) {
  for (seed in if (reml) 1:5 else 1:8) {
    d <- alias_data(seed)
    row(paste("alias seed", seed, if (reml) "REML" else "ML"),
        fc_capture(frm(y ~ x + (1 | g) + (1 | g2), data = d, REML = reml)))
  }
}
for (g2 in c("one_row", "merge2", "five_rows")) {
  for (seed in c(1, 3, 5)) {
    row(paste(g2, "seed", seed),
        fc_capture(frm(y ~ x + (1 | g) + (1 | g2), data = alias_data(seed, g2))))
  }
}
# a third group term with no variance (sd at 0, an edge) sends the SE
# check to tier 3, which removes a direction only at or below 1e-9 of
# the largest; the flat test then reads "kept by tiers 3/4" as resolved
for (reml in c(TRUE, FALSE)) {
  for (seed in 1:6) {
    d <- alias_data(seed)
    set.seed(100 + seed)
    d$h <- factor(sample(12L, nrow(d), TRUE))
    row(paste("alias+h seed", seed, if (reml) "REML" else "ML"),
        fc_capture(frm(y ~ x + (1 | g) + (1 | g2) + (1 | h), data = d,
                       REML = reml)))
  }
}
cat("PROBE2 DONE\n")
