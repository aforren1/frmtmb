# Reviewer (re-review): test-se-lost-re-predict.R's exact alias of two
# group terms (g2 a relabeled g), seeds 1:8 ML and 1:2 REML. Level,
# reasons, the SE check's losses and their sources, the flat test's
# reading with the lost parameters free, and se_one_sided() per lost
# parameter.
# Lane copy of dev/certlow-rev-p8.R, under the lane library (or, with
# FRMTMB_RELLIB unset and arg base, rellib-r31). Usage: Rscript dev/certlow-p8.R <lane|base>
a <- commandArgs(trailingOnly = TRUE)
.libPaths(c(if (a[1] == "lane") "C:/Users/adf44/source/r/wt-certlow-lib",
            "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
alias_data <- function(seed) {
  set.seed(seed)
  n <- 300L
  d <- data.frame(x = stats::rnorm(n), g = factor(rep(1:30, length.out = n)))
  gi <- as.integer(d$g)
  d$g2 <- factor(paste0("h", gi))
  d$y <- 1 + 0.5 * d$x + stats::rnorm(30, 0, 0.7)[gi] + stats::rnorm(n)
  d
}
src <- readLines("tests/testthat/test-se-lost-re-predict.R")
i0 <- grep("^alias_data <- function", src)
i1 <- i0 + which(src[(i0 + 1):length(src)] == "}")[1]
eval(parse(text = src[i0:i1]))
for (reml in c(FALSE, TRUE)) for (seed in if (reml) 1:2 else 1:8) {
  d <- alias_data(seed)
  f <- suppressWarnings(suppressMessages(frm(y ~ x + (1 | g) + (1 | g2),
                                             data = d, REML = reml)))
  lost <- ns$sdr_of(f)$se_lost
  src <- ns$se_flat_src(f)
  th <- names(lost)[lost == "flat"]
  fl <- if (length(th)) tryCatch(ns$cert_flat_check(f, unhold = th),
                                 error = function(e) list(flat = NA, ratio = NA))
  os <- vapply(th, function(n) ns$se_one_sided(f, n), NA)
  cat(sprintf("seed %d REML %-5s level %-12s reasons %-22s code %s grad %.2g est %s | lost %s | src %s | flatchk %s ratio %.3g | onesided %s\n",
              seed, reml, f$cert$level,
              paste(names(f$cert$reasons), collapse = ";"),
              f$opt$convergence, max(abs(f$cert$evidence$max_grad %||% NA)),
              paste(signif(f$opt$par[grepl("theta", names(f$opt$par))], 4), collapse = ","),
              paste(names(lost), lost, sep = "=", collapse = ","),
              paste(names(src), src, sep = "=", collapse = ","),
              fl$flat, fl$ratio %||% NA,
              paste(names(os), os, sep = "=", collapse = ",")))
}
cat("CERTLOW-P8 DONE\n")
