# Reviewer of lane flat: the warnings on the ML alias fits that the flat
# test misses (seeds 1, 5, 6, 8, 11, 12, 18 of flat-rev-probe2.R) and on
# two it flags (2, 4). Library: wt-flat-lib over rellib-r29.
#   Rscript dev/flat-rev-probe3.R
.libPaths(c("C:/Users/adf44/source/r/wt-flat-lib",
            "C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), "at", find.package("frmtmb"),
    " pid", Sys.getpid(), "\n")
ns <- asNamespace("frmtmb")
alias_data <- function(seed) {
  set.seed(seed)
  n <- 300L
  ng <- 30L
  d <- data.frame(x = stats::rnorm(n),
                  g = factor(rep(seq_len(ng), length.out = n)))
  d$g2 <- factor(paste0("h", d$g))
  d$y <- 1 + 0.5 * d$x + stats::rnorm(ng, 0, 0.7)[d$g] +
    stats::rnorm(n, 0, 0.5)
  d
}
for (s in c(1, 5, 6, 8, 11, 12, 18, 2, 4, 3)) {
  w <- list()
  fit <- withCallingHandlers(
    frm(y ~ x + (1 | g) + (1 | g2), data = alias_data(s)),
    warning = function(x) {
      w[[length(w) + 1L]] <<- x
      invokeRestart("muffleWarning")
    },
    message = function(x) invokeRestart("muffleMessage"))
  r <- ns$cert_flat_check(fit)
  cat(sprintf("seed %2d ratio %10.3g flat %-5s conv %d '%s'\n", s, r$ratio,
              r$flat, fit$opt$convergence, fit$opt$message))
  for (x in w) {
    cat("   ", paste(class(x)[1:2], collapse = "/"), ":",
        substr(gsub("\n", " ", conditionMessage(x)), 1, 160), "\n")
  }
}
cat("PROBE3 DONE\n")
