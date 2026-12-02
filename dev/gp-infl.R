# Lane gp, 6195: influence()'s deletion refits of a gp() term against a
# held-scale reference. The reference for deleting row i is the full-data
# model with row i's weight 0 (`y | weights(w) ~ ...`): the frame's scale is
# then the full data's, and row i adds nothing to the likelihood. "fresh" is
# a fit on the n - 1 kept rows, the scale computed from them.
# Rows: the one at the largest x (the scale moves), the smallest, a middle.
# Args: arm (base|lane)
args <- commandArgs(TRUE)
arm <- if (length(args)) args[1] else "base"
libs <- c("C:/Users/adf44/source/r/rellib-r23",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (arm == "lane") libs <- c("C:/Users/adf44/source/r/wt-gp-lib", libs)
.libPaths(libs)
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), as.character(packageVersion("frmtmb")), "\n")
quiet <- function(e) suppressWarnings(suppressMessages(e))
set.seed(6195)
n <- 30
d <- data.frame(x = sort(runif(n, 0, 10)))
d$y <- sin(d$x) + 0.3 * rnorm(n)
d$w <- 1
forms <- list(approx = list(f = y ~ gp(x, k = 10), fw = y | weights(w) ~ gp(x, k = 10)),
              exact = list(f = y ~ gp(x), fw = y | weights(w) ~ gp(x)),
              approx_c = list(f = y ~ gp(x, k = 8, c = 1.5),
                              fw = y | weights(w) ~ gp(x, k = 8, c = 1.5)))
for (nm in names(forms)) {
  fit <- quiet(frm(forms[[nm]]$f, data = d, family = gaussian()))
  t0 <- proc.time()[[3]]
  inf <- quiet(influence(fit))
  cat(sprintf("== %s influence wall %.2f\n", nm, proc.time()[[3]] - t0))
  vec <- function(f) c(frmtmb:::interop_coef_vector(f, simplex = FALSE), f$estimates$theta)
  full <- vec(fit)
  cat("full  ", paste(sprintf("%.6f", full), collapse = " "), "\n")
  for (i in c(n, 1L, 15L)) {
    di <- d; di$w[i] <- 0
    rw <- quiet(frm(forms[[nm]]$fw, data = di, family = gaussian(),
                    start = list(beta = fit$estimates$beta, betad = fit$estimates$betad,
                                 theta = fit$estimates$theta)))
    rf <- quiet(frm(forms[[nm]]$f, data = d[-i, ], family = gaussian(),
                    start = list(beta = fit$estimates$beta, betad = fit$estimates$betad,
                                 theta = fit$estimates$theta)))
    ref <- vec(rw)
    frs <- vec(rf)
    infr <- c(inf$fixed[i, ], inf$theta[i, ])
    cat(sprintf("ROW %s del %d x %.4f\n", nm, i, d$x[i]))
    cat("  infl ", paste(sprintf("%.6f", infr), collapse = " "), " cols", paste(c(colnames(inf$fixed), colnames(inf$theta)), collapse = ","), "\n")
    cat("  held ", paste(sprintf("%.6f", ref), collapse = " "), "\n")
    cat("  fresh", paste(sprintf("%.6f", frs), collapse = " "), "\n")
    k <- min(length(infr), length(ref))
    cat(sprintf("  max|infl - held| %.3e  max|infl - fresh| %.3e  ll held %.6f fresh %.6f\n",
                max(abs(infr[seq_len(k)] - ref[seq_len(k)])),
                max(abs(infr[seq_len(k)] - frs[seq_len(k)])),
                as.numeric(logLik(rw)), as.numeric(logLik(rf))))
  }
}
cat("DONE\n")
