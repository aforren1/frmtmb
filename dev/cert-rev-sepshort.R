# Reviewer of lane cert: separation beside a non-zero code from a stop that
# is short in the parameters the separation does not name. check_convergence()
# returns at the separation verdict when the code is not 0, so no gradient
# or Newton check reads the other parameters.
#   Rscript dev/cert-rev-sepshort.R lane|base
arm <- commandArgs(TRUE)[1]
libs <- c("C:/Users/adf44/source/r/rellib-r29",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (identical(arm, "lane")) libs <- c("C:/Users/adf44/source/r/wt-cert-lib", libs)
.libPaths(libs)
suppressMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
ns <- asNamespace("frmtmb")
has_cert <- exists("cert_reason", ns)
lab <- function(x) {
  r <- if (has_cert) ns$cert_reason(x) else character(0)
  paste0(class(x)[1L], if (length(r)) paste0("{", paste(r, collapse = "+"), "}"))
}
grab <- function(expr) {
  w <- character(0); m <- character(0)
  v <- withCallingHandlers(expr, warning = function(x) {
    w <<- c(w, lab(x)); invokeRestart("muffleWarning")
  }, message = function(x) {
    m <<- c(m, lab(x)); invokeRestart("muffleMessage")
  })
  list(value = v, w = w, m = m)
}
set.seed(2028)
n <- 400
d <- data.frame(x = rnorm(n), k = rbinom(n, 1, 0.25),
                g = factor(sample(1:20, n, TRUE)), z = rnorm(n))
d$y <- ifelse(d$k == 1, 1L, rbinom(n, 1, plogis(0.2 + 0.6 * d$x + 0.8 * d$z)))
full <- suppressWarnings(suppressMessages(
  frm(y ~ k + x + z, data = d, family = bernoulli())))
ll_full <- as.numeric(logLik(full))
for (it in c(4, 6, 8, 10, 15, 20, 30)) {
  r <- grab(frm(y ~ k + x + z, data = d, family = bernoulli(),
                control = frmtmb_control(restarts = 0,
                                         optCtrl = list(iter.max = it))))
  f <- r$value
  b <- f$estimates$beta
  bf <- full$estimates$beta
  cat(sprintf(paste0("iter.max %2d code %d  ll %.4f (full %.4f)  x %.4f (full %.4f) ",
                     "z %.4f (full %.4f)  w=[%s] m=[%s] level=%s\n"),
              it, f$opt$convergence, as.numeric(logLik(f)), ll_full,
              b[3], bf[3], b[4], bf[4], paste(r$w, collapse = " "),
              paste(r$m, collapse = " "),
              if (!is.null(f$cert)) f$cert$level else "-"))
}
cat("DONE\n")
