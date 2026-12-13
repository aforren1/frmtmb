# Lane cert: separation beside code 1 short of the maximum, on one build.
# Copied from frmtmb-wt-sedrop/dev/sedrop-weak.R (lane sedrop's scale scan
# of d-sep-linear-prior's data), cut to the scales near normal(0, 1e7) on
# the slope z, with each condition's class and the certificate printed.
#   Rscript dev/cert-weak.R lane|base
arm <- commandArgs(TRUE)[1]
libs <- c("C:/Users/adf44/source/r/rellib-r29",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (identical(arm, "lane")) libs <- c("C:/Users/adf44/source/r/wt-cert-lib", libs)
.libPaths(libs)
suppressMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
has_cert <- exists("cert_reason", asNamespace("frmtmb"))
lab <- function(x) {
  r <- if (has_cert) frmtmb:::cert_reason(x) else character(0)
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
ref_z <- function(X, y, s) {
  inner <- function(b1) {
    uniroot(function(b0) sum(y - plogis(b0 + b1 * X)), c(-500, 500),
            tol = 1e-13)$root
  }
  pg <- function(b1) {
    b0 <- inner(b1)
    sum((y - plogis(b0 + b1 * X)) * X) - b1 / s^2
  }
  uniroot(pg, c(0, 1e5), tol = 1e-12)$root
}
set.seed(801)
x0 <- runif(100, 0, 4)
for (s in c(1e6, 1e7, 1e8)) {
  for (k in 0:4) {
    d <- data.frame(y = as.integer(x0 > 2), z = (x0 - 2) * (1 + 2e-15 * k))
    r <- grab(frm(bf(y ~ z), data = d, family = bernoulli(),
                  prior = set_prior(sprintf("normal(0, %g)", s), class = "b")))
    f <- r$value
    cat(sprintf("scale %g k %d code %d z %.5g ref %.5g w=[%s] m=[%s]%s\n", s, k,
                f$opt$convergence, f$opt$par[2], ref_z(d$z, d$y, s),
                paste(r$w, collapse = ","), paste(r$m, collapse = ","),
                if (has_cert) paste0(" level=", f$cert$level, " reasons=",
                                     paste(names(f$cert$reasons),
                                           collapse = "+")) else ""))
  }
}
cat("WEAK DONE\n")
