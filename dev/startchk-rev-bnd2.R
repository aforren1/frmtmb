# Reviewer (narrow check): the boundary fixture with x1 drawn before y (the re-review data): is it forced?
# fixture's bnd fit under se = FALSE and TRUE: level, pdHess, and what a
# pdHess-reading rule would say.
.libPaths(c("C:/Users/adf44/source/r/wt-startchk-rev-lib", "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("RTMB", as.character(packageVersion("RTMB")), find.package("frmtmb"), "\n")
ns <- asNamespace("frmtmb")
set.seed(31)
n <- 200
d <- data.frame(x = seq(0, 10, length.out = n), g = factor(rep(1:10, 20)))
d$x1 <- stats::rnorm(n)
d$y <- sin(d$x) + stats::rnorm(n, 0, 0.3)
fo <- bf(y ~ sin(b * x) + a, b ~ 1, a ~ 1 + (1 | g), nl = TRUE)
st <- list(beta = c("b_(Intercept)" = 3))
q <- function(e) suppressMessages(suppressWarnings(e))
for (se in c(FALSE, TRUE)) {
  first <- q(frm(fo, data = d, start = st, se = se, control = frmtmb_control(starts = 0)))
  bnd <- q(frm(fo, data = d, se = se, control = frmtmb_control(starts = 0)))
  old <- c(ns$cert_starts_irregular(bnd),
           if (isFALSE(bnd$cache$sdr$pdHess)) "its Hessian is not positive definite")
  cat(sprintf("se %s | first obj %.4f code %d level %s | bnd obj %.4f code %d level %s reasons %s | sdr %s pdHess %s | new rule '%s' | old rule '%s' | sd_g %s\n",
              se, first$opt$objective, first$opt$convergence, first$cert$level,
              bnd$opt$objective, bnd$opt$convergence, bnd$cert$level,
              paste(names(bnd$cert$reasons), collapse = ","),
              !is.null(bnd$cache$sdr), format(bnd$cache$sdr$pdHess %||% NA),
              paste(ns$cert_starts_irregular(bnd), collapse = ";"), paste(old, collapse = ";"),
              format(signif(exp(bnd$opt$par[grepl("theta|sd|log", names(bnd$opt$par))]), 3))))
}
cat("BND2 DONE\n")
