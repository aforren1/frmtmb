# Lane flat: why the SE check's Hessian reads flat where the test's own
# reads indefinite (d-slope-prior, d-slope-smooth-flat), and how far
# apart they are on the alias. Per draw: whether the SE check took its
# Hessian on the centered coordinates (outer_re_basis() not NULL), the
# point it took it at against fit$opt$par, and both scaled ratios.
#   Rscript dev/flat-sediff.R > dev/flat-sediff.log
wt <- "C:/Users/adf44/source/r/frmtmb-wt-flat"
setwd(wt)
source("dev/flat-corpus/lib.R")
fc_root <- function() file.path(wt, "dev/flat-corpus")
.libPaths(c("C:/Users/adf44/source/r/wt-flat-lib",
            "C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), "at", find.package("frmtmb"), "\n")
ns <- asNamespace("frmtmb")
for (x in list(c("d-slope-prior", 0), c("d-slope-smooth-flat", 0),
               c("d-alias-ri-reml", 0), c("c-poi-rs-a", 0))) {
  cs <- fc_load_cases(x[1])[[1]]
  fit <- fc_capture(cs$fit(fc_draw_data(cs, as.integer(x[2]))))$value
  U <- ns$outer_re_basis(fit)
  h <- ns$fit_outer_hessian(fit)
  own <- ns$cert_flat_check(fit)
  se <- ns$cert_flat_check(fit, hess = h$H)
  # the fd_hessian() route on the user tape at the reported point, without
  # the centered map
  p <- fit$opt$par
  u <- fit$par_units %||% rep(1, length(p))
  fd <- ns$fd_hessian(p / u, function(q) as.numeric(fit$obj$gr(q * u)) * u,
                      eps = ns$outer_fd_steps(fit$frame, names(p), u))
  Hfd <- fd$H / outer(u, u)
  fdr <- ns$cert_flat_check(fit, hess = Hfd)
  cat(sprintf("%s k=%s centered=%s at==opt$par %s  own %.3g  se %.3g  user-tape fd %.3g  prefit %s\n",
              x[1], x[2], !is.null(U), isTRUE(all.equal(unname(as.numeric(h$at)),
                                                         unname(as.numeric(p)), tolerance = 0)),
              own$ratio, se$ratio, fdr$ratio, !is.null(fit$cache$prefit)))
}
