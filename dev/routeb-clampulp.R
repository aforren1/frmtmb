# Lane routeb: the clamp test's fixture (x = 2 + trt + 0.01 z, seed 4,
# y ~ x + (1 + x | g), test-slope-center.R) over ulp perturbations of the
# response, y * (1 + 2e-15 k): whether the pre-fit is a boundary stop by
# its own check, its correlation parameter centered and in x's units, and
# whether the fit takes the boundary route.
# Usage: Rscript dev/routeb-clampulp.R <ks>
a <- commandArgs(TRUE)
.libPaths(c("C:/Users/adf44/source/r/wt-routeb-lib",
            "C:/Users/adf44/source/r/rellib-r28",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("frmtmb", as.character(packageVersion("frmtmb")), "lib:",
    dirname(find.package("frmtmb")), "\n")
set.seed(4)
g <- factor(rep(1:20, each = 15))
trt <- rep(c(TRUE, FALSE), length.out = 300)
z <- stats::rnorm(300)
b0 <- stats::rnorm(20, 0, 0.5)[g]
b1 <- stats::rnorm(20, 0, 0.5)[g]
x <- 2 + trt + 0.01 * z
d0 <- data.frame(g = g, x = x,
                 y = 0.5 + b0 + (0.3 + b1) * (x - 2) + stats::rnorm(300))
fo <- y ~ x + (1 + x | g)
for (k in eval(parse(text = a[1]))) {
  d <- d0
  d$y <- d$y * (1 + 2e-15 * k)
  w <- character(0)
  f <- withCallingHandlers(frm(fo, data = d), warning = function(c) {
    w <<- c(w, class(c)[1])
    invokeRestart("muffleWarning")
  }, message = function(m) invokeRestart("muffleMessage"))
  plan <- ns$autoscale_decide(f$frame, frmtmb_control(autoscale = TRUE), FALSE)
  pre <- ns$autoscale_prefit(f$spec, f$frame, f$bform, f$call, REML = FALSE,
                             start = NULL, control = f$control, lower = NULL,
                             upper = NULL, prior = NULL, quadrature = FALSE,
                             plan = plan)
  bnd <- ns$autoscale_fit_boundary(pre$fit)
  ps <- ns$outer_from_template(pre$template, f$obj, f$frame)
  L <- if (isTRUE(bnd)) {
    match(names(attr(bnd, "se")$lost), ns$outer_par_names(pre$fit))
  } else 6L
  cat(sprintf("k %2d pre-fit boundary %s centered %.4g user %.4g clamp %.4g | fit boundary route %s | W [%s]\n",
              k, isTRUE(bnd), pre$fit$opt$par[L], ps[L],
              ns$se_cor_clamp_theta(), isTRUE(f$opt$prefit_point$boundary),
              paste(w, collapse = ",")))
}
cat("END\n")
