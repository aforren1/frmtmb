# Lane seremeas: the poisson GLMM on x + 1e6 of test-design-offset.R
# (seed 2): what se_axis_remeasure() measures on each asked row (w at the
# step, half and quarter), the finite-difference diagonal and noise, and the
# slope's SE against the fit on x.
#   Rscript dev/seremeas-dbg-offset.R <base|lane>
arm <- commandArgs(trailingOnly = TRUE)[1]
.libPaths(c(if (arm == "lane") "C:/Users/adf44/source/r/wt-seremeas-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "arm", arm, "\n")
set.seed(2)
n <- 150L; G <- 15L
g <- factor(rep(seq_len(G), length.out = n))
z <- stats::rnorm(n)
u <- stats::rnorm(G, 0, 0.7)[g]
y <- stats::rpois(n, exp(0.5 + 0.4 * z + u))
d <- data.frame(y = y, w = z + 1e6, z = z, g = g)
fz <- frm(bf(y ~ z + (1 | g)), family = poisson(), data = d)
fw <- frm(bf(y ~ w + (1 | g)), family = poisson(), data = d)
h <- fw$cache$hessian_fixed
cat("units", format(fw$par_units), " U null", is.null(frmtmb:::outer_re_basis(fw)), "\n")
print(signif(h$H, 8)); print(signif(h$E, 3))
p <- fw$opt$par
gr <- function(x) as.numeric(fw$obj$gr(x))
for (i in 1:3) {
  e <- numeric(3); e[i] <- 1
  c0 <- frmtmb:::se_obj_curv(fw, p, e)
  s <- attr(c0, "step")
  if (is.null(s)) { cat("row", i, "c0", format(c0), "\n"); next }
  w <- (gr(p + s * e) - gr(p - s * e)) / (2 * s)
  w2 <- (gr(p + s / 2 * e) - gr(p - s / 2 * e)) / s
  cat(sprintf("row %d step %g c0 %.10g\n  w  %s\n  w2 %s\n  |w-w2| %s\n", i, s,
              c0, paste(sprintf("%.10g", w), collapse = " "),
              paste(sprintf("%.10g", w2), collapse = " "),
              paste(sprintf("%.3g", abs(w - w2)), collapse = " ")))
}
sw <- sqrt(diag(suppressWarnings(vcov(fw))))
sz <- sqrt(diag(vcov(fz)))
cat(sprintf("slope SE ratio w/z %.10g\n", sw[[2]] / sz[[2]]))
