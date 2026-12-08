# Review of lane routeb: diagnose() on a boundary-route fit and on its
# standardized twin (bnd seed 1, y ~ x + (1 + x | g)).
# Usage: Rscript dev/routeb-review-diag.R <lib|r28>
a <- commandArgs(TRUE)
.libPaths(c(if (a[1] == "lib") "C:/Users/adf44/source/r/wt-routeb-lib",
            "C:/Users/adf44/source/r/rellib-r28",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("arm", a[1], "frmtmb", as.character(packageVersion("frmtmb")),
    "lib:", dirname(find.package("frmtmb")), "\n")
set.seed(1)
g <- factor(rep(1:20, each = 15))
z <- stats::rnorm(300)
b0 <- stats::rnorm(20, 0, 0.6)
d <- data.frame(g = g, x = 2000 + 3 * z,
                y = 0.5 + b0[g] + 0.5 * b0[g] * z + 0.3 * z + stats::rnorm(300))
dz <- d
dz$x <- (d$x - mean(d$x)) / sd(d$x)
f <- suppressMessages(suppressWarnings(frm(y ~ x + (1 + x | g), data = d)))
z <- suppressMessages(suppressWarnings(frm(y ~ x + (1 + x | g), data = dz)))
for (v in list(f, z)) {
  dg <- diagnose(v, quiet = TRUE)
  cat(sprintf("max_grad %.3g at %s | grad_proj %.3g | headroom %s | pdHess %s | min_cov_ev %.3g | bad_se %s\n",
              dg$max_grad, dg$worst_grad, dg$grad_proj,
              format(dg$grad_headroom), dg$pdHess, dg$min_cov_eigenvalue,
              paste(dg$bad_se, collapse = ",")))
}
cat("END\n")
