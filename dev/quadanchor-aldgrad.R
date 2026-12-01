# Lane quadanchor, item 5128: the asym_laplace rule's gradient off its
# anchor. Tapes the rule at the Laplace warm start of seed <s> (as
# quad_fit() does), then reads value and gradient at the anchor moved by
# eps along each outer coordinate, and the same for a gaussian() fit of
# the same data as the control.
#   Rscript dev/quadanchor-aldgrad.R <lib|base> <seed>
a <- commandArgs(TRUE)
lib <- "C:/Users/adf44/source/r/wt-quadanchor-lib"
.libPaths(c(if (a[1] == "lib") lib, "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
seed <- as.integer(a[2])
set.seed(seed)
d <- data.frame(x = rnorm(80), g = factor(rep(1:20, each = 4)))
d$y <- 1 + 0.5 * d$x + rnorm(20, 0, 0.7)[as.integer(d$g)] + rnorm(80)
for (fam in list(asym_laplace(), gaussian())) {
  frame <- suppressWarnings(suppressMessages(
    frm(y ~ x + (1 | g), family = fam, data = d, quadrature = TRUE,
        dry_run = "frame")))
  nll <- ns$build_objective(frame)
  tpl <- ns$make_start(frame, NULL)
  lap <- RTMB::MakeADFun(nll, tpl, random = "b", map = frame$map,
                         silent = TRUE)
  lo <- ns$optimize_obj(lap, frmtmb_control(),
                        list(lower = -Inf, upper = Inf))
  lap$fn(lo$par)
  q <- RTMB::MakeADFun(nll, lap$env$parList(lo$par), random = "b",
                       map = frame$map, integrate = ns$quad_gk_integrate(),
                       silent = TRUE)
  cat(sprintf("%s: anchor %s value %.6f grad finite %s\n", fam$family,
              paste(format(q$par, digits = 4), collapse = " "),
              q$fn(q$par), all(is.finite(q$gr(q$par)))))
  for (j in seq_along(q$par)) {
    res <- vapply(c(1e-10, 1e-6, 1e-3, 1e-1), function(eps) {
      p <- q$par
      p[j] <- p[j] + eps
      v <- q$fn(p)
      g <- q$gr(p)
      sprintf("%.0e:%s/%s", eps, if (is.finite(v)) "v" else "V!",
              if (all(is.finite(g))) "g" else "NaN")
    }, "")
    cat(sprintf("  coord %d (%s): %s\n", j, names(q$par)[j],
                paste(res, collapse = " ")))
  }
}
