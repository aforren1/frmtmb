# Lane ordmix, backlog 5597, third step: from the saved point with
# theta[2] at -50 (objective finite, gradient NaN; dev/ordmix-r86-nan2.R),
# move each extreme mean or threshold coordinate to a moderate value and
# read whether the Laplace gradient turns finite; and the inner Hessian
# (second order) against the outer gradient (third order).
#   Rscript dev/ordmix-r86-nan3.R
.libPaths(c("C:/Users/adf44/source/r/rellib-r24",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
r <- readRDS("dev/rel086-kt/ordmix-in/nan-cum_cum-int-300-29.rds")
f <- suppressWarnings(suppressMessages(frm(bf(y ~ x + z + (1 | g)),
  family = mixture(cumulative(), cumulative()), data = r$data,
  control = frmtmb_control(optCtrl = list(iter.max = 1, eval.max = 2),
                           starts = 0, check_se = "ignore"))))
obj <- f$obj
p <- r$p
th <- which(names(p) == "theta")
p[th[2]] <- -50
show <- function(lbl, pp) {
  v <- obj$fn(pp)
  g <- obj$gr(pp)
  H <- tryCatch(obj$env$spHess(obj$env$last.par, random = TRUE),
                error = function(e) NULL)
  hf <- if (is.null(H)) NA else all(is.finite(H@x))
  cat(sprintf("%-44s fn %.6f | gradient non-finite %2d | inner Hessian finite %s\n",
              lbl, v, sum(!is.finite(g)), hf))
}
show("theta[2] = -50", p)
nm <- paste0(names(p), "_", ave(seq_along(p), names(p), FUN = seq_along))
for (i in which(abs(p) > 20 & names(p) != "theta")) {
  for (v in c(5, 2, 0)) {
    pp <- p
    pp[i] <- sign(p[i]) * v
    show(sprintf("%s (%.1f) set to %g", nm[i], p[i], sign(p[i]) * v), pp)
  }
}
pp <- p
big <- which(abs(p) > 20 & names(p) != "theta")
pp[big] <- sign(p[big]) * 2
show("all of them set to +-2", pp)
# the same point without random effects in the way: the plain mixture
# objective's gradient at the fixed coordinates, through a fit of y ~ x + z
f0 <- suppressWarnings(suppressMessages(frm(bf(y ~ x + z),
  family = mixture(cumulative(), cumulative()), data = r$data,
  control = frmtmb_control(optCtrl = list(iter.max = 1, eval.max = 2),
                           starts = 0, check_se = "ignore"))))
p0 <- p[names(p) != "theta"]
stopifnot(identical(names(f0$obj$par), names(p0)))
g0 <- f0$obj$gr(p0)
cat("no random effects, same fixed coordinates: fn", f0$obj$fn(p0),
    "| gradient non-finite", sum(!is.finite(g0)), "\n")
he <- tryCatch(f0$obj$he(p0), error = function(e) NULL)
cat("  its Hessian non-finite entries:",
    if (is.null(he)) "error" else sum(!is.finite(he)), "\n")
cat("DONE\n")
