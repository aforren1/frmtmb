# Lane routeb: the readers of a fit on the proportional-slope design
# (dev/routeb-designs.R "bnd") against its standardized twin: the
# conditions each fit raised, the standard errors lost, and the relative
# differences of fitted() (with and without the group effects), the
# slope's sd and sigma with their errors (each the largest difference
# over the largest value), fixef(), the slope's group
# effects (ranef(), scaled by the column's sd) and fitted() at new rows.
# Usage: Rscript dev/routeb-readers.R <lib|r28|r27> <seeds> [design]
a <- commandArgs(TRUE)
.libPaths(c(if (a[1] == "lib") "C:/Users/adf44/source/r/wt-routeb-lib",
            if (a[1] == "r27") "C:/Users/adf44/source/r/rellib-r27" else
              "C:/Users/adf44/source/r/rellib-r28",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("arm", a[1], "frmtmb", as.character(packageVersion("frmtmb")),
    "lib:", dirname(find.package("frmtmb")), "\n")
source("dev/routeb-designs.R")
cond <- function(expr) {
  out <- character(0)
  v <- withCallingHandlers(expr, warning = function(x) {
    out <<- c(out, paste0("W:", class(x)[1]))
    invokeRestart("muffleWarning")
  }, message = function(m) {
    out <<- c(out, paste0("M:", class(m)[1]))
    invokeRestart("muffleMessage")
  })
  list(v = v, c = out)
}
rel <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  if (!any(ok)) return(NA_real_)
  if (!all(is.finite(x) == is.finite(y))) return(Inf)
  max(abs(x[ok] - y[ok])) / max(abs(y[ok]))
}
for (seed in eval(parse(text = a[2]))) {
  d <- bnd_data(seed)
  m <- mean(d$x)
  s <- sd(d$x)
  dz <- d
  dz$x <- (d$x - m) / s
  fd <- cond(frm(y ~ 1 + (1 + x | g), data = d))
  fz <- cond(frm(y ~ 1 + (1 + x | g), data = dz))
  f <- fd$v
  z <- fz$v
  r <- cond(list(
    dg = diagnose(f, quiet = TRUE), dgz = diagnose(z, quiet = TRUE),
    fit_c = fitted(f), fit_z = fitted(z),
    pop_c = fitted(f, re_formula = NA), pop_z = fitted(z, re_formula = NA),
    vc_c = VarCorr(f), vc_z = VarCorr(z),
    fe_c = fixef(f), fe_z = fixef(z),
    re_c = ranef(f), re_z = ranef(z),
    pr_c = fitted(f, newdata = data.frame(x = c(1995, 2000, 2006), g = "3")),
    pr_z = fitted(z, newdata = data.frame(x = (c(1995, 2000, 2006) - m) / s,
                                          g = "3"))))
  o <- r$v
  sdx <- c(o$vc_c$g$sd["x", "Estimate"] * s, o$vc_c$g$sd["x", "Est.Error"] * s)
  sdz <- o$vc_z$g$sd["x", c("Estimate", "Est.Error")]
  sg <- c(o$vc_c$residual__$sd[1, "Estimate"],
          o$vc_c$residual__$sd[1, "Est.Error"])
  sgz <- o$vc_z$residual__$sd[1, c("Estimate", "Est.Error")]
  cat(sprintf(paste("seed %d rb %s bnd %s | ll D - Z %.2e | lost D [%s] Z",
                    "[%s]\n"), seed, !is.null(f$opt$prefit_point),
              isTRUE(f$opt$prefit_point$boundary),
              as.numeric(logLik(f)) - as.numeric(logLik(z)),
              paste(names(ns$sdr_of(f)$se_lost), ns$sdr_of(f)$se_lost,
                    collapse = ","),
              paste(names(ns$sdr_of(z)$se_lost), ns$sdr_of(z)$se_lost,
                    collapse = ",")))
  cat("  D:", paste(fd$c, collapse = " "), "| Z:", paste(fz$c, collapse = " "),
      "| readers:", paste(r$c, collapse = " "), "| diagnose max_grad D",
      signif(o$dg$max_grad, 3), "headroom", signif(o$dg$grad_headroom, 3),
      "Z", signif(o$dgz$max_grad, 3), "\n")
  cat(sprintf(paste("  rel: fitted est %.1e se %.1e | pop est %.1e se %.1e |",
                    "sd_x est %.1e se %.1e | sigma est %.1e se %.1e |",
                    "fixef est %.1e se %.1e | ranef_x est %.1e se %.1e |",
                    "newdata est %.1e se %.1e | sd_x se %.4g %.4g\n"),
              rel(o$fit_c[, 1], o$fit_z[, 1]), rel(o$fit_c[, 2], o$fit_z[, 2]),
              rel(o$pop_c[, 1], o$pop_z[, 1]), rel(o$pop_c[, 2], o$pop_z[, 2]),
              rel(sdx[1], sdz[[1]]), rel(sdx[2], sdz[[2]]),
              rel(sg[1], sgz[[1]]), rel(sg[2], sgz[[2]]),
              rel(o$fe_c[, 1], o$fe_z[, 1]), rel(o$fe_c[, 2], o$fe_z[, 2]),
              rel(o$re_c$g[, "Estimate", "x"] * s,
                  o$re_z$g[, "Estimate", "x"]),
              rel(o$re_c$g[, "Est.Error", "x"] * s,
                  o$re_z$g[, "Est.Error", "x"]),
              rel(o$pr_c[, 1], o$pr_z[, 1]), rel(o$pr_c[, 2], o$pr_z[, 2]),
              sdx[2], sdz[[2]]))
}
cat("END\n")
