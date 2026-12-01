# Lane slopecenter, fix round 3, F8: where the default's fit time goes on
# designs the ratio rule engages (frm() only, as the grids time it).
# Rprof over the fits, total time by function, and the default's time
# over autoscale = FALSE.
# Usage: Rscript dev/slopecenter-prof.R <label>
lab <- commandArgs(TRUE)[1]
.libPaths(c("C:/Users/adf44/source/r/wt-slopecenter-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
mk <- function(seed, c0, s) {
  set.seed(seed)
  g <- factor(rep(1:20, each = 15))
  z <- rnorm(300)
  eta <- 0.5 + rnorm(20, 0, 0.5)[g] + rnorm(20, 0, 0.5)[g] * z + 0.3 * z
  data.frame(g = g, x = c0 + s * z, y = eta + rnorm(300))
}
cases <- list()
for (cs in list(c(2000, 3), c(40, 10), c(2000, 300))) for (fo in
  c("y ~ 1 + (1 + x | g)", "y ~ x + (1 + x | g)")) for (seed in 1:5) {
  cases[[length(cases) + 1L]] <- list(d = mk(seed, cs[1], cs[2]),
                                      fo = as.formula(fo))
}
q <- function(expr) suppressWarnings(suppressMessages(expr))
el <- function(expr) system.time(expr)[["elapsed"]]
tF <- sum(vapply(cases, function(cs) el(q(frm(cs$fo, data = cs$d,
  control = frmtmb_control(autoscale = FALSE)))), numeric(1)))
pf <- tempfile()
Rprof(pf, interval = 0.01)
tD <- sum(vapply(cases, function(cs) el(q(frm(cs$fo, data = cs$d))),
                 numeric(1)))
Rprof(NULL)
cat(lab, ": default", round(tD, 1), "s, autoscale = FALSE", round(tF, 1),
    "s, ratio", round(tD / tF, 2), "\n")
s <- summaryRprof(pf)$by.total
keep <- c("frm", "autoscale_prefit", "autoscale_route_b",
          "autoscale_tape_noise", "centered_tape0", "centered_tape",
          "prefit_outer_hessian", "fit_outer_hessian", "fit_outer_gr",
          "se_check", "check_convergence", "centered_joint",
          "autoscale_sdreport", "fit_assembled", "outer_re_hessian",
          "autoscale_choose", "headroom_reparam_hessian", "se_sd_gain_up0",
          "nlminb")
s <- s[intersect(paste0("\"", keep, "\""), rownames(s)), c("total.time",
                                                            "total.pct")]
print(s)
