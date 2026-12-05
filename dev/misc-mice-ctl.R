# Which optimizer control brings the per-imputation poisson fits of
# test-pooled-anova.R to glm()'s optimum, on the imputations of both mice
# versions (saved by misc-mice-probe.R)? Usage:
# Rscript misc-mice-ctl.R <out>
a <- commandArgs(trailingOnly = TRUE)
out <- a[1]
.libPaths(c("C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
sink(out)
cat("mice", as.character(packageVersion("mice")), "frmtmb",
    as.character(packageVersion("frmtmb")), dirname(find.package("frmtmb")),
    "\n")
rel <- function(a, b) max(abs(unname(a) / unname(b) - 1))
ctls <- list(
  lbfgsb_f1 = frmtmb_control(optimizer = "optim",
                             optCtrl = list(factr = 1, pgtol = 0,
                                            maxit = 1000)),
  default = frmtmb_control(),
  bfgs14 = frmtmb_control(optimizer = "optim",
                          optCtrl = list(method = "BFGS", maxit = 1000,
                                         reltol = 1e-14)),
  nlminb14 = frmtmb_control(optCtrl = list(rel.tol = 1e-14,
                                           eval.max = 1000,
                                           iter.max = 1000)),
  nlminb_x = frmtmb_control(optCtrl = list(rel.tol = 1e-15, x.tol = 0,
                                           eval.max = 1000,
                                           iter.max = 1000))
)
for (arm in c("319", "320")) {
  cmp <- readRDS(sprintf("C:/Users/adf44/source/r/frmtmb-wt-misc/dev/misc-out/probe%s-cmp.rds", arm))
  gl <- lapply(cmp, function(d) glm(y ~ x + z, family = poisson, data = d,
                                    control = glm.control(epsilon = 1e-14,
                                                          maxit = 100)))
  for (nm in names(ctls)) {
    t0 <- proc.time()[["elapsed"]]
    m1 <- frm_multiple(bf(y ~ x + z) + poisson(), data = cmp,
                       control = ctls[[nm]])
    el <- proc.time()[["elapsed"]] - t0
    cr <- vapply(seq_along(cmp), function(j) {
      rel(m1$fits[[j]]$estimates$beta, coef(gl[[j]]))
    }, 0)
    gr <- vapply(m1$fits, function(f) max(abs(f$obj$gr(f$opt$par))), 0)
    cat(sprintf("mice %s  %-9s max coef rel %.3e  max |grad| %.3e  %.2fs\n",
                arm, nm, max(cr), max(gr), el, m1$fits[[6]]$opt$message))
  }
}
sink()
