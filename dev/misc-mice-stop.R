# Why does a 3-parameter poisson GLM stop with |grad| near 2e-4 at
# reltol 1e-14? One imputation of the mice 3.20.0 data (imp 6).
# Usage: Rscript misc-mice-stop.R <out>
a <- commandArgs(trailingOnly = TRUE)
out <- a[1]
.libPaths(c("C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
sink(out)
cmp <- readRDS("C:/Users/adf44/source/r/frmtmb-wt-misc/dev/misc-out/probe320-cmp.rds")
d <- cmp[[6]]
g <- glm(y ~ x + z, family = poisson, data = d,
         control = glm.control(epsilon = 1e-14, maxit = 100))
ws <- list()
f <- withCallingHandlers(
  frm(bf(y ~ x + z) + poisson(), data = d,
      control = frmtmb_control(optimizer = "optim",
                               optCtrl = list(method = "BFGS", maxit = 1000,
                                              reltol = 1e-14))),
  warning = function(w) {
    ws[[length(ws) + 1]] <<- conditionMessage(w)
    invokeRestart("muffleWarning")
  })
cat("warnings:", length(ws), "\n")
for (w in unique(ws)) cat(" -", w, "\n")
print(f$opt[c("par", "objective", "convergence", "message", "counts")])
cat("names(opt$par):", names(f$opt$par), "\n")
cat("estimates beta:", format(f$estimates$beta, digits = 15), "\n")
cat("glm coef:      ", format(coef(g), digits = 15), "\n")
cat("obj$fn(opt$par)  ", format(f$obj$fn(f$opt$par), digits = 17), "\n")
cat("obj$gr(opt$par)  ", format(f$obj$gr(f$opt$par), digits = 6), "\n")
p_glm <- f$opt$par
p_glm[names(p_glm) == "beta"] <- coef(g)
cat("obj$fn(glm coef) ", format(f$obj$fn(p_glm), digits = 17), "\n")
cat("obj$gr(glm coef) ", format(f$obj$gr(p_glm), digits = 6), "\n")
cat("-logLik(glm)     ", format(-as.numeric(logLik(g)), digits = 17), "\n")
cat("-logLik(frm)     ", format(-as.numeric(logLik(f)), digits = 17), "\n")
cat("opt_fn_scale     ", format(frmtmb:::opt_fn_scale(f$obj, "optim")), "\n")
cat("polish:", format(f$opt$polish), "\n")
sink()
