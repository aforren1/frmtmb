# Lane parity3, item 7075: the frmtmb fit of skew_normal() with
# se(s, sigma = TRUE) beside ar(t, g) (cov = FALSE), its warnings, its
# estimates on the natural scale, and the outer parameter layout the exact
# marginal (dev/parity3-skew-exact.R) maps onto.
#   Rscript dev/parity3-skew-fit.R > dev/parity3-out/skew-fit.txt 2>&1
lib <- Sys.getenv("PARITY3_LIB", "C:/Users/adf44/source/r/wt-parity3-lib")
.libPaths(c(if (nzchar(lib)) lib, "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), "from",
    dirname(system.file(package = "frmtmb")), "\n")
here <- "C:/Users/adf44/source/r/frmtmb-wt-parity3/dev"
source(file.path(here, "parity3-skew-data.R"))
d <- ac_data()
ws <- character()
fit <- withCallingHandlers(
  frm(bf(y | se(s, sigma = TRUE) ~ x + ar(t, g)), family = skew_normal(),
      data = d),
  warning = function(w) {
    ws <<- c(ws, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
cat("warnings:", length(ws), "\n")
for (w in ws) cat(" -", w, "\n")
cat("logLik", format(as.numeric(logLik(fit)), digits = 12), " code",
    fit$opt$convergence, "\n")
cat("outer par:\n")
print(fit$opt$par, digits = 10)
print(summary(fit))
sdr <- frmtmb:::sdr_of(fit)
cat("cov.fixed diagonal:\n")
print(diag(as.matrix(sdr$cov.fixed)), digits = 6)
cat("se_lost:", names(sdr$se_lost), sdr$se_lost, "\n")
bk <- frmtmb:::frame_latres(fit$frame)[[1]]
cat("latres block struct:", bk$aux$ac$struct, " cov:", bk$aux$ac$cov,
    " theta_idx:", bk$theta_idx, " b_idx length:", length(bk$b_idx), "\n")
cat("theta:", fit$estimates$theta, "\n")
cat("shift tk:", frmtmb:::latres_shift_tk(fit, bk), "\n")
s <- summary(fit)
nat <- list(beta = unname(s$fixed[c("Intercept", "x"), "Estimate"]),
            sigma = s$spec_pars["sigma", "Estimate"],
            alpha = s$spec_pars["alpha", "Estimate"],
            sderr = s$cor_pars["sderr", "Estimate"],
            ar = s$cor_pars["ar[1]", "Estimate"])
se <- list(b0 = s$fixed["Intercept", "Est.Error"],
           b1 = s$fixed["x", "Est.Error"],
           sigma = s$spec_pars["sigma", "Est.Error"],
           alpha = s$spec_pars["alpha", "Est.Error"],
           sderr = s$cor_pars["sderr", "Est.Error"],
           ar = s$cor_pars["ar[1]", "Est.Error"])
cat("natural estimates:\n")
print(unlist(nat), digits = 12)
saveRDS(list(par = fit$opt$par, est = fit$estimates,
             ll = as.numeric(logLik(fit)), nat = nat, se = se),
        file.path(here, "parity3-out", "skew-fit.rds"))
