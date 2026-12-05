# Reviewer: brms #1192's other half, log_lik() with two categories and
# with a single draw, through frmtmb.sample, on the lane build.
.libPaths(c("C:/Users/adf44/source/r/wt-ordinal-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
Sys.setenv(R_MAKEVARS_USER = "C:/Users/adf44/Documents/.R/Makevars.win")
suppressPackageStartupMessages({
  library(frmtmb)
  library(frmtmb.sample)
})
cat("lib: frmtmb", find.package("frmtmb"), "| frmtmb.sample",
    find.package("frmtmb.sample"), "\n")
set.seed(20261206)
n <- 120
d <- data.frame(x = rnorm(n))
u <- rlogis(n) + 0.8 * d$x
d$y2 <- 1L + (u > 0)
d$y3 <- 1L + (u > -0.5) + (u > 0.7)
for (fam in list(quote(cumulative("probit")), quote(sratio("cloglog")),
                 quote(acat("cauchit")), quote(cumulative()))) {
  for (yv in c("y2", "y3")) {
    lab <- paste(deparse(fam), yv)
    r <- tryCatch({
      fit <- suppressWarnings(frm(as.formula(paste(yv, "~ x")), data = d,
                                  family = eval(fam)))
      ds <- suppressWarnings(suppressMessages(
        frm_sample(fit, chains = 1, iter = 200, refresh = 0, seed = 3)))
      L <- log_lik(ds)
      L1 <- log_lik(ds, ndraws = 1)
      E1 <- posterior_epred(ds, ndraws = 1)
      sprintf("log_lik %s finite %s | ndraws=1 %s finite %s | epred ndraws=1 %s",
              paste(dim(L), collapse = "x"), all(is.finite(L)),
              paste(dim(L1), collapse = "x"), all(is.finite(L1)),
              paste(dim(E1), collapse = "x"))
    }, error = function(e) paste("ERROR", conditionMessage(e)))
    cat(sprintf("LL %-28s %s\n", lab, r))
  }
}
cat("DONE ll\n")
