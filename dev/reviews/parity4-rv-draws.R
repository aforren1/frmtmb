# Reviewer of lane parity4: conditional_effects() on draws for an fs
# smooth (default displays and the g display), conditions = NULL on
# draws, rhat()/neff_ratio() dots. Seed 20261206.
#   Rscript dev/reviews/parity4-rv-draws.R <lane|base>
args <- commandArgs(TRUE)
arm <- if (length(args)) args[1] else "lane"
.libPaths(c(if (arm == "lane") "C:/Users/adf44/source/r/wt-parity4-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
Sys.setenv(R_MAKEVARS_USER = "C:/Users/adf44/Documents/.R/Makevars.win")
suppressMessages({library(frmtmb); library(frmtmb.sample)})
cat("arm:", arm, "lib:", find.package("frmtmb"), format(packageVersion("frmtmb")),
    find.package("frmtmb.sample"), format(packageVersion("frmtmb.sample")), "\n")
set.seed(20261206)
n <- 180
g <- factor(rep(c("a", "b", "c"), each = n / 3))
x <- runif(n)
d <- data.frame(x = x, g = g, y = sin(2 * pi * x) +
                  c(a = -0.6, b = 0, c = 0.8)[as.character(g)] + rnorm(n, 0, 0.3))
fit <- frm(bf(y ~ s(x, g, bs = "fs", k = 5)), family = gaussian(), data = d)
ds <- suppressWarnings(frm_sample(fit, chains = 1, iter = 400, warmup = 200,
                                  refresh = 0, seed = 7))
ce <- tryCatch(conditional_effects(ds, resolution = 5), error = function(e) e)
if (inherits(ce, "error")) {
  cat("ERROR:", conditionMessage(ce), "\n")
} else {
  cat("draws displays:", names(ce), "\n")
  if ("g" %in% names(ce)) {
    cat("draws g display:", sprintf("%.4f", ce[["g"]]$estimate__), "\n")
    cef <- conditional_effects(fit, resolution = 5)
    cat("fit   g display:", sprintf("%.4f", cef[["g"]]$estimate__), "\n")
    cat("draws g se:", sprintf("%.4f", ce[["g"]]$se__), "\n")
  }
  if ("x:g" %in% names(ce)) {
    xg <- ce[["x:g"]]
    cat("draws x:g rows", nrow(xg), "levels", levels(droplevels(factor(xg$g))), "\n")
    print(xg[, c("x", "g", "estimate__")])
  }
}
r <- tryCatch(conditional_effects(ds, "x", conditions = NULL,
                                  int_conditions = NULL),
              error = function(e) e)
cat("draws ce(conditions = NULL):", if (inherits(r, "error")) conditionMessage(r) else names(r), "\n")
for (cl in c("rhat(ds, variable = 'b_Intercept')", "rhat(ds, inc_warmup = TRUE)",
             "neff_ratio(ds, nosuch = 1)", "rhat(ds, 'b_Intercept')",
             "bayesplot::rhat(ds)", "posterior::rhat(ds)")) {
  r <- tryCatch(eval(parse(text = cl)), error = function(e) e)
  cat(cl, ":", if (inherits(r, "error")) paste("ERROR:", conditionMessage(r)) else
    paste(length(r), "values"), "\n")
}
cat("DONE\n")
