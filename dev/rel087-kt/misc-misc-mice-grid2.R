# Candidate test control for test-pooled-anova.R's mice comparison:
# L-BFGS-B at several factr (pgtol = 0), on the imputations of the
# installed mice, over 20 ulp perturbations of the covariates. Reports
# warnings, and the largest relative disagreement with mice's D1/D2 on
# glm() fits run to epsilon = 1e-14. Also glm's vcov at its default
# epsilon against the tight one.
# Usage: Rscript misc-mice-grid.R <arm> <out> [lib]
a <- commandArgs(trailingOnly = TRUE)
arm <- a[1]
out <- a[2]
lib <- if (length(a) > 2) a[3] else "C:/Users/adf44/source/r/rellib-r26"
.libPaths(c(lib, if (arm == "320") "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("KT header frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "brms", format(packageVersion("brms")), find.package("brms"), "\n")
sink(out)
cat("mice", as.character(packageVersion("mice")), "frmtmb",
    as.character(packageVersion("frmtmb")), dirname(find.package("frmtmb")),
    "\n")
rel <- function(a, b) max(abs(unname(a) / unname(b) - 1))
row <- function(x) unlist(x[c("statistic", "df1", "df2", "p", "riv")])
set.seed(9)
n <- 200
dp <- data.frame(x = rnorm(n), z = rnorm(n))
dp$y <- rpois(n, exp(0.3 + 0.4 * dp$x + 0.2 * dp$z))
dp$x[runif(n) < 0.2] <- NA
imp <- mice::mice(dp, m = 8, seed = 3, printFlag = FALSE)
cmp0 <- mice::complete(imp, "all")
tight <- glm.control(epsilon = 1e-14, maxit = 100)
gd <- with(imp, glm(y ~ x + z, family = poisson))
gt <- with(imp, glm(y ~ x + z, family = poisson, control = tight))
cat("glm tight converged:", all(vapply(gt$analyses, `[[`, NA, "converged")),
    " iter:", vapply(gt$analyses, `[[`, 0, "iter"), "\n")
cat("glm default vs tight: coef rel",
    format(max(mapply(function(a, b) rel(coef(a), coef(b)), gd$analyses,
                      gt$analyses)), digits = 3),
    " vcov rel", format(max(mapply(function(a, b) rel(vcov(a), vcov(b)),
                                   gd$analyses, gt$analyses)), digits = 3),
    "\n")
bfgs <- function(par, fn, gr, lower, upper, control) {
  r <- stats::optim(par, fn, gr, method = "BFGS",
                    control = list(reltol = 1e-15, maxit = 1000))
  list(par = r$par, objective = r$value, convergence = r$convergence,
       message = "")
}
ctls <- list(bfgs = frmtmb_control(optimizer = bfgs),
  lb100 = frmtmb_control(optimizer = "optim",
    optCtrl = list(factr = 100, maxit = 1000)))
msgs <- character()
for (factr in names(ctls)) {
  ctl <- ctls[[factr]]
  nw <- 0
  worst <- c(D1 = 0, D2 = 0, D1c = 0, D2L = 0)
  for (k in 0:19) {
    cmp <- lapply(cmp0, function(d) {
      d$x <- d$x * (1 + 2e-15 * k)
      d$z <- d$z * (1 + 2e-15 * k)
      d
    })
    imp_k <- mice::as.mids(do.call(rbind, c(list(dp), lapply(seq_along(cmp),
      function(i) cbind(cmp[[i]])))) |>
        transform(.imp = rep(0:8, each = n), .id = rep(seq_len(n), 9)))
    g1 <- with(imp_k, glm(y ~ x + z, family = poisson, control = tight))
    g0 <- with(imp_k, glm(y ~ x, family = poisson, control = tight))
    fit <- function(f) withCallingHandlers(
      frm_multiple(f, data = cmp, control = ctl),
      warning = function(w) {
        nw <<- nw + 1; msgs <<- c(msgs, substr(conditionMessage(w), 1, 90))
        invokeRestart("muffleWarning")
      })
    m1 <- fit(bf(y ~ x + z) + poisson())
    m0 <- fit(bf(y ~ x) + poisson())
    worst["D1"] <- max(worst["D1"], rel(row(anova(m1, m0, method = "D1")),
                                        as.numeric(mice::D1(g1, g0)$result)))
    worst["D2"] <- max(worst["D2"], rel(row(anova(m1, m0, method = "D2",
                                                  use = "wald")),
                                        as.numeric(mice::D2(g1, g0)$result)))
    worst["D1c"] <- max(worst["D1c"],
                        rel(row(anova(m1, constraint = c("x", "z"),
                                      method = "D1")),
                            as.numeric(mice::D1(g1)$result)))
    worst["D2L"] <- max(worst["D2L"],
                        rel(row(anova(m1, m0, method = "D2",
                                      use = "likelihood")),
                            as.numeric(mice::D2(g1, g0,
                                                use = "likelihood")$result)))
  }
  cat(sprintf("ctl %-6s warnings %3d  worst rel D1 %.2e D2 %.2e D1c %.2e D2L %.2e\n",
              factr, nw, worst["D1"], worst["D2"], worst["D1c"],
              worst["D2L"]))
}
print(table(msgs))
sink()
