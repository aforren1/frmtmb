# Review of lane misc: which optCtrl entries are dropped in silence, and
# what asking for a tighter tolerance costs. Lane build (unchanged code).
# Usage: Rscript misc-rv-optctrl.R <out> [lib]
a <- commandArgs(trailingOnly = TRUE)
out <- a[1]
lib <- if (length(a) > 1) a[2] else NULL
.libPaths(c(lib, "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
sink(out)
cat("frmtmb", as.character(packageVersion("frmtmb")), dirname(find.package("frmtmb")), "\n")
run <- function(lab, data, fml, fam, ref, ctl) {
  ws <- character()
  f <- tryCatch(withCallingHandlers(frm(fml, family = fam, data = data, control = ctl),
                                    warning = function(w) { ws <<- c(ws, conditionMessage(w)); invokeRestart("muffleWarning") }),
                error = function(e) e)
  if (inherits(f, "error")) { cat(sprintf("%-44s ERROR %s\n", lab, conditionMessage(f))); return(invisible()) }
  b <- f$estimates$beta
  err <- max(abs(b - ref) / pmax(abs(ref), 1e-8))
  cat(sprintf("%-44s rel.err %.3e  msg %-40s warnings %d\n", lab, err,
              substr(f$opt$message %||% "", 1, 40), length(ws)))
  for (m in ws) cat("      WARN:", substr(m, 1, 160), "\n")
}
`%||%` <- function(a, b) if (is.null(a)) b else a
ctls <- list(
  "nlminb default" = frmtmb_control(),
  "optim, default optCtrl" = frmtmb_control(optimizer = "optim"),
  "optim, list()" = frmtmb_control(optimizer = "optim", optCtrl = list()),
  "optim, method = BFGS" = frmtmb_control(optimizer = "optim", optCtrl = list(method = "BFGS")),
  "optim, reltol = 1e-14" = frmtmb_control(optimizer = "optim", optCtrl = list(reltol = 1e-14)),
  "optim, method BFGS + reltol 1e-14" = frmtmb_control(optimizer = "optim", optCtrl = list(method = "BFGS", reltol = 1e-14)),
  "optim, parscale = 1e-3" = frmtmb_control(optimizer = "optim", optCtrl = list(parscale = c(1e-3, 1e-3))),
  "optim, factr = 1 (honored)" = frmtmb_control(optimizer = "optim", optCtrl = list(factr = 1)),
  "nlminb, reltol = 1e-14 (optim's name)" = frmtmb_control(optCtrl = list(reltol = 1e-14)),
  "nlminb, rel.tol = 1e-14" = frmtmb_control(optCtrl = list(rel.tol = 1e-14)),
  "nlminb, typo rel_tol = 1e-14" = frmtmb_control(optCtrl = list(rel_tol = 1e-14))
)
set.seed(9)
n <- 200
dp <- data.frame(x = rnorm(n), z = rnorm(n))
dp$y <- rpois(n, exp(0.3 + 0.4 * dp$x + 0.2 * dp$z))
g <- glm(y ~ x + z, family = poisson, data = dp, control = glm.control(epsilon = 1e-14, maxit = 100))
cat("\n== poisson GLM, n = 200 (the test's model)\n")
for (nm in names(ctls)) run(nm, dp, bf(y ~ x + z), poisson(), coef(g), ctls[[nm]])

set.seed(21)
n <- 500
dl <- data.frame(x = rnorm(n, 50, 5), z = rnorm(n))
dl$y <- rbinom(n, 1, plogis(-5 + 0.1 * dl$x + 0.5 * dl$z))
gl <- glm(y ~ x + z, family = binomial, data = dl, control = glm.control(epsilon = 1e-14, maxit = 100))
cat("\n== logistic, x uncentered (mean 50, sd 5), n = 500\n")
for (nm in names(ctls)) run(nm, dl, bf(y ~ x + z), bernoulli(), coef(gl), ctls[[nm]])
cat("DONE\n")
sink()
