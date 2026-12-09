# Reviewer: measure the recursion claim (dstarts section 4.2): how many
# fit_assembled() calls, optimizer runs and autoscale passes one frm()
# call of a nonlinear model makes. trace() counters only.
.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
library(frmtmb)
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
ns <- asNamespace("frmtmb")
CNT <- new.env()
fns <- c("fit_assembled", "nl_fit_probed", "optimize_obj", "run_optimizer",
         "autoscale_starts", "autoscale_prefit", "autoscale_choose",
         "autoscale_decide", "nl_fit_off_saddle", "nl_sign_probe", "nl_pole_escape",
         "escape_stationary", "mo_search", "newton_polish", "make_start",
         "fit_recovery_starts", "nl_basis_descent", "sd_up_escape")
reset <- function() { for (f in c(fns, "nlminb", "fa_depth", "fa_maxdepth")) assign(f, 0L, CNT) }
for (f in fns) {
  if (f == "fit_assembled") {
    trace(f, where = ns, print = FALSE,
          tracer = quote({
            CNT$fit_assembled <- CNT$fit_assembled + 1L
            CNT$fa_depth <- CNT$fa_depth + 1L
            CNT$fa_maxdepth <- max(CNT$fa_maxdepth, CNT$fa_depth)
          }),
          exit = quote(CNT$fa_depth <- CNT$fa_depth - 1L))
  } else {
    trace(f, where = ns, print = FALSE,
          tracer = substitute(assign(F, get(F, CNT) + 1L, CNT), list(F = f)))
  }
}
trace("nlminb", where = asNamespace("stats"), print = FALSE,
      tracer = quote(CNT$nlminb <- CNT$nlminb + 1L))
nls_mm <- function(seed, family) {
  set.seed(seed * 1000 + 1)
  n <- 300
  d <- data.frame(x = round(rnorm(n), 3), z = round(rnorm(n), 3),
                  w = round(rnorm(n), 3), xp = round(runif(n, 0.1, 5), 3),
                  xq = round(runif(n, 0, 5), 3),
                  xb = round(runif(n, 0, 3000), 1),
                  g = factor(sample(1:15, n, TRUE)))
  d$ug <- rnorm(15, 0, 0.4)[d$g]
  lat <- 3 * d$xp / (1 + d$xp)
  d$nt <- 10L
  d$y <- switch(family,
                bernoulli = rbinom(n, 1, plogis(lat - 2)),
                binomial = rbinom(n, 10, plogis(lat - 2)))
  d
}
set.seed(101)
n <- 300
dsg <- data.frame(x = round(rnorm(n), 3), z = round(rnorm(n), 3))
dsg$y <- 1.5 * exp(0.6 * dsg$x) + 0.3 * dsg$z + rnorm(n, 0, 0.5)
dmm <- nls_mm(11, "binomial")
dre <- nls_mm(11, "binomial")
dsg$zs <- dsg$z * 1e-4; dmm$xs <- round(dmm$x * 1e-4, 8)
cases <- list(
  list(id = "exp-gaussian-seed101 + b1 ~ zs (zs sd 1e-4; autoscale)",
       call = quote(frm(bf(y ~ b1 * (1 - exp(-b2 * x)), b1 ~ 1 + zs, b2 ~ 1, nl = TRUE), data = dsg))),
  list(id = "mm-binomial-seed11 + K ~ xs (xs sd 1e-4; autoscale)",
       call = quote(frm(bf(y | trials(nt) ~ Vm * xp / (K + xp), Vm ~ 1, K ~ 1 + xs, nl = TRUE),
                        family = binomial(), data = dmm))),
  list(id = "linear + zs autoscale control", call = quote(frm(y ~ x + zs, data = dsg)))
)
cases_old <- list(
  list(id = "mm-binomial-seed11 (pole escape)",
       call = quote(frm(bf(y | trials(nt) ~ Vm * xp / (K + xp), Vm + K ~ 1, nl = TRUE),
                        family = binomial(), data = dmm))),
  list(id = "mm-binomial-seed11 nl_starts=FALSE",
       call = quote(frm(bf(y | trials(nt) ~ Vm * xp / (K + xp), Vm + K ~ 1, nl = TRUE),
                        family = binomial(), data = dmm,
                        control = frmtmb_control(nl_starts = FALSE)))),
  list(id = "exp-gaussian-seed101 (sign probe)",
       call = quote(frm(bf(y ~ b1 * (1 - exp(-b2 * x)), b1 + b2 ~ 1, nl = TRUE),
                        data = dsg))),
  list(id = "mm-binomial-seed11 + (1|g) on Vm, xb on K",
       call = quote(frm(bf(y | trials(nt) ~ Vm * xp / (K + xp), Vm ~ 1 + (1 | g), K ~ 1 + xb, nl = TRUE),
                        family = binomial(), data = dre))),
  list(id = "linear control: y ~ x + z gaussian",
       call = quote(frm(y ~ x + z, data = dsg)))
)
for (cs in cases) {
  reset()
  t0 <- proc.time()[[3]]
  r <- tryCatch(suppressWarnings(suppressMessages(eval(cs$call))), error = function(e) e)
  el <- proc.time()[[3]] - t0
  cat(sprintf("\n== %s  (%.1f s)%s\n", cs$id, el,
              if (inherits(r, "error")) paste(" ERROR:", conditionMessage(r)) else
                sprintf("  logLik %.6f", as.numeric(logLik(r)))))
  v <- vapply(c(fns, "nlminb", "fa_maxdepth"), function(f) get(f, CNT), 1L)
  print(v[v > 0])
}
cat("done\n")
