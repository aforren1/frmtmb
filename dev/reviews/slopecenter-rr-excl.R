# Re-review of lane slopecenter, route (b): is each excluded case really
# excluded (opt$prefit_point NULL), and what does each report? Two
# designs where route (b) engages under the default: item 5074's year
# (seed 2) and the test file's trt * year (seed 9). Reference: the
# default fit's log-likelihood (both are at the twin's maximum).
.libPaths(c("C:/Users/adf44/source/r/wt-slopecenter-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", find.package("frmtmb"), "\n")
year_data <- function(seed, s) {
  set.seed(seed)
  g <- factor(rep(1:20, each = 15))
  z <- stats::rnorm(300)
  eta <- 0.5 + stats::rnorm(20, 0, 0.5)[g] +
    stats::rnorm(20, 0, 0.5)[g] * z + 0.3 * z
  data.frame(g = g, x = 2000 + s * z, y = eta + stats::rnorm(300))
}
fac_data <- function(seed) {
  set.seed(seed)
  g <- factor(rep(1:20, each = 15))
  z <- stats::rnorm(300)
  b0 <- stats::rnorm(20, 0, 0.5)
  b1 <- stats::rnorm(20, 0, 0.5)
  trt <- rep(c(1, 0), length.out = 300)
  bt <- stats::rnorm(20, 0, 0.5)
  data.frame(g = g, trt = trt, x = trt * (2000 + 3 * z),
             y = 0.5 + b0[g] + trt * (0.2 + bt[g]) +
               trt * (0.3 + b1[g]) * z + stats::rnorm(300))
}
nlm_opt <- function(par, fn, gr, lower, upper, control) {
  r <- stats::nlminb(par, fn, gr, lower = lower, upper = upper)
  list(par = r$par, objective = r$objective, convergence = r$convergence,
       message = r$message)
}
run <- function(expr) {
  w <- character(0)
  f <- tryCatch(withCallingHandlers(expr, warning = function(c) {
    w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning")
  }, message = function(c) invokeRestart("muffleMessage")),
  error = function(e) e)
  list(fit = f, w = w)
}
for (des in list(list("5074", year_data(2, 3), y ~ 1 + (1 + x | g)),
                 list("fac9", fac_data(9), y ~ trt + x + (1 + trt + x | g)))) {
  d <- des[[2]]; fo <- des[[3]]
  ref <- NULL
  arms <- list(
    default = quote(frm(fo, data = d)),
    autoscale_TRUE = quote(frm(fo, data = d,
                               control = frmtmb_control(autoscale = TRUE))),
    autoscale_FALSE = quote(frm(fo, data = d,
                                control = frmtmb_control(autoscale = FALSE))),
    prior_b = quote(frm(fo, data = d,
                        prior = prior(normal(0, 100), class = Intercept))),
    prior_sd = quote(frm(fo, data = d,
                         prior = prior(student_t(3, 0, 10), class = sd))),
    REML = quote(frm(fo, data = d, REML = TRUE)),
    profile = quote(frm(fo, data = d,
                        control = frmtmb_control(profile = TRUE))),
    importance = quote(frm(fo, data = d, importance = 20L)),
    quadrature = quote(frm(fo, data = d, quadrature = TRUE)),
    optimizer_fn = quote(frm(fo, data = d,
                             control = frmtmb_control(optimizer = nlm_opt))),
    optimizer_optim = quote(frm(fo, data = d,
                                control = frmtmb_control(optimizer = "optim"))),
    student = quote(frm(fo, data = d, family = student())),
    start = quote(frm(fo, data = d, start = list(beta = c(0.5))))
  )
  for (nm in names(arms)) {
    t0 <- proc.time()[["elapsed"]]
    r <- run(eval(arms[[nm]]))
    tt <- proc.time()[["elapsed"]] - t0
    if (inherits(r$fit, "error")) {
      cat(sprintf("%-5s %-16s ERROR %s\n", des[[1]], nm,
                  substr(conditionMessage(r$fit), 1, 120)))
      next
    }
    ll <- as.numeric(logLik(r$fit))
    if (nm == "default") ref <- ll
    cat(sprintf("%-5s %-16s prefit_point %-5s autoscaled %-5s ll - default %+.2e conv %s t %.2f | warn %d %s\n",
                des[[1]], nm, !is.null(r$fit$opt$prefit_point),
                isTRUE(r$fit$autoscaled), ll - ref, r$fit$opt$convergence, tt,
                length(r$w), substr(paste(r$w, collapse = " || "), 1, 150)))
  }
}
