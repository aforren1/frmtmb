# Review of lane slopecenter: which part of the lane makes
# y ~ x + I(x^2) + (1 + x | g), x = 2000 + 3 z, seeds 8 and 9, warn or
# stop short where 0.84.0 reached the maximum cleanly? In this session
# only (nothing on disk changes), switch off in turn:
#   A: nothing (the lane as built)
#   B: outer_re_hessian() -> NULL (se_reparam_cov(), headroom)
#   C: outer_re_basis() -> NULL (every Hessian change of the lane)
# and fit the default, autoscale = TRUE and autoscale = FALSE.
.libPaths(c("C:/Users/adf44/source/r/wt-slopecenter-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("lib:", find.package("frmtmb"), "\n")
mkd <- function(seed) {
  set.seed(seed)
  g <- factor(rep(1:20, each = 15))
  z <- rnorm(300)
  eta <- 0.5 + rnorm(20, 0, 0.5)[g] + rnorm(20, 0, 0.5)[g] * z + 0.3 * z
  data.frame(g = g, x = 2000 + 3 * z, y = eta + rnorm(300))
}
run <- function(expr) {
  w <- character(0)
  f <- withCallingHandlers(expr, warning = function(c) {
    w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning")
  }, message = function(c) invokeRestart("muffleMessage"))
  list(fit = f, w = w)
}
swap <- function(name, value) {
  old <- get(name, envir = ns)
  unlockBinding(name, ns); assign(name, value, envir = ns)
  lockBinding(name, ns)
  old
}
form <- y ~ x + I(x^2) + (1 + x | g)
for (seed in c(7, 8, 9)) {
  d <- mkd(seed)
  dz <- d; dz$x <- (d$x - mean(d$x)) / sd(d$x)
  llz <- as.numeric(logLik(frm(form, data = dz)))
  for (mode in c("A", "B", "C")) {
    o1 <- o2 <- NULL
    if (mode == "B") o1 <- swap("outer_re_hessian", function(...) NULL)
    if (mode == "C") o2 <- swap("outer_re_basis", function(...) NULL)
    for (au in list(NULL, TRUE, FALSE)) {
      r <- run(frm(form, data = d, control = frmtmb_control(autoscale = au)))
      se <- fixef(r$fit)[, "Est.Error"]
      cat(sprintf("seed %d mode %s autoscale %-5s ll-twin %+.3e conv %s autoscaled %s SE %s | warn %d %s\n",
                  seed, mode, format(au %||% "NULL"),
                  as.numeric(logLik(r$fit)) - llz,
                  r$fit$opt$convergence, isTRUE(r$fit$autoscaled),
                  paste(signif(se, 4), collapse = " "), length(r$w),
                  substr(paste(r$w, collapse = " || "), 1, 120)))
    }
    if (!is.null(o1)) swap("outer_re_hessian", o1)
    if (!is.null(o2)) swap("outer_re_basis", o2)
  }
}
