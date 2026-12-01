# Re-review of lane slopecenter: fitted() SEs on y ~ x + (1 + x | g),
# x = 2000 + s z, with route (b) as built and with autoscale_route_b()
# replaced by NULL in this session only (nothing on disk changes), so the
# fit is the polish on the user's objective. Reference: the twin on the
# standardized column. Which fitted SEs are wrong, and is it said?
.libPaths(c("C:/Users/adf44/source/r/wt-slopecenter-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("lib:", find.package("frmtmb"), "\n")
mkd <- function(seed, s) {
  set.seed(seed)
  g <- factor(rep(1:20, each = 15))
  z <- rnorm(300)
  eta <- 0.5 + rnorm(20, 0, 0.5)[g] + rnorm(20, 0, 0.5)[g] * z + 0.3 * z
  data.frame(g = g, x = 2000 + s * z, y = eta + rnorm(300))
}
rel <- function(a, b) max(abs(a - b) / abs(b))
swap <- function(name, value) {
  old <- get(name, envir = ns)
  unlockBinding(name, ns); assign(name, value, envir = ns); lockBinding(name, ns)
  old
}
for (arm in c("built", "norb")) {
  old <- if (arm == "norb") swap("autoscale_route_b", function(...) NULL)
  for (s in c(1, 0.3, 0.1, 0.03)) for (seed in c(11, 12)) {
    d <- mkd(seed, s)
    dz <- d; dz$x <- (d$x - mean(d$x)) / sd(d$x)
    w <- character(0)
    f <- withCallingHandlers(frm(y ~ x + (1 + x | g), data = d),
      warning = function(c) { w <<- c(w, conditionMessage(c))
                              invokeRestart("muffleWarning") },
      message = function(c) invokeRestart("muffleMessage"))
    fz <- frm(y ~ x + (1 + x | g), data = dz)
    nd <- data.frame(x = range(d$x), g = NA)
    ndz <- nd; ndz$x <- (nd$x - mean(d$x)) / sd(d$x)
    wf <- character(0)
    fse <- withCallingHandlers(fitted(f)[, "Est.Error"], warning = function(c) {
      wf <<- c(wf, conditionMessage(c)); invokeRestart("muffleWarning") })
    pop <- rel(fitted(f, newdata = nd, re_formula = NA)[, "Est.Error"],
               fitted(fz, newdata = ndz, re_formula = NA)[, "Est.Error"])
    re <- tryCatch({
      a <- ranef(f)$g; b <- ranef(fz)$g
      if (length(dim(a)) == 3) rel(a[, "Est.Error", 1], b[, "Est.Error", 1]) else
        rel(as.matrix(a)[, grep("Est.Error|se", colnames(as.matrix(a)))[1]],
            as.matrix(b)[, grep("Est.Error|se", colnames(as.matrix(b)))[1]])
    }, error = function(e) NA_real_)
    cat(sprintf("%-5s s %-4g seed %d rb %-5s ll-twin %+.1e | fitted SE %.2e | population fitted SE %.2e | ranef(Intercept) SE %.2e | fit warn %d, fitted() warn %d %s\n",
                arm, s, seed, !is.null(f$opt$prefit_point),
                as.numeric(logLik(f)) - as.numeric(logLik(fz)),
                rel(fse, fitted(fz)[, "Est.Error"]), pop, re, length(w),
                length(wf), substr(paste(c(w, wf), collapse = " || "), 1, 110)))
  }
  if (!is.null(old)) swap("autoscale_route_b", old)
}
