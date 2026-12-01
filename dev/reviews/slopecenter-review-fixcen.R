# Review of lane slopecenter: does centering a planned fixed column on
# every non-qualifying column (intercept and factor dummies) change any
# reported quantity beyond the optimizer path? Designs where x is a year
# whose mean moves with a factor f, with a random year slope so the
# default engages. Saves fixef, vcov, predictions at new data (including
# a factor level by year combination outside the data), a hypothesis and
# conditional_effects per library; the compare step reads both.
# Usage: Rscript slopecenter-review-fixcen.R <before|after|compare>
args <- commandArgs(TRUE)
arm <- args[1]
od <- "dev/reviews"
if (arm == "compare") {
  b <- readRDS(file.path(od, "slopecenter-review-fixcen-before.rds"))
  a <- readRDS(file.path(od, "slopecenter-review-fixcen-after.rds"))
  rel <- function(x, y) max(abs(x - y) / pmax(abs(y), 1e-12))
  for (nm in names(a)) {
    A <- a[[nm]]; B <- b[[nm]]
    cat(sprintf("%-14s ll %+.3e (after - before) auto %s/%s | fixef %.2e | SE %.2e | pred %.2e | predSE %.2e | hyp %.2e | ce %.2e | warn %d/%d | twin ll %+.3e\n",
                nm, A$ll - B$ll, B$auto, A$auto, rel(A$fe[, 1], B$fe[, 1]),
                rel(A$fe[, 2], B$fe[, 2]), rel(A$pr[, 1], B$pr[, 1]),
                rel(A$pr[, 2], B$pr[, 2]), rel(A$hy, B$hy),
                rel(A$ce, B$ce), length(B$w), length(A$w), A$ll - A$llz))
    cat("   SE after/twin:", signif(A$fe[, 2] / A$fez, 4), " before/twin:",
        signif(B$fe[, 2] / B$fez, 4), "\n")
    if (length(A$w)) cat("   after warns:", substr(paste(A$w, collapse = " || "), 1, 200), "\n")
    if (length(B$w)) cat("   before warns:", substr(paste(B$w, collapse = " || "), 1, 200), "\n")
  }
  quit("no")
}
lib <- c(if (arm == "after") "C:/Users/adf44/source/r/wt-slopecenter-lib",
         "C:/Users/adf44/source/r/rellib-r23",
         "C:/Users/adf44/AppData/Local/R/win-library/4.6")
.libPaths(lib)
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", find.package("frmtmb"), "\n")
run <- function(expr) {
  w <- character(0)
  f <- withCallingHandlers(expr, warning = function(c) {
    w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning")
  }, message = function(c) invokeRestart("muffleMessage"))
  list(fit = f, w = w)
}
mk <- function(seed, kind) {
  set.seed(seed)
  n <- 360
  g <- factor(rep(1:24, each = 15))
  f <- factor(sample(c("a", "b", "c"), n, TRUE))
  z <- rnorm(n)
  shift <- c(a = 0, b = 6, c = 12)[as.character(f)]
  x <- if (kind == "small") 1e-4 * (z + shift / 6) else 1995 + shift + 3 * z
  b0 <- rnorm(24, 0, .5); b1 <- rnorm(24, 0, .3)
  y <- 1 + c(a = 0, b = .5, c = -.3)[as.character(f)] + b0[g] +
    (0.2 + b1[g]) * (x - mean(x)) / sd(x) + rnorm(n)
  data.frame(g = g, f = f, x = x, y = y)
}
cases <- list(
  fyear = list(1, "year", y ~ f + x + (1 + x | g)),
  fyear_int = list(2, "year", y ~ f * x + (1 + x | g)),
  fsmall = list(3, "small", y ~ f + x + (1 | g)),
  fyear_thin = list(4, "year", y ~ f + x + (1 + x | g)))
out <- list()
for (nm in names(cases)) {
  cs <- cases[[nm]]
  d <- mk(cs[[1]], cs[[2]])
  if (nm == "fyear_thin") options(frmtmb.unit_ls_cells = 60)
  r <- run(frm(cs[[3]], data = d))
  options(frmtmb.unit_ls_cells = NULL)
  fit <- r$fit
  dz <- d; dz$x <- (d$x - mean(d$x)) / sd(d$x)
  fz <- frm(cs[[3]], data = dz)
  nd <- data.frame(f = c("a", "b", "c", "a", "c"), g = NA,
                   x = range(d$x)[c(1, 1, 2, 2, 1)])
  ndz <- nd; ndz$x <- (nd$x - mean(d$x)) / sd(d$x)
  pr <- predict(fit, newdata = nd, re_formula = NA, summary = TRUE)
  fe <- fixef(fit)[, c("Estimate", "Est.Error")]
  # twin SEs for the coefficients that do not involve x are comparable
  fez <- fixef(fz)[, "Est.Error"]
  hy <- tryCatch(as.numeric(hypothesis(fit, "fb - fc = 0")$hypothesis[, 2:3]),
                 error = function(e) NA)
  ce <- tryCatch({
    c1 <- conditional_effects(fit, effects = "x")
    as.numeric(as.matrix(c1[[1]][, c("estimate__", "se__")]))
  }, error = function(e) NA)
  out[[nm]] <- list(ll = as.numeric(logLik(fit)), llz = as.numeric(logLik(fz)),
                    auto = isTRUE(fit$autoscaled), fe = fe, fez = fez,
                    pr = as.matrix(pr[, 1:2]), hy = hy, ce = ce, w = r$w,
                    V = vcov(fit))
  cat(nm, "done\n")
}
saveRDS(out, file.path(od, paste0("slopecenter-review-fixcen-", arm, ".rds")))
