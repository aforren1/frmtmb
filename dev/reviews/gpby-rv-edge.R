# Review of lane gpby: edge cases of gp_marginal_joint() on one arm. Per
# case: logLik, code, warnings, theta, wall, or the error.
#   Rscript dev/reviews/gpby-rv-edge.R <arm before|after>
arm <- commandArgs(TRUE)[1]
libs <- switch(arm,
  after = c("C:/Users/adf44/source/r/wt-gpby-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25"),
  before = c("C:/Users/adf44/source/r/uplib-r87",
             "C:/Users/adf44/source/r/rellib-r25"))
.libPaths(c(libs, "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("ARM", arm, "| frmtmb", format(packageVersion("frmtmb")), "at",
    find.package("frmtmb"), "| brms", format(packageVersion("brms")), "\n")
fitq <- function(...) {
  w <- character(0)
  f <- withCallingHandlers(tryCatch(frm(...), error = function(e) e),
    warning = function(c) {
      w <<- c(w, class(c)[1]); invokeRestart("muffleWarning")
    },
    message = function(c) invokeRestart("muffleMessage"))
  list(fit = f, warn = unique(w))
}
say <- function(tag, r, el) {
  if (inherits(r$fit, "error")) {
    cat(sprintf("EDGE %s ERROR %s\n", tag,
                gsub("\n", " ", substr(conditionMessage(r$fit), 1, 150))))
  } else {
    cat(sprintf("EDGE %s | ll %.6f conv %d w [%s] | wall %.2f | theta %s\n",
                tag, as.numeric(logLik(r$fit)), r$fit$opt$convergence,
                paste(r$warn, collapse = ","), el,
                paste(sprintf("%.4f", r$fit$estimates$theta), collapse = " ")))
  }
  flush.console()
}
run <- function(tag, ...) {
  t0 <- proc.time()[[3]]
  r <- fitq(...)
  say(tag, r, proc.time()[[3]] - t0)
}
for (seed in 1:3) {
  set.seed(5300 + seed)
  n <- 60
  x <- sort(round(runif(n, 0, 10), 3))
  f <- function(x) sin(2 * x) + 0.2 * x
  # a level whose rows all sit at one x
  g <- factor(sample(c("a", "b"), n, TRUE), levels = c("a", "b", "c"))
  dc <- data.frame(x = c(x, 5, 5, 5), g = factor(c(as.character(g), "c", "c", "c")))
  dc$y <- f(dc$x) + 0.05 * rnorm(nrow(dc))
  run(sprintf("constlevel s%d", seed), bf(y ~ g + gp(x, by = g)), data = dc)
  run(sprintf("constlevel-noscale s%d", seed),
      bf(y ~ g + gp(x, by = g, scale = FALSE)), data = dc)
  # a level with two rows
  d2 <- data.frame(x = c(x, 2.5, 7.5), g = factor(c(as.character(g), "c", "c")))
  d2$y <- f(d2$x) + 0.05 * rnorm(nrow(d2))
  run(sprintf("tinylevel s%d", seed), bf(y ~ g + gp(x, by = g)), data = d2)
  # AR beside gp(by =), rows in time order
  d3 <- data.frame(x = x, t = seq_len(n), g = droplevels(g))
  e <- as.numeric(stats::arima.sim(list(ar = 0.5), n, sd = 0.1))
  d3$y <- f(x) * c(1, -1)[d3$g] + e
  run(sprintf("ar s%d", seed), bf(y ~ g + gp(x, by = g) + ar(time = t)),
      data = d3)
  # student and a numeric by beside a factor by
  d4 <- data.frame(x = x, g = droplevels(g), w = runif(n, 0.5, 1.5))
  d4$y <- f(x) * d4$w + 0.1 * rt(n, 4)
  run(sprintf("student s%d", seed), bf(y ~ g + gp(x, by = g)), data = d4,
      family = student())
  run(sprintf("numby+fac s%d", seed), bf(y ~ gp(x, by = w) + gp(x, by = g)),
      data = d4)
  # cov = "matern32" levels
  run(sprintf("matern s%d", seed),
      bf(y ~ g + gp(x, by = g, cov = "matern32")), data = d3)
}
cat("EDGE DONE\n")
