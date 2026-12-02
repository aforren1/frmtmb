# Lane drawlaw, backlogs 6486, 5457, 5471, 6679: cost of predict()'s
# draw law, base (rellib-r23) against the lane library, each in its own
# process. Single runs on a shared machine; a block under 1 s is the
# least of 3.
#   R1 slpw:12 (a real fire on a mixed direction set: reweighted), and
#   R2 the poisson GLMM of dev/predraw2-cost.R (F2: 62 outer parameters,
#      2000 levels) with its cached verdict forced to fire, not warn-only:
#      the first and the second predict() of 1000 draws, and the number
#      of objective evaluations each makes.
#   D1, D2 gaussian y ~ 0 + f with 1000 and 2000 levels (p 1001, 2001):
#      draw_check_dirs() alone, its time, the largest memory R used in
#      it (gc() "max used", Vcells), and its stat and evaluation count.
# Usage: Rscript dev/drawlaw-cost.R <lib or "base"> [R1 R2 D1 D2]
args <- commandArgs(TRUE)
lib <- args[1]
.libPaths(c(if (lib != "base") lib, "C:/Users/adf44/source/r/rellib-r24",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("lib:", dirname(find.package("frmtmb")), "\n")
which_ <- if (length(args) > 1) args[-1] else c("R1", "R2", "D1", "D2")
q <- function(expr) suppressMessages(suppressWarnings(expr))
el <- function(expr) {
  t0 <- proc.time()[["elapsed"]]
  force(expr)
  proc.time()[["elapsed"]] - t0
}
counting <- function(fit) {
  n <- new.env()
  n$k <- 0L
  fn <- fit$obj$fn
  fit$obj$fn <- function(...) {
    n$k <- n$k + 1L
    fn(...)
  }
  list(fit = fit, n = n)
}
two_calls <- function(label, fit, force = FALSE) {
  if (force) {
    set.seed(1)
    q(predict(fit, ndraws = 20L))
    chk <- fit$cache[["draw_check"]]
    chk$fire <- TRUE
    chk$warn_only <- FALSE
    assign("draw_check", chk, envir = fit$cache)
  }
  cf <- counting(fit)
  set.seed(1)
  t1 <- el(q(predict(cf$fit, ndraws = 1000L, summary = FALSE)))
  n1 <- cf$n$k
  set.seed(2)
  t2 <- el(q(predict(cf$fit, ndraws = 1000L, summary = FALSE)))
  n2 <- cf$n$k - n1
  chk <- fit$cache[["draw_check"]]
  cat(sprintf("%-40s first predict %7.2f s (%5d evals) second %7.2f s (%5d evals) | fire %s warn_only %s\n",
              label, t1, n1, t2, n2, chk$fire, chk$warn_only))
}
if ("R1" %in% which_) {
  source("dev/rel086-kt/drawlaw-drawlaw-cases.R")
  two_calls("R1 slpw:12 (fires, reweighted)", dl_case("slpw:12")$fit)
}
if ("R2" %in% which_) {
  set.seed(2)
  n <- 20000
  d2 <- data.frame(f = factor(sample(sprintf("L%02d", 1:60), n, TRUE)),
                   g = factor(sample(1:2000, n, TRUE)), x = stats::rnorm(n))
  u <- stats::rnorm(2000, 0, 0.5)
  d2$y <- stats::rpois(n, exp(0.2 + as.integer(d2$f) / 100 + 0.3 * d2$x +
                                u[d2$g]))
  f2 <- q(frm(bf(y ~ f + x + (1 | g)), family = poisson(), data = d2))
  two_calls("R2 poisson f(60) + x + (1 | g:2000) forced", f2, force = TRUE)
}
dirs_one <- function(label, K) {
  set.seed(K)
  d <- data.frame(f = factor(sprintf("L%04d", rep(seq_len(K), each = 3))))
  d$y <- stats::rnorm(nrow(d), stats::rnorm(K)[d$f], 1)
  fit <- q(frm(bf(y ~ 0 + f), data = d))
  ds <- ns$fit_draw_space(fit)
  v0 <- ns$fit_outer_vector(fit, ds$map)
  dw <- list(L = chol(ds$V), law = NULL, v0 = v0, held = integer(0),
             off = length(v0) - length(fit$opt$par),
             labels = rownames(ds$V), comps = ds$map$comp)
  invisible(gc(reset = TRUE))
  m0 <- gc()["Vcells", "max used"]
  t <- el(r <- ns$draw_check_dirs(fit, dw))
  m1 <- gc()["Vcells", "max used"]
  cat(sprintf("%-40s p %5d dirs %6.2f s | max used %7.1f MB above the start %7.1f MB | stat %.10g n %d\n",
              label, length(v0), t, m1 * 8 / 2^20, (m1 - m0) * 8 / 2^20,
              r$stat, r$n))
}
if ("D1" %in% which_) dirs_one("D1 gaussian y ~ 0 + f(1000)", 1000L)
if ("D2" %in% which_) dirs_one("D2 gaussian y ~ 0 + f(2000)", 2000L)
cat("DONE\n")
