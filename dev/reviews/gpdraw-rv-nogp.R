# Review of lane gpdraw: predict() on fits the change must not touch, both
# arms, fixed seeds. Saves the draws and .Random.seed after each call to
# an RDS per arm; gpdraw-rv-nogp-cmp.R compares them.
# Fits: ordinary mixed models (gaussian, slope, poisson, binomial, REML,
# profile, smooth + group, cumulative), an approximate gp (k =), gp(by =)
# (two exact blocks) and two exact fields (Newton plan does not apply).
# Args: arm
args <- commandArgs(TRUE)
arm <- args[1]
libs <- c("C:/Users/adf44/source/r/rellib-r27",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (arm == "lane") libs <- c("C:/Users/adf44/source/r/wt-gpdraw-lib", libs)
.libPaths(libs)
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")),
    as.character(packageVersion("frmtmb")), "\n")
quiet <- function(expr) suppressWarnings(suppressMessages(expr))
set.seed(77)
n <- 80
d <- data.frame(x = stats::runif(n, 0, 6), z = stats::rnorm(n),
                g = factor(sample(1:8, n, TRUE)),
                h = factor(sample(c("a", "b"), n, TRUE)))
u0 <- stats::rnorm(8, 0, 0.6)
u1 <- stats::rnorm(8, 0, 0.3)
eta <- 0.5 + sin(d$x) + 0.4 * d$z + u0[d$g] + u1[d$g] * d$z
d$y <- eta + stats::rnorm(n, 0, 0.4)
d$cnt <- stats::rpois(n, exp(0.3 + 0.5 * eta))
d$bin <- stats::rbinom(n, 1, stats::plogis(eta - 0.5))
d$ord <- cut(eta + stats::rlogis(n), c(-Inf, 0, 1, 2, Inf),
             ordered_result = TRUE)
nd <- d[1:6, ]
nd$g <- factor(c(1, 2, 3, 9, 9, 4), levels = 1:9)
models <- list(
  gauss = list(f = bf(y ~ z + (1 | g)), fam = gaussian()),
  slope = list(f = bf(y ~ z + (1 + z | g)), fam = gaussian()),
  pois = list(f = bf(cnt ~ z + (1 | g)), fam = poisson()),
  binom = list(f = bf(bin ~ z + (1 | g)), fam = bernoulli()),
  reml = list(f = bf(y ~ z + (1 | g)), fam = gaussian(), REML = TRUE),
  prof = list(f = bf(y ~ z + (1 | g)), fam = gaussian(),
              control = frmtmb_control(profile = TRUE)),
  smooth = list(f = bf(y ~ s(x) + (1 | g)), fam = gaussian()),
  cumul = list(f = bf(ord ~ z + (1 | g)), fam = cumulative()),
  hsgp = list(f = bf(y ~ gp(x, k = 10) + (1 | g)), fam = gaussian()),
  gpby = list(f = bf(y ~ h + gp(x, by = h)), fam = gaussian()),
  gp2 = list(f = bf(y ~ gp(x) + gp(z)), fam = gaussian()),
  gpby_reml = list(f = bf(y ~ h + gp(x, by = h)), fam = gaussian(),
                   REML = TRUE)
)
out <- list()
for (nm in names(models)) {
  m <- models[[nm]]
  a <- list(m$f, data = d, family = m$fam)
  if (!is.null(m$REML)) a$REML <- m$REML
  if (!is.null(m$control)) a$control <- m$control
  fit <- tryCatch(quiet(do.call(frm, a)), error = function(e) e)
  if (inherits(fit, "error")) {
    cat("FIT", nm, "ERROR", conditionMessage(fit), "\n")
    next
  }
  res <- list()
  for (call in c("insample", "newdata", "reNA", "newlv")) {
    set.seed(123)
    p <- tryCatch(quiet(switch(call,
      insample = predict(fit, summary = FALSE, ndraws = 200),
      newdata = predict(fit, newdata = nd[nd$g != 9, ], summary = FALSE,
                        ndraws = 200),
      reNA = predict(fit, newdata = nd, re_formula = NA, summary = FALSE,
                     ndraws = 200),
      newlv = predict(fit, newdata = nd, allow_new_levels = TRUE,
                      sample_new_levels = "gaussian", summary = FALSE,
                      ndraws = 200))), error = function(e) e)
    res[[call]] <- list(p = if (inherits(p, "error")) conditionMessage(p)
                        else unclass(p), seed = .Random.seed)
  }
  out[[nm]] <- res
  cat("DONE", nm, "\n")
}
saveRDS(out, sprintf(
  "C:/Users/adf44/source/r/frmtmb-wt-gpdraw/dev/reviews/gpdraw-rv-out/nogp-%s.rds",
  arm))
cat("ALLDONE\n")
