# Re-review (route b) of lane slopecenter: item 5025 out of sample, own designs and
# seeds, own reference maxima (lme4 ML on the centered, standardized
# columns, and frmtmb on them; the reference is the larger).
# Usage: Rscript slopecenter-review-oos.R <before|after> <out.tsv> [seeds]
args <- commandArgs(TRUE)
arm <- args[1]
out <- args[2]
seeds <- if (length(args) > 2) eval(parse(text = args[3])) else 501:508
lib <- c(if (arm == "after") "C:/Users/adf44/source/r/wt-slopecenter-lib",
         "C:/Users/adf44/source/r/rellib-r23",
         "C:/Users/adf44/AppData/Local/R/win-library/4.6")
.libPaths(lib)
suppressPackageStartupMessages({library(frmtmb); library(lme4)})
cat("lib:", find.package("frmtmb"), "\n")

mk <- function(design, seed) {
  set.seed(seed)
  ng <- 24
  per <- 12
  n <- ng * per
  g <- factor(rep(seq_len(ng), each = per))
  z <- rnorm(n); z2 <- rnorm(n); z3 <- rnorm(n)
  b0 <- rnorm(ng, 0, .6); b1 <- rnorm(ng, 0, .4); b2 <- rnorm(ng, 0, .4)
  b3 <- rnorm(ng, 0, .3)
  d <- data.frame(g = g)
  if (design == "two_slopes") {
    d$x1 <- 1985 + 4 * z; d$x2 <- 120 + 2.5 * z2
    d$y <- 1 + b0[g] + (0.2 + b1[g]) * z + b2[g] * z2 + rnorm(n, 0, .8)
  } else if (design == "us3") {
    d$x1 <- 1985 + 4 * z; d$x2 <- 120 + 2.5 * z2; d$x3 <- 30 + 1.2 * z3
    d$y <- 1 + b0[g] + (0.2 + b1[g]) * z + b2[g] * z2 + b3[g] * z3 +
      rnorm(n, 0, .8)
  } else if (design == "nested") {
    g1 <- factor(rep(1:8, each = n / 8))
    g2 <- factor(rep(1:3, length.out = n))
    k <- as.integer(interaction(g1, g2))
    c0 <- rnorm(24, 0, .5); c1 <- rnorm(24, 0, .4)
    d <- data.frame(g1 = g1, g2 = g2, x = 2010 + 2 * z)
    d$y <- 0.5 + b0[as.integer(g1)] + b1[as.integer(g1)] * z + c0[k] +
      c1[k] * z + 0.3 * z + rnorm(n)
  } else if (design %in% c("cs2", "grby")) {
    d$h <- factor(ifelse(as.integer(g) <= ng / 2, "a", "b"))
    d$x <- 1995 + 2.5 * z
    d$y <- 0.5 + b0[g] + (0.3 + b1[g] * ifelse(d$h == "a", 1, 2)) * z +
      rnorm(n)
  } else if (design == "fac") {
    trt <- rep(c(0, 1), length.out = n)
    bt <- rnorm(ng, 0, .5)
    d$trt <- trt; d$x <- trt * (2005 + 3 * z)
    d$y <- 0.5 + b0[g] + trt * (0.2 + bt[g]) + trt * (0.3 + b1[g]) * z +
      rnorm(n)
  } else if (design == "pois2") {
    d$x1 <- 1985 + 4 * z; d$x2 <- 120 + 2.5 * z2
    d$y <- rpois(n, exp(0.5 + b0[g] + (0.2 + b1[g]) * z + b2[g] * z2))
  }
  d
}
forms <- list(
  two_slopes = y ~ 1 + (1 + x1 + x2 | g),
  us3 = y ~ 1 + (1 + x1 + x2 + x3 | g),
  nested = y ~ 1 + (1 + x | g1 / g2),
  cs2 = y ~ 1 + cs(1 + x | g),
  grby = y ~ 1 + (1 + x | gr(g, by = h)),
  fac = y ~ trt + x + (1 + trt + x | g),
  pois2 = y ~ 1 + (1 + x1 + x2 | g))
lmer_form <- list(
  two_slopes = y ~ 1 + (1 + x1 + x2 | g),
  us3 = y ~ 1 + (1 + x1 + x2 + x3 | g),
  nested = y ~ 1 + (1 + x | g1 / g2),
  cs2 = y ~ 1 + (1 + x | g),
  grby = y ~ 1 + (0 + ha + ha:x | g) + (0 + hb + hb:x | g),
  fac = y ~ trt + x + (1 + trt + x | g),
  pois2 = y ~ 1 + (1 + x1 + x2 | g))
std <- function(d, design) {
  for (v in intersect(c("x", "x1", "x2", "x3"), names(d))) {
    on <- if (design == "fac") d$trt == 1 else rep(TRUE, nrow(d))
    d[[v]][on] <- (d[[v]][on] - mean(d[[v]][on])) / sd(d[[v]][on])
  }
  if (design == "grby") {
    d$ha <- as.numeric(d$h == "a"); d$hb <- as.numeric(d$h == "b")
  }
  d
}
run <- function(expr) {
  w <- character(0); m <- character(0)
  t0 <- proc.time()[["elapsed"]]
  f <- withCallingHandlers(tryCatch(expr, error = function(e) e),
    warning = function(c) { w <<- c(w, conditionMessage(c))
                            invokeRestart("muffleWarning") },
    message = function(c) { m <<- c(m, conditionMessage(c))
                            invokeRestart("muffleMessage") })
  t1 <- proc.time()[["elapsed"]] - t0
  ll <- if (inherits(f, "error")) NA_real_ else as.numeric(logLik(f))
  list(fit = f, ll = ll, w = w, m = m, t = t1)
}
clean <- function(s) gsub("[\t\n]", " ", substr(paste(s, collapse = " || "), 1, 300))
hdr <- c("design", "seed", "llD", "llF", "llT", "llZ", "llL", "auto", "rb", "noise", "gain", "cst",
         "nwD", "nwF", "tD", "tF", "wD", "wF")
if (!file.exists(out)) cat(paste(hdr, collapse = "\t"), "\n", file = out)
for (design in names(forms)) for (seed in seeds) {
  d <- mk(design, seed)
  fam <- if (design == "pois2") poisson() else gaussian()
  D <- run(frm(forms[[design]], data = d, family = fam))
  F <- run(frm(forms[[design]], data = d, family = fam,
               control = frmtmb_control(autoscale = FALSE)))
  T <- run(frm(forms[[design]], data = d, family = fam,
               control = frmtmb_control(autoscale = TRUE)))
  ds <- std(d, design)
  Z <- run(frm(forms[[design]], data = ds, family = fam))
  L <- run(if (design == "pois2") {
    glmer(lmer_form[[design]], data = ds, family = poisson,
          control = glmerControl(optimizer = "bobyqa",
                                 optCtrl = list(maxfun = 1e5)))
  } else {
    lmer(lmer_form[[design]], data = ds, REML = FALSE,
         control = lmerControl(optimizer = "bobyqa",
                               optCtrl = list(maxfun = 1e5)))
  })
  auto <- if (inherits(D$fit, "error")) NA else isTRUE(D$fit$autoscaled)
  pp <- if (!inherits(D$fit, "error")) D$fit$opt$prefit_point
  rbv <- c(!is.null(pp), if (is.null(pp)) c(NA, NA, NA) else
    c(pp$noise, pp$gain, D$fit$opt$objective - as.numeric(pp$obj$fn(pp$pc))))
  row <- c(design, seed, sprintf("%.10f", c(D$ll, F$ll, T$ll, Z$ll, L$ll)),
           auto, rbv[1], sprintf("%.3e", rbv[-1]), length(D$w), length(F$w), sprintf("%.2f", c(D$t, F$t)),
           clean(D$w), clean(F$w))
  cat(paste(row, collapse = "\t"), "\n", file = out, append = TRUE)
  cat(design, seed, "done\n")
}
