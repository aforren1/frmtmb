# Lane slopecenter, fix round 4 (G2): which fits without a centered tape
# warn frmtmb_joint_lossy, what their joint precision holds, and how far
# fitted() SEs are from the twin's. REML, profile, a bound, quadrature.
# Usage: Rscript dev/slopecenter-g2scope.R
setwd("C:/Users/adf44/source/r/frmtmb-wt-slopecenter")
.libPaths(c("C:/Users/adf44/source/r/wt-slopecenter-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
mkd <- function(seed, s, ng = 20) {
  set.seed(seed)
  g <- factor(rep(seq_len(ng), each = 15))
  n <- length(g)
  z <- rnorm(n)
  eta <- 0.5 + rnorm(ng, 0, 0.5)[g] + rnorm(ng, 0, 0.5)[g] * z + 0.3 * z
  data.frame(g = g, x = 40 + s * z, y = eta + rnorm(n), z = z,
             cnt = rpois(n, exp(eta / 2)))
}
cond <- function(expr) {
  w <- character(0)
  v <- withCallingHandlers(expr, warning = function(x) {
    w <<- c(w, class(x)[1]); invokeRestart("muffleWarning")
  })
  list(v = v, w = w)
}
rel <- function(a, b) max(abs(a - b) / abs(b))
arms <- list(
  reml = list(f = y ~ x + (1 + x | g), REML = TRUE),
  profile = list(f = y ~ x + (1 + x | g),
                 control = frmtmb_control(profile = TRUE)),
  bound = list(f = y ~ x + (1 + x | g),
               prior = prior(uniform(-100, 100), class = "b", coef = "x",
                             lb = -100, ub = 100)),
  quad = list(f = cnt ~ x + (1 + x | g), family = poisson(),
              quadrature = TRUE))
for (an in c("bound", "quad")) for (s in c(1, 0.1)) for (seed in 11) {
  d <- mkd(seed, s)
  m <- mean(d$x); sx <- sd(d$x)
  dz <- d; dz$x <- (d$x - m) / sx
  a <- arms[[an]]
  args <- c(list(formula = a$f), a[setdiff(names(a), "f")])
  f <- cond(do.call(frm, c(args, list(data = d))))
  fz <- cond(do.call(frm, c(args, list(data = dz))))
  sdr <- ns$sdr_of(f$v)
  rn <- rownames(sdr$jointPrecision)
  fv <- cond(fitted(f$v))
  fvz <- suppressWarnings(fitted(fz$v))
  ct <- ns$centered_tape(f$v)
  cat(sprintf(paste0("%-8s s %-4g seed %d | fit warns %s | joint rows: %s |",
                     " centered tape %s | fitted SE rel %.1e | fitted warns %s\n"),
              an, s, seed, paste(unique(f$w), collapse = ","),
              paste(names(table(rn)), table(rn), collapse = " "),
              !is.null(ct), rel(fv$v[, "Est.Error"], fvz[, "Est.Error"]),
              paste(unique(fv$w), collapse = ",")))
}
