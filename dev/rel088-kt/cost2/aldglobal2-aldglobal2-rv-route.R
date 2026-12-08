# Reviewer of lane aldglobal2: does elf_quad_route() agree with what
# fit_assembled() accepts under quadrature = TRUE? For each model: the
# default fit (route taken or not, error or not) and the explicit
# quadrature = TRUE fit (accepted or refused).
#   Rscript dev/reviews/aldglobal2-rv-route.R <base|lane> [models]
a <- commandArgs(TRUE)
lib_arg <- a[1]
setwd("C:/Users/adf44/source/r/frmtmb-wt-rel088")
source("dev/rel088-kt/cost2/aldglobal2-aldglobal2-common.R")

set.seed(20261207)
n <- 120
d <- data.frame(x = rnorm(n), z = rnorm(n),
                g = factor(rep(1:24, each = 5)),
                h = factor(rep(1:6, length.out = n)),
                g2 = factor(sample(1:24, n, TRUE)),
                k = factor(rep(c("a", "b"), length.out = n)),
                o = sample(1:4, n, TRUE),
                w = runif(n, 0.5, 1.5),
                cc = sample(c(0, 0, 0, 1), n, TRUE),
                tt = rep(1:5, 24))
d$o <- factor(d$o, ordered = TRUE)
d$y <- 1 + 0.5 * d$x + rnorm(24, 0, 0.7)[d$g] + rnorm(n)
d$y2 <- 0.5 * d$x + rnorm(24, 0, 0.7)[d$g] + rnorm(n)
d$gh <- interaction(d$g, d$k)

el <- quantile_elf(smoothing = 0.5)
mods <- list(
  intercept = bf(y ~ x + (1 | g)),
  crossed = bf(y ~ x + (1 | g) + (1 | h)),
  nested = bf(y ~ x + (1 | g / k)),
  nested_colon = bf(y ~ x + (1 | g) + (1 | g:k)),
  uncorr_slope = bf(y ~ x + (x || g)),
  corr_slope = bf(y ~ x + (1 + x | g)),
  mm = bf(y ~ x + (1 | mm(g, g2))),
  gr_by = bf(y ~ x + (1 | gr(g, by = k))),
  sigma_re = bf(y ~ x + (1 | g), sigma ~ (1 | g)),
  sigma_z = bf(y ~ x + (1 | g), sigma ~ z),
  weights = bf(y | weights(w) ~ x + (1 | g)),
  cens = bf(y | cens(cc) ~ x + (1 | g)),
  smooth = bf(y ~ s(z, k = 5) + (1 | g)),
  mo_fixed = bf(y ~ mo(o) + (1 | g)),
  mo_re = bf(y ~ x + (mo(o) | g)),
  student_re = bf(y ~ x + (1 | gr(g, dist = "student"))),
  offset = bf(y ~ x + offset(z) + (1 | g)),
  nl = bf(y ~ a + b * x, a ~ 1 + (1 | g), b ~ 1, nl = TRUE),
  ar = bf(y ~ x + (1 | g) + ar(time = tt, gr = g)),
  slope_only = bf(y ~ x + (0 + x | g)),
  three_nested = bf(y ~ x + (1 | h / g / k))
)
pick <- if (length(a) >= 2) strsplit(a[2], ",")[[1]] else names(mods)
one <- function(expr) {
  t0 <- proc.time()
  r <- cap(expr)
  tt <- (proc.time() - t0)[["elapsed"]]
  f <- r$v
  if (inherits(f, "error")) {
    return(sprintf("ERROR (%s)", substr(gsub("\\s+", " ", conditionMessage(f)), 1, 160)))
  }
  sprintf("quad %s | ll %.8f | code %d | %.1f s | warn %s",
          isTRUE(f$quadrature), as.numeric(logLik(f)), f$opt$convergence, tt,
          paste(unique(sub("^frmtmb_", "", r$wc)), collapse = ","))
}
for (nm in pick) {
  fo <- mods[[nm]]
  cat(sprintf("ROUTE %s | default: %s\n", nm, one(frm(fo, family = el, data = d))))
  cat(sprintf("ROUTE %s | quad=TRUE: %s\n", nm,
              one(frm(fo, family = el, data = d, quadrature = TRUE))))
  if (nm %in% c("mm", "gr_by", "sigma_re", "nested_colon", "uncorr_slope")) {
    # gaussian, where the Laplace approximation is exact: quadrature must agree
    cat(sprintf("ROUTE %s | gaussian laplace: %s\n", nm,
                one(frm(fo, family = gaussian(), data = d))))
    cat(sprintf("ROUTE %s | gaussian quad: %s\n", nm,
                one(frm(fo, family = gaussian(), data = d, quadrature = TRUE))))
  }
}
cat("DONE\n")
