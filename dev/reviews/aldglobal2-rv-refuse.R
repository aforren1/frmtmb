# Reviewer of lane aldglobal2: the new asym_laplace() refusals under the
# Laplace approximation (exact gp(), rr(), a me() value in a fixed slope
# beside a group-level term): the message, and the cases beside them.
#   Rscript dev/reviews/aldglobal2-rv-refuse.R <base|lane>
lib_arg <- commandArgs(TRUE)[1]
setwd("C:/Users/adf44/source/r/frmtmb-wt-aldglobal2")
source("dev/aldglobal2-common.R")
set.seed(20261209)
n <- 80
d <- data.frame(x = rnorm(n), z = runif(n), x2 = rnorm(n),
                g = factor(rep(1:20, each = 4)), k = factor(rep(c("a", "b"), 40)))
d$y <- 1 + 0.5 * d$x + sin(3 * d$z) + rnorm(20, 0, 0.5)[d$g] + rnorm(n)
d$xo <- d$x + rnorm(n, 0, 0.3)
d$sx <- 0.3
mods <- list(
  gp = bf(y ~ x + gp(z)),
  gp_by = bf(y ~ x + gp(z, by = k)),
  gp_approx = bf(y ~ x + gp(z, k = 10)),
  rr1 = bf(y ~ x + rr(0 + x + x2 | g, d = 1)),
  me_slope = bf(y ~ me(xo, sx) + (1 | g)),
  me_sigma_fixed = bf(y ~ me(xo, sx) + (1 | g), sigma ~ x),
  me_quantile = bf(y ~ me(xo, sx) + (1 | g), quantile ~ me(xo, sx)),
  me_only = bf(y ~ me(xo, sx)),
  gp_quantile_fixed = bf(y ~ x + gp(z), quantile = 0.3),
  gp_loglink = bf(y + 10 ~ x + gp(z))
)
for (nm in names(mods)) {
  fam <- if (nm == "gp_loglink") asym_laplace(link = "log") else asym_laplace()
  t0 <- proc.time()
  r <- cap(frm(mods[[nm]], family = fam, data = d))
  tt <- (proc.time() - t0)[["elapsed"]]
  f <- r$v
  if (inherits(f, "error")) {
    cat(sprintf("REFUSE %s | %.1f s | ERROR class %s\n  %s\n", nm, tt,
                paste(class(f), collapse = "/"), gsub("\\s+", " ", conditionMessage(f))))
  } else {
    cat(sprintf("REFUSE %s | %.1f s | fit ll %.6f code %d | warn %s\n", nm, tt,
                as.numeric(logLik(f)), f$opt$convergence,
                paste(unique(sub("^frmtmb_", "", r$wc)), collapse = ",")))
  }
}
cat("DONE\n")
