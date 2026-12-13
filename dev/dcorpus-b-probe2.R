# Helper b of lane dcorpus: the noint design's profiled ML deviance over
# the slope's relative sd (lme4's devfun on the column divided by its sd,
# an exact reparametrization), to see whether a second maximum exists.
#   Rscript dev/dcorpus-b-probe2.R <seeds>
.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
seeds <- eval(parse(text = commandArgs(TRUE)[1]))
for (seed in seeds) {
  set.seed(seed)
  g <- factor(rep(1:20, each = 15))
  z <- rnorm(300); z2 <- rnorm(300)
  b0 <- rnorm(20, 0, 0.5); b1 <- rnorm(20, 0, 0.5); b2 <- rnorm(20, 0, 0.5)
  e <- rnorm(300)
  x <- 5 + 0.1 * z; x[c(7, 150, 290)] <- 50
  d <- data.frame(g = g, x = x / sd(x), y = 0.5 + (0.3 + b1[g]) * z + e)
  dv <- lme4::lmer(y ~ x + (0 + x | g), data = d, REML = FALSE,
                   devFunOnly = TRUE)
  th <- c(0, 10^seq(-4, 3, by = 0.25))
  v <- vapply(th, function(t) -dv(t) / 2, 0)
  cat("seed", seed, "\n")
  print(round(cbind(theta = th, ll = v), 4))
}
