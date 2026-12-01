# Lane nlpole: the roundings of the wall design (dev/nlpole-ulp.R, WALL,
# seed 3) where the wall end was kept: each call of nl_wall_rises() with
# its end's distance to the walls and the probe values minus the end's.
#   Rscript dev/nlpole-wallk.R [ks]
args <- commandArgs(trailingOnly = TRUE)
ks <- if (length(args)) eval(parse(text = args[1])) else c(5, 6, 21, 0)
source("dev/nlpole-common.R")
d <- band_data(3)
x1 <- min(d$x[d$x > 2])
set.seed(503)
p <- plogis(2 / (d$x - x1))
p[d$x == x1] <- 1
d$y <- rbinom(nrow(d), 1, p)
suppressMessages(trace("nl_wall_rises", tracer = quote({
  .f0 <- as.numeric(obj$fn(par))
  for (.w in walls[is.finite(walls)]) {
    .v <- vapply(nl_wall_steps, function(t) {
      q <- par
      q[j] <- par[j] + t * (.w - par[j])
      as.numeric(obj$fn(q))
    }, 0)
    cat(sprintf("   PROBE c %.15g dist %.3g f0 %.17g | v - f0 %s\n", par[j],
                abs(.w - par[j]), .f0,
                paste(format(.v - .f0, digits = 3), collapse = " ")))
  }
}), exit = quote(cat("   RISES", returnValue(), "\n")), print = FALSE,
where = ns))
for (k in ks) {
  dk <- d
  dk$x <- dk$x * (1 + 2e-15 * k)
  cat("K", k, "\n")
  r <- tt(frm(band_form, data = dk, family = bernoulli()))
  cat(sprintf("FIT k %d ll %.6f warn %s msg %s\n", k, llv(r), wsum(r),
              msum(r)))
}
