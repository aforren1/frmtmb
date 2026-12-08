# Reviewer of lane nlpole2: fits that must not move. Default fits of
# linear models, nonlinear bodies without poles, and bodies with a
# denominator the lane now reads whose fit was right on 0.87.1. One ROW
# per fit: value and estimates to full precision, code, condition classes.
source("C:/Users/adf44/source/r/frmtmb-wt-nlpole2/dev/reviews/nlpole2-rv-common.R")
row <- function(lab, expr) {
  t0 <- proc.time()[["elapsed"]]
  q <- tt(expr)
  el <- proc.time()[["elapsed"]] - t0
  est <- if (iserr(q)) paste("ERR", q$msg) else
    paste(sprintf("%.17g", unlist(q$estimates[c("beta", "theta", "betad")])), collapse = ",")
  cat(sprintf("ROW %s | ll %.17g | code %s | warn %s | msg %s | est %s\n",
              lab, llv(q), if (iserr(q)) "ERR" else q$opt$convergence,
              wsum(q), msum(q), est))
  cat(sprintf("TIME %s %.2f\n", lab, el))
  flush.console()
}
for (s in 1:5) {
  set.seed(s)
  n <- 200
  d <- data.frame(x = runif(n, 0.1, 5), g = factor(sample(1:10, n, TRUE)))
  d$z <- rnorm(n)
  # linear
  d$yl <- 1 + 0.5 * d$x + rnorm(10)[d$g] * 0.5 + rnorm(n)
  row(sprintf("lin gauss s%d", s), frm(yl ~ x + z, data = d))
  row(sprintf("lin gauss re s%d", s), frm(yl ~ x + (1 | g), data = d))
  d$yp <- rpois(n, exp(0.2 + 0.3 * d$x))
  row(sprintf("lin pois s%d", s), frm(yp ~ x, family = poisson(), data = d))
  # nonlinear, no denominator
  d$yd <- 5 * exp(-0.7 * d$x) + rnorm(n, 0, 0.3)
  row(sprintf("nl decay s%d", s), frm(bf(yd ~ A * exp(-k * x), A + k ~ 1, nl = TRUE), data = d))
  d$yg <- 10 / (1 + exp((2.5 - d$x) / 0.6)) + rnorm(n, 0, 0.5)
  row(sprintf("nl logis s%d", s),
      frm(bf(yg ~ Asym / (1 + exp((xmid - x) / scal)), Asym + xmid + scal ~ 1, nl = TRUE), data = d))
  d$yw <- 2 * d$x^0.7 + rnorm(n, 0, 0.2)
  row(sprintf("nl power s%d", s), frm(bf(yw ~ a * x^b, a + b ~ 1, nl = TRUE), data = d))
  # Michaelis-Menten, K positive: walls at K = -x, fit beyond the band
  d$ym <- 10 * d$x / (1.5 + d$x) + rnorm(n, 0, 0.5)
  row(sprintf("nl mm gauss s%d", s), frm(bf(ym ~ Vm * x / (K + x), Vm + K ~ 1, nl = TRUE), data = d))
  d$ymp <- rpois(n, 8 * d$x / (1.5 + d$x))
  row(sprintf("nl mm pois s%d", s),
      frm(bf(ymp ~ log(Vm * x / (K + x)), Vm + K ~ 1, nl = TRUE), family = poisson(), data = d))
  d$ymr <- 10 * d$x / (1.5 + d$x) + rnorm(10, 0, 1)[d$g] + rnorm(n, 0, 0.5)
  row(sprintf("nl mm re s%d", s),
      frm(bf(ymr ~ Vm * x / (K + x), Vm ~ 1 + (1 | g), K ~ 1, nl = TRUE), data = d))
  # Hill with h
  d$yh <- 10 * d$x^2 / (3^2 + d$x^2) + rnorm(n, 0, 0.5)
  row(sprintf("nl hill s%d", s),
      frm(bf(yh ~ Emax * x^h / (EC50^h + x^h), Emax + EC50 + h ~ 1, nl = TRUE), data = d))
  # denominators the lane now reads, pole outside the data (right on 0.87.1?)
  d$ye <- 1 / (6 - d$x) + rnorm(n, 0, 0.05)
  row(sprintf("mono exp out s%d", s), frm(bf(ye ~ a / (exp(b) - x), a + b ~ 1, nl = TRUE), data = d))
  row(sprintf("mono sinh out s%d", s), frm(bf(ye ~ a / (sinh(b) - x), a + b ~ 1, nl = TRUE), data = d))
  d$yc <- 1 / (exp(0.5) + d$x) + rnorm(n, 0, 0.05)
  row(sprintf("mono exp plus s%d", s), frm(bf(yc ~ a / (exp(b) + x), a + b ~ 1, nl = TRUE), data = d))
  d$yk <- 2 / (1 + exp(1) * d$x) + rnorm(n, 0, 0.05)
  row(sprintf("mono expx s%d", s), frm(bf(yk ~ a / (1 + exp(b) * x), a + b ~ 1, nl = TRUE), data = d))
  d$yq <- 3 / (2^3 + d$x^3) * 10 + rnorm(n, 0, 0.05)
  row(sprintf("mono cube pos s%d", s), frm(bf(yq ~ a / (b^3 + x^3), a + b ~ 1, nl = TRUE), data = d))
  # gaussian with a scale model, nl
  d$ys <- 5 * exp(-0.7 * d$x) + rnorm(n, 0, exp(-1.5 + 0.2 * d$z))
  row(sprintf("nl decay sigma s%d", s),
      frm(bf(ys ~ A * exp(-k * x), A + k ~ 1, sigma ~ z, nl = TRUE), data = d))
}
cat("DONE\n")
