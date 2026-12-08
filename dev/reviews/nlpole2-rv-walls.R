# Reviewer of lane nlpole2: nl_pole_walls() on bodies beyond the three
# named, at a template the script sets. Prints, per case, the wall sets
# read and the largest error of each row's wall against the true root.
source("C:/Users/adf44/source/r/frmtmb-wt-nlpole2/dev/reviews/nlpole2-rv-common.R")
set.seed(1)
fitof <- function(f, d) {
  suppressWarnings(suppressMessages(tryCatch(
    frm(bf(f, a + b ~ 1, nl = TRUE), data = d,
        control = frmtmb_control(nl_starts = FALSE)),
    error = function(e) NULL)))
}
walls_at <- function(fit, b0) {
  lp <- Filter(function(q) !is.null(q$nl_body), fit$frame$linpreds)[[1L]]
  tpl <- fit$estimates
  tpl$beta[2L] <- b0
  ns$nl_pole_walls(fit$frame, lp, tpl, "beta", 2L, ns$nl_denoms(lp$nl_body))
}
show <- function(tag, f, d, b0, root = NULL) {
  fit <- fitof(f, d)
  if (is.null(fit)) { cat(sprintf("CASE %-28s b0 %-10g FITFAIL\n", tag, b0)); return() }
  t0 <- proc.time()[["elapsed"]]
  wl <- tryCatch(walls_at(fit, b0), error = function(e) conditionMessage(e))
  el <- proc.time()[["elapsed"]] - t0
  if (is.character(wl)) { cat(sprintf("CASE %-28s b0 %-10g ERROR %s\n", tag, b0, wl)); return() }
  if (is.null(wl)) { cat(sprintf("CASE %-28s b0 %-10g walls NULL secs %.2f\n", tag, b0, el)); return() }
  for (w in wl) {
    wr <- w$wall_row
    err <- if (!is.null(root)) {
      tr <- root(d$x)
      ok <- is.finite(tr) & is.finite(wr)
      miss <- sum(is.finite(tr) & !is.finite(wr))
      extra <- sum(!is.finite(tr) & is.finite(wr))
      sprintf("maxrelerr %.2e miss %d extra %d",
              if (any(ok)) max(abs(wr[ok] - tr[ok]) / pmax(1, abs(tr[ok]))) else NA,
              miss, extra)
    } else ""
    cat(sprintf("CASE %-28s b0 %-10g set lo %.6g hi %.6g n %d pressed %s dist %.3g gap %.3g %s secs %.2f\n",
                tag, b0, w$lo, w$hi, sum(is.finite(wr)),
                ns$nl_pole_pressed(w), w$dist, w$gap, err, el))
  }
}
dpos <- data.frame(x = runif(200, 0.5, 4)); dpos$y <- rnorm(200)
dsym <- data.frame(x = runif(200, -2, 2)); dsym$y <- rnorm(200)
d01 <- data.frame(x = runif(200, -0.9, 0.9)); d01$y <- rnorm(200)
dwide <- data.frame(x = runif(200, -3, 3)); dwide$y <- rnorm(200)
# monotone g beyond the three named
show("b^5 - x", y ~ a / (b^5 - x), dsym, 0.3, function(x) sign(x) * abs(x)^(1/5))
show("sinh(b) - x", y ~ a / (sinh(b) - x), dsym, 0.3, asinh)
show("expm1(b) - x", y ~ a / (expm1(b) - x), dsym, 0.3,
     function(x) ifelse(x > -1, log1p(x), NA))
show("exp(2*b) - x", y ~ a / (exp(2 * b) - x), dpos, 0.3, function(x) log(x) / 2)
show("exp(b)^2 - x", y ~ a / (exp(b)^2 - x), dpos, 0.3, function(x) log(x) / 2)
show("exp(b^3) - x", y ~ a / (exp(b^3) - x), dpos, 0.3,
     function(x) sign(log(x)) * abs(log(x))^(1/3))
show("tanh(b) - x", y ~ a / (tanh(b) - x), d01, 0.1, atanh)
show("tanh(b) - x wide", y ~ a / (tanh(b) - x), dwide, 0.1,
     function(x) ifelse(abs(x) < 1, atanh(pmax(pmin(x, 0.999999), -0.999999)), NA))
show("atan(b) - x", y ~ a / (atan(b) - x), dwide, 0.1,
     function(x) ifelse(abs(x) < pi / 2, tan(x), NA))
show("1/b - x (b0 0.1)", y ~ a / (1 / b - x), dpos, 0.1, function(x) 1 / x)
show("1/b - x (b0 5)", y ~ a / (1 / b - x), dpos, 5, function(x) 1 / x)
show("log(b) - x", y ~ a / (log(b) - x), dsym, 1, exp)
show("sqrt(b) - x", y ~ a / (sqrt(b) - x), dpos, 1, function(x) x^2)
show("b*x - 1 (affine)", y ~ a / (b * x - 1), dpos, 0.1, function(x) 1 / x)
show("exp(b)*x - 1", y ~ a / (exp(b) * x - 1), dpos, 0.1, function(x) -log(x))
show("exp(b - x) - 1", y ~ a / (exp(b - x) - 1), dpos, 0.1, function(x) x)
# not monotone: must not be read
show("b^2 - x b0 0.3", y ~ a / (b^2 - x), dpos, 0.3)
show("b^2 - x b0 3", y ~ a / (b^2 - x), dpos, 3)
show("b^2 - x b0 30", y ~ a / (b^2 - x), dpos, 30)
show("cos(b) - x b0 0.3", y ~ a / (cos(b) - x), d01, 0.3)
show("cos(b) - x b0 1e-3", y ~ a / (cos(b) - x), d01, 1e-3)
show("sin(b) - x b0 0.1", y ~ a / (sin(b) - x), d01, 0.1)
show("b^4 - x b0 2", y ~ a / (b^4 - x), dpos, 2)
show("(b-1)^2 - x b0 3", y ~ a / ((b - 1)^2 - x), dpos, 3)
show("exp(-b^2) - x/5 b0 1", y ~ a / (exp(-b^2) - x / 5), dpos, 1)
show("b*abs(b) - x", y ~ a / (b * abs(b) - x), dsym, 0.3,
     function(x) sign(x) * sqrt(abs(x)))
show("(b-x)^3 (not one g)", y ~ a / ((b - x)^3), dpos, 0.1)
# affine x + b at a template pressed beside a row: rounding of the check
for (x0 in c(0, 1e2, 1e4, 1e5, 1e7)) {
  dl <- data.frame(x = x0 + runif(200, 0, 4)); dl$y <- rnorm(200)
  xs <- sort(dl$x)
  for (del in c(1e-3, 1e-6, 1e-9, 1e-12)) {
    # just past the smallest row's wall (-x_min), toward the others
    show(sprintf("x+b x0 %g del %g", x0, del), y ~ a / (x + b), dl,
         -xs[1] + del, function(x) -x)
    # inside the band, beside an interior row
    show(sprintf("x+b in x0 %g del %g", x0, del), y ~ a / (x + b), dl,
         -xs[100] + del, function(x) -x)
  }
}
cat("DONE\n")
