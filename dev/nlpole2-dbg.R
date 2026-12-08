# Lane nlpole2: debug the wall reading of a / (exp(b) - x) at the default fit.
source("dev/nlpole2-common.R")
set.seed(1)
x <- runif(400, 0.05, 4)
x <- x[abs(x - 2) > 0.3]
d <- data.frame(x = x, y = 1 / (2 - x) + rnorm(length(x), 0, 0.2))
fe <- bf(y ~ a / (exp(b) - x), a + b ~ 1, nl = TRUE)
f <- frm(fe, data = d, control = frmtmb_control(nl_starts = FALSE))
print(f$estimates$beta)
frame <- f$frame
for (lp in frame$linpreds) {
  if (is.null(lp$nl_body)) next
  dens <- ns$nl_denoms(lp$nl_body)
  print(dens)
  bc <- ns$nl_body_coefs(frame, lp)
  print(bc$coefs)
  for (par in names(bc$coefs)) for (at in bc$coefs[[par]]) {
    trace("nl_mono_walls", where = ns, print = FALSE, exit = quote({
      cat("mono returned", if (is.null(returnValue())) "NULL" else
        summary(returnValue()), "\n")
    }))
    wl <- ns$nl_pole_walls(frame, lp, f$estimates, par, at, dens,
                           ns$nl_pole_response(frame, lp))
    cat("at", at, "walls", length(wl), "\n")
    str(lapply(wl, function(z) z[c("lo", "hi", "dist", "below", "above", "gap", "mixed", "holes", "jumps")]))
  }
}
# step through nl_mono_walls with prints
lp <- Filter(function(q) !is.null(q$nl_body), frame$linpreds)[[1]]
dens <- ns$nl_denoms(lp$nl_body)
tpl <- f$estimates; par <- "beta"; at <- 2L
c0 <- tpl[[par]][at]; h <- 1e-3 * max(1, abs(c0))
at_c <- function(v) { t <- tpl; t[[par]][at] <- v; ns$nl_body_at(frame, lp, t, exprs = dens)[[1]] }
a <- at_c(c0); b <- at_c(c0 + h); m <- at_c(c0 - h)
d1 <- b - m; d2 <- b - 2 * a + m
rnd <- 16 * .Machine$double.eps * pmax(abs(a), abs(b), abs(m))
reads <- abs(d1) > 1e-12 * max(abs(d1))
r <- sum(d1[reads] * d2[reads]) / sum(d1[reads]^2)
cat("r", r, "max gate excess", max(abs(d2 - r * d1) - (1e-6 * abs(r * d1) + rnd)), "\n")
at_rows <- function(v) ns$nl_body_at(frame, lp, tpl, exprs = dens, move = list(par = par, at = at, v = v))[[1]]
print(summary(at_rows(rep(c0 + h, length(a))) - b))
