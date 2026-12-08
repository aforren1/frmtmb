# Lane nlpole2: the default fit of bodies whose denominator is affine in a
# monotone function g of a coefficient, against the exact maximum over the
# pole's place (gaussian; a and sigma profiled out in closed form).
#   expb   a / (exp(b) - x), y = 1 / (2 - x) + N(0, 0.2), 400 rows of
#          U(0.05, 4); hole 0.3 (no rows within 0.3 of 2) and dense
#   hill   a / (e^3 + x^3), y = 1 / (8 + x^3) + N(0, 0.2), 400 rows of
#          U(-4, 4) (pole at x = -2, walls at e = -x_i); hole 0.3, dense
#   logb   a / (log(b) - x), y = 1 / (log(2) - x) + N(0, 0.2), x in
#          U(-1, 2) (walls at b = exp(x_i)); hole 0.3, dense
# NLPOLE2_ARM=before|after Rscript dev/nlpole2-repro.R <sections> <seeds>
args <- commandArgs(trailingOnly = TRUE)
secs <- if (length(args)) strsplit(args[1], ",")[[1]] else c("expb")
seeds <- if (length(args) > 1) eval(parse(text = args[2])) else 1:3
source("dev/rel088-kt/nlpole2-nlpole2-common.R")
row <- function(tag, r, g, tr, el) {
  cat(sprintf(paste0("ROW %s | ll %.6f code %s coef %.6g warn %s msg %s | ",
                     "GLOB %.6f at %.6g | short %.3f | t %.2f\n"),
              tag, llv(r), if (iserr(r)) NA else r$opt$convergence,
              if (iserr(r)) NA else tr(r$estimates$beta[2]), wsum(r),
              msum(r), g[1], g[2], g[1] - llv(r), el))
  if (iserr(r)) cat("   ERR", r$msg, "\n")
  for (w in attr(r, "w")) cat("   WARN", substr(w, 1, 300), "\n")
}
run <- function(tag, fe, d, wx, g_inv, lo_lim = -Inf) {
  g <- glob_w(wx, d$y, lo_lim = lo_lim)
  g[2] <- g_inv(g[2])
  t0 <- proc.time()[["elapsed"]]
  r <- tt(frm(fe, data = d))
  row(tag, r, g, identity, proc.time()[["elapsed"]] - t0)
}
for (hole in c(0.3, 0)) for (s in seeds) {
  if ("expb" %in% secs) {
    set.seed(s)
    x <- runif(400, 0.05, 4)
    x <- x[abs(x - 2) > hole]
    d <- data.frame(x = x, y = 1 / (2 - x) + rnorm(length(x), 0, 0.2))
    run(sprintf("expb hole %.1f seed %d", hole, s),
        bf(y ~ a / (exp(b) - x), a + b ~ 1, nl = TRUE), d, d$x, log,
        lo_lim = 0)
  }
  if ("hill" %in% secs) {
    set.seed(s)
    x <- runif(400, -4, 4)
    x <- x[abs(x + 2) > hole]
    d <- data.frame(x = x, y = 1 / (8 + x^3) + rnorm(length(x), 0, 0.2))
    run(sprintf("hill hole %.1f seed %d", hole, s),
        bf(y ~ a / (e^3 + x^3), a + e ~ 1, nl = TRUE), d, -d$x^3,
        function(w) sign(w) * abs(w)^(1 / 3))
  }
  if ("logb" %in% secs) {
    set.seed(s)
    x <- runif(400, -1, 2)
    x <- x[abs(x - log(2)) > hole]
    d <- data.frame(x = x, y = 1 / (log(2) - x) + rnorm(length(x), 0, 0.2))
    run(sprintf("logb hole %.1f seed %d", hole, s),
        bf(y ~ a / (log(b) - x), a + b ~ 1, nl = TRUE), d, d$x, exp)
  }
}
cat("DONE\n")
