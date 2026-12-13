# Reviewer of lane sedrop, punch verification: sep_held() false triggers,
# the bounded-above rule, and the time sep_held() adds on controls.
#   Rscript dev/sedrop-rev-punch.R lane|base
arm <- commandArgs(TRUE)[1]
libs <- c("C:/Users/adf44/source/r/rellib-r29",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (identical(arm, "lane")) libs <- c("C:/Users/adf44/source/r/wt-sedrop-lib", libs)
.libPaths(libs)
suppressMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
`%||%` <- function(a, b) if (is.null(a)) b else a
grab <- function(expr) {
  w <- character(0); m <- character(0)
  v <- tryCatch(withCallingHandlers(expr, warning = function(x) {
    w <<- c(w, paste0(class(x)[1L], ": ", substr(conditionMessage(x), 1, 100)))
    invokeRestart("muffleWarning")
  }, message = function(x) {
    m <<- c(m, paste0(class(x)[1L], ": ", substr(conditionMessage(x), 1, 70)))
    invokeRestart("muffleMessage")
  }), error = function(e) structure(list(err = conditionMessage(e)), class = "err"))
  list(value = v, w = w, m = m)
}
show <- function(lab, r, Href = NULL) {
  cat("\n##", lab, "\n")
  if (inherits(r$value, "err")) { cat("  ERROR:", r$value$err, "\n"); return(invisible()) }
  f <- r$value
  fe <- fixef(f)
  an <- f$cache$se_fit_an %||% f$cache$se_analysis
  cat("  conv", f$opt$convergence, " sep_named=", paste(f$cache$se_sep_named, collapse = ","), "\n")
  if (length(an$lost)) cat("  lost:", paste(names(an$lost), an$lost, sep = ":", collapse = " "), "\n")
  cat("  est:", format(fe[, "Estimate"], digits = 6), "\n")
  cat("  se: ", format(fe[, "Est.Error"], digits = 6), "\n")
  if (!is.null(Href)) {
    ref <- sqrt(diag(solve(Href(fe[, "Estimate"]))))
    cat("  penalized-Hessian se:", format(ref, digits = 6),
        " ratio-1:", format(fe[, "Est.Error"] / ref - 1, digits = 3), "\n")
  }
  for (x in r$w) cat("  W", x, "\n")
  for (x in r$m) cat("  M", x, "\n")
}
set.seed(801)
x <- runif(100, 0, 4)
d <- data.frame(x = x, y = as.integer(x > 2), z = x - 2)
Hlog <- function(X, pc) function(b) {
  p <- plogis(as.numeric(X %*% b))
  crossprod(X, X * (p * (1 - p))) + diag(pc(b))
}
X <- cbind(1, d$z)

cat("\n==== B. bounded-above rule\n")
r <- grab(frm(bf(y ~ z), data = d, family = bernoulli(),
              prior = set_prior("gamma(0.5, 1)", class = "b")))
show("B gamma(0.5, 1) on the slope", r)
r <- grab(frm(bf(y ~ z), data = d, family = bernoulli(),
              prior = set_prior("gamma(2, 1)", class = "b")))
show("B gamma(2, 1) on the slope", r, Hlog(X, function(b) c(0, 1 / b[2]^2)))
r <- grab(frm(bf(y ~ z), data = d, family = bernoulli(),
              prior = set_prior("gamma(1, 1)", class = "b")))
show("B gamma(1, 1) on the slope (finite at 0)", r, Hlog(X, function(b) c(0, 0)))
r <- grab(frm(bf(y ~ z), data = d, family = bernoulli(),
              prior = set_prior("beta(0.5, 2)", class = "b")))
show("B beta(0.5, 2) on the slope", r)
r <- grab(frm(bf(y ~ z), data = d, family = bernoulli(),
              prior = set_prior("inv_gamma(0.5, 1)", class = "b")))
show("B inv_gamma(0.5, 1) on the slope", r)

cat("\n==== A. sep_held() with a strong prior and another SE loss\n")
# A1: a group sd at 0 beside a strong prior on the separating slope
set.seed(7)
d1 <- d; d1$g <- factor(rep(1:10, 10))
r <- grab(frm(bf(y ~ z + (1 | g)), data = d1, family = bernoulli(),
              prior = set_prior("normal(0, 2)", class = "b")))
show("A1 normal(0,2) on z, (1 | g) with no group effect", r)
# A2: a column the likelihood never reads (nonzero only on weight-0 rows),
# prior on z only, so v is flat for its own reason
d2 <- d; d2$wt <- 1; d2$v <- 0
extra <- d[1:10, ]; extra$z <- extra$z; extra$wt <- 0; extra$v <- rnorm(10)
extra$y <- rbinom(10, 1, 0.5)
d2 <- rbind(d2, extra)
r <- grab(frm(bf(y | weights(wt) ~ z + v), data = d2, family = bernoulli(),
              prior = set_prior("normal(0, 2)", class = "b", coef = "z")))
show("A2 weight-0 column v (flat), normal(0,2) on z only", r)
r <- grab(frm(bf(y | weights(wt) ~ z + v), data = d2, family = bernoulli(),
              prior = set_prior("normal(0, 2)", class = "b", coef = "z") +
                set_prior("normal(0, 2)", class = "b", coef = "v")))
show("A2b weight-0 column v, normal(0,2) on z and v", r)
# A3: a near-alias of the separating column, both carrying the prior
set.seed(9)
d3 <- d; d3$z2 <- d$z + rnorm(100, 0, 1e-7)
r <- grab(frm(bf(y ~ z + z2), data = d3, family = bernoulli(),
              prior = set_prior("normal(0, 2)", class = "b")))
show("A3 z2 = z + 1e-7 noise, normal(0,2) on both", r,
     Hlog(cbind(1, d3$z, d3$z2), function(b) c(0, 1 / 4, 1 / 4)))
# A4: an exact duplicate built through a factor-like alias: z2 = 2 z
d4 <- d; d4$z2 <- 2 * d$z
r <- grab(frm(bf(y ~ z + z2), data = d4, family = bernoulli(),
              prior = set_prior("normal(0, 2)", class = "b")))
show("A4 z2 = 2 z exactly, normal(0,2) on both", r)

cat("\n==== C. time on controls (median of 15 frm() calls)\n")
set.seed(3)
n <- 2000
dc <- data.frame(x1 = rnorm(n), x2 = rnorm(n), g = factor(sample(1:40, n, TRUE)))
dc$y <- rbinom(n, 1, plogis(0.3 + 0.8 * dc$x1 - 0.5 * dc$x2 + rnorm(40, 0, 0.5)[dc$g]))
tm <- function(expr) {
  e <- substitute(expr)
  ts <- vapply(1:15, function(i) {
    t0 <- proc.time()[[3]]
    suppressWarnings(suppressMessages(eval(e)))
    proc.time()[[3]] - t0
  }, 0)
  c(median = median(ts), min = min(ts))
}
pr <- set_prior("normal(0, 2)", class = "b")
for (lab in c("C1 bernoulli y ~ x1 + x2, prior on b",
              "C2 bernoulli y ~ x1 + x2 + (1 | g), prior on b",
              "C3 bernoulli y ~ x1 + x2, no prior")) {
  t <- switch(substr(lab, 1, 2),
    C1 = tm(frm(bf(y ~ x1 + x2), data = dc, family = bernoulli(), prior = pr)),
    C2 = tm(frm(bf(y ~ x1 + x2 + (1 | g)), data = dc, family = bernoulli(), prior = pr)),
    C3 = tm(frm(bf(y ~ x1 + x2), data = dc, family = bernoulli())))
  cat(sprintf("%-48s median %.4f s  min %.4f s\n", lab, t[["median"]], t[["min"]]))
}
cat("\nPUNCH PROBE DONE\n")
