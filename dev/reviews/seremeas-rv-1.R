# Review of lane seremeas: the fits whose Hessian the new gate changed in
# test-latres-brms.R, test-mm-id-cov.R and test-osa-cdf.R. Per arm: the
# conditions, the estimates and objective to full precision, the lost
# reasons, the outer SEs and a few fitted() SEs. Reference: the Hessian
# as numDeriv's Richardson jacobian of the AD gradient at the estimate.
#   Rscript dev/reviews/seremeas-rv-1.R <base|lane>
arm <- commandArgs(trailingOnly = TRUE)[1]
.libPaths(c(if (arm == "lane") "C:/Users/adf44/source/r/wt-seremeas-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "frmtmb",
    format(packageVersion("frmtmb")), "arm", arm, "\n")
ns <- asNamespace("frmtmb")
orig <- get("se_axis_remeasure", ns)
wrap <- function(fit, H, E) {
  r <- orig(fit, H, E)
  if (!is.null(r)) cat("  REMEASURE rows", attr(r$H, "remeasured"), "\n")
  r
}
unlockBinding("se_axis_remeasure", ns)
assign("se_axis_remeasure", wrap, envir = ns)
lockBinding("se_axis_remeasure", ns)

cap <- function(expr) {
  w <- character(0)
  m <- character(0)
  v <- withCallingHandlers(expr, warning = function(x) {
    w <<- c(w, conditionMessage(x))
    invokeRestart("muffleWarning")
  }, message = function(x) {
    m <<- c(m, conditionMessage(x))
    invokeRestart("muffleMessage")
  })
  list(value = v, warnings = w, messages = m)
}

lrb_data <- function() {
  set.seed(167)
  d <- expand.grid(t = 1:5, g = factor(1:30))
  d <- d[order(d$g, d$t), ]
  n <- nrow(d)
  d$x <- stats::rnorm(n)
  e <- as.vector(replicate(30, stats::arima.sim(list(ar = 0.5), 5, sd = 0.5)))
  eta <- 0.8 + 0.4 * d$x + e
  d$count <- stats::rpois(n, exp(eta))
  d$bin <- stats::rbinom(n, 1, stats::plogis(eta - 0.8))
  d
}
mmid_data <- function(seed = 70, n = 160) {
  set.seed(seed)
  lv <- letters[1:8]
  d <- data.frame(x = rnorm(n), x1 = rnorm(n), x2 = rnorm(n),
                  g1 = factor(sample(lv, n, TRUE), levels = lv),
                  g2 = factor(sample(lv, n, TRUE), levels = lv),
                  w1 = runif(n, 0.2, 1), w2 = runif(n, 0.2, 2))
  u <- stats::setNames(rnorm(8, 0, 0.8), lv)
  d$y <- 1 + 0.5 * d$x + 0.5 * (u[as.character(d$g1)] + u[as.character(d$g2)]) +
    rnorm(n, 0, 0.5)
  d
}
osa_data <- function() {
  set.seed(1)
  d <- data.frame(x = stats::rnorm(200), g = factor(rep(1:20, each = 10)))
  d$t <- rep(1:10, 20)
  d$bin <- stats::rbinom(200, 1, stats::plogis(0.2 + 0.4 * d$x +
                                                 stats::rnorm(20, 0, 0.6)[d$g]))
  d
}

report <- function(label, r) {
  fit <- r$value
  cat("== FIT", label, "\n")
  for (w in r$warnings) cat("  W:", substr(gsub("\n", " ", w), 1, 160), "\n")
  for (m in r$messages) cat("  M:", substr(gsub("\n", " ", m), 1, 160), "\n")
  cat("  code", fit$opt$convergence, "objective", sprintf("%.17g", fit$opt$objective), "\n")
  cat("  par", sprintf("%.17g", fit$opt$par), "\n")
  s <- frmtmb:::sdr_of(fit)
  cat("  lost [", paste(names(s$se_lost), s$se_lost), "]\n")
  se <- sqrt(diag(s$cov.fixed))
  cat("  outer SE", sprintf("%.10g", se), "\n")
  fe <- cap(fixef(fit))
  cat("  fixef SE", sprintf("%.10g", fe$value[, "Est.Error"]), "\n")
  for (w in fe$warnings) cat("  fixef W:", substr(w, 1, 120), "\n")
  fv <- cap(fitted(fit))
  cat("  fitted SE[1:4]", sprintf("%.10g", fv$value[1:4, "Est.Error"]), "\n")
  for (w in unique(fv$warnings)) cat("  fitted W:", substr(w, 1, 120), "\n")
  # reference: Richardson jacobian of the AD gradient
  obj <- fit$obj
  p <- fit$opt$par
  Href <- tryCatch(numDeriv::jacobian(function(x) as.numeric(obj$gr(x)), p,
                                      method = "Richardson"),
                   error = function(e) NULL)
  if (!is.null(Href)) {
    Href <- (Href + t(Href)) / 2
    ev <- eigen(Href, symmetric = TRUE, only.values = TRUE)$values
    cat("  ref eig", sprintf("%.4e", ev), "\n")
    cat("  ref diag", sprintf("%.4e", diag(Href)), "\n")
    Vr <- tryCatch(solve(Href), error = function(e) NULL)
    if (!is.null(Vr)) cat("  ref SE", sprintf("%.10g", sqrt(pmax(diag(Vr), NaN))), "\n")
    cat("  ref/arm SE", sprintf("%.6g", sqrt(pmax(diag(Vr), NaN)) / se), "\n")
  }
  obj$fn(p)
  invisible(NULL)
}

d <- lrb_data()
report("lrb bernoulli ar cov", cap(frm(bf(bin ~ x + ar(t, g, p = 1, cov = TRUE)),
                                       family = bernoulli(), data = d)))
report("lrb bernoulli arma cov", cap(frm(bf(bin ~ x + arma(t, g, p = 1, q = 1, cov = TRUE)),
                                         family = bernoulli(), data = d)))
report("lrb bernoulli ma cov", cap(frm(bf(bin ~ x + ma(t, g, q = 1, cov = TRUE)),
                                       family = bernoulli(), data = d)))
dd <- mmid_data()
report("mmid merged", cap(frm(bf(y ~ x + (1 + mmc(x1, x2) | p | mm(g1, g2)),
                                 sigma ~ 1 + (1 | p | mm(g1, g2))), data = dd)))
od <- osa_data()
report("osa ar cov", cap(frm(bin ~ x + ar(t, g, cov = TRUE), family = bernoulli(),
                             data = od)))
cat("DONE\n")
