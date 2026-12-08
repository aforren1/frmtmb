# Review of lane seremeas.
# Part A: the new NaN routes on test-se-limit.R's ZIP fit (zi_x at its
# end, seed 31): routes that do not read zi_x, or rows zi_x does not
# move, must keep their SEs bit for bit; and a nearby ZIP fit without a
# limit (the guard absent) must be unchanged.
# Part B: fits with a group term (the remeasure runs only there) where a
# row is weak: a separating covariate, a badly scaled covariate. Outer SEs
# against a Richardson Hessian of the AD gradient.
#   Rscript dev/reviews/seremeas-rv-4.R <base|lane>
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
  v <- withCallingHandlers(expr, warning = function(x) {
    w <<- c(w, conditionMessage(x))
    invokeRestart("muffleWarning")
  }, message = function(x) invokeRestart("muffleMessage"))
  list(value = v, warnings = w)
}
pw <- function(r) {
  for (w in unique(r$warnings)) cat("     W:", substr(gsub("\n", " ", w), 1, 110), "\n")
}
f17 <- function(x) paste(sprintf("%.15g", x), collapse = " ")

cat("== PART A\n")
set.seed(31)
zA <- stats::runif(200)
yA <- ifelse(stats::runif(200) < stats::plogis(-9 + 18 * zA), 0L,
             stats::rpois(200, 4))
xB <- stats::runif(100, 1, 2)
d <- data.frame(x = c(rep(0, 200), xB), z = c(zA, rep(0, 100)),
                y = c(yA, 1L + stats::rpois(100, 3)))
f <- cap(frm(bf(y ~ 1, zi ~ x + z), data = d, family = zero_inflated_poisson()))$value
cat("  lost [", paste(names(frmtmb:::sdr_of(f)$se_lost), frmtmb:::sdr_of(f)$se_lost), "]\n")
far <- data.frame(x = c(1, 1, 1.5, 0, 0), z = c(1, 0.8, 0.9, 0.5, 0))
r <- cap(fitted(f, newdata = far))
cat("  fitted mu-mean SE", f17(r$value[, "Est.Error"]), "\n"); pw(r)
r <- cap(fitted(f, newdata = far, dpar = "mu"))
cat("  fitted dpar mu SE", f17(r$value[, "Est.Error"]), "\n"); pw(r)
r <- cap(fitted(f, newdata = far, dpar = "zi"))
cat("  fitted dpar zi SE", f17(r$value[, "Est.Error"]), "\n"); pw(r)
r <- cap(fitted(f, dpar = "zi"))
cat("  fitted dpar zi in-sample NaN", sum(is.nan(r$value[, "Est.Error"])), "of",
    nrow(r$value), "; rows x=0 NaN", sum(is.nan(r$value[d$x == 0, "Est.Error"])), "\n"); pw(r)
for (ty in c("link", "response")) {
  r <- cap(frm_linpred(f, newdata = far, dpar = "mu", type = ty, se.fit = TRUE))
  cat("  linpred mu", ty, "SE", f17(r$value$se.fit), "\n"); pw(r)
  r <- cap(frm_linpred(f, newdata = far, dpar = "zi", type = ty, se.fit = TRUE))
  cat("  linpred zi", ty, "SE", f17(r$value$se.fit), "\n"); pw(r)
}
for (h in c("Intercept = 0", "zi_Intercept = 0", "zi_Intercept + zi_z = 0",
            "zi_x = 0", "zi_Intercept + 0.001 * zi_x = 0",
            "Intercept + zi_x * 0 = 0", "exp(zi_x) = 0", "plogis(zi_Intercept + zi_x) = 0")) {
  r <- cap(hypothesis(f, h))
  cat("  hyp", h, ": Est", sprintf("%.6g", r$value$hypothesis$Estimate),
      "SE", f17(r$value$hypothesis$Est.Error), "\n"); pw(r)
}
# the guard absent: the same design with no limit
set.seed(31)
zA <- stats::runif(200)
yA <- ifelse(stats::runif(200) < stats::plogis(-1 + 2 * zA), 0L, stats::rpois(200, 4))
d2 <- data.frame(x = c(rep(0, 200), xB), z = c(zA, rep(0, 100)),
                 y = c(yA, 1L + stats::rpois(100, 3)))
d2$y[201:300] <- ifelse(stats::runif(100) < 0.2, 0L, d2$y[201:300])
f2 <- cap(frm(bf(y ~ 1, zi ~ x + z), data = d2, family = zero_inflated_poisson()))
pw(f2)
f2 <- f2$value
cat("  nolimit lost [", paste(names(frmtmb:::sdr_of(f2)$se_lost), frmtmb:::sdr_of(f2)$se_lost), "]",
    "par", sprintf("%.4g", f2$opt$par), "\n")
r <- cap(fitted(f2, newdata = far, dpar = "zi"))
cat("  nolimit fitted zi SE", f17(r$value[, "Est.Error"]), "\n"); pw(r)
r <- cap(frm_linpred(f2, newdata = far, dpar = "zi", type = "link", se.fit = TRUE))
cat("  nolimit linpred zi SE", f17(r$value$se.fit), "\n"); pw(r)
r <- cap(hypothesis(f2, "zi_Intercept + zi_x + zi_z = 0"))
cat("  nolimit hyp SE", f17(r$value$hypothesis$Est.Error), "\n"); pw(r)

cat("== PART B\n")
refse <- function(fit) {
  p <- fit$opt$par
  H <- numDeriv::jacobian(function(x) as.numeric(fit$obj$gr(x)), p, method = "Richardson")
  H <- (H + t(H)) / 2
  fit$obj$fn(p)
  ev <- eigen(H, symmetric = TRUE, only.values = TRUE)$values
  list(ev = ev, se = tryCatch(sqrt(diag(solve(H))), error = function(e) rep(NA, length(p))))
}
show <- function(label, r) {
  fit <- r$value
  s <- frmtmb:::sdr_of(fit)
  se <- sqrt(diag(s$cov.fixed))
  rf <- refse(fit)
  cat(" FIT", label, "code", fit$opt$convergence, "\n")
  pw(r)
  cat("   par", sprintf("%.6g", fit$opt$par), "\n")
  cat("   lost [", paste(names(s$se_lost), s$se_lost), "]\n")
  cat("   outer SE", sprintf("%.6g", se), "\n")
  cat("   ref eig", sprintf("%.3e", rf$ev), "\n")
  cat("   ref SE", sprintf("%.6g", rf$se), "\n")
  cat("   arm/ref", sprintf("%.5f", se / rf$se), "\n")
}
for (s in 1:3) {
  set.seed(s)
  g <- factor(rep(1:20, each = 10))
  x <- stats::rnorm(200)
  u <- stats::rnorm(20, 0, 0.5)[g]
  y <- as.integer(x + 0.3 * u > 0)
  show(paste("bernoulli separating x + (1|g), seed", s),
       cap(frm(y ~ x + (1 | g), family = bernoulli(), data = data.frame(y, x, g))))
  y2 <- y
  flip <- which(abs(x) < 0.3)[1:2]
  y2[flip] <- 1L - y2[flip]
  show(paste("bernoulli quasi-separating x + (1|g), seed", s),
       cap(frm(y ~ x + (1 | g), family = bernoulli(), data = data.frame(y = y2, x, g))))
  xs <- stats::rnorm(200) * 1e-4
  yp <- stats::rpois(200, exp(0.5 + 2000 * xs + u))
  show(paste("poisson tiny-scale x + (1|g), seed", s),
       cap(frm(y ~ xs + (1 | g), family = poisson(), data = data.frame(y = yp, xs, g))))
  yg <- 1 + 0.5 * x + u * 0.05 + stats::rnorm(200)
  show(paste("gaussian small sd (1|g), seed", s),
       cap(frm(y ~ x + (1 | g), data = data.frame(y = yg, x, g))))
}
cat("DONE\n")
