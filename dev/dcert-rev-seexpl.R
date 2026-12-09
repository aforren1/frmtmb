# Reviewer construction (dcert review, 2026-12-09): does a verdict that
# check_convergence() returns silence the SE check of parameters it does
# not explain?  Bernoulli GLMM: an indicator `s` separates (every s = 1
# row is a 1), a random intercept over `g` with true variance 0.
# Arm A: default nlminb. Arm B: the same nlminb run, reported with a
# non-zero code (as a BLAS-dependent code 9 would be; see the roxygen of
# separation_check()). Same data, same point.
# Then 20 draws of z perturbed by a few ulps under the default optimizer.
.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")

mk <- function(seed = 11) {
  set.seed(seed)
  n <- 300
  d <- data.frame(z = rnorm(n), s = rbinom(n, 1, 0.3),
                  g = factor(sample(1:15, n, TRUE)))
  d$y <- ifelse(d$s == 1, 1L, rbinom(n, 1, plogis(-0.3 + 0.8 * d$z)))
  d
}
grab <- function(expr) {
  w <- list(); m <- list()
  v <- withCallingHandlers(expr,
    warning = function(x) { w[[length(w) + 1L]] <<- x; invokeRestart("muffleWarning") },
    message = function(x) { m[[length(m) + 1L]] <<- x; invokeRestart("muffleMessage") })
  list(value = v, w = w, m = m)
}
cls <- function(L) vapply(L, function(x) class(x)[1L], "")
code9 <- function(par, fn, gr, lower, upper, control) {
  o <- stats::nlminb(par, fn, gr, lower = lower, upper = upper,
                     control = list(iter.max = 1000, eval.max = 2000))
  list(par = o$par, objective = o$objective, convergence = 1L,
       message = "function evaluation limit reached without convergence (9)")
}
show <- function(lab, r) {
  f <- r$value
  cat("\n==", lab, "\n")
  cat("opt code:", f$opt$convergence, "|", f$opt$message, "\n")
  cat("objective:", format(f$opt$objective, digits = 12), "\n")
  cat("warnings:", paste(cls(r$w), collapse = ", "), "\n")
  cat("messages:", paste(cls(r$m), collapse = ", "), "\n")
  cat("se_explained:", format(f$cache$se_explained), "\n")
  w2 <- list()
  v <- withCallingHandlers(vcov(f), warning = function(x) {
    w2[[length(w2) + 1L]] <<- x; invokeRestart("muffleWarning") })
  se <- sqrt(diag(as.matrix(v)))
  print(round(se, 4))
  cat("vcov() warnings:", length(w2), "\n")
  cat("estimates:\n"); print(round(f$opt$par, 4))
}
d <- mk()
fo <- y ~ s + z + (1 | g)
A <- grab(frm(fo, data = d, family = bernoulli(),
              control = frmtmb_control(restarts = 0)))
show("A default nlminb", A)
B <- grab(frm(fo, data = d, family = bernoulli(),
              control = frmtmb_control(optimizer = code9, restarts = 0)))
show("B same run, code reported non-zero", B)

cat("\n== 20 ulp draws of z, default optimizer\n")
tab <- character(0)
for (k in 1:20) {
  dk <- d; dk$z <- d$z * (1 + 2e-15 * k)
  r <- grab(frm(fo, data = dk, family = bernoulli()))
  tab <- c(tab, paste0("code=", r$value$opt$convergence,
                       " w=[", paste(cls(r$w), collapse = ","), "]",
                       " m=[", paste(cls(r$m), collapse = ","), "]"))
}
print(table(tab))
cat("done\n")
