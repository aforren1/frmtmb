# Reviewer of lane gp, 6390: is the profile start's gate (gp_profile_applies())
# what decides where it helps? The byc rows of gp-rv-scope2.R (gp(by = g),
# constant sigma) and the gsigma data fit as y ~ gp(x) ("plain"), with
# gp_profile_applies() forced TRUE ("forced") against the lane ("lane",
# which is the gate's FALSE there). Same data and reference as
# gp-rv-scope.R. Args: classes (comma) seeds (R expr)
args <- commandArgs(TRUE)
classes <- strsplit(args[1], ",")[[1]]
seeds <- eval(parse(text = args[2]))
.libPaths(c("C:/Users/adf44/source/r/wt-gp-lib", "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), as.character(packageVersion("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
real <- ns$gp_profile_applies
put <- function(f) {
  unlockBinding("gp_profile_applies", ns)
  assign("gp_profile_applies", f, envir = ns)
  lockBinding("gp_profile_applies", ns)
}
fitq <- function(...) {
  w <- character(0)
  f <- withCallingHandlers(tryCatch(frm(...), error = function(e) e),
    warning = function(c) { w <<- c(w, class(c)[1]); invokeRestart("muffleWarning") },
    message = function(c) invokeRestart("muffleMessage"))
  list(fit = f, warn = w)
}
curves <- list(mix = function(x) 2 * sin(3 * x) + 0.5 * x,
               wig = function(x) sin(7 * x) + 0.2 * x,
               two = function(x) sin(x) + 0.4 * sin(10 * x),
               smooth = function(x) sin(x), step = function(x) 2 * (x > 5) - 1)
for (cl in classes) for (seed in seeds) for (cn in names(curves)) for (n in c(40L, 80L)) {
  set.seed(74000 + seed * 31 + n)
  x <- sort(round(runif(n, 0, 10), 4))
  z <- rnorm(n); e <- 0.02 * rnorm(n); f <- curves[[cn]]
  if (cl == "byc") {
    g <- factor(sample(c("a", "b"), n, TRUE))
    d <- data.frame(x = x, z = z, g = g, y = f(x) + e)
    fo <- bf(y ~ g + gp(x, by = g))
  } else {
    d <- data.frame(x = x, z = z, y = f(x) + e)
    fo <- bf(y ~ gp(x))
  }
  t0 <- proc.time()[[3]]
  rl <- fitq(fo, data = d, family = gaussian())
  el_l <- proc.time()[[3]] - t0
  put(function(frame) TRUE)
  t0 <- proc.time()[[3]]
  rf <- fitq(fo, data = d, family = gaussian())
  el_f <- proc.time()[[3]] - t0
  put(real)
  if (inherits(rl$fit, "error") || inherits(rf$fit, "error")) { cat("FORCE ERROR", cl, cn, n, seed, "\n"); next }
  ll_l <- as.numeric(logLik(rl$fit)); ll_f <- as.numeric(logLik(rf$fit))
  th0 <- rl$fit$estimates$theta
  ref <- -Inf
  for (rho0 in c(0.1, 0.3, 1, 3, 8)) for (sd0 in c(0.3, 3)) {
    th <- th0
    for (b in rl$fit$frame$re_blocks) if (b$covstruct %in% c("gp", "hsgp")) {
      th[b$theta_idx[1]] <- log(sd0); th[b$theta_idx[-1]] <- log(rho0)
    }
    r2 <- fitq(fo, data = d, family = gaussian(), start = list(theta = th))
    if (inherits(r2$fit, "error")) next
    v <- as.numeric(logLik(r2$fit))
    if (is.finite(v) && v > ref) ref <- v
  }
  best <- max(ref, ll_l, ll_f)
  sil <- function(r) identical(r$fit$opt$convergence, 0L) && !length(r$warn)
  cat(sprintf("FORCE %s %s %d %d | lane %.6f gap %.3e sil %d | forced %.6f gap %.3e sil %d w [%s] | ref %.6f | wall lane %.2f forced %.2f\n",
              cl, cn, n, seed, ll_l, ll_l - best, sil(rl), ll_f, ll_f - best, sil(rf),
              paste(rf$warn, collapse = ","), ref, el_l, el_f))
  flush.console()
}
cat("DONE\n")
