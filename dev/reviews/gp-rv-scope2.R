# Copy of gp-rv-scope.R with classes byc (gp(by = g), constant sigma) and
# twoc (two gp(), constant sigma) added.
# Reviewer of lane gp, 6390: is the short stop of bf(y ~ gp(x), sigma ~ z)
# confined to the profile start's gate? Model classes beside it, on the data
# of the gsigma grid (seed 74000 + 31 seed + n, five curves, n 40 and 80).
# Per row: "lane" (as built), "off" (gp_profile_applies() mocked FALSE, the
# 0.84.0 route on these rows; run only where the gate is TRUE), and the best
# of 10 starts of every gp() block's theta (sd 0.3, 3 by length scale 0.1,
# 0.3, 1, 3, 8). best = max(ref, lane, off). SHORT where a default is below
# best by more than 1e-3; silent = code 0 and no warning.
# Args: classes (comma) seeds (R expr)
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
mk <- function(cl, x, f, n) {
  z <- rnorm(n)
  e <- 0.02 * rnorm(n)
  switch(cl,
    approx = list(d = data.frame(x = x, z = z, y = f(x) + e),
                  fo = bf(y ~ gp(x, k = 20), sigma ~ z), fam = gaussian()),
    by = {
      g <- factor(sample(c("a", "b"), n, TRUE))
      list(d = data.frame(x = x, z = z, g = g, y = f(x) + e),
           fo = bf(y ~ g + gp(x, by = g), sigma ~ z), fam = gaussian())
    },
    two = {
      x2 <- round(runif(n, 0, 10), 4)
      list(d = data.frame(x = x, x2 = x2, z = z, y = f(x) + 0.5 * cos(x2) + e),
           fo = bf(y ~ gp(x) + gp(x2), sigma ~ z), fam = gaussian())
    },
    re = {
      g <- factor(rep(1:8, length.out = n))
      u <- rnorm(8, 0, 0.3)
      list(d = data.frame(x = x, g = g, y = f(x) + u[g] + e),
           fo = bf(y ~ gp(x) + (1 | g)), fam = gaussian())
    },
    sz = list(d = data.frame(x = x, z = z, y = f(x) + e),
              fo = bf(y ~ gp(x), sigma ~ s(z, k = 5)), fam = gaussian()),
    gamma = list(d = data.frame(x = x, z = z,
                                y = rgamma(n, 400, 400 / exp(f(x) / 2))),
                 fo = bf(y ~ gp(x), shape ~ z), fam = Gamma(link = "log")),
    byc = {
      g <- factor(sample(c("a", "b"), n, TRUE))
      list(d = data.frame(x = x, z = z, g = g, y = f(x) + e),
           fo = bf(y ~ g + gp(x, by = g)), fam = gaussian())
    },
    twoc = {
      x2 <- round(runif(n, 0, 10), 4)
      list(d = data.frame(x = x, x2 = x2, z = z, y = f(x) + 0.5 * cos(x2) + e),
           fo = bf(y ~ gp(x) + gp(x2)), fam = gaussian())
    },
    gsigma = list(d = data.frame(x = x, z = z, y = f(x) + e),
                  fo = bf(y ~ gp(x), sigma ~ z), fam = gaussian()))
}
for (cl in classes) for (seed in seeds) for (cn in names(curves)) for (n in c(40L, 80L)) {
  set.seed(74000 + seed * 31 + n)
  x <- sort(round(runif(n, 0, 10), 4))
  m <- mk(cl, x, curves[[cn]], n)
  t0 <- proc.time()[[3]]
  rl <- fitq(m$fo, data = m$d, family = m$fam)
  el_l <- proc.time()[[3]] - t0
  if (inherits(rl$fit, "error")) {
    cat(sprintf("SCOPE %s %s %d %d ERROR %s\n", cl, cn, n, seed,
                substr(conditionMessage(rl$fit), 1, 100)))
    next
  }
  gate <- isTRUE(real(rl$fit$frame))
  ll_l <- as.numeric(logLik(rl$fit))
  ll_o <- ll_l; el_o <- NA_real_; ro <- rl
  if (gate) {
    put(function(frame) FALSE)
    t0 <- proc.time()[[3]]
    ro <- fitq(m$fo, data = m$d, family = m$fam)
    el_o <- proc.time()[[3]] - t0
    put(real)
    ll_o <- if (inherits(ro$fit, "error")) NA_real_ else as.numeric(logLik(ro$fit))
  }
  th0 <- rl$fit$estimates$theta
  ref <- -Inf
  for (rho0 in c(0.1, 0.3, 1, 3, 8)) for (sd0 in c(0.3, 3)) {
    th <- th0
    for (b in rl$fit$frame$re_blocks) if (b$covstruct %in% c("gp", "hsgp")) {
      th[b$theta_idx[1]] <- log(sd0); th[b$theta_idx[-1]] <- log(rho0)
    }
    r2 <- fitq(m$fo, data = m$d, family = m$fam, start = list(theta = th))
    if (inherits(r2$fit, "error")) next
    v <- as.numeric(logLik(r2$fit))
    if (is.finite(v) && v > ref) ref <- v
  }
  best <- max(ref, ll_l, ll_o, na.rm = TRUE)
  sil <- function(r) {
    !inherits(r$fit, "error") && identical(r$fit$opt$convergence, 0L) &&
      !length(r$warn)
  }
  cat(sprintf(paste("SCOPE %s %s %d %d gate %d | lane %.6f gap %.3e sil %d w [%s]",
                    "| off %.6f gap %.3e sil %d | ref %.6f | wall lane %.2f off %.2f\n"),
              cl, cn, n, seed, gate, ll_l, ll_l - best, sil(rl),
              paste(rl$warn, collapse = ","), ll_o, ll_o - best, sil(ro), ref,
              el_l, el_o))
  flush.console()
}
cat("DONE\n")
