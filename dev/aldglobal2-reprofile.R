# Lane aldglobal2, item 3 (backlog 6508): the Laplace objective of an
# asym_laplace() fit along the scale of an exact gp(), an rr() block and
# a (1 | g) block beside a me() latent in a fixed slope. Runs on the base
# build (which fits them, with the kink's warnings). The other outer
# parameters are held at the fit's values, so the proof says the
# approximation never falls along the scale. Where TMB's value falls,
# the joint negative log-likelihood is read at TMB's inner mode and at
# the previous step's mode scaled by c_prev / c (a point the proof says
# is at least as good): a lower value there shows TMB's inner search
# missed the mode.
#   Rscript dev/aldglobal2-reprofile.R base
lib_arg <- commandArgs(TRUE)[1]
source("dev/aldglobal2-common.R")

set.seed(20261205)
n <- 80
d <- data.frame(x = rnorm(n), z = runif(n), g = factor(rep(1:20, each = 4)))
d$y <- 1 + 0.5 * d$x + sin(3 * d$z) + rnorm(20, 0, 0.7)[as.integer(d$g)] +
  rnorm(n)
d$xo <- d$x + rnorm(n, 0, 0.3)
d$sx <- 0.3
d$x2 <- rnorm(n)
models <- list(
  gp = bf(y ~ x + gp(z)),
  rr = bf(y ~ x + rr(0 + x + x2 | g, d = 1)),
  me = bf(y ~ me(xo, sx) + (1 | g))
)
steps <- c(0, 1, 2, 4, 8)
for (nm in names(models)) {
  r <- cap(frm(models[[nm]], family = asym_laplace(), data = d))
  f <- r$v
  if (inherits(f, "error")) {
    cat(nm, "ERROR", conditionMessage(f), "\n")
    next
  }
  cat(sprintf("%s: fit code %d logLik %.3f warnings %s\n", nm,
              f$opt$convergence, as.numeric(logLik(f)),
              paste(unique(r$wc), collapse = ",")))
  obj <- f$obj
  par0 <- f$opt$par
  bks <- f$frame$re_blocks
  k <- which(vapply(bks, function(bk) {
    bk$covstruct %in% c("gp", "rr", "us", "diag")
  }, NA))[1]
  bk <- bks[[k]]
  tpos <- which(names(par0) == "theta")[bk$theta_idx]
  rnd <- obj$env$random
  # the block's coefficients in the random vector: gp and rr hold
  # standard normal factors that the scale multiplies; (1 | g) holds b
  bpos <- rnd[bk$b_idx]
  vals <- numeric(0)
  lbs <- numeric(0)
  carry <- NULL
  carry_c <- NULL
  for (s in steps) {
    p <- par0
    cc <- exp(s)
    if (bk$covstruct == "rr") p[tpos] <- p[tpos] * cc else
      p[tpos[1]] <- p[tpos[1]] + s
    v <- tryCatch(obj$fn(p), error = function(e) NA_real_)
    full <- obj$env$last.par
    jt <- tryCatch(obj$env$f(full, order = 0), error = function(e) NA)
    # the inner Hessian is the factors' or effects' prior alone, a
    # constant, so the objective at another inner point differs from
    # TMB's by the joint negative log-likelihood's difference
    best_u <- full[rnd]
    gain <- 0
    if (!is.null(carry)) {
      alt <- full
      alt[rnd] <- carry
      if (bk$covstruct %in% c("gp", "rr")) {
        alt[bpos] <- carry[bk$b_idx] * carry_c / cc
      }
      ja <- tryCatch(obj$env$f(alt, order = 0), error = function(e) NA)
      if (is.finite(ja) && is.finite(jt) && ja < jt) {
        gain <- jt - ja
        best_u <- alt[rnd]
      }
    }
    carry <- best_u
    carry_c <- cc
    vals <- c(vals, -v)
    lbs <- c(lbs, -v + gain)
    cat(sprintf(paste0("  %s scale +%d: TMB -objective %.3f | at the better of ",
                       "TMB's inner mode and the carried mode %.3f (TMB's ",
                       "mode short by %.3f)\n"), nm, s, -v, -v + gain, gain))
  }
  cat(sprintf("  %s: TMB's value never falls %s | the carried value never falls %s\n",
              nm, all(diff(vals) >= -1e-6, na.rm = TRUE),
              all(diff(lbs) >= -1e-6, na.rm = TRUE)))
}
cat("DONE\n")
