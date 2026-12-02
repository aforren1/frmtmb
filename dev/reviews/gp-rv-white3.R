# Reviewer of lane gp, 4991, part 3: a direct check of the certified fits of
# gp-rv-white.R (same data, same seeds): each refit from start theta
# (0, log L0), L0 = 0.3, 0.45, 0.7, 1, 2. STARTGAIN is the gain of that refit
# over the default fit; the certificate is false where one gains > 1e-3.
# Also prints the fixed-others profile f(ls) - f(fit) at a few length scales.
# Args: designs (comma) seeds (R expr)
args <- commandArgs(TRUE)
designs <- strsplit(args[1], ",")[[1]]
seeds <- eval(parse(text = args[2]))
.libPaths(c("C:/Users/adf44/source/r/wt-gp-lib", "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), as.character(packageVersion("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
fitq <- function(...) {
  w <- character(0)
  f <- withCallingHandlers(tryCatch(frm(...), error = function(e) e),
    warning = function(c) { w <<- c(w, class(c)[1]); invokeRestart("muffleWarning") },
    message = function(c) { w <<- c(w, paste0("M:", class(c)[1])); invokeRestart("muffleMessage") })
  list(fit = f, warn = w)
}
field <- function(xs, L) {
  K <- exp(-outer(xs, xs, "-")^2 / (2 * L^2)) + diag(1e-8, length(xs))
  as.vector(t(chol(K)) %*% rnorm(length(xs)))
}
mkd <- function(des, seed) {
  set.seed(4991000 + seed)
  switch(des,
    grid30 = , grid35 = , grid40 = , grid45 = , grid50 = {
      L <- as.numeric(sub("grid", "", des)) / 100
      xs <- 0:29
      u <- field(xs, L)
      data.frame(x = rep(xs, each = 3), y = rep(u, each = 3) + 0.3 * rnorm(90))
    },
    few_iid = {
      xs <- seq(0, 10, length.out = 6); u <- rnorm(6)
      data.frame(x = rep(xs, each = 5), y = rep(u, each = 5) + 0.3 * rnorm(30))
    },
    few_sin = {
      xs <- seq(0, 10, length.out = 6)
      data.frame(x = rep(xs, each = 5), y = rep(sin(xs), each = 5) + 0.3 * rnorm(30))
    })
}
for (des in designs) for (seed in seeds) {
  d <- mkd(des, seed)
  r <- fitq(bf(y ~ gp(x)), data = d, family = gaussian())
  f <- r$fit
  if (inherits(f, "error")) next
  bk <- Filter(function(b) identical(b$covstruct, "gp"), f$frame$re_blocks)[[1]]
  cert <- isTRUE(ns$gp_exact_white(f, bk))
  ll0 <- as.numeric(logLik(f))
  om <- ns$outer_par_map(f); thpos <- which(om$comp == "theta")
  j <- thpos[bk$theta_idx[2]]
  p <- f$opt$par; f0 <- f$obj$fn(p)
  pr <- vapply(log(c(0.3, 0.45, 0.7, 1, 2)), function(lt) {
    q <- p; q[j] <- lt; f0 - f$obj$fn(q)
  }, 0)
  cat(sprintf("W3 %s %d | ll %.6f ls %.4g cert %d cond [%s] | fixed-others gain at ls 0.3,0.45,0.7,1,2: %s\n",
              des, seed, ll0, exp(f$estimates$theta[2]), cert, paste(r$warn, collapse = ","),
              paste(sprintf("%.3g", pr), collapse = " ")))
  for (L0 in c(0.3, 0.45, 0.7, 1, 2)) {
    r3 <- fitq(bf(y ~ gp(x)), data = d, family = gaussian(),
               start = list(theta = c(0, log(L0))))
    if (inherits(r3$fit, "error")) next
    l3 <- as.numeric(logLik(r3$fit))
    cat(sprintf("  STARTGAIN %s %d L0 %.2f ll %.6f gain %.4e ls %.4g code %d cond [%s]\n",
                des, seed, L0, l3, l3 - ll0, exp(r3$fit$estimates$theta[2]),
                r3$fit$opt$convergence, paste(r3$warn, collapse = ",")))
  }
  flush.console()
}
cat("DONE\n")
