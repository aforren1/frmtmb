# Reviewer (d089 dcorpus): which standard error of the log sds is right on
# a bernoulli random slope at a correlation limit (c-ber-rs-b, c-ber-rs-a)?
# The lane's reference takes route A (0.813, 1.279 on c-ber-rs-b) where
# route B reads 0.870, 1.628; the package reports B's. Here: glmmTMB on
# the same model with its correlation parameter held at the limit
# (map), whose sdreport gives the log-sd SEs conditional on it, and a
# profile-likelihood curvature of the package's own objective in each log
# sd (every other parameter re-optimized except the correlation, which is
# held, as at the limit).
#   Rscript dev/dcorpus-rev-berrs.R
source("dev/fitcorpus/lib.R")
fc_setup("C:/Users/adf44/source/r/rellib-r29")
q <- function(expr) suppressMessages(suppressWarnings(expr))
for (id in c("c-ber-rs-b", "c-ber-rs-a")) {
  cs <- fc_load_case(file.path(fc_root(), "cases", paste0(id, ".R")))
  d <- cs$data(cs$seed)
  f <- q(cs$fit(d))
  keys <- fc_outer_keys(f)
  tab <- fc_read_tsv(file.path(fc_root(), "data", "refs", paste0(id, ".tsv")))
  se_pkg <- q(fc_pkg_se(f))
  cat("==", id, "\n")
  for (k in grep("^theta", keys, value = TRUE)) {
    i <- which(tab$key == k)
    cat(sprintf("  %-14s p_ref %10.5f  A %-10.5g B %-10.5g use %-10.5g package %-10.5g\n",
                k, as.numeric(tab$p_ref[i]), as.numeric(tab$se_ref[i]),
                as.numeric(tab$se_fn[i]), as.numeric(tab$se_use[i]),
                se_pkg[[k]]))
  }
  # profile curvature on the package's objective, correlation held
  p0 <- f$opt$par
  fn <- function(p) as.numeric(f$obj$fn(p))
  gr <- function(p) as.numeric(f$obj$gr(p))
  ic <- which(keys == "theta:theta_3")
  for (k in c("theta:theta_1", "theta:theta_2")) {
    j <- which(keys == k)
    hold <- c(j, ic)
    pr <- function(b) {
      o <- nlminb(p0[-hold], function(v) { p <- p0; p[-hold] <- v; p[j] <- b; fn(p) },
                  function(v) { p <- p0; p[-hold] <- v; p[j] <- b; gr(p)[-hold] },
                  control = list(rel.tol = 1e-14, iter.max = 2000))
      o$objective
    }
    for (h in c(0.2, 0.1, 0.05)) {
      cv <- (pr(p0[j] + h) - 2 * pr(p0[j]) + pr(p0[j] - h)) / h^2
      cat(sprintf("  profile %-14s h %.2f: SE %.5f (correlation held)\n", k, h,
                  1 / sqrt(cv)))
    }
  }
  # glmmTMB, correlation held at the package's limit value
  m <- q(glmmTMB::glmmTMB(y ~ x + (x | g), data = d, family = binomial()))
  th <- m$fit$par[names(m$fit$par) == "theta"]
  cat("  glmmTMB free fit theta", paste(signif(th, 7), collapse = " "),
      " nll", -as.numeric(logLik(m)), " frm nll", f$opt$objective, "\n")
  st <- list(theta = c(th[1:2], th[3]))
  m2 <- q(glmmTMB::glmmTMB(y ~ x + (x | g), data = d, family = binomial(),
                           start = st, map = list(theta = factor(c(1, 2, NA)))))
  sdr <- m2$sdr
  sv <- sqrt(diag(sdr$cov.fixed))
  cat("  glmmTMB, corr parameter held at", signif(th[3], 6), ": theta",
      paste(signif(m2$fit$par[names(m2$fit$par) == "theta"], 7), collapse = " "),
      " SE theta", paste(signif(sv[names(sv) == "theta"], 6), collapse = " "),
      " SE beta", paste(signif(sv[names(sv) == "beta"], 6), collapse = " "), "\n")
}
cat("BERRS DONE\n")
