# Version 2 (the first, dev/parity3-skew-exactmax.R, ran 70 minutes on its
# first start at reltol 1e-10 and was stopped): a coarser step for the
# search, reltol 1e-8, a trace line per evaluation batch, and the alpha
# profile warm-started from one point to the next.
#
# Lane parity3, item 7075: the exact maximum of the marginal likelihood of
# skew_normal() + se(s, sigma = TRUE) + ar(t, g) (cov = FALSE), by the grid
# quadrature of dev/parity3-skew-grid.R, against frmtmb's Laplace fit.
#
# The optimizer reads the grid at step H_OPT on [-L_OPT, L_OPT]; its value
# at the end point is read again at step 0.01 on [-8, 8], and the gap
# between the two is the quadrature error the table carries. Two starts:
# frmtmb's estimates, and one moved off them.
#   Rscript dev/parity3-skew-exactmax.R > dev/parity3-out/skew-exactmax2.txt 2>&1
H_OPT <- as.numeric(Sys.getenv("PARITY3_HOPT", "0.05"))
L_OPT <- as.numeric(Sys.getenv("PARITY3_LOPT", "6"))
here <- "C:/Users/adf44/source/r/frmtmb-wt-parity3/dev"
src <- readLines(file.path(here, "parity3-skew-exact.R"))
cut <- grep("^dr_opt <- draws", src)
eval(parse(text = src[1:(cut - 1)]))
source(file.path(here, "parity3-skew-grid.R"))
cat("H_OPT", H_OPT, " L_OPT", L_OPT, "\n")
t0 <- proc.time()[[3]]
n_eval <- 0L
f_opt <- function(th) {
  v <- grid_ll(th, h = H_OPT, L = L_OPT)
  n_eval <<- n_eval + 1L
  if (n_eval %% 50L == 0L) {
    cat(sprintf("  eval %d: %.6f at %s
", n_eval, v,
                paste(signif(th, 5), collapse = " ")))
  }
  v
}
fine <- function(th) grid_ll(th, h = 0.01, L = 8)

cat(sprintf("at frmtmb's fit: grid(H_OPT) %.8f, grid(0.01) %.8f, Laplace %.8f\n",
            f_opt(th_f), fine(th_f), laplace_ll(th_f)))
starts <- list(frmtmb = th_f,
               moved = th_f + c(0.1, -0.05, 0.3, -28, -0.2, 0.2))
res <- list()
for (nm in names(starts)) {
  op <- optim(starts[[nm]], f_opt, method = "BFGS",
              control = list(fnscale = -1, reltol = 1e-8, maxit = 150,
                             ndeps = rep(1e-4, 6)))
  res[[nm]] <- op
  cat(sprintf("\nexact maximum from the %s start: %.8f (code %d, %d evals)\n",
              nm, op$value, op$convergence, op$counts[[1]]))
  print(op$par, digits = 8)
}
best <- res[[which.max(vapply(res, `[[`, 0, "value"))]]
ex_e <- fine(best$par)
lap_e <- laplace_ll(best$par)
ex_f <- fine(th_f)
cat(sprintf(paste0("\nexact (h = 0.01) at the exact maximum %.8f; at ",
                   "frmtmb's fit %.8f; gain %.6f\n"),
            ex_e, ex_f, ex_e - ex_f))
cat(sprintf("Laplace at the exact maximum %.8f; Laplace minus exact %.6f\n",
            lap_e, lap_e - ex_e))
cat(sprintf("Laplace at frmtmb's fit %.8f; Laplace minus exact %.6f\n",
            laplace_ll(th_f), laplace_ll(th_f) - ex_f))
cat(sprintf("quadrature error at the maximum: grid(H_OPT) minus grid(0.01) %.3g\n",
            best$value - ex_e))

nat <- function(th) {
  p <- unpack(th)
  c(b0 = p$beta[1], b1 = p$beta[2], sigma = p$sigma, alpha = p$alpha,
    sderr = p$sderr, ar = p$ar)
}
tab <- rbind(laplace = nat(th_f), exact = nat(best$par),
             do.call(rbind, lapply(res, function(o) nat(o$par))))
cat("\nestimates, natural scale (rows: frmtmb's Laplace fit, the exact ",
    "maximum, then each start's end):\n", sep = "")
print(signif(tab, 6))
cat("\nexact minus Laplace, in frmtmb's standard errors:\n")
print(signif((nat(best$par) - nat(th_f)) / unlist(fr$se), 3))
cat("log(sderr):", signif(best$par[5] - th_f[5], 4), " ar:",
    signif(nat(best$par)[["ar"]] - nat(th_f)[["ar"]], 4), "\n")

# the exact profile over alpha, the other five at their maximum, beside
# the Laplace value at the same point
warm <- best$par[-4]
prof <- t(vapply(c(32, 16, 8, 4, 2, 1, 0.5, 0), function(a) {
  fx <- function(t5) f_opt(append(t5, a, after = 3))
  o <- optim(warm, fx, method = "BFGS",
             control = list(fnscale = -1, reltol = 1e-8, maxit = 100,
                            ndeps = rep(1e-4, 5)))
  warm <<- o$par
  th <- append(o$par, a, after = 3)
  c(alpha = a, exact = o$value, laplace = laplace_ll(th),
    sderr = exp(th[5]), ar = tanh(th[6]))
}, numeric(5)))
cat("\nprofile over alpha (exact at step H_OPT):\n")
print(round(prof, 4))
cat("\nelapsed", round(proc.time()[[3]] - t0), "s\n")
saveRDS(list(best = best, res = res, prof = prof, ex_e = ex_e, ex_f = ex_f),
        file.path(here, "parity3-out", "skew-exactmax2.rds"))
