# Lane hmmst, punch list F1/F2: probe D4 at frmtmb_control(grad_tol = 1e-9),
# hmm_starts(n = 3, jitter = 2, seed = 2), over 20 ulp draws of y
# (y * (1 + 2e-15 k)). Per draw: the refits' logLik and status, whether
# a warned refit is the only fit at the best optimum (the case the old
# rule loses), and the invariant
#   logLik($best) >= max(logLik of the original and the rows that pass
#                        the gradient test) - mode_tol.
# HMMST_LIB, when set, goes ahead of rellib-r29.
#   Rscript dev/hmmst-measure-f2.R
.libPaths(c(if (nzchar(Sys.getenv("HMMST_LIB"))) Sys.getenv("HMMST_LIB"),
            "C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({
  library(frmtmb)
  library(frmtmb.latent)
})
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
cat("frmtmb.latent", format(packageVersion("frmtmb.latent")),
    find.package("frmtmb.latent"), "\n")
d4_data <- function() {
  set.seed(2026)
  K <- 2L; N <- 25L; Tg <- 30L
  G <- matrix(c(0.85, 0.15, 0.20, 0.80), 2, 2, byrow = TRUE)
  mu <- c(0, 3); sg <- c(0.6, 0.6); sd_b <- c(0.7, 0.5)
  stat <- local({
    A <- rbind(t(diag(K) - G), 1)
    drop(qr.solve(A, c(rep(0, K), 1)))
  })
  b <- cbind(stats::rnorm(N, 0, sd_b[1L]), stats::rnorm(N, 0, sd_b[2L]))
  d <- do.call(rbind, lapply(seq_len(N), function(g) {
    s <- integer(Tg)
    s[1L] <- sample.int(K, 1L, prob = stat)
    for (t in seq_len(Tg - 1L)) s[t + 1L] <- sample.int(K, 1L, prob = G[s[t], ])
    data.frame(ID = g, t = seq_len(Tg),
               y = stats::rnorm(Tg, mu[s] + b[g, s], sg[s]))
  }))
  d$gf <- factor(d$ID)
  d
}
fam <- hmm(K = 2, gaussian(), time = t, group = ID, init = "stationary")
fo <- bf(y ~ 1 + (1 | gf), mu2 ~ 1 + (1 | gf))
ctl <- frmtmb_control(grad_tol = 1e-9)
d0 <- d4_data()
t0 <- proc.time()[["elapsed"]]
n_inv <- 0L; n_teeth <- 0L
for (k in 0:19) {
  dk <- d0
  dk$y <- dk$y * (1 + 2e-15 * k)
  fit <- suppressWarnings(frm(fo, family = fam, data = dk, control = ctl))
  ms <- suppressWarnings(suppressMessages(
    hmm_starts(fit, n = 3, jitter = 2, seed = 2L)))
  tb <- ms$table
  pass <- tb$status %in% c("original", "converged", "warned")
  top <- max(tb$logLik[pass])
  near <- pass & tb$logLik >= top - ms$mode_tol
  teeth <- !near[1L] && !any(near & tb$status == "converged")
  bll <- as.numeric(logLik_penalized(ms$best))
  inv <- bll >= top - ms$mode_tol
  n_inv <- n_inv + inv
  n_teeth <- n_teeth + teeth
  cat(sprintf("draw %2d logLik=[%s] status=[%s] best=%.6f best_start=%s warned_only_at_top=%s invariant=%s\n",
              k, paste(sprintf("%.6f", tb$logLik[-1L]), collapse = ","),
              paste(tb$status[-1L], collapse = ","), bll,
              if (is.null(ms$best_start)) "absent" else ms$best_start,
              teeth, inv))
}
cat(sprintf("invariant held on %d of 20; a warned refit alone at the best optimum on %d of 20; %.1f s\n",
            n_inv, n_teeth, proc.time()[["elapsed"]] - t0))
cat("\nprint() of the last draw's result:\n")
print(ms)
