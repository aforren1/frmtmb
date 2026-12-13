# Lane dcert (design round d089), punch round 1, R3 continued: a winning
# refit of frmtmb.latent::hmm_starts() that raises a condition, and
# whether that condition reaches the caller of hmm_starts(). Two arms on
# probe D4 of frmtmb.latent's test-hmm-starts.R (see dev/dcert-repro.R):
#   h3     a grouping factor of 3 levels with no effect added to the first
#          state mean, so a fit can end with that sd at its boundary;
#   tight  the D4 model fitted with frmtmb_control(grad_tol = 1e-9), so
#          check_convergence() warns where hmm_starts()'s own relative
#          test (default 1e-3) calls the refit converged.
# Each refit is then run again alone, from the same start, so that its own
# conditions can be seen.
# Run from the worktree root:  Rscript dev/dcert-repro-hmm.R
# copied from frmtmb-wt-dcert/dev/dcert-repro-hmm.R; HMMST_LIB, when set,
# goes ahead of the base build (the "after" arm)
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

grab <- function(expr) {
  w <- list(); m <- list()
  v <- withCallingHandlers(expr,
    warning = function(x) {
      w[[length(w) + 1L]] <<- x; invokeRestart("muffleWarning")
    },
    message = function(x) {
      m[[length(m) + 1L]] <<- x; invokeRestart("muffleMessage")
    })
  list(value = v, w = w, m = m)
}
cls <- function(L) paste(vapply(L, function(x) class(x)[1L], ""),
                         collapse = ",")
said <- function(r) paste0("w=[", cls(r$w), "] m=[", cls(r$m), "]")
lost_of <- function(f) {
  an <- f$cache$se_fit_an %||% f$cache$se_analysis
  l <- an$lost
  if (!length(l)) return("none")
  paste(sort(unique(unname(l))), collapse = "/")
}
code9 <- function(par, fn, gr, lower, upper, control) {
  o <- stats::nlminb(par, fn, gr, lower = lower, upper = upper,
                     control = list(iter.max = 1000, eval.max = 2000))
  list(par = o$par, objective = o$objective, convergence = 1L,
       message = "function evaluation limit reached without convergence (9)")
}
cat("\n== R3 hmm_starts() and the winning refit's conditions\n")
d4_data <- function() {
  # probe D4 of test-hmm-starts.R, as written there
  set.seed(2026)
  K <- 2L
  N <- 25L
  Tg <- 30L
  G <- matrix(c(0.85, 0.15, 0.20, 0.80), 2, 2, byrow = TRUE)
  mu <- c(0, 3)
  sg <- c(0.6, 0.6)
  sd_b <- c(0.7, 0.5)
  stat <- local({
    A <- rbind(t(diag(K) - G), 1)
    drop(qr.solve(A, c(rep(0, K), 1)))
  })
  b <- cbind(stats::rnorm(N, 0, sd_b[1L]), stats::rnorm(N, 0, sd_b[2L]))
  d <- do.call(rbind, lapply(seq_len(N), function(g) {
    s <- integer(Tg)
    s[1L] <- sample.int(K, 1L, prob = stat)
    for (t in seq_len(Tg - 1L)) {
      s[t + 1L] <- sample.int(K, 1L, prob = G[s[t], ])
    }
    data.frame(ID = g, t = seq_len(Tg),
               y = stats::rnorm(Tg, mu[s] + b[g, s], sg[s]))
  }))
  d$gf <- factor(d$ID)
  d
}
d3 <- d4_data()
set.seed(99)
d3$h3 <- factor(sample(1:3, nrow(d3), TRUE))
fam3 <- hmm(K = 2, gaussian(), time = t, group = ID, init = "stationary")
arms <- list(
  h3 = list(fo = bf(y ~ 1 + (1 | gf) + (1 | h3), mu2 ~ 1 + (1 | gf)),
            ctl = frmtmb_control()),
  tight = list(fo = bf(y ~ 1 + (1 | gf), mu2 ~ 1 + (1 | gf)),
               ctl = frmtmb_control(grad_tol = 1e-9)))
for (a in names(arms)) {
  r0 <- grab(frm(arms[[a]]$fo, family = fam3, data = d3,
                 control = arms[[a]]$ctl))
  fit3 <- r0$value
  cat("\n--", a, "\noriginal fit:", said(r0), " logLik",
      format(as.numeric(logLik(fit3)), digits = 10), "\n")
  rs <- grab(hmm_starts(fit3, n = 6, jitter = 2, seed = 4101))
  ms <- rs$value
  cat("hmm_starts() call:", said(rs), "\n")
  # each condition the call raised: its classes and the refits it names
  for (x in c(rs$w, rs$m)) {
    cat("   class:", paste(class(x), collapse = ","), " refits:",
        paste(x$refits, collapse = ","), "\n")
  }
  print(ms$table[, intersect(c("start", "logLik", "grad_rel", "status",
                               "conditions"), names(ms$table))])
  won <- !identical(ms$best, fit3)
  cat("a refit won:", won, " best logLik",
      format(as.numeric(logLik(ms$best)), digits = 10),
      " best_start", if (is.null(ms$best_start)) "absent" else ms$best_start,
      "\n")
  if (won) {
    rb <- grab(eval(ms$best$call, envir = environment()))
    cat("the winning call evaluated again:", said(rb), " logLik",
        format(as.numeric(logLik(rb$value)), digits = 10), "\n")
    for (x in c(rb$w, rb$m)) {
      cat("  ", class(x)[1L], ":", substr(conditionMessage(x), 1L, 140L),
          "\n")
    }
  }
  # each refit run again outside hmm_starts(), from the same jittered
  # start: the same draws (hmm_starts() sets the seed, then draws
  # rnorm(length(par), 0, jitter * scale) per refit) through its own
  # internal helpers, so each row's logLik must match the table above
  par <- fit3$opt$par
  sc <- frmtmb.latent:::hmm_starts_scale(fit3)
  set.seed(4101)
  for (i in 1:6) {
    v <- as.numeric(par) + stats::rnorm(length(par), 0, 2 * sc$s)
    st <- frmtmb.latent:::hmm_starts_relist(fit3, v)
    ri <- grab(stats::update(fit3, start = st, se = FALSE))
    cat(sprintf("  refit %d alone: logLik %.6f (table %.6f) %s\n", i,
                as.numeric(logLik(ri$value)), ms$table$logLik[i + 1L],
                said(ri)))
  }
}
cat("done\n")
