# Lane nlpole fix round 3: why nl_rows_refit() stops short on pair-same
# seed 7005 (the short check's finding 3). For the refit of the kept fit
# without row 24: each nlminb run's end, message and evaluations, with
# the default control and with a larger budget.
#   Rscript dev/nlpole-probe9.R
source("dev/reviews/nlpole-review-common.R")
f_cab <- bf(y ~ c + a / (x + b), c + a + b ~ 1, nl = TRUE)
cap <- NULL
suppressMessages(trace("nl_pole_carried", tracer = quote({
  cap <<- list(f0 = fit0, f1 = fit1, resp = resp, ck = ck, fr = frame)
}), print = FALSE, where = ns))
probe <- function(seed, rows, k, amt) {
  set.seed(seed)
  x <- runif(400, 0, 4)
  y <- 2 + 0.5 / (x + 0.5) + rnorm(400, 0, 0.2)
  kk <- order(x)[k]
  cat(sprintf("seed %d moved rows %s (x %s)\n", seed,
              paste(kk, collapse = ","),
              paste(signif(x[kk], 6), collapse = ",")))
  y[kk] <- y[kk] + amt
  cap <<- NULL
  r <- suppressWarnings(suppressMessages(frm(f_cab,
                                             data = data.frame(x = x, y = y))))
  ck <- cap$ck
  pc <- ns$nl_pole_carried(cap$f0, cap$f1, cap$resp, ck, cap$fr)
  cat(sprintf("seed %d carried rows %s (x %s) lead %s\n", seed,
              paste(pc$rows, collapse = ","),
              paste(signif(x[pc$rows], 6), collapse = ","),
              format(pc$lead)))
  for (nm in c("f1", "f0")) {
    fit <- cap[[nm]]
    keep <- setdiff(seq_len(400), rows)
    wl <- ns$nl_pole_walls(cap$fr, ck$lp, fit$estimates, ck$par, ck$at,
                           ck$dens)
    c0 <- fit$estimates[[ck$par]][ck$at]
    pc <- ns$nl_kept_piece(wl, c0, keep)
    f <- function(p) {
      l <- ns$nl_row_loglik_at(fit, cap$resp, ns$nl_par_est(fit, p))
      v <- if (is.null(l)) Inf else -sum(l[keep])
      if (is.finite(v)) v else Inf
    }
    p0 <- fit$opt$par
    bx <- ns$fit_outer_box(fit)
    lo <- rep_len(bx$lower, length(p0)); hi <- rep_len(bx$upper, length(p0))
    fin <- pc[is.finite(pc)]
    in_by <- 1e-6 * if (length(fin) == 2L) diff(pc) else max(1, abs(fin))
    if (is.finite(pc[1L])) lo[ck$j] <- max(lo[ck$j], pc[1L] + in_by)
    if (is.finite(pc[2L])) hi[ck$j] <- min(hi[ck$j], pc[2L] - in_by)
    cat(sprintf("seed %d %s rows %s piece %s start %s ll0 %.4f\n", seed, nm,
                paste(rows, collapse = ","), paste(signif(pc, 7),
                                                   collapse = " "),
                paste(signif(p0, 6), collapse = " "), -f(p0)))
    for (ctl in list(list(), list(eval.max = 2000, iter.max = 1000))) {
      p <- p0
      for (run in 1:4) {
        o <- nlminb(p, f, lower = lo, upper = hi, control = ctl)
        cat(sprintf("  ctl %s run %d ll %.4f it %d ev %d msg %s end %s\n",
                    if (length(ctl)) "big" else "def", run, -o$objective,
                    o$iterations, o$evaluations[[1]], o$message,
                    paste(signif(o$par, 6), collapse = " ")))
        p <- o$par
      }
    }
  }
}
probe(7005, 24, 200:201, 8)
probe(7004, 248, 200:201, 8)
probe(7101, c(304, 372), 200:201, c(8, -8))
cat("DONE\n")
