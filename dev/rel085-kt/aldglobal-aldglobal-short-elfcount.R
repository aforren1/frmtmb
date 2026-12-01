# rel085 key-table copy (lane aldglobal) of dev/reviews/aldglobal-short-elfcount.R.
# Edits to the lane script (paths, libraries and the lib: line only;
# every computation, seed and design is unchanged):
#   - source(): dev/reviews/aldglobal-review-common.R -> dev/rel085-kt/aldglobal-aldglobal-review-common.R
# ----- original script follows -----
# Short review of aldglobal fix round 1, item 3: the valley gate of the
# sawtooth scan, on the reviewer's own seeds (20270000 + s, s = 1..10;
# the lane used 20261113 + s). Designs as dev/aldglobal-elfcount.R (g4,
# g10, g2, al4 at quantile 0.5, g4 at 0.9). For each fit: the final
# build's verdict (warned, code), the two reference profiles of
# dev/aldglobal-elfcount2.R (offsets -3..8 and -1.25..1.25, others
# re-optimized; not points the scan reads), and an emulation of the
# first build's scan (held line -1.5..1.5 by 0.025; the 4 re-optimized
# points always when the held line found nothing), recording which part
# found the point, so other gates can be judged from this log.
#   Rscript dev/reviews/aldglobal-short-elfcount.R "<smoothings>"
a <- commandArgs(TRUE)
lib_arg <- "lane"
hs <- eval(parse(text = a[1]))
source("dev/rel085-kt/aldglobal-aldglobal-review-common.R")
ns <- asNamespace("frmtmb")
mk_data <- function(seed, design) {
  set.seed(seed)
  gs <- switch(design, g4 = 4, al4 = 4, g10 = 10, g2 = 2)
  n <- if (design == "g10") 100 else 80
  d <- data.frame(x = rnorm(n), g = factor(rep(seq_len(n / gs), each = gs)))
  u <- rnorm(n / gs, 0, 0.7)[as.integer(d$g)]
  e <- if (design == "al4") {
    p <- 0.3; v <- rexp(n); w <- rexp(n)
    0.5 * (v / p - w / (1 - p))
  } else rnorm(n)
  d$y <- 1 + 0.5 * d$x + u + e
  d
}
profile_sd <- function(fit, offsets) {
  obj <- fit$obj
  par <- fit$opt$par
  it <- which(names(par) == "theta")[1L]
  vapply(offsets, function(k) {
    f <- function(p) {
      full <- par
      full[-it] <- p
      full[it] <- par[it] + k
      v <- obj$fn(full)
      if (!is.finite(v)) 1e10 else v
    }
    o <- nlminb(par[-it], f, control = list(iter.max = 300, eval.max = 600))
    -o$objective
  }, 0)
}
# the first build's scan, its parts kept apart: gains (fit objective
# minus the point's) of the old held line, the new held line, and each
# re-optimized offset
old_scan <- function(fit, tol = 1e-3) {
  obj <- fit$obj
  par <- fit$opt$par
  j <- which(names(par) == "theta")[1L]
  saved <- ns$obj_state_save(obj)
  on.exit(ns$obj_state_restore(obj, saved))
  fn <- function(q) {
    v <- tryCatch(ns$se_quiet(obj$fn(q)), error = function(e) NA_real_)
    if (is.finite(v)) v else NA_real_
  }
  f0 <- fn(par)
  held <- function(ks) {
    vapply(ks, function(k) { q <- par; q[j] <- par[j] + k; f0 - fn(q) }, 0)
  }
  ho <- held(seq(-1.5, 1.5, by = 0.025))
  t0 <- proc.time()[["elapsed"]]
  ro <- vapply(c(-1, -0.5, 0.5, 1), function(k) {
    q <- par; q[j] <- par[j] + k
    f <- function(p) { q[-j] <- p; v <- fn(q); if (is.finite(v)) v else Inf }
    gr <- function(p) {
      q[-j] <- p
      g <- tryCatch(drop(ns$se_quiet(obj$gr(q)))[-j], error = function(e) NULL)
      if (is.null(g) || !all(is.finite(g))) rep(NaN, length(p)) else g
    }
    o <- tryCatch(ns$se_quiet(stats::nlminb(par[-j], f, gr,
                                            control = list(iter.max = 100))),
                  error = function(e) NULL)
    if (is.null(o)) return(NA_real_)
    q[-j] <- o$par
    f0 - fn(q)
  }, 0)
  t_re <- proc.time()[["elapsed"]] - t0
  list(held_old = max(ho, na.rm = TRUE), reopt = ro, t_re = t_re,
       old_found = max(ho, na.rm = TRUE) > tol ||
         max(ro, na.rm = TRUE) > tol)
}
combos <- list(c("g4", 0.5), c("g10", 0.5), c("g2", 0.5), c("al4", 0.5),
               c("g4", 0.9))
res <- NULL
for (h in hs) for (cb in combos) for (s in 1:10) {
  d <- mk_data(20270000 + s, cb[1])
  fo <- bf(y ~ x + (1 | g), quantile = as.numeric(cb[2]))
  t0 <- proc.time()[["elapsed"]]
  r <- cap(frm(fo, family = quantile_elf(smoothing = h), data = d))
  tf <- proc.time()[["elapsed"]] - t0
  f <- r$v
  if (inherits(f, "error")) next
  ll <- as.numeric(logLik(f))
  g1 <- max(profile_sd(f, c(-3, -2, -1, -0.5, 0.5, 1, 2, 4, 8))) - ll
  g2 <- max(profile_sd(f, c(-1.25, -0.75, -0.25, 0.25, 0.75, 1.25))) - ll
  os <- old_scan(f)
  saw <- "frmtmb_laplace_sawtooth" %in% r$wc
  silent <- f$opt$convergence == 0 && !length(r$wc)
  cat(sprintf(paste0("h %.2f %-3s q %s seed %2d code %d saw %-5s gap10 %+.4f ",
                     "gap6 %+.4f | old: held %+.4f reopt %s found %-5s ",
                     "t_re %.2f | fit %.2f s\n"),
              h, cb[1], cb[2], s, f$opt$convergence, saw, g1, g2,
              os$held_old, paste(sprintf("%+.3f", os$reopt), collapse = " "),
              os$old_found, os$t_re, tf))
  res <- rbind(res, data.frame(h = h, gap = pmax(g1, g2), saw = saw,
                               silent = silent, old = os$old_found,
                               time = tf))
}
for (k in split(res, res$h)) {
  sh <- k$gap > 1e-3
  cat(sprintf(paste0("SUMMARY h %.2f: n %d | short %d | silent short (final) ",
                     "%d | warned %d (not short %d) | old scan found %d ",
                     "(short %d) | old found, final silent, short > 0.1: %d ",
                     "| median fit %.2f s\n"),
              k$h[1], nrow(k), sum(sh), sum(sh & k$silent), sum(k$saw),
              sum(k$saw & !sh), sum(k$old), sum(k$old & sh),
              sum(k$old & k$silent & k$gap > 0.1), median(k$time)))
}
cat("DONE\n")
