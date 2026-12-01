# rel085 key-table copy (lane aldglobal) of dev/aldglobal-elfcount.R.
# Edits to the lane script (paths, libraries and the lib: line only;
# every computation, seed and design is unchanged):
#   - source(): dev/aldglobal-common.R -> dev/rel085-kt/aldglobal-aldglobal-common.R (read by aldglobal-aldglobal-elfcount2.R)
# ----- original script follows -----
# Lane aldglobal, item 5381: how many quantile_elf() fits with (1 | g)
# stop below a higher point of their own Laplace profile in log sd, and
# which of them warn. 5449's designs as in dev/squant-re.R (g4, g10, g2,
# al4 at quantile 0.5; g4 at 0.9; seeds 20261114 to 20261123), the
# 10-point profile of that script (every other parameter re-optimized).
# "short" is a profile point above the fit by more than 1e-3.
#   Rscript dev/aldglobal-elfcount.R <base|lane> <smoothing values>
a <- commandArgs(TRUE)
lib_arg <- a[1]
hs <- eval(parse(text = a[2]))
source("dev/rel085-kt/aldglobal-aldglobal-common.R")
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
offsets <- c(-3, -2, -1, -0.5, 0.5, 1, 2, 4, 8)
combos <- list(c("g4", 0.5), c("g10", 0.5), c("g2", 0.5), c("al4", 0.5),
               c("g4", 0.9))
res <- NULL
for (h in hs) for (cb in combos) for (s in 1:10) {
  d <- mk_data(20261113 + s, cb[1])
  fo <- bf(y ~ x + (1 | g), quantile = as.numeric(cb[2]))
  t0 <- proc.time()[["elapsed"]]
  r <- cap(frm(fo, family = quantile_elf(smoothing = h), data = d))
  tf <- proc.time()[["elapsed"]] - t0
  f <- r$v
  if (inherits(f, "error")) {
    cat(sprintf("h %.2f %s q %s seed %d ERROR %s\n", h, cb[1], cb[2], s,
                conditionMessage(f)))
    next
  }
  ll <- as.numeric(logLik(f))
  pr <- profile_sd(f, offsets)
  gap <- max(pr) - ll
  cls <- unique(sub("^frmtmb_", "", r$wc))
  saw <- "laplace_sawtooth" %in% cls
  cat(sprintf(paste0("h %.2f %-3s q %s seed %2d code %d ll %.4f profile ",
                     "best %+.4f at %+.1f time %.2f | %s\n"),
              h, cb[1], cb[2], s, f$opt$convergence, ll, gap,
              offsets[which.max(pr)], tf, paste(cls, collapse = ",")))
  res <- rbind(res, data.frame(h = h, gap = gap, code = f$opt$convergence,
                               warned = length(cls) > 0, saw = saw,
                               time = tf))
}
for (k in split(res, res$h)) {
  sh <- k$gap > 1e-3
  cat(sprintf(paste0("SUMMARY h %.2f: n %d | short > 1e-3: %d (> 1e-4: %d) ",
                     "| short, code 0, no warning: %d | sawtooth warned: %d ",
                     "(short %d, not short %d) | max gap %.3f | median ",
                     "time %.2f max %.2f\n"),
              k$h[1], nrow(k), sum(sh), sum(k$gap > 1e-4),
              sum(sh & k$code == 0 & !k$warned), sum(k$saw),
              sum(k$saw & sh), sum(k$saw & !sh), max(k$gap),
              median(k$time), max(k$time)))
}
cat("DONE\n")
