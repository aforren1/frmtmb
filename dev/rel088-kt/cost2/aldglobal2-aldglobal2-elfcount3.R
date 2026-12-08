# Lane aldglobal2, item 4 (backlog 5929): the 150 stops of the earlier
# lane's count (dev/aldglobal-elfcount2.R at c5198119; designs g4, g10,
# g2, al4 at quantile 0.5 and g4 at 0.9, seeds 20261114 to 20261123,
# y ~ x + (1 | g)) and smoothing 1 beside them. Per fit: the route
# (quadrature or Laplace), code, warnings, time, the logLik against the
# exact marginal at the fit's parameters (each group's integral by
# integrate()), and two re-optimized profiles of the fit's own objective
# in the log group sd: offsets -3 to 8 and -1.25 to 1.25. "short" is a
# profile point above the fit by more than 1e-3.
#   Rscript dev/aldglobal2-elfcount3.R <base|lane> <smoothings> [mode]
#   mode: "auto" (no quadrature argument), "laplace" (quadrature = FALSE)
a <- commandArgs(TRUE)
lib_arg <- a[1]
hs <- eval(parse(text = a[2]))
mode <- if (length(a) >= 3) a[3] else "auto"
src <- readLines("dev/rel088-kt/cost2/aldglobal2-aldglobal2-elfquad.R")
cut <- grep("^combos <- ", src)
from <- grep("^source[(]", src)
eval(parse(text = src[from:(cut - 1L)]))
profile_sd <- function(fit, offsets) {
  obj <- fit$obj
  par <- fit$opt$par
  it <- which(names(par) == "theta")[1L]
  vapply(offsets, function(k) {
    f <- function(p) {
      full <- par
      full[-it] <- p
      full[it] <- par[it] + k
      v <- tryCatch(obj$fn(full), error = function(e) NA_real_)
      if (!is.finite(v)) 1e10 else v
    }
    o <- nlminb(par[-it], f, control = list(iter.max = 300, eval.max = 600))
    -o$objective
  }, 0)
}
off1 <- c(-3, -2, -1, -0.5, 0.5, 1, 2, 4, 8)
off2 <- c(-1.25, -0.75, -0.25, 0.25, 0.75, 1.25)
combos <- list(c("g4", 0.5), c("g10", 0.5), c("g2", 0.5), c("al4", 0.5),
               c("g4", 0.9))
res <- NULL
for (h in hs) for (cb in combos) for (s in 1:10) {
  d <- mk_data(20261113 + s, cb[1])
  qq <- as.numeric(cb[2])
  fo <- bf(y ~ x + (1 | g), quantile = qq)
  t0 <- proc.time()[["elapsed"]]
  r <- cap(if (mode == "laplace") {
    frm(fo, family = quantile_elf(smoothing = h), data = d,
        quadrature = FALSE)
  } else frm(fo, family = quantile_elf(smoothing = h), data = d))
  tf <- proc.time()[["elapsed"]] - t0
  f <- r$v
  if (inherits(f, "error")) {
    cat(sprintf("h %.2f %-3s q %s seed %2d ERROR %s\n", h, cb[1], cb[2], s,
                substr(conditionMessage(f), 1, 150)))
    next
  }
  ll <- as.numeric(logLik(f))
  g1 <- max(profile_sd(f, off1)) - ll
  g2 <- max(profile_sd(f, off2)) - ll
  ex <- tryCatch(exact_ll(f, d, qq, h), error = function(e) NA_real_)
  cls <- unique(sub("^frmtmb_", "", r$wc))
  quad <- isTRUE(f$quadrature)
  cat(sprintf(paste0("h %.2f %-3s q %s seed %2d quad %-5s code %d ll %.8f ",
                     "exact %.8f err %+.2e lsd %.6f gap10 %+.4f gap6 %+.4f ",
                     "time %.2f | %s\n"),
              h, cb[1], cb[2], s, quad, f$opt$convergence, ll, ex, ll - ex,
              f$opt$par[[which(names(f$opt$par) == "theta")[1L]]], g1, g2,
              tf, paste(cls, collapse = ",")))
  res <- rbind(res, data.frame(h = h, g = pmax(g1, g2), code =
                                 f$opt$convergence,
                               warned = length(cls) > 0,
                               saw = "laplace_sawtooth" %in% cls,
                               quad = quad, err = abs(ll - ex), time = tf))
}
for (k in split(res, res$h)) {
  sh <- k$g > 1e-3
  cat(sprintf(paste0("SUMMARY h %.2f: n %d | quadrature %d | short %d, ",
                     "silent %d | warned %d (sawtooth %d) | max |logLik - ",
                     "exact| %.2e | median time %.2f max %.2f\n"),
              k$h[1], nrow(k), sum(k$quad), sum(sh),
              sum(sh & k$code == 0 & !k$warned), sum(k$warned), sum(k$saw),
              max(k$err, na.rm = TRUE), median(k$time), max(k$time)))
}
cat("DONE\n")
