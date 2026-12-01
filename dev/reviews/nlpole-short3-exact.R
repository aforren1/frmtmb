# Third short check of lane nlpole (all 12 loose60 warnings): seeds 501 and 530, where frm()
# on the data less the named rows, from the kept fit's estimates, still
# leads. Package refits (nl_rows_refit) against frm() refits: values,
# ends, and the kept piece.
setwd("C:/Users/adf44/source/r/frmtmb-wt-nlpole")
source("dev/reviews/nlpole-review-common.R")
f_ab <- bf(y ~ a / (x + b), a + b ~ 1, nl = TRUE)
cap <- NULL; res <- NULL
suppressMessages(trace("nl_pole_carried",
  tracer = quote(cap <<- list(f0 = fit0, f1 = fit1, resp = resp, ck = ck,
                              fr = frame)),
  exit = quote(res <<- returnValue()), print = FALSE, where = ns))
for (h in seq(0.2, 1.6, by = 0.02)) {
  set.seed(13)
  x <- runif(2000, 0, 4)
  x <- x[abs(x - 2) > h][seq_len(60)]
  hs <- ns$nl_pole_holes(sort(unique(-x)))
  if (!is.null(hs) && any(hs[, "lo"] < -2 & hs[, "hi"] > -2)) break
}
prof <- function(x, y, b) { z <- 1 / (x + b); a <- sum(y * z) / sum(z^2); n <- length(y); -n / 2 * (log(2 * pi * sum((y - a * z)^2) / n) + 1) }
pmax_in <- function(x, y, p) { lo <- if (is.finite(p[1])) p[1] else -50; hi <- if (is.finite(p[2])) p[2] else 50; w <- sort(-x); w <- w[w > lo & w < hi]; e <- c(lo, w, hi); best <- -Inf; for (i in seq_len(length(e) - 1)) { o <- optimize(function(b) prof(x, y, b), c(e[i], e[i + 1]), maximum = TRUE, tol = 1e-12); best <- max(best, o$objective) }; best }
for (s in c(501, 504, 506, 508, 509, 511, 512, 514, 515, 517, 518, 530)) {
  set.seed(s)
  d <- data.frame(x = x, y = 0.2 / (x - 2) + rnorm(60, 0, 2))
  r <- suppressWarnings(suppressMessages(frm(f_ab, data = d)))
  ck <- cap$ck; fr <- cap$fr; rows <- res$rows
  keep <- setdiff(seq_len(60), rows)
  wl <- ns$nl_pole_walls(fr, ck$lp, cap$f1$estimates, ck$par, ck$at, ck$dens)
  wl0 <- ns$nl_pole_walls(fr, ck$lp, cap$f0$estimates, ck$par, ck$at,
                          ck$dens)
  c1 <- cap$f1$estimates$beta[2]; c0 <- cap$f0$estimates$beta[2]
  p1 <- ns$nl_kept_piece(wl, c1, keep); p0 <- ns$nl_kept_piece(wl0, c0, keep)
  r1 <- ns$nl_rows_refit(cap$f1, cap$resp, keep, ck$j, p1)
  r0 <- ns$nl_rows_refit(cap$f0, cap$resp, keep, ck$j, p0)
  cat(sprintf("SEED %d rows %s | kept b %.6f piece %.6f %.6f | beaten b %.6f piece %.6f %.6f\n",
              s, paste(rows, collapse = ","), c1, p1[1], p1[2], c0, p0[1],
              p0[2]))
  cat(sprintf("   package: kept %.4f at %s | beaten %.4f at %s | lead %.4f\n",
              r1, paste(signif(attr(r1, "par"), 7), collapse = " "), r0,
              paste(signif(attr(r0, "par"), 7), collapse = " "), r1 - r0))
  e1 <- pmax_in(x[keep], d$y[keep], p1); e0 <- pmax_in(x[keep], d$y[keep], p0)
  cat(sprintf("   EXACT profile max in piece: kept %.4f beaten %.4f lead %.4f | flips %s
", e1, e0, e1 - e0, e1 - e0 <= 0.01))
  dd <- d[keep, ]
  for (nm in c("f1", "f0")) {
    g <- suppressWarnings(suppressMessages(
      frm(f_ab, data = dd, start = list(beta = cap[[nm]]$estimates$beta),
          control = frmtmb_control(nl_starts = FALSE))))
    cat(sprintf("   frm from %s: ll %.4f code %s beta %s\n", nm, ll(g),
                g$opt$convergence,
                paste(signif(g$estimates$beta, 7), collapse = " ")))
  }
}
cat("DONE\n")
