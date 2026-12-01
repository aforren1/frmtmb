# rel085 key-table copy (lane nlpole) of dev/reviews/nlpole-short2-carried2.R.
# Edits to the lane script (paths, libraries and the lib: line only;
# every computation, seed and design is unchanged):
#   - source(): dev/reviews/nlpole-review-common.R -> dev/rel085-kt/nlpole-nlpole-review-common.R
# ----- original script follows -----
# Second short check of lane nlpole (fix round 2): the refit test of
# nl_pole_carried(). For every kept gap fit: the package's verdict, the
# top rows, whether they bound the pole's gap, the lead without them by
# the package's nl_rows_refit() and by a thorough refit (nlminb restarted
# from its own end and from 3 jittered starts, the same box and piece),
# and the time of nl_pole_carried().
#   Rscript dev/reviews/nlpole-short2-carried2.R <sections>
args <- commandArgs(trailingOnly = TRUE)
secs <- strsplit(args[1], ",")[[1]]
source("dev/rel085-kt/nlpole-nlpole-review-common.R")
f_ab <- bf(y ~ a / (x + b), a + b ~ 1, nl = TRUE)
f_cab <- bf(y ~ c + a / (x + b), c + a + b ~ 1, nl = TRUE)
cap <- NULL; tc <- NA_real_
suppressMessages(trace("nl_pole_carried",
  tracer = quote({
    cap <<- list(f0 = fit0, f1 = fit1, resp = resp, ck = ck, fr = frame)
    t0c <<- proc.time()[[3]]
  }),
  exit = quote(tc <<- proc.time()[[3]] - t0c),
  print = FALSE, where = ns))
# nl_rows_refit() with restarts: its own end, and 3 jittered starts
thorough <- function(fit, resp, keep, j, piece) {
  f <- function(p) {
    l <- ns$nl_row_loglik_at(fit, resp, ns$nl_par_est(fit, p))
    v <- if (is.null(l)) Inf else -sum(l[keep])
    if (is.finite(v)) v else Inf
  }
  p0 <- fit$opt$par
  bx <- ns$fit_outer_box(fit)
  lo <- rep_len(bx$lower, length(p0)); hi <- rep_len(bx$upper, length(p0))
  fin <- piece[is.finite(piece)]
  in_by <- 1e-6 * if (length(fin) == 2L) diff(piece) else max(1, abs(fin))
  if (is.finite(piece[1L])) lo[j] <- max(lo[j], piece[1L] + in_by)
  if (is.finite(piece[2L])) hi[j] <- min(hi[j], piece[2L] - in_by)
  best <- -f(p0); pb <- p0
  st <- list(p0)
  set.seed(1)
  for (k in 1:3) {
    q <- p0 + rnorm(length(p0), 0, 0.05 * pmax(abs(p0), 0.1))
    q[j] <- min(max(q[j], lo[j]), hi[j])
    st[[length(st) + 1L]] <- q
  }
  for (s in st) for (rep in 1:2) {
    o <- tryCatch(stats::nlminb(s, f, lower = lo, upper = hi,
                                control = list(eval.max = 2000,
                                               iter.max = 1000)),
                  error = function(e) NULL)
    if (is.null(o) || !is.finite(o$objective)) break
    if (-o$objective > best) { best <- -o$objective; pb <- o$par }
    s <- o$par
  }
  best
}
judge <- function(tag, r) {
  if (iserr(r)) return(cat("J", tag, "ERROR", r$msg, "\n"))
  kept <- "frmtmb_nl_pole_start" %in% attr(r, "m")
  warned <- "frmtmb_nl_pole_carried" %in% attr(r, "w")
  line <- sprintf("J %s | kept %s warned %s | ll %.4f | carried time %s",
                  tag, kept, warned, ll(r),
                  if (is.na(tc)) "-" else sprintf("%.2f", tc))
  if (!kept || is.null(cap)) return(cat(line, "\n"))
  ck <- cap$ck; fr <- cap$fr
  l0 <- ns$nl_row_loglik(cap$f0, cap$resp)
  l1 <- ns$nl_row_loglik(cap$f1, cap$resp)
  if (is.null(l0) || is.null(l1)) return(cat(line, "| no row ll\n"))
  d <- l1 - l0; o <- order(d, decreasing = TRUE)
  wl <- ns$nl_pole_walls(fr, ck$lp, cap$f1$estimates, ck$par, ck$at,
                         ck$dens)
  wl0 <- ns$nl_pole_walls(fr, ck$lp, cap$f0$estimates, ck$par, ck$at,
                          ck$dens)
  bound <- unique(unlist(lapply(wl, function(x) x$bound)))
  c1 <- cap$f1$estimates[[ck$par]][ck$at]
  c0 <- cap$f0$estimates[[ck$par]][ck$at]
  x <- fr$data$x %||% r$data$x
  cat(sprintf(paste0("%s | gain %.3f | pole %.6f | top rows %s (x %s, gain",
                     " %s) | bound %s\n"),
              line, sum(d), -c1, paste(o[1:3], collapse = ","),
              paste(signif(r$data$x[o[1:3]], 6), collapse = ","),
              paste(signif(d[o[1:3]], 4), collapse = ","),
              paste(bound, collapse = ",")))
  for (k in 1:2) {
    s <- o[seq_len(k)]
    keep <- setdiff(seq_along(d), s)
    p1 <- ns$nl_kept_piece(wl, c1, keep); p0 <- ns$nl_kept_piece(wl0, c0, keep)
    a1 <- ns$nl_rows_refit(cap$f1, cap$resp, keep, ck$j, p1)
    a0 <- ns$nl_rows_refit(cap$f0, cap$resp, keep, ck$j, p0)
    b1 <- thorough(cap$f1, cap$resp, keep, ck$j, p1)
    b0 <- thorough(cap$f0, cap$resp, keep, ck$j, p0)
    cat(sprintf(paste0("   without top %d (bound %s): lead pkg %.4f ",
                       "(%.4f - %.4f) | thorough %.4f (%.4f - %.4f)\n"),
                k, all(s %in% bound), a1 - a0, a1, a0, b1 - b0, b1, b0))
  }
  for (w in attr(r, "wt")) if (grepl("carried by", w)) {
    cat("   WARN:", w, "\n")
  }
}
go <- function(tag, d, form, fam = gaussian()) {
  cap <<- NULL; tc <<- NA_real_
  t0 <- proc.time()[[3]]
  r <- tt(frm(form, data = d, family = fam))
  el <- proc.time()[[3]] - t0
  judge(sprintf("%s | frm %.2f s", tag, el), r)
}
base_y <- function(x) 2 + 0.5 / (x + 0.5)
if ("pair" %in% secs) {
  # two adjacent rows moved the same way (a double entry error)
  for (s in 1:5) {
    set.seed(7000 + s)
    x <- runif(400, 0, 4)
    y <- base_y(x) + rnorm(400, 0, 0.2)
    k <- order(x)[200:201]
    y[k] <- y[k] + 8
    go(sprintf("PAIRSAME %d", s), data.frame(x = x, y = y), f_cab)
  }
  # two adjacent rows moved opposite ways
  for (s in 1:3) {
    set.seed(7100 + s)
    x <- runif(400, 0, 4)
    y <- base_y(x) + rnorm(400, 0, 0.2)
    k <- order(x)[200:201]
    y[k] <- y[k] + c(8, -8)
    go(sprintf("PAIROPP %d", s), data.frame(x = x, y = y), f_cab)
  }
  # one outlier at the edge of the data
  for (s in 1:3) {
    set.seed(7200 + s)
    x <- runif(400, 0, 4)
    y <- base_y(x) + rnorm(400, 0, 0.2)
    k <- order(x)[2]
    y[k] <- y[k] + 8
    go(sprintf("EDGE %d", s), data.frame(x = x, y = y), f_cab)
  }
}
if ("t2" %in% secs) for (s in c(1, 11)) {
  set.seed(2000 + s)
  x <- runif(1000, 0, 4)
  y <- 2 + 0.5 / (x + 0.5) + 0.2 * rt(1000, 2)
  go(sprintf("T2 %d", s), data.frame(x = x, y = y), f_cab)
}
if ("five" %in% secs) {
  for (h in seq(0.2, 1.6, by = 0.02)) {
    set.seed(13)
    x <- runif(2000, 0, 4)
    x <- x[abs(x - 2) > h][seq_len(60)]
    hs <- ns$nl_pole_holes(sort(unique(-x)))
    if (!is.null(hs) && any(hs[, "lo"] < -2 & hs[, "hi"] > -2)) break
  }
  cat(sprintf("loose60 hole: rows below %.4f, above %.4f\n",
              max(x[x < 2]), min(x[x > 2])))
  for (s in c(501, 512, 514, 518, 513)) {
    set.seed(s)
    go(sprintf("LOOSE60 %d", s),
       data.frame(x = x, y = 0.2 / (x - 2) + rnorm(60, 0, 2)), f_ab)
  }
  set.seed(15000 + 2)
  x <- runif(15, 0, 4)
  go("DENSE15 sd1 2", data.frame(x = x, y = 1 / (x - 2) + rnorm(15, 0, 1)),
     f_ab)
}
if ("cost" %in% secs) {
  for (s in 1:3) {
    set.seed(s)
    x <- runif(400, 0, 4)
    go(sprintf("DENSE %d", s),
       data.frame(x = x, y = 1 / (x - 2) + rnorm(400, 0, 0.2)), f_ab)
  }
  for (s in c(1, 2, 4)) {
    set.seed(100 + s)
    x <- runif(400, 0, 4)
    y <- base_y(x) + rnorm(400, 0, 0.2)
    k <- order(x)[200]
    y[k] <- y[k] + c(8, 8, 4, 15)[s]
    go(sprintf("OUTLIER %d", s), data.frame(x = x, y = y), f_cab)
  }
  for (s in c(2, 3, 5, 16)) {
    set.seed(2000 + s)
    x <- runif(1000, 0, 4)
    y <- 2 + 0.5 / (x + 0.5) + 0.2 * rt(1000, 2)
    go(sprintf("T2 %d", s), data.frame(x = x, y = y), f_cab)
  }
}
cat("DONE\n")
