# Lane nlpole fix round 3: the rows the carried rule names, and where
# their walls lie. For each kept gap fit: the rows, the lead without
# them, the kept pole, and for each named row the number of other rows'
# walls between its wall and the kept coefficient (0: its wall bounds
# the pole's gap).
#   Rscript dev/nlpole-probe10.R <sections>   (loose, t2, pair)
args <- commandArgs(trailingOnly = TRUE)
secs <- strsplit(args[1], ",")[[1]]
source("dev/reviews/nlpole-review-common.R")
f_ab <- bf(y ~ a / (x + b), a + b ~ 1, nl = TRUE)
f_cab <- bf(y ~ c + a / (x + b), c + a + b ~ 1, nl = TRUE)
cap <- NULL
suppressMessages(trace("nl_pole_carried", tracer = quote({
  cap <<- list(f0 = fit0, f1 = fit1, resp = resp, ck = ck, fr = frame)
}), print = FALSE, where = ns))
between <- function(wl, c1, rows) {
  w <- wl[[1]]$wall_row
  vapply(rows, function(i) {
    lo <- min(w[i], c1); hi <- max(w[i], c1)
    sum(is.finite(w) & w > lo & w < hi)
  }, numeric(1))
}
go <- function(tag, d, form) {
  cap <<- NULL
  r <- tt(frm(form, data = d))
  if (iserr(r) || is.null(cap) ||
      !("frmtmb_nl_pole_start" %in% attr(r, "m"))) {
    return(cat("P", tag, "not kept\n"))
  }
  ck <- cap$ck
  pc <- ns$nl_pole_carried(cap$f0, cap$f1, cap$resp, ck, cap$fr)
  wl <- ns$nl_pole_walls(cap$fr, ck$lp, cap$f1$estimates, ck$par, ck$at,
                         ck$dens)
  c1 <- cap$f1$estimates[[ck$par]][ck$at]
  l0 <- ns$nl_row_loglik(cap$f0, cap$resp)
  l1 <- ns$nl_row_loglik(cap$f1, cap$resp)
  o <- order(l1 - l0, decreasing = TRUE)[1:2]
  cat(sprintf(paste0("P %s | warned %s | gain %.3f | pole %.5f | rows %s",
                     " (x %s) between %s | lead %s | top2 %s between %s\n"),
              tag, !is.null(pc), sum(l1 - l0), -c1,
              paste(pc$rows, collapse = ","),
              paste(signif(d$x[pc$rows], 6), collapse = ","),
              paste(between(wl, c1, pc$rows), collapse = ","),
              if (is.null(pc)) "-" else sprintf("%.4f", pc$lead),
              paste(o, collapse = ","),
              paste(between(wl, c1, o), collapse = ",")))
}
if ("loose" %in% secs) {
  for (h in seq(0.2, 1.6, by = 0.02)) {
    set.seed(13)
    x <- runif(2000, 0, 4)
    x <- x[abs(x - 2) > h][seq_len(60)]
    hs <- ns$nl_pole_holes(sort(unique(-x)))
    if (!is.null(hs) && any(hs[, "lo"] < -2 & hs[, "hi"] > -2)) break
  }
  for (s in 501:530) {
    set.seed(s)
    go(sprintf("LOOSE60 %d", s),
       data.frame(x = x, y = 0.2 / (x - 2) + rnorm(60, 0, 2)), f_ab)
  }
}
if ("t2" %in% secs) for (s in c(1, 2, 3, 5, 11, 16)) {
  set.seed(2000 + s)
  x <- runif(1000, 0, 4)
  go(sprintf("T2 %d", s),
     data.frame(x = x, y = 2 + 0.5 / (x + 0.5) + 0.2 * rt(1000, 2)), f_cab)
}
if ("pair" %in% secs) {
  for (s in 1:5) {
    set.seed(7000 + s)
    x <- runif(400, 0, 4)
    y <- 2 + 0.5 / (x + 0.5) + rnorm(400, 0, 0.2)
    k <- order(x)[200:201]
    y[k] <- y[k] + 8
    go(sprintf("PAIRSAME %d", s), data.frame(x = x, y = y), f_cab)
  }
  for (s in 1:3) {
    set.seed(7100 + s)
    x <- runif(400, 0, 4)
    y <- 2 + 0.5 / (x + 0.5) + rnorm(400, 0, 0.2)
    k <- order(x)[200:201]
    y[k] <- y[k] + c(8, -8)
    go(sprintf("PAIROPP %d", s), data.frame(x = x, y = y), f_cab)
  }
}
cat("DONE\n")
