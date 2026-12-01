# Lane nlpole fix round 4: the text of every carried warning, and for
# each named row the number of other rows' walls between its wall and
# the kept pole (0: the row borders the pole's gap). The clause "The
# pole sits beside row k" must come for the rows at 0 and only for them
# (fix round 5: the other named row's wall does not count; "any row"
# gives the count with it; fix round 6: the row must also have a gain
# above 0 at the kept fit).
#   Rscript dev/nlpole-probe11.R <sections>
#   (loose60, loose50, t2, outlier, pair, triple, edge, pois)
args <- commandArgs(trailingOnly = TRUE)
secs <- strsplit(args[1], ",")[[1]]
source("dev/reviews/nlpole-review-common.R")
f_ab <- bf(y ~ a / (x + b), a + b ~ 1, nl = TRUE)
f_cab <- bf(y ~ c + a / (x + b), c + a + b ~ 1, nl = TRUE)
cap <- NULL
suppressMessages(trace("nl_pole_carried", tracer = quote({
  cap <<- list(f0 = fit0, f1 = fit1, resp = resp, ck = ck, fr = frame)
}), print = FALSE, where = ns))
between <- function(wl, c1, i, rows = i) {
  w <- wl[[1]]$wall_row
  o <- setdiff(rows, i)
  w[o] <- NA
  sum(is.finite(w) & w > min(w[i], c1) & w < max(w[i], c1))
}
go <- function(tag, d, form, fam = gaussian()) {
  cap <<- NULL
  r <- tt(frm(form, data = d, family = fam))
  if (iserr(r)) return(cat("T", tag, "ERROR", r$msg, "\n"))
  w <- attr(r, "wt")[grepl("is carried by", attr(r, "wt"))]
  if (!length(w)) return(cat("T", tag, "no carried warning\n"))
  ck <- cap$ck
  wl <- ns$nl_pole_walls(cap$fr, ck$lp, cap$f1$estimates, ck$par, ck$at,
                         ck$dens)
  c1 <- cap$f1$estimates[[ck$par]][ck$at]
  pat <- ".*carried by [a-z]+ rows? [(]([0-9 and]+)[)].*"
  rows <- as.integer(strsplit(sub(pat, "\\1", w[1]), " and ")[[1]])
  bt <- vapply(rows, function(i) between(wl, c1, i, rows), numeric(1))
  bt0 <- vapply(rows, function(i) between(wl, c1, i), numeric(1))
  bes <- regmatches(w[1], regexpr("The pole sits beside rows? [0-9 and]+",
                                  w[1]))
  brow <- if (length(bes)) {
    as.integer(strsplit(sub("The pole sits beside rows? ", "", bes),
                        " and ")[[1]])
  } else integer(0)
  dg <- ns$nl_row_loglik(cap$f1, cap$resp)[rows] -
    ns$nl_row_loglik(cap$f0, cap$resp)[rows]
  ok <- setequal(brow, rows[bt == 0 & dg > 0])
  cat(sprintf(paste0("T %s | rows %s between %s (any row %s) | clause ",
                     "rows %s | gain %s | %s\n"), tag,
              paste(rows, collapse = ","), paste(bt, collapse = ","),
              paste(bt0, collapse = ","),
              if (length(brow)) paste(brow, collapse = ",") else "-",
              paste(signif(dg, 3), collapse = ","),
              if (ok) "OK" else "WRONG"))
  cat("   WARN:", w[1], "\n")
}
if ("loose60" %in% secs) {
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
if ("loose50" %in% secs) for (s in 1:12) {
  set.seed(930 + s)
  x <- runif(400, 0, 3)
  x <- x[abs(x - 1.3) > 0.5][1:50]
  go(sprintf("LOOSE50 %d", s),
     data.frame(x = x, y = 0.2 / (x - 1.3) + rnorm(50, 0, 1.5)), f_ab)
}
if ("t2" %in% secs) for (s in 1:20) {
  set.seed(2000 + s)
  x <- runif(1000, 0, 4)
  go(sprintf("T2 %d", s),
     data.frame(x = x, y = 2 + 0.5 / (x + 0.5) + 0.2 * rt(1000, 2)), f_cab)
}
if ("outlier" %in% secs) for (s in 1:4) {
  set.seed(100 + s)
  x <- runif(400, 0, 4)
  y <- 2 + 0.5 / (x + 0.5) + rnorm(400, 0, 0.2)
  k <- order(x)[200]
  y[k] <- y[k] + c(8, 8, 4, 15)[s]
  go(sprintf("OUTLIER %d", s), data.frame(x = x, y = y), f_cab)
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
if ("triple" %in% secs) for (s in 1:3) {
  set.seed(7300 + s)
  x <- runif(400, 0, 4)
  y <- 2 + 0.5 / (x + 0.5) + rnorm(400, 0, 0.2)
  k <- order(x)[200:202]
  y[k] <- y[k] + 8
  go(sprintf("TRIPLE %d", s), data.frame(x = x, y = y), f_cab)
}
if ("edge" %in% secs) for (s in 1:3) {
  set.seed(7200 + s)
  x <- runif(400, 0, 4)
  y <- 2 + 0.5 / (x + 0.5) + rnorm(400, 0, 0.2)
  k <- order(x)[2]
  y[k] <- y[k] + 8
  go(sprintf("EDGE %d", s), data.frame(x = x, y = y), f_cab)
}
if ("pois" %in% secs) for (s in 1:10) {
  set.seed(4100 + s)
  x <- runif(300, 0, 4)
  y <- rpois(300, exp(1 + 0.5 / (x + 0.5)))
  k <- order(x)[150]
  y[k] <- 60
  go(sprintf("POISOUT %d", s), data.frame(x = x, y = y), f_cab,
     fam = poisson())
}
cat("DONE\n")
