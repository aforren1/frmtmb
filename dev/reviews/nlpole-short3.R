# Third short check of lane nlpole (fix rounds 3 and 4), lane library.
# For every kept gap fit: warned or not, the rows named, the clause, the
# time of nl_pole_carried(); for every warning, an independent probe of
# "flips the choice between the two starts": frm() on the data less the
# named rows, from the kept fit's and from the beaten fit's estimates,
# nl_starts off, and the package refits against restarted ones.
#   Rscript dev/reviews/nlpole-short3.R <sections>
setwd("C:/Users/adf44/source/r/frmtmb-wt-nlpole")
args <- commandArgs(trailingOnly = TRUE)
secs <- strsplit(args[1], ",")[[1]]
source("dev/reviews/nlpole-review-common.R")
f_ab <- bf(y ~ a / (x + b), a + b ~ 1, nl = TRUE)
f_cab <- bf(y ~ c + a / (x + b), c + a + b ~ 1, nl = TRUE)
cap <- NULL; res <- NULL; tc <- NA_real_
suppressMessages(trace("nl_pole_carried",
  tracer = quote({
    cap <<- list(f0 = fit0, f1 = fit1, resp = resp, ck = ck, fr = frame)
    t0c <<- proc.time()[[3]]
  }),
  exit = quote({
    tc <<- proc.time()[[3]] - t0c
    res <<- returnValue()
  }),
  print = FALSE, where = ns))
tot <- list()
refit_from <- function(form, d, fam, beta) {
  r <- tt(frm(form, data = d, family = fam, start = list(beta = beta),
              control = frmtmb_control(nl_starts = FALSE)))
  if (iserr(r)) NA_real_ else ll(r)
}
go <- function(design, truth, s, d, form, fam = gaussian()) {
  cap <<- NULL; res <<- NULL; tc <<- NA_real_
  t0 <- proc.time()[[3]]
  r <- tt(frm(form, data = d, family = fam))
  el <- proc.time()[[3]] - t0
  if (iserr(r)) return(cat("S3", design, s, "ERROR", r$msg, "\n"))
  kept <- "frmtmb_nl_pole_start" %in% attr(r, "m")
  warned <- "frmtmb_nl_pole_carried" %in% attr(r, "w")
  key <- paste(design, truth)
  t0k <- tot[[key]] %||% c(fits = 0, kept = 0, warned = 0)
  tot[[key]] <<- t0k + c(1, kept, warned)
  wt <- grep("carried by", attr(r, "wt"), value = TRUE)
  clause <- if (length(wt)) {
    m <- regmatches(wt, regexpr("The pole sits beside row[s]? [^,]*", wt))
    if (length(m)) m else "no clause"
  } else "-"
  cat(sprintf(paste0("S3 %s truth %s seed %d | kept %s warned %s | frm %.2f",
                     " s carried %s s | rows %s lead %s | %s\n"),
              design, truth, s, kept, warned, el,
              if (is.na(tc)) "-" else sprintf("%.2f", tc),
              if (is.null(res)) "-" else paste(res$rows, collapse = ","),
              if (is.null(res)) "-" else sprintf("%.4g", res$lead), clause))
  if (warned && !is.null(res) && !is.null(cap)) {
    dd <- d[-res$rows, , drop = FALSE]
    l1 <- refit_from(form, dd, fam, cap$f1$estimates$beta)
    l0 <- refit_from(form, dd, fam, cap$f0$estimates$beta)
    flips <- is.finite(l0) && is.finite(l1) && l0 - l1 > -0.01
    cat(sprintf(paste0("   FLIP? data less rows %s: from kept %.4f, from ",
                       "beaten %.4f, kept leads by %.4f | claim %s\n"),
                paste(res$rows, collapse = ","), l1, l0, l1 - l0,
                if (flips) "HOLDS" else "FALSE"))
    if (length(wt)) cat("   TEXT:", wt, "\n")
  }
}
base_y <- function(x) 2 + 0.5 / (x + 0.5)
if ("pair" %in% secs) {
  for (s in 1:5) {
    set.seed(7000 + s)
    x <- runif(400, 0, 4)
    y <- base_y(x) + rnorm(400, 0, 0.2)
    k <- order(x)[200:201]
    y[k] <- y[k] + 8
    cat("   moved rows", k, "\n")
    go("pairsame", "rows", s, data.frame(x = x, y = y), f_cab)
  }
  for (s in 1:3) {
    set.seed(7100 + s)
    x <- runif(400, 0, 4)
    y <- base_y(x) + rnorm(400, 0, 0.2)
    k <- order(x)[200:201]
    y[k] <- y[k] + c(8, -8)
    cat("   moved rows", k, "\n")
    go("pairopp", "rows", s, data.frame(x = x, y = y), f_cab)
  }
  # three adjacent rows moved the same way: more than two rows carry it
  for (s in 1:3) {
    set.seed(7300 + s)
    x <- runif(400, 0, 4)
    y <- base_y(x) + rnorm(400, 0, 0.2)
    k <- order(x)[200:202]
    y[k] <- y[k] + 8
    cat("   moved rows", k, "\n")
    go("triple", "rows", s, data.frame(x = x, y = y), f_cab)
  }
  for (s in 1:3) {
    set.seed(7200 + s)
    x <- runif(400, 0, 4)
    y <- base_y(x) + rnorm(400, 0, 0.2)
    k <- order(x)[2]
    y[k] <- y[k] + 8
    go("edge", "row", s, data.frame(x = x, y = y), f_cab)
  }
  for (s in c(1, 2, 4)) {
    set.seed(100 + s)
    x <- runif(400, 0, 4)
    y <- base_y(x) + rnorm(400, 0, 0.2)
    k <- order(x)[200]
    y[k] <- y[k] + c(8, 8, 4, 15)[s]
    go("outlier", "row", s, data.frame(x = x, y = y), f_cab)
  }
}
if ("t2" %in% secs) for (s in 1:20) {
  set.seed(2000 + s)
  x <- runif(1000, 0, 4)
  y <- 2 + 0.5 / (x + 0.5) + 0.2 * rt(1000, 2)
  go("t2n1000", "row", s, data.frame(x = x, y = y), f_cab)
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
    go("loose60", "pole", s,
       data.frame(x = x, y = 0.2 / (x - 2) + rnorm(60, 0, 2)), f_ab)
  }
}
for (k in names(tot)) {
  cat("TOTAL", k, paste(names(tot[[k]]), tot[[k]], collapse = " "), "\n")
}
cat("DONE\n")
