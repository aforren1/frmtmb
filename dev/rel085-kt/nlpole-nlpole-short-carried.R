# rel085 key-table copy (lane nlpole) of dev/reviews/nlpole-short-carried.R.
# Edits to the lane script (paths, libraries and the lib: line only;
# every computation, seed and design is unchanged):
#   - source(): dev/reviews/nlpole-review-common.R -> dev/rel085-kt/nlpole-nlpole-review-common.R
# ----- original script follows -----
# Short check of lane nlpole fix round 1: the carried rule
# (frmtmb_nl_pole_carried) on designs it was not tuned on. TRUTH "pole"
# means the data come from a pole model whose pole many rows support (a
# warning is false); "row" means a pole-free model plus one outlying row
# (a kept pole fit without the warning is a miss). The rows' gains are
# recomputed from the two fits nl_pole_carried() is handed.
#   Rscript dev/reviews/nlpole-short-carried.R <designs>
args <- commandArgs(trailingOnly = TRUE)
des <- strsplit(args[1], ",")[[1]]
source("dev/rel085-kt/nlpole-nlpole-review-common.R")
f_ab <- bf(y ~ a / (x + b), a + b ~ 1, nl = TRUE)
f_cab <- bf(y ~ c + a / (x + b), c + a + b ~ 1, nl = TRUE)
f_bab <- bf(y | trials(n) ~ a / (x + b), a + b ~ 1, nl = TRUE)
cap <- NULL
suppressMessages(trace("nl_pole_carried", tracer = quote({
  cap <<- list(f0 = fit0, f1 = fit1, resp = resp)
}), print = FALSE, where = ns))
tot <- list()
run1 <- function(design, truth, s, d, form, fam = gaussian(), bcol = 2L) {
  cap <<- NULL
  r <- tt(frm(form, data = d, family = fam))
  if (iserr(r)) return(cat("CR", design, s, "ERROR", r$msg, "\n"))
  kept <- "frmtmb_nl_pole_start" %in% attr(r, "m")
  warned <- "frmtmb_nl_pole_carried" %in% attr(r, "w")
  sh1 <- sh2 <- g <- dist <- NA
  if (!is.null(cap)) {
    l0 <- ns$nl_row_loglik(cap$f0, cap$resp)
    l1 <- ns$nl_row_loglik(cap$f1, cap$resp)
    if (!is.null(l0) && !is.null(l1)) {
      dd <- l1 - l0; g <- sum(dd); o <- order(dd, decreasing = TRUE)
      sh1 <- dd[o[1]] / g; sh2 <- sum(dd[o[1:2]]) / g
      pole <- -r$estimates$beta[bcol]
      mg <- median(diff(sort(unique(d$x))))
      dist <- abs(d$x[o[1]] - pole) / mg
    }
  }
  key <- paste(design, truth)
  t0 <- tot[[key]] %||% c(fits = 0, kept = 0, warned = 0)
  tot[[key]] <<- t0 + c(1, kept, warned)
  cat(sprintf(paste0("CR %s truth %s seed %d | kept %s warned %s | gain %.3f",
                     " top1 %.3f top2 %.3f | top row to pole %.2f median ",
                     "gaps | ll %.4f | w %s m %s\n"),
              design, truth, s, kept, warned, g, sh1, sh2, dist, ll(r),
              cls(r, "w"), cls(r, "m")))
}
if ("loose" %in% des) {
  # the nlband test's design (true pole in a hole, n 60, sd 2), new noise
  for (h in seq(0.2, 1.6, by = 0.02)) {
    set.seed(13)
    x <- runif(2000, 0, 4)
    x <- x[abs(x - 2) > h][seq_len(60)]
    hs <- ns$nl_pole_holes(sort(unique(-x)))
    if (!is.null(hs) && any(hs[, "lo"] < -2 & hs[, "hi"] > -2)) break
  }
  for (s in 501:530) {
    set.seed(s)
    run1("loose60", "pole", s,
         data.frame(x = x, y = 0.2 / (x - 2) + rnorm(60, 0, 2)), f_ab)
  }
}
if ("small" %in% des) for (n in c(15, 20, 30)) for (sd in c(0.2, 1)) {
  for (s in 1:15) {
    set.seed(1000 * n + s)
    x <- runif(n, 0, 4)
    run1(sprintf("dense n%d sd%g", n, sd), "pole", s,
         data.frame(x = x, y = 1 / (x - 2) + rnorm(n, 0, sd)), f_ab)
  }
}
if ("student" %in% des) {
  for (s in 1:15) {
    set.seed(3000 + s)
    x <- runif(100, 0, 4)
    run1("student dense n100 t3", "pole", s,
         data.frame(x = x, y = 1 / (x - 2) + 0.2 * rt(100, 3)), f_ab,
         fam = student())
  }
  for (s in 1:10) {
    set.seed(3100 + s)
    x <- runif(400, 0, 4)
    y <- 2 + 0.5 / (x + 0.5) + rnorm(400, 0, 0.2)
    k <- order(x)[200]
    y[k] <- y[k] + 8
    run1("student outlier n400", "row", s, data.frame(x = x, y = y), f_cab,
         fam = student(), bcol = 3L)
  }
}
if ("pois" %in% des) {
  for (s in 1:15) {
    set.seed(4000 + s)
    x <- runif(200, 0, 4)
    run1("poisson log a/(x+b) n200", "pole", s,
         data.frame(x = x, y = rpois(200, exp(0.1 / (x - 2)))), f_ab,
         fam = poisson())
  }
  for (s in 1:10) {
    set.seed(4100 + s)
    x <- runif(300, 0, 4)
    y <- rpois(300, exp(1 + 0.5 / (x + 0.5)))
    k <- order(x)[150]
    y[k] <- 60
    run1("poisson outlier n300", "row", s, data.frame(x = x, y = y), f_cab,
         fam = poisson(), bcol = 3L)
  }
}
if ("binom" %in% des) {
  for (s in 1:15) {
    set.seed(5000 + s)
    x <- runif(300, 0, 4)
    x <- x[abs(x - 2) > 0.3]
    d <- data.frame(x = x, n = 20)
    d$y <- rbinom(nrow(d), 20, plogis(1 / (x - 2)))
    run1("binomial band n20", "pole", s, d, f_bab, fam = binomial())
  }
}
if ("clusters" %in% des) {
  for (s in 1:15) {
    set.seed(6000 + s)
    x <- c(runif(15, 1.9, 1.98), runif(15, 2.02, 2.1), runif(15, 0, 1.5),
           runif(15, 2.5, 4))
    run1("two clusters n60", "pole", s,
         data.frame(x = x, y = 0.3 / (x - 2) + rnorm(60, 0, 0.3)), f_ab)
  }
}
for (k in names(tot)) {
  cat("TOTAL", k, paste(names(tot[[k]]), tot[[k]], collapse = " "), "\n")
}
cat("DONE\n")
