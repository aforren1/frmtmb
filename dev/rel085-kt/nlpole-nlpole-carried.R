# rel085 key-table copy (lane nlpole) of dev/nlpole-carried.R.
# Edits to the lane script (paths, libraries and the lib: line only;
# every computation, seed and design is unchanged):
#   - source(): dev/nlpole-common.R -> dev/rel085-kt/nlpole-nlpole-common.R
# ----- original script follows -----
# Lane nlpole, fix round 1, user decision (a): how much of a kept gap
# fit's gain the 1 and 2 rows with the largest per-row gain carry. For
# every fit that nl_pole_escape() replaces by a gap fit, prints the gain,
# the shares of the top 1 and top 2 rows (nl_row_loglik() at the kept fit
# minus at the fit it beat), the third row's share, and those rows' x.
# Designs: with a pole that many rows support (dense, near, band, edge,
# visits, double pole, binomial and bernoulli band, binnear binomial
# seeds 1 to 4, poisson band, student band) and the review's one-row
# designs (outlier under c + a / (x + b), t2 noise n 1000).
#   Rscript dev/nlpole-carried.R [sections]
args <- commandArgs(trailingOnly = TRUE)
secs <- if (length(args)) strsplit(args[1], ",")[[1]] else
  c("many", "one")
source("dev/rel085-kt/nlpole-nlpole-common.R")
cap <- new.env()
suppressMessages(trace("nl_pole_escape", exit = quote({
  .rv <- returnValue()
  .e <- get("cap", envir = globalenv())
  if (!is.null(.rv$fit) && identical(.rv$where$kind, "hole")) {
    .e$f0 <- fit
    .e$f1 <- .rv$fit
  }
}), print = FALSE, where = ns))
# fix round 2: the time of nl_pole_carried() (the refits), where it runs
if (exists("nl_pole_carried", ns)) {
  suppressMessages(trace("nl_pole_carried", tracer = quote({
    assign(".tc0", proc.time()[["elapsed"]], envir = globalenv())
  }), exit = quote({
    .e <- get("cap", envir = globalenv())
    .e$tc <- proc.time()[["elapsed"]] - get(".tc0", envir = globalenv())
  }), print = FALSE, where = ns))
}
share_row <- function(tag, expr, x) {
  rm(list = ls(cap), envir = cap)
  t0 <- proc.time()[["elapsed"]]
  r <- tt(expr)
  cap$tfit <- proc.time()[["elapsed"]] - t0
  if (is.null(cap$f1)) {
    return(cat(sprintf("ROW %s | no gap fit kept | ll %.6f w %s m %s\n", tag,
                       llv(r), wsum(r), msum(r))))
  }
  rn <- names(cap$f1$spec$responses)[1]
  l0 <- ns$nl_row_loglik(cap$f0, rn)
  l1 <- ns$nl_row_loglik(cap$f1, rn)
  if (is.null(l0) || is.null(l1)) {
    return(cat("ROW", tag, "| no row log-likelihood\n"))
  }
  d <- l1 - l0
  g <- sum(d)
  o <- order(d, decreasing = TRUE)
  # the same with the rows' common shift (a changed dispersion moves every
  # row alike) taken out: each row's gain above the median row's, and the
  # top rows' share of the positive part of that
  e <- d - stats::median(d)
  ep <- sum(e[e > 0])
  cat(sprintf(paste0("ROW %s | gain %.3f | top1 %.4f top2 %.4f third %.4f | ",
                     "ex1 %.4f ex2 %.4f | x %s | w %s m %s | tcarried %s ",
                     "tfit %.2f\n"), tag, g,
              d[o[1]] / g, sum(d[o[1:2]]) / g, d[o[3]] / g, e[o[1]] / ep,
              sum(e[o[1:2]]) / ep,
              paste(signif(x[o[1:2]], 6), collapse = " "), wsum(r), msum(r),
              if (is.null(cap$tc)) "-" else sprintf("%.2f", cap$tc),
              cap$tfit))
}
dense <- function(s, n = 400) {
  set.seed(s)
  x <- runif(n, 0, 4)
  data.frame(x = x, y = 1 / (x - 2) + rnorm(n, 0, 0.2))
}
if ("many" %in% secs) {
  for (s in 1:13) {
    d <- dense(s)
    share_row(paste("dense", s), frm(band_form, data = d), d$x)
  }
  for (s in 1:3) {
    d <- band_data(s)
    p <- min(d$x[d$x > 2]) - 0.003
    set.seed(s + 700)
    d$y <- 1 / (d$x - p) + rnorm(nrow(d), 0, 0.2)
    share_row(paste("near", s), frm(band_form, data = d), d$x)
    d <- band_data(s)
    share_row(paste("band", s), frm(band_form, data = d), d$x)
    d$y <- 1 / (d$x - 2)^2 + rnorm(nrow(d), 0, 0.2)
    share_row(paste("double", s),
              frm(bf(y ~ a / (x + b)^2, a + b ~ 1, nl = TRUE), data = d),
              d$x)
    d <- band_data(s)
    set.seed(s)
    d$yb <- rbinom(nrow(d), 10, plogis(1 / (d$x - 2)))
    d$nt <- 10L
    share_row(paste("binomial band", s),
              frm(bf(yb | trials(nt) ~ a / (x + b), a + b ~ 1, nl = TRUE),
                  data = d, family = binomial()), d$x)
    d$y1 <- rbinom(nrow(d), 1, plogis(2 / (d$x - 2)))
    share_row(paste("bernoulli band", s),
              frm(bf(y1 ~ a / (x + b), a + b ~ 1, nl = TRUE), data = d,
                  family = bernoulli()), d$x)
    set.seed(s)
    x <- band_data(s)$x
    d2 <- data.frame(x = x, y = rpois(length(x), exp(1 / (x - 2))))
    share_row(paste("poisson band", s),
              frm(band_form, data = d2, family = poisson()), d2$x)
    set.seed(s)
    d3 <- data.frame(x = x, y = 1 / (x - 2) + 0.2 * rt(length(x), 3))
    share_row(paste("student band", s),
              frm(band_form, data = d3, family = student()), d3$x)
  }
  for (k in c(6, 12)) for (s in 1:3) {
    set.seed(s)
    x <- c(runif(k, 0, 0.1), runif(400 - k, 0.4, 4))
    d <- data.frame(x = x, y = 1 / (x - 0.25) + rnorm(400, 0, 0.2))
    share_row(sprintf("edge k%d %d", k, s), frm(band_form, data = d), d$x)
  }
  for (s in 1:5) {
    set.seed(s)
    x <- rep(1:10, each = 40) + runif(400, -0.2, 0.2)
    d <- data.frame(x = x, y = 1 / (x - 5.5) + rnorm(400, 0, 0.2))
    share_row(paste("visits", s), frm(band_form, data = d), d$x)
  }
  fb <- bf(y | trials(n) ~ a / (x + b), a + b ~ 1, nl = TRUE)
  for (s in 1:4) {
    set.seed(s)
    x <- runif(300, 0, 4)
    x <- x[abs(x - 2) > 0.3]
    p0 <- min(x[x > 2]) - 0.003
    set.seed(s + 900)
    d <- data.frame(x = x, n = 20L)
    d$y <- rbinom(nrow(d), 20, plogis(1 / (x - p0)))
    share_row(paste("binnear", s), frm(fb, data = d, family = binomial()),
              d$x)
  }
}
if ("one" %in% secs) {
  f_cab <- bf(y ~ c + a / (x + b), c + a + b ~ 1, nl = TRUE)
  for (s in 1:4) {
    set.seed(100 + s)
    x <- runif(400, 0, 4)
    y <- 2 + 0.5 / (x + 0.5) + rnorm(400, 0, 0.2)
    k <- order(x)[200]
    y[k] <- y[k] + c(8, 8, 4, 15)[s]
    share_row(paste("outlier", s), frm(f_cab, data = data.frame(x = x,
                                                                 y = y)), x)
  }
  for (s in 1:20) {
    set.seed(2000 + s)
    x <- runif(1000, 0, 4)
    y <- 2 + 0.5 / (x + 0.5) + 0.2 * rt(1000, 2)
    share_row(paste("t2n1000", s), frm(f_cab, data = data.frame(x = x,
                                                                 y = y)), x)
  }
}
if ("small" %in% secs) {
  # dense poles on few rows, and the release review's loose design
  for (n in c(50, 100)) for (sdv in c(0.2, 1)) for (s in 1:10) {
    set.seed(s)
    x <- runif(n, 0, 4)
    d <- data.frame(x = x, y = 1 / (x - 2) + rnorm(n, 0, sdv))
    share_row(sprintf("dense n%d sd%.1f %d", n, sdv, s),
              frm(band_form, data = d), d$x)
  }
  for (s in 1:12) {
    set.seed(930 + s)
    x <- runif(400, 0, 3)
    x <- x[abs(x - 1.3) > 0.5][1:50]
    d <- data.frame(x = x, y = 0.2 / (x - 1.3) + rnorm(50, 0, 1.5))
    share_row(paste("loose", s), frm(band_form, data = d), d$x)
  }
}
cat("DONE\n")
