# Lane cumse, fix round 2: on the fit-time outer Hessian (h$H, h$E of
# fit_outer_hessian(), cached as fit$cache$hessian_fixed), each outer
# parameter's diagonal against its row's measured noise max_j |E_ij|, and
# the objective's curvature along that axis by se_obj_curv(). Designs:
#   cum7 <seed> <k>   the review's degree-7 cumulative REML fit (F1)
#   cum5 <seed>       item 4915's cumulative REML fit (dev/cumse-cumlost.R)
#   sd0               gaussian degree-7 REML, group sd 0 (cumse-vcovfull.R)
#   cor               gaussian (1 + x1 | g) REML, correlation at its bound
#   Rscript dev/cumse-r2noise.R <base|lane> <design> [seed] [k]
a <- commandArgs(trailingOnly = TRUE)
arm <- a[1]
design <- a[2]
seed <- if (length(a) >= 3L) as.integer(a[3]) else 1L
k <- if (length(a) >= 4L) as.integer(a[4]) else 0L
.libPaths(c(if (arm == "lane") "C:/Users/adf44/source/r/wt-cumse-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
q <- function(expr) suppressWarnings(suppressMessages(expr))
src <- readLines("tests/testthat/test-se-reparam-reml.R")
grab <- function(name) {
  i <- grep(paste0("^", name, " <- function"), src)
  j <- i - 1L + which(src[i:length(src)] == "}")[1]
  eval(parse(text = src[i:j]), envir = globalenv())
}
grab("cum7_data")
grab("sparse_route_data")
fit <- switch(design,
  cum7 = q(frm(yc ~ x1 + x2 + x3 + x4 + x5 + x6 + x7 + (1 | g),
               data = cum7_data(seed, k), family = cumulative(),
               REML = TRUE)),
  cum5 = q(frm(yc ~ x1 + x2 + x3 + x4 + x5 + (1 | g),
               data = sparse_route_data(seed), family = cumulative(),
               REML = TRUE)),
  sd0 = {
    set.seed(1)
    d <- data.frame(x = stats::runif(200, 1, 2),
                    g = factor(rep(seq_len(100), length.out = 200)))
    d$y <- sin(3 * d$x) + stats::rnorm(100, 0, 0)[d$g] +
      stats::rnorm(200, 0, 0.3)
    for (j in 1:7) d[[paste0("x", j)]] <- d$x^j
    q(frm(y ~ x1 + x2 + x3 + x4 + x5 + x6 + x7 + (1 | g), data = d,
          REML = TRUE))
  },
  cor = {
    set.seed(2)
    d <- data.frame(x = stats::runif(300, 1, 2),
                    g = factor(rep(1:30, length.out = 300)),
                    h = factor(sample(rep(1:12, length.out = 300))),
                    f = factor(rep(c("a", "b"), length.out = 300)))
    for (j in 1:5) d[[paste0("x", j)]] <- d$x^j
    ug <- stats::rnorm(30, 0, 0.5)
    sg <- stats::rnorm(30, 0, 0.4)
    invisible(stats::rnorm(12, 0, 0.3))
    d$y <- sin(3 * d$x) + ug[d$g] + 0.3 * (d$f == "b") + sg[d$g] * d$x +
      stats::rnorm(300, 0, 0.3)
    q(frm(y ~ x1 + x2 + x3 + x4 + x5 + (1 + x1 | g), data = d,
          REML = TRUE))
  })
s <- q(frmtmb:::sdr_of(fit))
h <- fit$cache$hessian_fixed
cat(sprintf("%s %s seed %d k %d: par %s; lost [%s]\n", arm, design, seed, k,
            paste(names(fit$opt$par), collapse = ","),
            paste(names(s$se_lost), s$se_lost, collapse = ",")))
if (is.null(h)) {
  cat("  no cached Hessian\n")
} else {
  H <- h$H
  E <- h$E
  nE <- apply(abs(E), 1L, max)
  for (i in seq_len(nrow(H))) {
    e <- numeric(nrow(H)); e[i] <- 1
    c0 <- frmtmb:::se_obj_curv(fit, fit$opt$par, e)
    cat(sprintf(paste("  %-8s H_ii %11.4e  row noise %10.3e  ratio %10.3e",
                      " objective curvature %s (step %s)\n"),
                names(fit$opt$par)[i], H[i, i], nE[i], abs(H[i, i]) / nE[i],
                format(as.numeric(c0), digits = 5),
                format(attr(c0, "step") %||% NA)))
  }
}
