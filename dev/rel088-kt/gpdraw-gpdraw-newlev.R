# Lane gpdraw fix round, from dev/reviews/gpdraw-rv-renA.R: predict() at a
# NEW level (allow_new_levels = TRUE) on y ~ gp(x) + (1 | g); the reference
# adds the new level N(0, sd_g) to the field with u integrated out.
# (renA header follows.) predict(re_formula = NA) and fitted(re_formula =
# NA) on y ~ gp(x) + (1 | g), gaussian, against a closed-form reference
# built here: per parameter draw (predict_par_drawer(), the law predict()
# draws), the field at the rows given the parameters with u integrated out,
#   f | theta, y ~ N(Kf S^-1 (y - b0), Kf - Kf S^-1 Kf),
# then mu = b0 + f and a response mu + N(0, sigma). predict(): ndraws N,
# set.seed(1); reference set.seed(2).
# Args: arm (base|lane) design (d1|d2) N
args <- commandArgs(TRUE)
arm <- args[1]
design <- args[2]
N <- as.integer(args[3])
libs <- c("C:/Users/adf44/source/r/rellib-r27",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (arm == "lane") libs <- c("C:/Users/adf44/source/r/rellib-r28", libs[-1])
.libPaths(libs)
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")),
    as.character(packageVersion("frmtmb")), "brms",
    as.character(packageVersion("brms")), "\n")
ns <- asNamespace("frmtmb")
quiet <- function(expr) suppressWarnings(suppressMessages(expr))
if (design == "d1") {
  set.seed(9200)
  n <- 30
  d <- data.frame(x = sort(stats::runif(n, 0, 10)))
  d$y <- 2 * sin(d$x) + stats::rnorm(n, 0, 0.2)
  d$g <- factor(rep(1:5, length.out = n))
  u <- stats::rnorm(5, 0, 0.5)
  d$y <- d$y + u[d$g]
  rows <- c(5L, 15L)
} else {
  set.seed(5478)
  n <- 60
  d <- data.frame(x = sort(stats::runif(n, 0, 8)))
  d$y <- 1.5 * cos(d$x) + stats::rnorm(n, 0, 0.3)
  d$g <- factor(sample(rep(1:10, length.out = n)))
  u <- stats::rnorm(10, 0, 0.7)
  d$y <- d$y + u[d$g]
  rows <- c(5L, 30L)
}
Zg <- stats::model.matrix(~ 0 + g, d)
d2raw <- outer(d$x, d$x, "-")^2
routes <- list(ml = list(), reml = list(REML = TRUE))
for (rt in names(routes)) {
  fit <- quiet(do.call(frm, c(list(bf(y ~ gp(x) + (1 | g)), data = d,
                                   family = gaussian()), routes[[rt]])))
  bks <- fit$frame$re_blocks
  kf <- which(vapply(bks, function(b) identical(b$covstruct, "gp"), NA))
  bkf <- bks[[kf]]
  bkg <- bks[[setdiff(seq_along(bks), kf)]]
  nd <- data.frame(x = d$x[rows], g = factor(c("new1", "new2")))
  set.seed(1)
  p <- quiet(predict(fit, newdata = nd, allow_new_levels = TRUE, summary = FALSE,
                     ndraws = N))
  set.seed(1)
  pe <- tryCatch(quiet(fitted(fit, newdata = nd, re_formula = NA, summary = FALSE,
                     ndraws = N)), error = function(e) NA)
  set.seed(2)
  draw <- ns$predict_par_drawer(fit, TRUE, N)
  yr <- mr <- matrix(NA_real_, N, length(rows))
  for (s in seq_len(N)) {
    est <- draw(s)$estimates
    thf <- est$theta[bkf$theta_idx]
    sdf <- exp(thf[1])
    rho <- exp(thf[2])
    sdg <- exp(est$theta[bkg$theta_idx][1])
    sig <- exp(est$betad[1])
    b0 <- est$beta[1]
    Kf <- sdf^2 * (exp(-d2raw / (2 * rho^2)) + diag(1e-12, n))
    S <- Kf + sdg^2 * tcrossprod(Zg) + diag(sig^2, n)
    A <- Kf[rows, , drop = FALSE] %*% solve(S)
    m <- b0 + as.vector(A %*% (d$y - b0))
    V <- Kf[rows, rows] - A %*% Kf[, rows]
    f <- m + as.vector(t(chol(V)) %*% stats::rnorm(length(rows)))
    mr[s, ] <- f
    yr[s, ] <- f + stats::rnorm(length(rows), 0, sdg) + stats::rnorm(length(rows), 0, sig)
  }
  sdp <- apply(p, 2, stats::sd)
  sdr <- apply(yr, 2, stats::sd)
  sde <- if (is.matrix(pe)) apply(pe, 2, stats::sd) else NA
  sdm <- apply(mr, 2, stats::sd)
  cov <- vapply(seq_along(rows), function(j) {
    q <- stats::quantile(p[, j], c(0.025, 0.975))
    mean(yr[, j] >= q[1] & yr[, j] <= q[2])
  }, 0)
  cat(sprintf(paste0("NEWLEV %s %s %s N %d | predict sd %s ref %s ratio %s ",
                     "cov %s | fitted sd %s ref %s ratio %s | mean predict %s ",
                     "ref %s (se %s)\n"),
              arm, design, rt, N,
              paste(sprintf("%.3f", sdp), collapse = " "),
              paste(sprintf("%.3f", sdr), collapse = " "),
              paste(sprintf("%.3f", sdp / sdr), collapse = " "),
              paste(sprintf("%.3f", cov), collapse = " "),
              paste(sprintf("%.3f", sde), collapse = " "),
              paste(sprintf("%.3f", sdm), collapse = " "),
              paste(sprintf("%.3f", sde / sdm), collapse = " "),
              paste(sprintf("%.3f", colMeans(p)), collapse = " "),
              paste(sprintf("%.3f", colMeans(yr)), collapse = " "),
              paste(sprintf("%.3f", sqrt(sdp^2 / N + sdr^2 / N)),
                    collapse = " ")))
}
cat("DONE\n")
