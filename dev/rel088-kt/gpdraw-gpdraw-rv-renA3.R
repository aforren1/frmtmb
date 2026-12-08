# Review of lane gpdraw: localize the re_formula = NA miss. Hold ONE moved
# parameter vector (the estimates plus `dl` along one component), draw the
# drawer N times at it (as test-gp-draw-inner.R does), and compare mean and
# variance of mu_NA = b0 + f at two rows with the closed form at that vector
# (u integrated out) and with the closed form given u at its estimate.
# Args: arm design N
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
    as.character(packageVersion("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
quiet <- function(expr) suppressWarnings(suppressMessages(expr))
set.seed(5478)
n <- 60
d <- data.frame(x = sort(stats::runif(n, 0, 8)))
d$y <- 1.5 * cos(d$x) + stats::rnorm(n, 0, 0.3)
d$g <- factor(sample(rep(1:10, length.out = n)))
u <- stats::rnorm(10, 0, 0.7)
d$y <- d$y + u[d$g]
rows <- c(5L, 30L)
Zg <- stats::model.matrix(~ 0 + g, d)
d2raw <- outer(d$x, d$x, "-")^2
for (rt in c("ml", "reml")) {
  fit <- quiet(frm(bf(y ~ gp(x) + (1 | g)), data = d, family = gaussian(),
                   REML = rt == "reml"))
  bks <- fit$frame$re_blocks
  kf <- which(vapply(bks, function(b) identical(b$covstruct, "gp"), NA))
  bkf <- bks[[kf]]
  bkg <- bks[[setdiff(seq_along(bks), kf)]]
  map <- ns$fit_draw_space(fit)$map
  v0 <- ns$fit_outer_vector(fit, map)
  se <- sqrt(diag(ns$fit_draw_space(fit)$V))
  cat("MAP", rt, paste(map$names, collapse = ","), "| se",
      paste(sprintf("%.3f", se), collapse = ","), "\n")
  for (k in c(0L, seq_along(v0))) {
    dl <- numeric(length(v0))
    if (k > 0) dl[k] <- 2 * se[k]
    fs <- ns$fit_set_outer(fit, v0 + dl, map)
    est <- fs$estimates
    set.seed(5)
    bdraw <- ns$predict_b_drawer(fit, NA, function(s) dl, N, TRUE)
    Lm <- t(vapply(seq_len(N), function(s) {
      fb <- bdraw(fs, s)
      f <- ns$gp_field(fb$estimates$b[bkf$b_idx], est$theta[bkf$theta_idx],
                       fb$frame$re_blocks[[kf]])
      est$beta[1] + f[rows]
    }, numeric(2)))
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
    v <- diag(Kf[rows, rows] - A %*% Kf[, rows])
    zm <- (colMeans(Lm) - m) / sqrt(v / N)
    cat(sprintf(paste0("MOVE %s %s %s +2se | lane mean %s closed %s ",
                       "(z %s) | lane var %s closed %s\n"),
                arm, rt, if (k) map$names[k] else "none",
                paste(sprintf("%.4f", colMeans(Lm)), collapse = " "),
                paste(sprintf("%.4f", m), collapse = " "),
                paste(sprintf("%.1f", zm), collapse = " "),
                paste(sprintf("%.4f", apply(Lm, 2, stats::var)),
                      collapse = " "),
                paste(sprintf("%.4f", v), collapse = " ")))
  }
}
cat("DONE\n")
