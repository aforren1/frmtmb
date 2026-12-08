# Review of lane gpdraw: predict()'s field draw against a closed-form
# gaussian law built here, independent of the package's gp helpers.
#
# For y ~ gp(x) + (1 | g), gaussian identity: the signal s = f + Z u given
# the parameters (beta, sigma, sdgp, lscale, sd_g) and y is normal with
#   prior cov K = sdgp^2 (exp(-c d2 / (2 lscale^2)) + 1e-12 I) + sd_g^2 Z Z'
#   mean    X beta + K S^-1 (y - X beta),  S = K + sigma^2 I
#   cov     K - K S^-1 K
# with d2 the squared differences of x computed here and c the data scale
# factor read once (checked against the frame's aux_D2 entrywise).
# Per parameter draw s (predict_par_drawer(), the law predict() draws) the
# drawer's mu at every row is standardized by that draw's closed-form mean
# and sd: z should be N(0, 1) per row, for the mean (bias) and the spread.
# With re_formula = NA the field alone is checked against its marginal
# given the parameters (u integrated out).
# Args: arm (base|lane) design (d1|d2) N
args <- commandArgs(TRUE)
arm <- args[1]
design <- args[2]
N <- as.integer(args[3])
fixed <- length(args) > 3 && args[4] == "fixed"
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
} else {
  set.seed(5478)
  n <- 60
  d <- data.frame(x = sort(stats::runif(n, 0, 8)))
  d$y <- 1.5 * cos(d$x) + stats::rnorm(n, 0, 0.3)
  d$g <- factor(sample(rep(1:10, length.out = n)))
  u <- stats::rnorm(10, 0, 0.7)
  d$y <- d$y + u[d$g]
}
Zg <- stats::model.matrix(~ 0 + g, d)
d2raw <- outer(d$x, d$x, "-")^2

closed <- function(est, bkf, bkg, field_only = FALSE) {
  thf <- est$theta[bkf$theta_idx]
  sdf <- exp(thf[1])
  rho <- exp(thf[2])
  sdg <- exp(est$theta[bkg$theta_idx][1])
  sig <- exp(est$betad[1])
  b0 <- est$beta[1]
  Kf <- sdf^2 * (exp(-cfac * d2raw / (2 * rho^2)) + diag(1e-12, n))
  K <- Kf + sdg^2 * tcrossprod(Zg)
  S <- K + diag(sig^2, n)
  Si <- solve(S)
  r <- d$y - b0
  if (field_only) {
    return(list(m = as.vector(Kf %*% Si %*% r),
                v = diag(Kf - Kf %*% Si %*% Kf)))
  }
  list(m = b0 + as.vector(K %*% Si %*% r), v = diag(K - K %*% Si %*% K),
       V = K - K %*% Si %*% K)
}

routes <- list(ml = list(), reml = list(REML = TRUE),
               profile = list(control = frmtmb_control(profile = TRUE)))
for (rt in names(routes)) {
  fit <- quiet(do.call(frm, c(list(bf(y ~ gp(x) + (1 | g)), data = d,
                                   family = gaussian()), routes[[rt]])))
  bks <- fit$frame$re_blocks
  kf <- which(vapply(bks, function(b) identical(b$covstruct, "gp"), NA))
  bkf <- bks[[kf]]
  bkg <- bks[[setdiff(seq_along(bks), kf)]]
  aux <- bkf$aux_D2[[1]]
  off <- d2raw > 0
  cfac <- stats::median(aux[off] / d2raw[off])
  cat(sprintf("SCALE %s %s c %.6g max rel dev %.2e npos %d\n", design, rt,
              cfac, max(abs(aux[off] / d2raw[off] / cfac - 1)), nrow(aux)))
  # check the closed form at the estimates: its mean is the fit's mu (ML:
  # mode = mean for a gaussian; REML/profile: given the estimated beta)
  cf0 <- closed(fit$estimates, bkf, bkg)
  mu0 <- as.numeric(ns$eval_dpars(fit)[[1]]$mu)
  cat(sprintf("CHECK %s %s max|closed mean - fit mu| %.2e (mu sd %.3f)\n",
              design, rt, max(abs(cf0$m - mu0)), stats::sd(mu0)))
  for (rf in c("full", "NA")) {
    set.seed(11)
    draw <- ns$predict_par_drawer(fit, TRUE, N)
    if (fixed) {
      p0 <- length(attr(draw, "delta")(1))
      draw <- function(s) fit
      attr(draw, "delta") <- function(s) numeric(p0)
    }
    bdraw <- ns$predict_b_drawer(fit, if (rf == "NA") NA else NULL,
                                 attr(draw, "delta"), N, TRUE)
    Zs <- matrix(NA_real_, N, n)
    P2 <- matrix(NA_real_, N, 2)
    rows <- if (design == "d1") c(5L, 15L) else c(5L, 30L)
    t0 <- proc.time()[[3]]
    for (s in seq_len(N)) {
      fs <- draw(s)
      fb <- bdraw(fs, s)
      if (rf == "full") {
        mu <- as.numeric(ns$eval_dpars(fb)[[1]]$mu)
        cf <- closed(fs$estimates, bkf, bkg)
        Zs[s, ] <- (mu - cf$m) / sqrt(cf$v)
        dv <- (mu - cf$m)[rows]
        Vr <- cf$V[rows, rows]
        P2[s, ] <- c(sum(dv * solve(Vr, dv)), 0)
      } else {
        f <- ns$gp_field(fb$estimates$b[bkf$b_idx],
                         fb$estimates$theta[bkf$theta_idx],
                         fb$frame$re_blocks[[kf]])
        cf <- closed(fs$estimates, bkf, bkg, field_only = TRUE)
        Zs[s, ] <- (f - cf$m) / sqrt(cf$v)
      }
    }
    tt <- proc.time()[[3]] - t0
    zm <- colMeans(Zs)
    zv <- apply(Zs, 2, stats::var)
    # per row: mean in Monte Carlo se (1/sqrt(N)), variance ratio
    cat(sprintf(paste0("Z%s %s %s %s re=%s N %d | mean z: pooled %.4f, ",
                       "max|row| %.4f (%.1f se) | var z: pooled %.3f, ",
                       "rows %.3f..%.3f (se %.3f) | rows %s var %.3f %.3f ",
                       "mean %.3f %.3f%s | %.1fs\n"),
                if (fixed) "FIXED" else "", arm, design, rt, rf, N, mean(Zs), max(abs(zm)),
                max(abs(zm)) * sqrt(N), mean(zv), min(zv), max(zv),
                sqrt(2 / N), paste(rows, collapse = ","), zv[rows[1]],
                zv[rows[2]], zm[rows[1]], zm[rows[2]],
                if (rf == "full") sprintf(" | chi2(2) of rows mean %.3f",
                                          mean(P2[, 1])) else "", tt))
  }
}
cat("DONE\n")
