# Lane gpdraw, second fix round: the assertions of
# tests/testthat/test-gp-draw-inner.R that the first ulp run did not
# cover, over 20 perturbations of the response, y * (1 + 2e-15 k),
# k = 1..20, each with the test's own seeds:
# - "a field beside a group term is pinned where beta is inner": REML and
#   profile sd within exp(0.1) of ML's (|log ratio| / 0.1 < 1);
# - "a field and a group term are drawn from their joint law": variance
#   and mean statistics against 4, ML and REML, re_formula NULL and NA.
# Prints each statistic and a PASS count per assertion.
# Args: label (the BLAS the R running this uses)
args <- commandArgs(TRUE)
lab <- if (length(args)) args[1] else "ref"
.libPaths(c("C:/Users/adf44/source/r/wt-gpdraw-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")),
    as.character(packageVersion("frmtmb")), "brms",
    as.character(packageVersion("brms")), "blas", lab,
    extSoftVersion()[["BLAS"]], La_library(), "\n")
ns <- asNamespace("frmtmb")
quiet <- function(expr) suppressWarnings(suppressMessages(expr))
gpdi_data <- function() {
  set.seed(9200)
  n <- 30
  d <- data.frame(x = sort(stats::runif(n, 0, 10)))
  d$y <- 2 * sin(d$x) + stats::rnorm(n, 0, 0.2)
  d
}
gpdi_group_data <- function() {
  d <- gpdi_data()
  d$g <- factor(rep(1:5, length.out = nrow(d)))
  u <- stats::rnorm(5, 0, 0.5)
  d$y <- d$y + u[d$g]
  d
}
gpdi_exact <- function(d, est, bkf, bkg, rows, with_g) {
  thf <- est$theta[bkf$theta_idx]
  sdg <- exp(est$theta[bkg$theta_idx][1L])
  sig <- exp(est$betad[1L])
  b0 <- est$beta[1L]
  n <- nrow(d)
  Kf <- exp(2 * thf[1L]) *
    exp(-outer(d$x, d$x, "-")^2 / (2 * exp(2 * thf[2L])))
  Kg <- sdg^2 * outer(d$g, d$g, "==")
  S <- Kf + Kg + diag(sig^2, n)
  Kr <- if (with_g) Kf + Kg else Kf
  A <- Kr[rows, , drop = FALSE] %*% solve(S)
  list(m = b0 + as.vector(A %*% (d$y - b0)),
       v = diag(Kr[rows, rows] - A %*% Kr[, rows]))
}
cnt <- list()
tally <- function(nm, ok) cnt[[nm]] <<- c(cnt[[nm]], ok)
for (k in 1:20) {
  d <- gpdi_group_data()
  d$y <- d$y * (1 + 2e-15 * k)
  nd <- d[c(5L, 15L), c("x", "g")]
  set.seed(3)
  p_ml <- quiet(predict(quiet(frm(bf(y ~ gp(x) + (1 | g)), data = d,
                                  family = gaussian())),
                        newdata = nd, summary = FALSE, ndraws = 2000))
  for (rt in c("reml", "profile")) {
    a <- if (rt == "reml") list(REML = TRUE) else
      list(control = frmtmb_control(profile = TRUE))
    fit <- quiet(do.call(frm, c(list(bf(y ~ gp(x) + (1 | g)), data = d,
                                     family = gaussian()), a)))
    set.seed(3)
    p <- quiet(predict(fit, newdata = nd, summary = FALSE, ndraws = 2000))
    r <- apply(p, 2L, stats::sd) / apply(p_ml, 2L, stats::sd)
    s <- max(abs(log(r))) / 0.1
    tally(paste("beside", rt, "vs ml"), s < 1)
    cat(sprintf("ULP2 %s k %2d beside %s | |log ratio|/0.1 %.3f\n", lab, k,
                rt, s))
  }
  rows <- c(5L, 15L)
  N <- 3000
  for (rt in c("ml", "reml")) {
    a <- if (rt == "reml") list(REML = TRUE) else list()
    fit <- quiet(do.call(frm, c(list(bf(y ~ gp(x) + (1 | g)), data = d,
                                     family = gaussian()), a)))
    bks <- fit$frame$re_blocks
    kf <- which(vapply(bks, function(b) identical(b$covstruct, "gp"), NA))
    bkf <- bks[[kf]]
    bkg <- bks[[setdiff(seq_along(bks), kf)]]
    map <- ns$fit_draw_space(fit)$map
    v0 <- ns$fit_outer_vector(fit, map)
    th <- which(map$comp == "theta")
    dl <- numeric(length(v0))
    dl[th[bkf$theta_idx]] <- c(0.3, -0.2)
    dl[th[bkg$theta_idx]] <- 0.6
    fs <- ns$fit_set_outer(fit, v0 + dl, map)
    for (rf in list(NULL, NA)) {
      set.seed(5)
      drawer <- ns$predict_b_drawer(fit, rf, function(s) dl, N, TRUE)
      ths <- fs$estimates$theta[bkf$theta_idx]
      M <- t(vapply(seq_len(N), function(s) {
        out <- drawer(fs, s)
        f <- ns$gp_field(out$estimates$b[bkf$b_idx], ths,
                         out$frame$re_blocks[[kf]])
        mu <- out$estimates$beta[1L] + f[rows]
        if (is.null(rf)) {
          mu <- mu + out$estimates$b[bkg$b_idx][as.integer(d$g[rows])]
        }
        mu
      }, numeric(length(rows))))
      ex <- gpdi_exact(d, fs$estimates, bkf, bkg, rows, is.null(rf))
      rfl <- if (is.null(rf)) "NULL" else "NA"
      for (j in seq_along(rows)) {
        sv <- abs(stats::var(M[, j]) / ex$v[j] - 1) / sqrt(2 / N)
        sm <- abs(mean(M[, j]) - ex$m[j]) / sqrt(ex$v[j] / N)
        tally(paste("joint var", rt, rfl), sv < 4)
        tally(paste("joint mean", rt, rfl), sm < 4)
        cat(sprintf(paste0("ULP2 %s k %2d joint %s re %s row %d | var stat ",
                           "%.2f | mean stat %.2f (bound 4)\n"),
                    lab, k, rt, rfl, rows[j], sv, sm))
      }
    }
  }
}
for (nm in names(cnt)) {
  cat(sprintf("ULP2SUM %s %s pass %d of %d\n", lab, nm, sum(cnt[[nm]]),
              length(cnt[[nm]])))
}
cat("DONE\n")
