# predict()'s draw of an exact gp() field from its law given each
# replicate's own parameters and other group effects, where beta is inner
# (REML = TRUE, profile = TRUE) and on the ML route (R/predict-brms.R
# gp_field_draw()). Data of test-gp-predict-draw.R.

gpdi_data <- function() {
  set.seed(9200)
  n <- 30
  d <- data.frame(x = sort(stats::runif(n, 0, 10)))
  d$y <- 2 * sin(d$x) + stats::rnorm(n, 0, 0.2)
  d
}

test_that("a field is pinned at its positions where beta is inner", {
  # 0.84.0 drew z to first order there: at a fitted position the spread
  # was 1.36 (profile) and 1.72 (REML) where the noise is 0.2, against
  # 0.246 on the ML route and 0.242 in brms
  skip_on_cran()
  d <- gpdi_data()
  nd <- data.frame(x = c(d$x[5L], 60))
  for (a in list(list(REML = TRUE),
                 list(control = frmtmb_control(profile = TRUE)))) {
    fit <- do.call(frm, c(list(bf(y ~ gp(x)), data = d,
                               family = gaussian()), a))
    sdgp <- exp(fit$estimates$theta[1L])
    sigma <- exp(fit$estimates$betad[1L])
    set.seed(3)
    p <- predict(fit, newdata = nd, summary = FALSE, ndraws = 2000)
    expect_lt(stats::sd(p[, 1L]), 3 * sigma)
    # far out the field is its prior, as on the ML route
    expect_gt(stats::sd(p[, 2L]), 0.8 * sqrt(sdgp^2 + sigma^2))
  }
})

# the data above plus a group of 5 levels with effects N(0, 0.5)
gpdi_group_data <- function() {
  d <- gpdi_data()
  d$g <- factor(rep(1:5, length.out = nrow(d)))
  u <- stats::rnorm(5, 0, 0.5)
  d$y <- d$y + u[d$g]
  d
}

test_that("a field beside a group term is pinned where beta is inner", {
  # The field's exact law given the parameters spreads rows 5 and 15 by
  # 0.25 here, under ML and REML alike. The first-order draw of the field
  # gave 1.64 (REML) and 1.29 (profile), where the ML route read 0.31
  skip_on_cran()
  d <- gpdi_group_data()
  nd <- d[c(5L, 15L), c("x", "g")]
  set.seed(3)
  p_ml <- predict(frm(bf(y ~ gp(x) + (1 | g)), data = d,
                      family = gaussian()),
                  newdata = nd, summary = FALSE, ndraws = 2000)
  for (a in list(list(REML = TRUE),
                 list(control = frmtmb_control(profile = TRUE)))) {
    fit <- do.call(frm, c(list(bf(y ~ gp(x) + (1 | g)), data = d,
                               family = gaussian()), a))
    set.seed(3)
    p <- predict(fit, newdata = nd, summary = FALSE, ndraws = 2000)
    # the profile fit has the ML estimates and the same law of them, so
    # its spread is the ML route's; REML's exact law reads 0.99 of ML's
    # here (0.252 against 0.254). 0.1 fails a spread 1.11 times too wide
    r <- apply(p, 2L, stats::sd) / apply(p_ml, 2L, stats::sd)
    expect_lt(max(abs(log(r))), 0.1)
  }
})

# The law of the latent mean at rows `rows` given the parameters of `est`
# for y ~ gp(x) + (1 | g), gaussian, in closed form from the data alone:
# the field and the group effects given y, with the group effects in
# (`with_g`) or integrated out. Squared exponential kernel at sd and
# length scale exp(theta), as gp() defines it.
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

test_that("a field and a group term are drawn from their joint law", {
  # At a replicate whose group log sd, field log sd and length scale move
  # off the estimates, the latent mean at a row is normal with the exact
  # law above, with the group term (re_formula = NULL) or with it
  # integrated out (re_formula = NA). Drawn given the group effects at
  # their first-order draw, whose variance is read at the estimates, the
  # field missed most of the group term's share: with the group log sd
  # up 2 standard errors the exact variance doubled where that draw
  # stayed put. 4 Monte Carlo standard errors of the variance at N = 3000
  # is 10 percent, so a spread 0.95 of the law fails.
  skip_on_cran()
  ns <- asNamespace("frmtmb")
  d <- gpdi_group_data()
  rows <- c(5L, 15L)
  N <- 3000
  for (a in list(list(), list(REML = TRUE))) {
    fit <- do.call(frm, c(list(bf(y ~ gp(x) + (1 | g)), data = d,
                               family = gaussian()), a))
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
        # x is sorted and distinct, so position j is row j
        mu <- out$estimates$beta[1L] + f[rows]
        if (is.null(rf)) {
          mu <- mu + out$estimates$b[bkg$b_idx][as.integer(d$g[rows])]
        }
        mu
      }, numeric(length(rows))))
      ex <- gpdi_exact(d, fs$estimates, bkf, bkg, rows, is.null(rf))
      for (j in seq_along(rows)) {
        expect_lt(abs(stats::var(M[, j]) / ex$v[j] - 1) / sqrt(2 / N), 4)
        expect_lt(abs(mean(M[, j]) - ex$m[j]) / sqrt(ex$v[j] / N), 4)
      }
    }
  }
})

test_that("the field's draw is its exact law at the replicate's parameters", {
  # A gaussian field given the parameters is normal with precision
  # C^-1 + W, C = sd^2 K at the replicate's sd and length scale. The
  # replicate here moves sd and the length scale off the estimates; a
  # deviation drawn from the precision at the estimates and read through
  # the replicate's own factor misses that variance.
  skip_on_cran()
  ns <- asNamespace("frmtmb")
  d <- gpdi_data()
  N <- 3000
  for (a in list(list(), list(REML = TRUE))) {
    fit <- do.call(frm, c(list(bf(y ~ gp(x)), data = d,
                               family = gaussian()), a))
    map <- ns$fit_draw_space(fit)$map
    v0 <- ns$fit_outer_vector(fit, map)
    dl <- numeric(length(v0))
    th <- which(map$comp == "theta")
    dl[th[1L]] <- 0.5
    dl[th[2L]] <- -0.3
    fs <- ns$fit_set_outer(fit, v0 + dl, map)
    set.seed(5)
    drawer <- ns$predict_b_drawer(fit, NULL, function(s) dl, N, TRUE)
    bk <- fit$frame$re_blocks[[1L]]
    ths <- fs$estimates$theta[bk$theta_idx]
    Fd <- t(vapply(seq_len(N), function(s) {
      out <- drawer(fs, s)
      ns$gp_field(out$estimates$b[bk$b_idx], ths,
                  out$frame$re_blocks[[1L]])
    }, numeric(length(bk$b_idx))))
    sigma <- exp(fs$estimates$betad[1L])
    # x is sorted and distinct, so position j is row j and W is diagonal
    C <- exp(2 * ths[1L]) * ns$gp_corr(ths, bk)
    W <- diag(1 / sigma^2, ncol(C))
    V <- solve(solve(C) + W)
    m <- as.vector(V %*% (W %*% (d$y - fs$estimates$beta[1L])))
    for (j in c(5L, 15L)) {
      v <- stats::var(Fd[, j])
      expect_lt(abs(v / V[j, j] - 1) / sqrt(2 / N), 4)
      expect_lt(abs(mean(Fd[, j]) - m[j]) / sqrt(V[j, j] / N), 4)
    }
  }
})

test_that("two fields are drawn from their joint law", {
  # The plan took one exact field; two of them, those of gp(x, by = g)
  # among them, were drawn to first order: 2.3 to 3.8 times the exact
  # law's spread under ML, 6 to 12.5 times under REML = TRUE, where the
  # estimate moved as well (-1.30 for -2.02). The latent mean at a
  # replicate's parameters is normal with the law computed here from the
  # data alone.
  skip_on_cran()
  ns <- asNamespace("frmtmb")
  set.seed(5483)
  n <- 40
  d <- data.frame(x = sort(stats::runif(n, 0, 8)), w = stats::runif(n, 0, 5),
                  g = factor(rep(c("a", "b"), n / 2)))
  e <- stats::rnorm(n, 0, 0.25)
  d$y1 <- 2 * sin(d$x) + cos(d$w) + e
  d$y2 <- ifelse(d$g == "a", 2 * sin(d$x), 1.5 * cos(d$x)) + e
  N <- 2000
  rows <- c(5L, 20L)
  se_kernel <- function(v, th) {
    exp(2 * th[1L]) * exp(-outer(v, v, "-")^2 / (2 * exp(2 * th[2L])))
  }
  for (f in list(bf(y1 ~ gp(x) + gp(w)), bf(y2 ~ gp(x, by = g)))) {
    two <- length(all.vars(f$formula)) == 3L && "w" %in% all.vars(f$formula)
    for (a in list(list(), list(REML = TRUE))) {
      fit <- do.call(frm, c(list(f, data = d, family = gaussian()), a))
      bks <- fit$frame$re_blocks
      expect_length(bks, 2L)
      map <- ns$fit_draw_space(fit)$map
      v0 <- ns$fit_outer_vector(fit, map)
      dl <- numeric(length(v0))
      dl[which(map$comp == "theta")] <- c(0.3, -0.2, -0.2, 0.2)
      fs <- ns$fit_set_outer(fit, v0 + dl, map)
      est <- fs$estimates
      sig <- exp(est$betad[1L])
      K <- if (two) {
        se_kernel(d$x, est$theta[bks[[1L]]$theta_idx]) +
          se_kernel(d$w, est$theta[bks[[2L]]$theta_idx])
      } else {
        A <- outer(d$g == "a", d$g == "a")
        B <- outer(d$g == "b", d$g == "b")
        A * se_kernel(d$x, est$theta[bks[[1L]]$theta_idx]) +
          B * se_kernel(d$x, est$theta[bks[[2L]]$theta_idx])
      }
      y <- if (two) d$y1 else d$y2
      H <- K[rows, ] %*% solve(K + diag(sig^2, n))
      m <- est$beta[1L] + as.vector(H %*% (y - est$beta[1L]))
      v <- diag(K[rows, rows] - H %*% K[, rows])
      set.seed(5)
      drawer <- ns$predict_b_drawer(fit, NULL, function(s) dl, N, TRUE)
      M <- t(vapply(seq_len(N), function(s) {
        out <- drawer(fs, s)
        as.numeric(ns$eval_dpars(out)[[1L]]$mu)[rows]
      }, numeric(2L)))
      for (j in 1:2) {
        expect_lt(abs(stats::var(M[, j]) / v[j] - 1) / sqrt(2 / N), 4)
        expect_lt(abs(mean(M[, j]) - m[j]) / sqrt(v[j] / N), 4)
      }
    }
  }
})
