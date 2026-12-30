# The ordinal densities where a category is improbable: a linear
# predictor far beyond the thresholds. brms 2.24.0 evaluates its ordinal
# densities and log_lik() on the log scale for every link (#1962,
# #1192); frmtmb's must be finite, with a finite gradient, wherever the
# log probability is a double. The referee is a 256-bit Rmpfr
# evaluation that reads each tail of each link directly.

ordt_tau <- c(-1, 0.5, 2)
# |eta| = 1e16 is left out: there the gap 1.5 between two thresholds is
# one ulp of tau - eta, and only the links that read the gap itself
# recover the category (brms 2.24.0's log_lik() is -Inf there)
# 1e8: cauchit's categories; 1e4 and 1000: past probit's switch to its
# tail series and cloglog's clamp; 40: where the logit saturates
ordt_eta <- c(-1e8, -1e4, -1000, -40, 0, 40, 1000, 1e8)

ordt_mp <- function(x) Rmpfr::mpfr(x, 256)

# the families whose internal threshold vector is (tau_1, log increments)
ordt_ordered <- function(fam) fam %in% c("cumulative", "hurdle_cumulative")

# log F and log(1 - F) of each ordinal link at an mpfr argument, each
# from its own tail
ordt_log_inv_logit <- function(c) {
  if (c < 0) c - log1p(exp(c)) else -log1p(exp(-c))
}
ordt_logF <- function(X, link) {
  switch(link,
    logit = ordt_log_inv_logit(X),
    probit_approx = ordt_log_inv_logit(0.07056 * X^3 + 1.5976 * X),
    probit = {
      if (X < -100) {
        # the Mills-ratio series: 40 terms are below 1e-100 here
        z <- 1 / X^2
        s <- ordt_mp(0)
        term <- ordt_mp(1)
        for (k in 1:40) {
          term <- -term * (2 * k - 1) * z
          s <- s + term
        }
        -X^2 / 2 - log(-X) - 0.5 * log(2 * Rmpfr::Const("pi", 256)) +
          log1p(s)
      } else if (X > 100) {
        log1p(-exp(ordt_logF(-X, "probit")))
      } else {
        log(Rmpfr::pnorm(X))
      }
    },
    cloglog = if (X < -1000) X else log(-expm1(-exp(X))),
    cauchit = log(0.5 + atan(X) / Rmpfr::Const("pi", 256)),
    softit = if (X < -1000) X else {
      s <- if (X > 1000) X + exp(-X) else log1p(exp(X))
      log(s) - log1p(s)
    })
}
ordt_logS <- function(X, link) {
  switch(link,
    cloglog = -exp(X),
    softit = {
      s <- if (X > 1000) X + exp(-X) else log1p(exp(X))
      -log1p(s)
    },
    ordt_logF(-X, link))
}

# log P(Y = y) from M[[k]] = tau_k - eta, a list of mpfr numbers
ordt_ref <- function(fam, link, M, y, hu = 0.3) {
  K1 <- length(M)
  l1m <- function(d) log(-expm1(d))
  if (fam == "hurdle_cumulative") {
    if (y == 0) return(log(ordt_mp(hu)))
    return(log1p(-ordt_mp(hu)) + ordt_ref("cumulative", link, M, y))
  }
  if (fam == "cumulative") {
    if (y == 1) return(ordt_logF(M[[1]], link))
    if (y == K1 + 1) return(ordt_logS(M[[K1]], link))
    lFb <- ordt_logF(M[[y - 1]], link)
    if (lFb < log(ordt_mp(0.5))) {
      lFa <- ordt_logF(M[[y]], link)
      return(lFa + l1m(lFb - lFa))
    }
    lSb <- ordt_logS(M[[y - 1]], link)
    return(lSb + l1m(ordt_logS(M[[y]], link) - lSb))
  }
  if (fam %in% c("sratio", "cratio")) {
    out <- ordt_mp(0)
    sr <- fam == "sratio"
    for (j in seq_len(min(y - 1, K1))) {
      out <- out + if (sr) ordt_logS(M[[j]], link) else
        ordt_logF(-M[[j]], link)
    }
    if (y <= K1) {
      out <- out + if (sr) ordt_logF(M[[y]], link) else
        ordt_logS(-M[[y]], link)
    }
    return(out)
  }
  # acat: category k is prod_{j < k} F(x_j) prod_{j >= k} (1 - F(x_j)),
  # x_j = eta - tau_j, normalized
  p <- lapply(seq_len(K1 + 1), function(k) {
    s <- ordt_mp(0)
    for (j in seq_len(K1)) {
      s <- s + if (link == "logit") {
        if (j < k) -M[[j]] else ordt_mp(0)
      } else if (j < k) ordt_logF(-M[[j]], link) else
        ordt_logS(-M[[j]], link)
    }
    s
  })
  m <- p[[1]]
  for (v in p) if (v > m) m <- v
  tot <- ordt_mp(0)
  for (v in p) tot <- tot + exp(v - m)
  p[[y]] - m - log(tot)
}

# the reference's value and its derivative in eta, read at the doubles
# tau_k - eta that frmtmb itself forms; a forward difference at 256
# bits with a step of 1e-30 is exact to about 1e-30 relative
ordt_ref_pair <- function(fam, link, eta, y, tau = ordt_tau) {
  M <- lapply(tau - eta, ordt_mp)
  h <- ordt_mp(1e-30) * max(1, abs(eta))
  v <- ordt_ref(fam, link, M, y)
  d <- (ordt_ref(fam, link, lapply(M, function(m) m - h), y) - v) / h
  c(v = Rmpfr::asNumeric(v), d = Rmpfr::asNumeric(d))
}

ordt_points <- function(fam, link) {
  ys <- if (fam == "hurdle_cumulative") 0:4 else 1:4
  pts <- expand.grid(eta = ordt_eta, y = ys)
  r <- t(mapply(function(e, y) ordt_ref_pair(fam, link, e, y), pts$eta,
                pts$y))
  pts$ref <- r[, "v"]
  pts$dref <- r[, "d"]
  # an eta where every category's log probability is a double, which the
  # one-step density needs: it sums every category, each times a 0 or 1
  ok <- is.finite(pts$ref) & is.finite(pts$dref)
  pts$all_ok <- ave(ok, pts$eta, FUN = all)
  # only where the log probability and its derivative are doubles
  pts[ok, ]
}

ordt_fams <- c("cumulative", "sratio", "cratio", "acat", "hurdle_cumulative")

test_that("every ordinal density is finite where its log probability is", {
  skip_on_cran()
  skip_if_not_installed("Rmpfr")
  osa <- methods::getClass("osa", where = asNamespace("RTMB"))
  for (fam in ordt_fams) {
    for (link in frmtmb:::brms_mu_links[[fam]]) {
      lab <- paste(fam, link)
      ff <- get(fam, asNamespace("frmtmb"))(link = link)
      raw <- frmtmb:::ord_raw_from_tau(ordt_tau, ordt_ordered(fam))
      ex <- list(tau_raw = raw)
      pts <- ordt_points(fam, link)
      dp <- function(mu) list(mu = mu, hu = 0.3)
      # the doubles, as logLik() of a fit and log_lik() of draws read them
      v <- ff$lpdf(pts$y, dp(pts$eta), list(), ex)
      expect_true(all(is.finite(v)), label = paste(lab, "finite"))
      err <- abs(v - pts$ref) / pmax(1, abs(pts$ref))
      # 1e-7: at |eta| = 1e8 the gap between two thresholds is 1.5e-8 of
      # tau - eta, and that much of a cauchit or softit category's
      # probability is the conditioning of the doubles themselves
      expect_lt(max(err), 1e-7, label = paste(lab, "value"))
      # one tape over every point: each row's derivative in its own eta,
      # and a term one row does not read must not reach another row's
      tp <- RTMB::MakeTape(function(e) {
        ff$lpdf(pts$y, dp(e), list(), ex)
      }, pts$eta)
      J <- as.matrix(tp$jacobian(pts$eta))
      expect_true(all(is.finite(J)), label = paste(lab, "gradient"))
      expect_identical(J[row(J) != col(J)], numeric(nrow(pts)^2 - nrow(pts)),
                       label = paste(lab, "no row reads another"))
      expect_lt(max(abs(diag(J) - pts$dref) / pmax(1, abs(pts$dref))), 1e-7,
                label = paste(lab, "derivative"))
      # the one-step density reads the same values, at the etas where
      # every category's log probability is a double; the hurdle has no
      # one-step density
      if (fam != "hurdle_cumulative") {
        o <- pts$all_ok
        vo <- ff$lpdf(methods::new(osa, x = as.numeric(pts$y[o]),
                                   keep = matrix(1, sum(o), 1)),
                      dp(pts$eta[o]), list(), ex)
        expect_true(all(is.finite(as.numeric(vo))),
                    label = paste(lab, "one-step finite"))
        expect_lt(max(abs(as.numeric(vo) - v[o]) / pmax(1, abs(v[o]))),
                  1e-12, label = paste(lab, "one-step value"))
      }
    }
  }
})

test_that("softit's category keeps its digits however close its thresholds", {
  skip_if_not_installed("Rmpfr")
  # F(a) - F(b) from the gap itself: as a difference of two log odds it
  # was 1e-4 off at a gap of 1e-10 and eta = -1000, and -Inf at 1e16
  mp <- function(x) Rmpfr::mpfr(x, 600)
  s <- function(X) {
    if (X < -1000) exp(X) else if (X > 1000) X + exp(-X) else log1p(exp(X))
  }
  ref <- function(e, g) {
    b <- -e
    a <- b + mp(g)
    log(s(a) - s(b)) - log1p(s(a)) - log1p(s(b))
  }
  fam <- cumulative("softit")
  for (eta in c(-1e16, -1e8, -1000, -45, -39, 0, 5, 40, 1000)) {
    for (g in c(1e-10, 1.5, 60)) {
      lab <- paste("eta", eta, "gap", g)
      x <- c(eta, 0, log(g))
      tp <- RTMB::MakeTape(function(p) {
        fam$lpdf(2, list(mu = p[1]), list(), list(tau_raw = p[2:3]))
      }, x)
      e <- mp(eta)
      h <- mp(1e-60) * max(1, abs(eta))
      v <- ref(e, g)
      d <- Rmpfr::asNumeric((ref(e + h, g) - v) / h)
      v <- Rmpfr::asNumeric(v)
      expect_lt(abs(tp(x) - v), 1e-14 * max(1, abs(v)), label = lab)
      expect_lt(abs(tp$jacobian(x)[1] - d), 1e-13, label = lab)
      expect_true(all(is.finite(tp$jacfun()$jacobian(x))), label = lab)
    }
  }
  # thresholds that touch hold no probability
  expect_identical(fam$lpdf(2, list(mu = 0), list(),
                            list(tau_raw = c(1, -Inf))), -Inf)
})

test_that("a crossed cs() category leaves the other rows' one-step density", {
  # The one-step density cannot index the category, its response being
  # on the tape, so every category's term is multiplied by an indicator;
  # a crossed pair's log is NaN, and 0 * NaN made every row NaN. Rows 2
  # and 3 have category 3 crossed and take categories 1 and 4
  osa <- methods::getClass("osa", where = asNamespace("RTMB"))
  cs <- matrix(c(0, 0, 0, 0, -2, 0, 0, -2, 0), 3, 3, byrow = TRUE)
  raw <- c(-1, log(0.5), log(1))
  y <- c(2, 1, 4)
  dp <- list(mu = c(0, 0, 0), disc = c(1, 1, 1), .cs = cs)
  for (lk in c("logit", "probit", "cauchit")) {
    fam <- cumulative(lk)
    a <- fam$lpdf(y, dp, list(), list(tau_raw = raw))
    b <- fam$lpdf(methods::new(osa, x = y, keep = matrix(1, 3, 1)), dp,
                  list(), list(tau_raw = raw))
    expect_true(all(is.finite(a)), label = lk)
    expect_lt(max(abs(as.numeric(b) - a) / abs(a)), 1e-12, label = lk)
    # a row that takes the crossed category is undefined on both paths,
    # the log of a negative number
    a3 <- allow_warnings(fam$lpdf(c(2, 3, 4), dp, list(),
                                  list(tau_raw = raw)), "NaNs produced")
    b3 <- allow_warnings(
      fam$lpdf(methods::new(osa, x = c(2, 3, 4), keep = matrix(1, 3, 1)),
               dp, list(), list(tau_raw = raw)), "NaNs produced")
    expect_true(is.nan(a3[2]) && is.nan(as.numeric(b3)[2]), label = lk)
    expect_equal(as.numeric(b3)[-2], a3[-2], tolerance = 1e-12, label = lk)
  }
})

test_that("a cs() fit with two crossed rows keeps its other residuals", {
  skip_on_cran()
  # 300 rows, the last six at extreme x, where two rows' other
  # thresholds cross at the fit: the one-step residuals of the other
  # rows stay finite (all 300 were lost when a crossed category reached
  # every row)
  set.seed(20261203)
  n <- 300
  d <- data.frame(x = c(rnorm(n - 6), c(-6, -5, -4, 4, 5, 6)))
  u <- rlogis(n) + 0.5 * d$x
  d$y <- 1L + (u > -1 + 0.4 * d$x) + (u > 0.3) + (u > 1.5 - 0.4 * d$x)
  fit <- allow_warnings(frm(y ~ cs(x), family = cumulative(), data = d),
                        "Category specific effects")
  est <- fit$estimates
  lp <- Filter(function(l) identical(l$dpar, "mu"), fit$frame$linpreds)[[1L]]
  b <- est[[lp$cs[[1L]]$par]]
  tau <- frmtmb:::ord_threshold_values(family(fit), est$tau_raw)
  thr <- matrix(tau, n, 3, byrow = TRUE) - outer(d$x, b)
  crossed <- which(apply(thr, 1, function(t) any(diff(t) <= 0)))
  expect_gt(length(crossed), 0)
  r <- allow_warnings(residuals(fit, type = "osa")[, "Estimate"],
                      "one-step-ahead residuals are not finite")
  expect_true(all(is.finite(r[-crossed])))
})

test_that("the grouped-threshold densities are finite in the same tails", {
  # each row reads its own group's slice, so each group must give the
  # ungrouped density of its thresholds, in value and derivative, which
  # the test above holds to the referee in the same tails
  tau2 <- c(-0.5, 1)
  lay <- frmtmb:::thres_layout(c(3L, 2L))
  for (fam in ordt_fams) {
    ordered <- ordt_ordered(fam)
    raw1 <- frmtmb:::ord_raw_from_tau(ordt_tau, ordered)
    raw2 <- frmtmb:::ord_raw_from_tau(tau2, ordered)
    for (link in frmtmb:::brms_mu_links[[fam]]) {
      lab <- paste(fam, link, "thres(gr = )")
      ff <- get(fam, asNamespace("frmtmb"))(link = link)
      gl <- ff$ord_glpdf_make(lay, ordered)
      y0 <- if (fam == "hurdle_cumulative") 0L else 1L
      pts <- expand.grid(eta = ordt_eta, g = 1:2, y = y0:4)
      pts <- pts[pts$y <= ifelse(pts$g == 1L, 4L, 3L), ]
      dp <- function(mu) list(mu = mu, hu = 0.3)
      one <- function(e, g) {
        rw <- if (g == 1L) raw1 else raw2
        ff$lpdf(pts$y[pts$g == g], dp(e), list(), list(tau_raw = rw))
      }
      want <- c(one(pts$eta[pts$g == 1L], 1L), one(pts$eta[pts$g == 2L], 2L))
      ord <- order(pts$g)
      pts <- pts[ord, ]
      ok <- is.finite(want)
      av <- list(thres_gr = pts$g)
      tp <- RTMB::MakeTape(function(e) {
        gl(pts$y, dp(e), av, list(tau_raw = c(raw1, raw2)))
      }, pts$eta)
      v <- gl(pts$y, dp(pts$eta), av, list(tau_raw = c(raw1, raw2)))
      expect_identical(is.finite(v), ok, label = paste(lab, "finite"))
      expect_lt(max(abs(v[ok] - want[ok]) / pmax(1, abs(want[ok]))),
                1e-12, label = paste(lab, "value"))
      J <- as.matrix(tp$jacobian(pts$eta))
      g1 <- diag(as.matrix(RTMB::MakeTape(function(e) one(e, 1L),
        pts$eta[pts$g == 1L])$jacobian(pts$eta[pts$g == 1L])))
      g2 <- diag(as.matrix(RTMB::MakeTape(function(e) one(e, 2L),
        pts$eta[pts$g == 2L])$jacobian(pts$eta[pts$g == 2L])))
      gw <- c(g1, g2)
      fin <- ok & is.finite(gw)
      expect_true(all(is.finite(diag(J)[fin])),
                  label = paste(lab, "gradient"))
      expect_lt(max(abs(diag(J)[fin] - gw[fin]) / pmax(1, abs(gw[fin]))),
                1e-12, label = paste(lab, "derivative"))
    }
  }
})

test_that("the improbable categories of brms 2.24.0's own test hold", {
  # brms 2.24.0, tests.log_lik.R, "ordinal log_lik is finite for
  # improbable categories": the values brms 2.23.0 gave as -Inf, NaN
  # and -Inf, and the two-category case it failed on
  lp <- function(fam, mu, y, thres) {
    ff <- get(fam, asNamespace("frmtmb"))()
    raw <- frmtmb:::ord_raw_from_tau(thres, fam == "cumulative")
    ff$lpdf(y, list(mu = mu), list(), list(tau_raw = raw))
  }
  expect_equal(lp("cumulative", -750, 2, c(0, 2)), -750 + log1p(-exp(-2)),
               tolerance = 1e-14)
  expect_equal(lp("sratio", 750, 1, c(0, 2)), -750, tolerance = 1e-14)
  expect_equal(lp("acat", 85, 10, 0:8), 0)
  expect_equal(lp("cratio", 0.4, 2, 0.3), log(stats::plogis(0.1)),
               tolerance = 1e-14)
})

test_that("the ordinal densities are brms 2.24.0's log_lik far out", {
  skip_on_cran()
  skip_unless_brms()
  # brms's R-side log_lik_<family>() on a prep built by hand, one draw
  # per eta and one observation, as brms's own test builds it.
  # probit_approx is left out: brms's R side reads it as pnorm() while
  # its Stan program, which frmtmb follows, reads Phi_approx()
  bll <- function(fam, link, eta, y, tau) {
    nd <- length(eta)
    prep <- structure(list(
      dpars = list(mu = matrix(eta, nd, 1), disc = matrix(1, nd, 1),
                   hu = matrix(0.3, nd, 1)),
      thres = list(thres = matrix(tau, nd, length(tau), byrow = TRUE)),
      data = list(Y = y), family = list(link = link), ndraws = nd),
      class = "brmsprep")
    get(paste0("log_lik_", fam), asNamespace("brms"))(1, prep)
  }
  for (fam in ordt_fams) {
    for (link in setdiff(frmtmb:::brms_mu_links[[fam]], "probit_approx")) {
      ff <- get(fam, asNamespace("frmtmb"))(link = link)
      raw <- frmtmb:::ord_raw_from_tau(ordt_tau, ordt_ordered(fam))
      for (y in if (fam == "hurdle_cumulative") 0:4 else 1:4) {
        b <- bll(fam, link, ordt_eta, y, ordt_tau)
        v <- ff$lpdf(rep(y, length(ordt_eta)),
                     list(mu = ordt_eta, hu = 0.3), list(),
                     list(tau_raw = raw))
        ok <- is.finite(b)
        expect_true(all(is.finite(v[ok])),
                    label = paste(fam, link, y, "finite where brms is"))
        expect_lt(max(abs(v[ok] - b[ok]) / pmax(1, abs(b[ok]))), 1e-7,
                  label = paste(fam, link, y))
      }
    }
  }
})
