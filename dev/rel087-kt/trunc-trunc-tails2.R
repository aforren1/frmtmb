# Lane trunc, items 1 and 3 (brms #1956, #1899): two-sided truncation
# and interval censoring with both bounds far in one tail, for every
# core family with a CDF.
#
# For one row at a time, at fixed natural-scale dpars:
#   ref  : the log-likelihood from a high-precision Rmpfr reference: the
#          window's mass from closed-form CDFs at 2000 bits, taken in the
#          tail that keeps it (S(lo) - S(hi) or F(hi) - F(lo)), a sum of
#          masses for a count, or 300-bit Romberg quadrature of the
#          density (skew_normal)
#   frm  : frmtmb's row_lpdf() on doubles (the objective's and
#          log_lik()'s composition); and its relative error
#   brms : brms 2.24.0's log_lik_<family>() on a hand-built brmsprep
#   grad : the taped gradient in the natural dpars against central
#          differences of the reference at its own precision (step 1e-30
#          at 2000 bits; 1e-8 for the quadrature), relative error with
#          the reference floored at 1e-8 (a true derivative of 0 is a
#          cancellation the tape keeps to rounding)
# A trunc case is y | trunc(lb, ub), the log density minus the window's
# log mass; an int case is y | cens(2, y2), the mass of (y, y2].
# Relative error is |v - ref| / max(1, |ref|).
#   TRUNC_ARM=<lane|base> Rscript dev/trunc-tails2.R [family ...]
source("C:/Users/adf44/source/r/frmtmb-wt-rel087/dev/rel087-kt/trunc-trunc-common.R")
suppressPackageStartupMessages(library(Rmpfr))
only <- commandArgs(TRUE)
B <- 2000
m <- function(v) mpfr(v, B)
bns <- asNamespace("brms")
fam_of <- function(f) frmtmb:::as_frmtmb_family(f)

# the window's log mass from closed-form F and S, in the tail that
# keeps it; F and S take (q, p) with p a list of mpfr dpars
fs_mass <- function(Ff, Sf) {
  function(lo, hi, p) {
    sl <- Sf(m(lo), p)
    if (as.numeric(sl) < 0.5) log(sl - Sf(m(hi), p)) else
      log(Ff(m(hi), p) - Ff(m(lo), p))
  }
}
# a count's log mass on (lo, hi] from its log pmf
sum_mass <- function(lpmf) {
  function(lo, hi, p) {
    j <- m(seq(lo + 1, hi))
    lp <- lpmf(j, p)
    mx <- max(lp)
    mx + log(sum(exp(lp - mx)))
  }
}
Phi <- function(z, lower = TRUE) Rmpfr::pnorm(z, lower.tail = lower)
lphi <- function(z) -z * z / 2 - log(2 * Const("pi", B)) / 2

refs <- list()
refs$gaussian <- list(
  fam = gaussian(), bfam = "gaussian", p = c(mu = 0, sigma = 1),
  ld = function(y, p) lphi((m(y) - p$mu) / p$sigma) - log(p$sigma),
  mass = fs_mass(function(q, p) Phi((q - p$mu) / p$sigma),
                 function(q, p) Phi((q - p$mu) / p$sigma, FALSE)),
  up = list(c(10, 11), c(40, 41)), lo = list(c(-11, -10), c(-41, -40)))
st4 <- function(t) t * (t * t + 6) / (2 * (t * t + 4)^1.5)
refs$student <- list(
  fam = student(), bfam = "student", p = c(mu = 0, sigma = 1, nu = 4),
  # nu is held at 4 by the reference's closed form
  fixed = "nu",
  ld = function(y, p) {
    t <- (m(y) - p$mu) / p$sigma
    log(m(3) / 8) - 2.5 * log1p(t * t / 4) - log(p$sigma)
  },
  mass = fs_mass(function(q, p) 0.5 + st4((q - p$mu) / p$sigma),
                 function(q, p) 0.5 - st4((q - p$mu) / p$sigma)),
  up = list(c(1e6, 2e6), c(1e80, 2e80)),
  lo = list(c(-2e6, -1e6), c(-2e80, -1e80)))
refs$lognormal <- list(
  fam = lognormal(), bfam = "lognormal", p = c(mu = 0, sigma = 1),
  ld = function(y, p) {
    lphi((log(m(y)) - p$mu) / p$sigma) - log(p$sigma) - log(m(y))
  },
  mass = fs_mass(function(q, p) Phi((log(q) - p$mu) / p$sigma),
                 function(q, p) Phi((log(q) - p$mu) / p$sigma, FALSE)),
  up = list(exp(c(10, 11)), exp(c(40, 41))),
  lo = list(exp(c(-11, -10)), exp(c(-41, -40))))
refs$shifted_lognormal <- list(
  fam = shifted_lognormal(), bfam = "shifted_lognormal",
  p = c(mu = 0, sigma = 1, ndt = 0.5),
  ld = function(y, p) {
    d <- m(y) - p$ndt
    lphi((log(d) - p$mu) / p$sigma) - log(p$sigma) - log(d)
  },
  mass = fs_mass(function(q, p) Phi((log(q - p$ndt) - p$mu) / p$sigma),
                 function(q, p) {
                   Phi((log(q - p$ndt) - p$mu) / p$sigma, FALSE)
                 }),
  up = list(0.5 + exp(c(10, 11)), 0.5 + exp(c(40, 41))),
  # the lower tail beside a shift far below the window, so that q - ndt
  # keeps its digits
  lo = list(1e-20 + exp(c(-11, -10)), 1e-20 + exp(c(-41, -40))),
  plo = c(ndt = 1e-20))
exg_parts <- function(q, p) {
  u <- p$sigma / p$beta
  z <- (q - p$mu + p$beta) / p$sigma
  list(z = z, u = u, x = exp(u * u / 2 - u * z) * Phi(z - u))
}
refs$exgaussian <- list(
  fam = exgaussian(), bfam = "exgaussian",
  p = c(mu = 0, sigma = 1, beta = 1),
  ld = function(y, p) {
    e <- exg_parts(m(y), p)
    log(e$x) - log(p$beta)
  },
  mass = fs_mass(function(q, p) {
    e <- exg_parts(q, p)
    Phi(e$z) - e$x
  }, function(q, p) {
    e <- exg_parts(q, p)
    Phi(e$z, FALSE) + e$x
  }),
  up = list(c(60, 62), c(900, 905)), lo = list(c(-11, -10), c(-41, -40)))
wb_sc <- function(p) p$mu / gamma(1 + 1 / p$shape)
refs$weibull <- list(
  fam = weibull(), bfam = "weibull", p = c(mu = 1, shape = 2),
  ld = function(y, p) {
    s <- wb_sc(p)
    k <- p$shape
    log(k) - log(s) + (k - 1) * log(m(y) / s) - (m(y) / s)^k
  },
  mass = fs_mass(function(q, p) -expm1(-(q / wb_sc(p))^p$shape),
                 function(q, p) exp(-(q / wb_sc(p))^p$shape)),
  up = list(c(8, 8.5), c(34, 35)), lo = list(c(1e-20, 2e-20),
                                             c(1e-170, 2e-170)))
refs$exponential <- list(
  fam = exponential(), bfam = "exponential", p = c(mu = 1),
  ld = function(y, p) -log(p$mu) - m(y) / p$mu,
  mass = fs_mass(function(q, p) -expm1(-q / p$mu),
                 function(q, p) exp(-q / p$mu)),
  up = list(c(50, 52), c(900, 905)), lo = list(c(1e-40, 2e-40),
                                               c(1e-300, 2e-300)))
fr_sc <- function(p) p$mu / gamma(1 - 1 / p$nu)
refs$frechet <- list(
  fam = frechet(), bfam = "frechet", p = c(mu = 2, nu = 3),
  ld = function(y, p) {
    s <- fr_sc(p)
    z <- m(y) / s
    log(p$nu) - log(s) - (1 + p$nu) * log(z) - z^(-p$nu)
  },
  mass = fs_mass(function(q, p) exp(-(q / fr_sc(p))^(-p$nu)),
                 function(q, p) -expm1(-(q / fr_sc(p))^(-p$nu))),
  up = list(c(1e14, 2e14), c(1e107, 2e107)),
  lo = list(c(0.38, 0.40), c(0.150, 0.155)))
gev_t <- function(q, p) (1 + p$xi * (q - p$mu) / p$sigma)^(-1 / p$xi)
refs$gen_extreme_value <- list(
  fam = gen_extreme_value(), bfam = "gen_extreme_value",
  p = c(mu = 0, sigma = 1, xi = 0.2),
  ld = function(y, p) {
    t <- gev_t(m(y), p)
    -log(p$sigma) + (p$xi + 1) * log(t) - t
  },
  mass = fs_mass(function(q, p) exp(-gev_t(q, p)),
                 function(q, p) -expm1(-gev_t(q, p))),
  up = list(c(5e8, 1e9), c(5e64, 1e65)),
  lo = list(c(-2.75, -2.70), c(-3.72, -3.71)))
ig_FS <- function(q, p, lower) {
  r <- sqrt(p$shape / q)
  a <- Phi(r * (q / p$mu - 1), lower)
  b <- exp(2 * p$shape / p$mu) * Phi(-r * (q / p$mu + 1))
  if (lower) a + b else a - b
}
refs$inverse.gaussian <- list(
  fam = inverse.gaussian(), bfam = "inverse.gaussian",
  p = c(mu = 1, shape = 2),
  ld = function(y, p) {
    y <- m(y)
    0.5 * log(p$shape / (2 * Const("pi", B) * y^3)) -
      p$shape * (y - p$mu)^2 / (2 * p$mu^2 * y)
  },
  mass = fs_mass(function(q, p) ig_FS(q, p, TRUE),
                 function(q, p) ig_FS(q, p, FALSE)),
  up = list(c(50, 52), c(900, 905)),
  lo = list(c(0.019, 0.020), c(0.00108, 0.00111)))
al_F <- function(q, p) {
  u <- (q - p$mu) / p$sigma
  if (as.numeric(u) < 0) p$quantile * exp((1 - p$quantile) * u) else
    1 - (1 - p$quantile) * exp(-p$quantile * u)
}
al_S <- function(q, p) {
  u <- (q - p$mu) / p$sigma
  if (as.numeric(u) < 0) 1 - p$quantile * exp((1 - p$quantile) * u) else
    (1 - p$quantile) * exp(-p$quantile * u)
}
refs$asym_laplace <- list(
  fam = asym_laplace(), bfam = "asym_laplace",
  p = c(mu = 0, sigma = 1, quantile = 0.3),
  ld = function(y, p) {
    u <- (m(y) - p$mu) / p$sigma
    w <- if (as.numeric(u) < 0) p$quantile - 1 else p$quantile
    log(p$quantile) + log(1 - p$quantile) - log(p$sigma) - u * w
  },
  mass = fs_mass(al_F, al_S),
  up = list(c(165, 170), c(3000, 3010)),
  lo = list(c(-72, -70), c(-1300, -1290)))
refs$Gamma <- list(
  # shape 2, held, so that the survivor is closed: e^(-r q) (1 + r q)
  fam = Gamma("log"), bfam = "gamma", p = c(mu = 1, shape = 2),
  fixed = "shape",
  ld = function(y, p) {
    r <- p$shape / p$mu
    2 * log(r) + log(m(y)) - r * m(y)
  },
  mass = fs_mass(function(q, p) {
    r <- p$shape / p$mu
    1 - exp(-r * q) * (1 + r * q)
  }, function(q, p) {
    r <- p$shape / p$mu
    exp(-r * q) * (1 + r * q)
  }),
  up = list(c(25, 26), c(450, 455)),
  lo = list(c(1e-20, 2e-20), c(1e-160, 2e-160)))
refs$Beta <- list(
  # shapes 2 and 2, held: F = 3 x^2 - 2 x^3
  fam = Beta(), bfam = "beta", p = c(mu = 0.5, phi = 4),
  fixed = c("mu", "phi"),
  ld = function(y, p) log(6 * m(y) * (1 - m(y))),
  mass = fs_mass(function(q, p) 3 * q^2 - 2 * q^3,
                 function(q, p) {
                   e <- 1 - q
                   3 * e^2 - 2 * e^3
                 }),
  up = list(c(1 - 2e-12, 1 - 1e-12)),
  lo = list(c(1e-20, 2e-20), c(1e-160, 2e-160)))
sn_dens <- function(t, p) {
  delta <- p$alpha / sqrt(1 + p$alpha^2)
  omega <- p$sigma / sqrt(1 - 2 * delta^2 / Const("pi", 300))
  xi <- p$mu - omega * delta * sqrt(2 / Const("pi", 300))
  z <- (t - xi) / omega
  2 / omega * Rmpfr::dnorm(z) * Rmpfr::pnorm(p$alpha * z)
}
refs$skew_normal <- list(
  fam = skew_normal(), bfam = "skew_normal", quad = TRUE,
  p = c(mu = 0, sigma = 1, alpha = 3),
  ld = function(y, p) {
    p3 <- lapply(p, function(v) mpfr(as.numeric(v), 300))
    log(sn_dens(mpfr(y, 300), p3))
  },
  mass = function(lo, hi, p) {
    p3 <- lapply(p, function(v) mpfr(as.numeric(v), 300))
    r <- integrateR(function(t) sn_dens(t, p3), mpfr(lo, 300),
                    mpfr(hi, 300), rel.tol = 1e-20, max.ord = 16)
    log(r$value)
  },
  up = list(c(8, 8.5), c(30, 31)), lo = list(c(-5, -4.5), c(-12, -11.5)))
pois_lpmf <- function(j, p) j * log(p$mu) - p$mu - lgamma(j + 1)
refs$poisson <- list(
  fam = poisson(), bfam = "poisson", p = c(mu = 3), disc = TRUE,
  ld = function(y, p) pois_lpmf(m(y), p), mass = sum_mass(pois_lpmf),
  up = list(c(60, 65), c(250, 260)),
  # the lower tail at a large mean
  lo = list(c(700, 720), c(100, 110)), plo = c(mu = 1000))
nb_lpmf <- function(j, p) {
  lgamma(j + p$shape) - lgamma(p$shape) - lgamma(j + 1) +
    p$shape * log(p$shape / (p$shape + p$mu)) +
    j * log(p$mu / (p$shape + p$mu))
}
refs$negbinomial <- list(
  fam = negbinomial(), bfam = "negbinomial", p = c(mu = 3, shape = 4),
  disc = TRUE, ld = function(y, p) nb_lpmf(m(y), p),
  mass = sum_mass(nb_lpmf),
  up = list(c(80, 90), c(1000, 1010)),
  lo = list(c(300, 320), c(1, 5)), plo = c(mu = 1000, shape = 500))
geo_lpmf <- function(j, p) j * log(p$mu / (1 + p$mu)) - log1p(p$mu)
refs$geometric <- list(
  fam = geometric(), bfam = "geometric", p = c(mu = 3), disc = TRUE,
  ld = function(y, p) geo_lpmf(m(y), p), mass = sum_mass(geo_lpmf),
  up = list(c(200, 210), c(3000, 3010)))
bin_lpmf <- function(j, p) {
  lgamma(p$trials + 1) - lgamma(j + 1) - lgamma(p$trials - j + 1) +
    j * log(p$mu) + (p$trials - j) * log1p(-p$mu)
}
refs$binomial <- list(
  fam = binomial(), bfam = "binomial", p = c(mu = 0.01), disc = TRUE,
  trials = 1000, ld = function(y, p) bin_lpmf(m(y), p),
  mass = sum_mass(bin_lpmf),
  up = list(c(100, 110), c(500, 510)),
  lo = list(c(880, 890), c(500, 510)), plo = c(mu = 0.99))
bb_lpmf <- function(j, p) {
  a <- p$mu * p$phi
  b <- (1 - p$mu) * p$phi
  n <- p$trials
  lgamma(n + 1) - lgamma(j + 1) - lgamma(n - j + 1) +
    lgamma(j + a) + lgamma(n - j + b) - lgamma(n + a + b) -
    (lgamma(a) + lgamma(b) - lgamma(a + b))
}
refs$beta_binomial <- list(
  fam = beta_binomial(), bfam = "beta_binomial",
  p = c(mu = 0.1, phi = 50), disc = TRUE, trials = 1000,
  ld = function(y, p) bb_lpmf(m(y), p), mass = sum_mass(bb_lpmf),
  up = list(c(400, 410), c(900, 910)),
  lo = list(c(500, 510), c(30, 40)), plo = c(mu = 0.9, phi = 50))
refs$discrete_weibull <- list(
  fam = discrete_weibull(), bfam = "discrete_weibull",
  p = c(mu = 0.5, shape = 1.5), disc = TRUE,
  ld = function(y, p) {
    y <- m(y)
    log(p$mu^(y^p$shape) - p$mu^((y + 1)^p$shape))
  },
  mass = function(lo, hi, p) {
    log(p$mu^(m(lo + 1)^p$shape) - p$mu^(m(hi + 1)^p$shape))
  },
  up = list(c(17, 19), c(120, 125)))

# the zero-inflated and hurdle families: a window above zero is the
# base's window times the weight of the base part
zh <- function(base, fam, bfam, w, hurdle = FALSE) {
  b <- refs[[base]]
  wn <- if (hurdle) "hu" else "zi"
  lw <- function(p) {
    l <- log1p(-p[[wn]])
    if (hurdle && isTRUE(b$disc)) {
      l <- l - log1p(-exp(b$ld(0, p)))
    }
    l
  }
  list(fam = fam, bfam = bfam, p = c(b$p, setNames(w, wn)),
       fixed = b$fixed, disc = b$disc, trials = b$trials,
       ld = function(y, p) b$ld(y, p) + lw(p),
       mass = function(lo, hi, p) b$mass(lo, hi, p) + lw(p),
       up = b$up,
       lo = if (is.null(b$plo) && !isTRUE(b$disc)) b$lo,
       plo = NULL)
}
refs$zero_inflated_poisson <- zh("poisson", zero_inflated_poisson(),
                                 "zero_inflated_poisson", 0.3)
refs$hurdle_poisson <- zh("poisson", hurdle_poisson(), "hurdle_poisson",
                          0.3, TRUE)
refs$zero_inflated_negbinomial <- zh("negbinomial",
                                     zero_inflated_negbinomial(),
                                     "zero_inflated_negbinomial", 0.3)
refs$hurdle_negbinomial <- zh("negbinomial", hurdle_negbinomial(),
                              "hurdle_negbinomial", 0.3, TRUE)
refs$zero_inflated_binomial <- zh("binomial", zero_inflated_binomial(),
                                  "zero_inflated_binomial", 0.3)
refs$zero_inflated_beta_binomial <- zh("beta_binomial",
                                       zero_inflated_beta_binomial(),
                                       "zero_inflated_beta_binomial", 0.3)
refs$hurdle_lognormal <- zh("lognormal", hurdle_lognormal(),
                            "hurdle_lognormal", 0.3, TRUE)
refs$hurdle_gamma <- zh("Gamma", hurdle_gamma(), "hurdle_gamma", 0.3, TRUE)
refs$zero_inflated_beta <- zh("Beta", zero_inflated_beta(),
                              "zero_inflated_beta", 0.3)
refs$zero_inflated_asym_laplace <- zh("asym_laplace",
                                      zero_inflated_asym_laplace(),
                                      "zero_inflated_asym_laplace", 0.3)

# brms 2.24.0's pointwise log density of one row on a hand-built prep
brms_ll <- function(r, p, y, lb = NULL, ub = NULL, cens = NULL,
                    y2 = NULL) {
  dp <- lapply(as.list(p), function(v) matrix(v, 1, 1))
  dp$trials <- NULL
  dat <- list(Y = y, lb = lb, ub = ub, cens = cens, rcens = y2,
              trials = r$trials)
  dat <- dat[!vapply(dat, is.null, NA)]
  prep <- structure(list(dpars = dp, data = dat, ndraws = 1, nobs = 1,
                         family = brms::brmsfamily(r$bfam)),
                    class = "brmsprep")
  f <- get(paste0("log_lik_", r$bfam), bns)
  tryCatch(suppressWarnings(as.numeric(f(1, prep))),
           error = function(e) paste("ERROR", conditionMessage(e)))
}

rel <- function(v, r) abs(v - r) / max(1, abs(r))
fe <- function(v) {
  if (is.character(v)) return(v)
  if (!is.finite(v)) return(format(v))
  formatC(v, digits = 1, format = "e")
}
for (nm in names(refs)) {
  if (length(only) && !nm %in% only) next
  r <- refs[[nm]]
  fam <- fam_of(r$fam)
  disc <- isTRUE(r$disc)
  for (side in c("up", "lo")) {
    wins <- r[[side]]
    if (is.null(wins)) next
    p0 <- if (side == "lo" && !is.null(r$plo)) {
      v <- r$p
      v[names(r$plo)] <- r$plo
      v
    } else r$p
    pall <- p0
    if (!is.null(r$trials)) pall <- c(pall, trials = r$trials)
    pm <- lapply(as.list(pall), m)
    for (wi in seq_along(wins)) {
      w <- wins[[wi]]
      lb <- w[1]
      ub <- w[2]
      y <- if (disc) round((lb + ub) / 2) else (lb + ub) / 2
      lo_edge <- if (disc) lb - 1 else lb
      for (kind in c("trunc", "int")) {
        av <- if (kind == "trunc") list(trunc_lb = lb, trunc_ub = ub) else
          list(cens = 2, cens_y2 = ub)
        yy <- if (kind == "trunc") y else lo_edge
        if (!is.null(r$trials)) av$trials <- r$trials
        refll <- function(pp) {
          if (kind == "trunc") {
            r$ld(yy, pp) - r$mass(lo_edge, ub, pp)
          } else {
            r$mass(lo_edge, ub, pp)
          }
        }
        ref <- as.numeric(refll(pm))
        dpl <- as.list(p0)
        frm_v <- tryCatch(as.numeric(suppressWarnings(
          frmtmb:::row_lpdf(fam, yy, yy, dpl, av, NULL))),
          error = function(e) paste("ERROR", conditionMessage(e)))
        bl <- if (kind == "trunc") {
          brms_ll(r, pall, yy, lb = lb, ub = ub)
        } else {
          brms_ll(r, pall, yy, cens = 2, y2 = ub)
        }
        # the gradient in the free natural dpars
        free <- setdiff(names(p0), r$fixed)
        gerr <- if (!length(free)) "none" else tryCatch({
          tp <- RTMB::MakeTape(function(th) {
            dd <- dpl
            for (k in seq_along(free)) dd[[free[k]]] <- th[k]
            sum(frmtmb:::row_lpdf(fam, yy, yy, dd, av, NULL))
          }, unname(p0[free]))
          g <- as.numeric(tp$jacobian(unname(p0[free])))
          # central differences of the reference at its own precision:
          # Richardson differences on doubles were 7e-3 off a component
          # of 1e-8 (dev/trunc-graddbg.R)
          h <- if (isTRUE(r$quad)) 1e-8 else 1e-30
          gr <- vapply(seq_along(free), function(j) {
            at <- function(s) {
              pp <- pm
              pp[[free[j]]] <- pp[[free[j]]] + s * m(h)
              refll(pp)
            }
            as.numeric((at(1) - at(-1)) / (2 * m(h)))
          }, 0)
          if (any(!is.finite(g))) paste0("nonfinite(", paste(g, collapse = ","),
                                         ")") else
            max(abs(g - gr) / pmax(abs(gr), 1e-8))
        }, error = function(e) paste("ERROR", conditionMessage(e)))
        cat(sprintf(
          "%-27s %-2s %d %-5s ref %14.8g | frm %-8s | brms %-8s | grad %s\n",
          nm, side, wi, kind, ref,
          if (is.character(frm_v)) frm_v else fe(rel(frm_v, ref)),
          if (is.character(bl)) bl else fe(rel(bl, ref)),
          if (is.character(gerr)) gerr else fe(gerr)))
      }
    }
  }
}
cat("DONE trunc-tails2\n")
