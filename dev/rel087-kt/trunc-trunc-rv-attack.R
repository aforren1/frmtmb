# Reviewer of lane trunc (2026-12-03): targeted cases against 2000-bit
# Rmpfr references. Each row: the relative error of row_lpdf() on
# doubles (|v - ref| / max(1, |ref|)), of the tape's value at the point,
# and of the taped gradient in the free natural dpars against 2000-bit
# central differences (step 1e-30), floored at 1e-8.
#   TRUNC_ARM=<lane|base> Rscript dev/reviews/trunc-rv-attack.R
source("C:/Users/adf44/source/r/frmtmb-wt-rel087/dev/rel087-kt/trunc-trunc-common.R")
suppressPackageStartupMessages(library(Rmpfr))
B <- 2000
m <- function(v) mpfr(v, B)
fam_of <- function(f) frmtmb:::as_frmtmb_family(f)
Phi <- function(z, lower = TRUE) Rmpfr::pnorm(z, lower.tail = lower)
lphi <- function(z) -z * z / 2 - log(2 * Const("pi", B)) / 2
# log(a - b) and log(a + b) of mpfr
lmass_tail <- function(Sf, Ff) {
  function(lo, hi, p) {
    sl <- if (is.finite(lo)) Sf(m(lo), p) else m(1)
    sh <- if (is.finite(hi)) Sf(m(hi), p) else m(0)
    if (as.numeric(sl) < 0.5) return(log(sl - sh))
    fh <- if (is.finite(hi)) Ff(m(hi), p) else m(1)
    fl <- if (is.finite(lo)) Ff(m(lo), p) else m(0)
    log(fh - fl)
  }
}
gauss <- list(
  fam = gaussian(),
  ld = function(y, p) lphi((m(y) - p$mu) / p$sigma) - log(p$sigma),
  mass = lmass_tail(function(q, p) Phi((q - p$mu) / p$sigma, FALSE),
                    function(q, p) Phi((q - p$mu) / p$sigma)))
expo <- list(
  fam = exponential(),
  ld = function(y, p) -log(p$mu) - m(y) / p$mu,
  mass = lmass_tail(function(q, p) if (q <= 0) m(1) else exp(-q / p$mu),
                    function(q, p) if (q <= 0) m(0) else -expm1(-q / p$mu)))
wsc <- function(p) p$mu / gamma(1 + 1 / p$shape)
weib <- list(
  fam = weibull(),
  ld = function(y, p) {
    s <- wsc(p)
    k <- p$shape
    log(k / s) + (k - 1) * log(m(y) / s) - (m(y) / s)^k
  },
  mass = lmass_tail(function(q, p) if (q <= 0) m(1) else exp(-(q / wsc(p))^p$shape),
                    function(q, p) {
                      if (q <= 0) m(0) else -expm1(-(q / wsc(p))^p$shape)
                    }))
# GEV: F = exp(-t^(-1/xi)), t = 1 + xi (q - mu) / sigma; 0 / 1 outside
gev_t <- function(q, p) 1 + p$xi * (q - p$mu) / p$sigma
gevF <- function(q, p) {
  t <- gev_t(q, p)
  if (as.numeric(t) <= 0) return(if (as.numeric(p$xi) > 0) m(0) else m(1))
  exp(-t^(-1 / p$xi))
}
gevS <- function(q, p) {
  t <- gev_t(q, p)
  if (as.numeric(t) <= 0) return(if (as.numeric(p$xi) > 0) m(1) else m(0))
  -expm1(-t^(-1 / p$xi))
}
gev <- list(
  fam = gen_extreme_value(),
  ld = function(y, p) {
    t <- gev_t(m(y), p)
    -log(p$sigma) - (1 + 1 / p$xi) * log(t) - t^(-1 / p$xi)
  },
  mass = lmass_tail(gevS, gevF))
# nbinom1: size r = mu / phi
nb1_lpmf <- function(j, p) {
  r <- p$mu / p$phi
  lgamma(j + r) - lgamma(r) - lgamma(j + 1) + r * log(r / (r + p$mu)) +
    j * log(p$mu / (r + p$mu))
}
nb1 <- list(
  fam = nbinom1(),
  ld = function(y, p) nb1_lpmf(m(y), p),
  mass = function(lo, hi, p) {
    j <- m(seq(lo + 1, hi))
    lp <- nb1_lpmf(j, p)
    mx <- max(lp)
    mx + log(sum(exp(lp - mx)))
  })
pois_lpmf <- function(j, p) j * log(p$mu) - p$mu - lgamma(j + 1)
pois <- list(
  fam = poisson(),
  ld = function(y, p) pois_lpmf(m(y), p),
  mass = function(lo, hi, p) {
    j <- m(seq(lo + 1, hi))
    lp <- pois_lpmf(j, p)
    mx <- max(lp)
    mx + log(sum(exp(lp - mx)))
  })
binom_lpmf <- function(j, p, n = 20) {
  lgamma(m(n) + 1) - lgamma(j + 1) - lgamma(m(n) - j + 1) +
    j * log(p$mu) + (n - j) * log1p(-p$mu)
}
binom <- list(
  fam = binomial(), trials = 20,
  ld = function(y, p) binom_lpmf(m(y), p),
  mass = function(lo, hi, p) {
    j <- m(seq(max(lo + 1, 0), min(hi, 20)))
    lp <- binom_lpmf(j, p)
    mx <- max(lp)
    mx + log(sum(exp(lp - mx)))
  })
# a two-component mixture of the references above, theta1 the log odds
# of component 1 against component 2
mix2 <- function(a, b, fam) {
  sp <- function(p, k) {
    nm <- names(p)
    sel <- grepl(paste0(k, "$"), nm) & !grepl("^theta", nm)
    out <- p[sel]
    names(out) <- sub(paste0(k, "$"), "", names(out))
    out
  }
  lw <- function(p) {
    l1 <- p$theta1 - log1p(exp(p$theta1))
    c(l1, -log1p(exp(p$theta1)))
  }
  lse2 <- function(x, y) {
    if (!is.finite(as.numeric(x))) return(y)
    if (!is.finite(as.numeric(y))) return(x)
    mx <- if (x > y) x else y
    mx + log(exp(x - mx) + exp(y - mx))
  }
  list(fam = fam,
       ld = function(y, p) {
         w <- lw(p)
         lse2(w[[1]] + a$ld(y, sp(p, 1)), w[[2]] + b$ld(y, sp(p, 2)))
       },
       mass = function(lo, hi, p) {
         w <- lw(p)
         lse2(w[[1]] + a$mass(lo, hi, sp(p, 1)),
              w[[2]] + b$mass(lo, hi, sp(p, 2)))
       })
}
mgg <- mix2(gauss, gauss, mixture(gaussian(), gaussian()))
mew <- mix2(expo, weib, mixture(exponential(), weibull()))
mge <- mix2(gauss, expo, mixture(gaussian(), exponential()))

# kind: "trunc" (y | trunc(lb, ub)), "int" (cens(2) on (lb, ub]),
# "right" (cens(1) at y with trunc(lb, ub)), "left" (cens(-1) at y)
cases <- list(
  # the switch at S(lo) = 1/2: lo at the median exactly and 1e-12 off
  list("gauss int at median", gauss, c(mu = 0, sigma = 1), "int", 0, 0.5),
  list("gauss int median+1e-12", gauss, c(mu = 0, sigma = 1), "int", 1e-12,
       0.5),
  list("gauss int median-1e-12", gauss, c(mu = 0, sigma = 1), "int", -1e-12,
       0.5),
  list("gauss int straddle -1,38", gauss, c(mu = 0, sigma = 1), "int", -1, 38),
  list("gauss int straddle -38,1", gauss, c(mu = 0, sigma = 1), "int", -38, 1),
  list("gauss int straddle -39,39", gauss, c(mu = 0, sigma = 1), "int", -39,
       39),
  list("gauss int 0.5,40", gauss, c(mu = 0, sigma = 1), "int", 0.5, 40),
  list("gauss narrow 3,3+1e-9", gauss, c(mu = 0, sigma = 1), "int", 3,
       3 + 1e-9),
  list("gauss narrow 39,39+1e-6", gauss, c(mu = 0, sigma = 1), "int", 39,
       39 + 1e-6),
  list("gauss right 40 | ub 41", gauss, c(mu = 0, sigma = 1), "right", NA,
       41, y = 40),
  list("gauss left -40 | lb -41", gauss, c(mu = 0, sigma = 1), "left", -41,
       NA, y = -40),
  list("gauss right 40 | lb 39 ub 41", gauss, c(mu = 0, sigma = 1), "right",
       39, 41, y = 40),
  list("gauss trunc lb 40 only", gauss, c(mu = 0, sigma = 1), "trunc", 40,
       NA, y = 40.5),
  list("gauss trunc ub -40 only", gauss, c(mu = 0, sigma = 1), "trunc", NA,
       -40, y = -40.5),
  list("expo trunc lb 0 ub 1e-300", expo, c(mu = 1), "trunc", 0, 1e-300,
       y = 5e-301),
  list("expo trunc lb -1 ub 2", expo, c(mu = 1), "trunc", -1, 2, y = 1),
  list("expo int 0,2", expo, c(mu = 1), "int", 0, 2),
  list("expo int 1e-20,2e-20", expo, c(mu = 1), "int", 1e-20, 2e-20),
  list("expo int 0.69,0.70 (median)", expo, c(mu = 1), "int", log(2), 0.7),
  list("weib trunc lb 0 ub 2", weib, c(mu = 1, shape = 2), "trunc", 0, 2,
       y = 1),
  list("weib int 0,1e-100", weib, c(mu = 1, shape = 2), "int", 0, 1e-100),
  list("weib int 30,31 shape 0.5", weib, c(mu = 1, shape = 0.5), "int",
       3e4, 3.1e4),
  list("weib right 0.5 | ub 1e-3?", weib, c(mu = 1, shape = 2), "right", NA,
       3, y = 0.5),
  list("gev trunc lb below support", gev, c(mu = 0, sigma = 1, xi = 0.3),
       "trunc", -5, 1, y = 0),
  list("gev trunc ub above support xi<0", gev, c(mu = 0, sigma = 1, xi = -0.3),
       "trunc", -1, 5, y = 0),
  list("gev int far upper xi 0.01", gev, c(mu = 0, sigma = 1, xi = 0.01),
       "int", 600, 610),
  list("gev int lower xi -0.2", gev, c(mu = 0, sigma = 1, xi = -0.2),
       "int", -4, -3.9),
  list("gev int at upper end xi -0.2", gev, c(mu = 0, sigma = 1, xi = -0.2),
       "int", 4.9, 4.999),
  list("nbinom1 trunc far 400-420", nb1, c(mu = 3, phi = 1), "trunc", 400,
       420, y = 410),
  list("nbinom1 trunc far 2600-2620", nb1, c(mu = 3, phi = 1), "trunc", 2600,
       2620, y = 2610),
  list("nbinom1 int 0,1 (lb-1 = -1?)", nb1, c(mu = 3, phi = 1), "int", 0, 1),
  list("pois trunc lb=ub-1 299-300", pois, c(mu = 3), "trunc", 299, 300,
       y = 300),
  list("pois trunc lb 1 ub 2", pois, c(mu = 3), "trunc", 1, 2, y = 1),
  list("pois trunc lb 0 ub 1", pois, c(mu = 3), "trunc", 0, 1, y = 0),
  list("binom trunc lb 19 ub 20", binom, c(mu = 0.4), "trunc", 19, 20, y = 20),
  list("binom trunc lb 15 ub 20", binom, c(mu = 0.4), "trunc", 15, 20, y = 17),
  list("binom int 18,20", binom, c(mu = 0.4), "int", 18, 20),
  list("binom trunc lb 0 ub 2 mu .99", binom, c(mu = 0.99), "trunc", 0, 2,
       y = 1),
  list("mixgg far, pi1 e-40", mgg, c(mu1 = 0, sigma1 = 1, mu2 = 0, sigma2 = 2,
                                     theta1 = -40), "int", 60, 61),
  list("mixgg far lower, pi1 e-40", mgg, c(mu1 = 0, sigma1 = 1, mu2 = 0,
                                           sigma2 = 2, theta1 = -40),
       "int", -61, -60),
  list("mixgg trunc far", mgg, c(mu1 = 0, sigma1 = 1, mu2 = 3, sigma2 = 1,
                                 theta1 = 2), "trunc", 40, 41, y = 40.5),
  list("mixgg trunc far past 1e-308", mgg, c(mu1 = 0, sigma1 = 1, mu2 = 3,
                                             sigma2 = 1, theta1 = 2),
       "trunc", 45, 46, y = 45.5),
  list("mixgg theta1 30, far", mgg, c(mu1 = 0, sigma1 = 1, mu2 = 0,
                                      sigma2 = 3, theta1 = 30), "int", 30, 31),
  list("mixew far upper", mew, c(mu1 = 1, mu2 = 1, shape2 = 2, theta1 = 0),
       "int", 300, 301),
  list("mixew lb 0 ub 1e-200", mew, c(mu1 = 1, mu2 = 1, shape2 = 2,
                                      theta1 = 0), "trunc", 0, 1e-200,
       y = 5e-201),
  list("mixge lb 0 ub 1", mge, c(mu1 = 0, sigma1 = 1, mu2 = 1, theta1 = 0),
       "trunc", 0, 1, y = 0.5),
  list("mixge int -3,-2 (expo none)", mge, c(mu1 = 0, sigma1 = 1, mu2 = 1,
                                            theta1 = 0), "int", -3, -2),
  list("mixge right -1 | lb -2", mge, c(mu1 = 0, sigma1 = 1, mu2 = 1,
                                        theta1 = 0), "right", -2, NA, y = -1),
  list("mixge left -1", mge, c(mu1 = 0, sigma1 = 1, mu2 = 1, theta1 = 0),
       "left", NA, NA, y = -1)
)

rel <- function(v, r) abs(v - r) / max(1, abs(r))
fe <- function(v) {
  if (is.character(v)) return(v)
  if (!is.finite(v)) return(format(v))
  formatC(v, digits = 1, format = "e")
}
for (k in cases) {
  nm <- k[[1]]
  r <- k[[2]]
  p0 <- k[[3]]
  kind <- k[[4]]
  lb <- k[[5]]
  ub <- k[[6]]
  y <- k$y
  fam <- fam_of(r$fam)
  disc <- identical(fam$type, "discrete")
  lo <- if (is.na(lb)) -Inf else if (disc) lb - 1 else lb
  hi <- if (is.na(ub)) Inf else ub
  av <- switch(kind,
    trunc = c(if (!is.na(lb)) list(trunc_lb = lb),
              if (!is.na(ub)) list(trunc_ub = ub)),
    int = list(cens = 2, cens_y2 = ub),
    right = c(list(cens = 1), if (!is.na(lb)) list(trunc_lb = lb),
              if (!is.na(ub)) list(trunc_ub = ub)),
    left = c(list(cens = -1), if (!is.na(lb)) list(trunc_lb = lb),
             if (!is.na(ub)) list(trunc_ub = ub)))
  if (!is.null(r$trials)) av$trials <- r$trials
  yy <- if (kind == "int") lb else y
  refll <- function(pp) {
    switch(kind,
      trunc = r$ld(yy, pp) - r$mass(lo, hi, pp),
      int = r$mass(if (disc) lb else lb, ub, pp),
      right = r$mass(yy, hi, pp) - r$mass(lo, hi, pp),
      left = r$mass(lo, yy, pp) - r$mass(lo, hi, pp))
  }
  pm <- lapply(as.list(p0), m)
  ref <- tryCatch(as.numeric(refll(pm)), error = function(e) NA_real_)
  dpl <- as.list(p0)
  v <- tryCatch(as.numeric(suppressWarnings(
    frmtmb:::row_lpdf(fam, yy, yy, dpl, av, NULL))),
    error = function(e) paste("ERROR", conditionMessage(e)))
  free <- names(p0)
  tv <- NA_real_
  gtxt <- tryCatch({
    tp <- RTMB::MakeTape(function(th) {
      dd <- dpl
      for (j in seq_along(free)) dd[[free[j]]] <- th[j]
      sum(frmtmb:::row_lpdf(fam, yy, yy, dd, av, NULL))
    }, unname(p0))
    tv <- as.numeric(tp(unname(p0)))
    g <- as.numeric(tp$jacobian(unname(p0)))
    h <- 1e-30
    gr <- vapply(seq_along(free), function(j) {
      at <- function(s) {
        pp <- pm
        pp[[free[j]]] <- pp[[free[j]]] + s * m(h)
        refll(pp)
      }
      as.numeric((at(1) - at(-1)) / (2 * m(h)))
    }, 0)
    if (any(!is.finite(g))) {
      paste0("nonfinite(", paste(signif(g, 3), collapse = ","), ")")
    } else {
      fe(max(abs(g - gr) / pmax(abs(gr), 1e-8)))
    }
  }, error = function(e) paste("ERROR", conditionMessage(e)))
  cat(sprintf("%-34s ref %16.10g | frm %-8s %-18s | tape %-8s | grad %s\n",
              nm, ref,
              if (is.character(v)) v else fe(rel(v, ref)),
              if (is.character(v)) "" else sprintf("(%.10g)", v),
              fe(rel(tv, ref)), gtxt))
}
cat("DONE trunc-rv-attack\n")
