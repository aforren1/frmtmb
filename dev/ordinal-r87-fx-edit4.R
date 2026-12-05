# Lane ordinal, fix round 1 (review findings 2 and 3): the links.
# cloglog: logit_eta back to the 0.86.0 form, which the binomial-type
# densities read; the ordinal families read ord_logit_eta, which adds
# one upper clamp. probit: the tail's log term on the leading-term
# continuation, no series. cauchit: ord_logit_eta only, one exp.
rep1 <- function(s, old, new) {
  hits <- gregexpr(old, s, fixed = TRUE)[[1]]
  if (length(hits) != 1L || hits[1] < 0) {
    stop("not exactly one match: ", substr(old, 1, 60))
  }
  sub(old, new, s, fixed = TRUE)
}
f <- "C:/Users/adf44/source/r/frmtmb-wt-ordinal/R/links.R"
s <- paste(readLines(f), collapse = "\n")
s <- rep1(s, '    # up to 3.6e-12 relative (the review\'s dev/optima-rev-links.R).
    #
    # Above eta = 709.78 exp(eta) overflows, and the log-odds with it:
    # an infinite log-odds gave the derivative of log F, which is 0
    # there, as 0 * Inf = NaN, and made an ordinal category\'s
    # log-probability NaN where it is 0 (cumulative("cloglog") at
    # eta = -1000, dev/ordinal-r87-probe.R). So it is read at 709.78
    # and continued with slope one: exact wherever exp(eta) is a
    # double, finite beyond, where log(1 - F) = -exp(eta) is not one.
    # Each clamp is exact on its inside, and off it lands within half an
    # ulp of eta of its bound, so the upper one is taken twice: once at
    # 1000, which brings eta below 2^62 back near 1000, and then at
    # 709.78; the lower one again after them, for an eta whose ulp
    # exceeds 1000.
    logit_eta = function(eta) {
      lo <- -40
      hi <- 709.78
      e <- eta + 0.5 * ((lo - eta) + abs(lo - eta))
      h <- e - 0.5 * ((e - 1000) + abs(e - 1000))
      h <- h - 0.5 * ((h - hi) + abs(h - hi))
      h <- h + 0.5 * ((lo - h) + abs(lo - h))
      t <- exp(h)
      log(-expm1(-t)) + t + (eta - e) + (e - h)
    }
  ),', '    # up to 3.6e-12 relative (the review\'s dev/optima-rev-links.R).
    logit_eta = function(eta) {
      lo <- -40
      e <- eta + 0.5 * ((lo - eta) + abs(lo - eta))
      t <- exp(e)
      log(-expm1(-t)) + t + (eta - e)
    },
    # The ordinal families\' log odds: also read at 700 above and
    # continued with slope one. Past 709.78 exp(eta) overflows, and an
    # infinite log odds gave the derivative of log F, which is 0 there,
    # as 0 * Inf = NaN: a certain category, cumulative("cloglog") at
    # y = 1 and eta = -1000, had a NaN gradient and, through the masked
    # form of the density, a NaN value (dev/ordinal-r87-probe.R). At 700
    # rather than 709.78 because the reverse sweep forms products of
    # exp(eta) with its own adjoints, which overflowed from 709.4
    # (the review\'s dev/reviews/ordinal-rv-cll.R). So log(1 - F) =
    # -exp(eta) is exact down to -1.0e304 and a finite stand-in below.
    # The clamp lands within half an ulp of eta of 700, so it holds to
    # an eta of 1.4e17, where that ulp passes the 9 left before exp()
    # overflows. Kept off logit_eta because the binomial-type densities
    # gain nothing from it and would pay for it on every row
    # (dev/ordinal-r87-fx-prof2.R).
    ord_logit_eta = function(eta) {
      lo <- -40
      hi <- 700
      e <- eta + 0.5 * ((lo - eta) + abs(lo - eta))
      h <- e - 0.5 * ((e - hi) + abs(e - hi))
      t <- exp(h)
      log(-expm1(-t)) + t + (eta - e) + (e - h)
    }
  ),')
s <- rep1(s, '    #
    # The continuation is the tail\'s asymptotic (Mills ratio) series,
    # log pnorm(-a) = -a^2 / 2 - log(a) - log(2 pi) / 2 + log1p(s(a)),
    # taken from a = 1000 on: four terms of s are exact to double
    # precision there. The leading term alone, used through 0.86.0,
    # dropped log(a / 1000) and so erred by 2.3 at eta = 1e4 (4.6e-8
    # relative), and its derivative by 1.2e-4 relative
    # (dev/ordinal-r87-probe.R); brms 2.24.0\'s log_Phi() uses the same
    # series below -37.
    logit_eta = function(eta) {
      cap <- 1000
      e <- eta - 0.5 * ((eta - cap) + abs(eta - cap))
      e <- e + 0.5 * ((-cap - e) + abs(-cap - e))
      # max(|eta|, cap), exactly cap inside, so the correction is 0 there
      a <- cap + 0.5 * ((abs(eta) - cap) + abs(abs(eta) - cap))
      tail <- function(a) {
        z <- 1 / (a * a)
        -0.5 * a * a - log(a) +
          log1p(z * (-1 + z * (3 + z * (-15 + 105 * z))))
      }
      # sign() rather than e / cap: the tape\'s derivative of the clamped
      # e is 0 only to rounding, 2e-17, and times tail(a) that put 1e-4
      # into the derivative at eta = 1e16
      RTMB::pnorm(e, log.p = TRUE) - RTMB::pnorm(-e, log.p = TRUE) -
        sign(eta) * (tail(a) - tail(cap))
    }', '    #
    # The continuation is the tail\'s asymptotic (Mills ratio) series,
    # log pnorm(-a) = -a^2 / 2 - log(a) - log(2 pi) / 2 + log1p(s(a)),
    # from a = 1000 on, written as its change from 1000: the quadratic
    # and the log term. The leading quadratic alone, without log(a /
    # 1000), was 2.3 off at eta = 1e4 (4.6e-8 relative), and its
    # derivative 1e-6 off at 1000 (dev/ordinal-r87-probe.R); brms
    # 2.24.0\'s log_Phi() reads the same series. The rest, s(a) - s(1000)
    # with s(a) = -1 / a^2 + 3 / a^4 - ..., is under 1e-6 in value
    # (2e-12 relative) and is left out: each operation here is taped on
    # every row of every fit with the link, inside 1000 as well.
    # sign() rather than e / cap: the tape\'s derivative of the clamped e
    # is 0 only to rounding, 2e-17, and times the quadratic that put
    # 1e-4 into the derivative at eta = 1e16.
    logit_eta = function(eta) {
      cap <- 1000
      e <- eta - 0.5 * ((eta - cap) + abs(eta - cap))
      e <- e + 0.5 * ((-cap - e) + abs(-cap - e))
      # |eta| - 1000 outside, exactly 0 inside
      ad <- abs(eta - e)
      RTMB::pnorm(e, log.p = TRUE) - RTMB::pnorm(-e, log.p = TRUE) +
        sign(eta) * (0.5 * ad * (ad + 2 * cap) + log1p(ad / cap))
    }')
s <- rep1(s, '    mu_eta  = function(eta) 1 / (pi * (1 + eta^2)),
    # F(eta) = 2 atan(exp(asinh(eta))) / pi, and 1 - F(eta) is the same
    # at -eta. exp(asinh(eta)) is eta + sqrt(1 + eta^2) without that
    # sum\'s cancellation below zero, so each tail is read directly, as
    # brms 2.24.0\'s log_inv_cauchit() reads them through atan2().
    logit_eta = function(eta) {
      a <- asinh(eta)
      log(atan(exp(a))) - log(atan(exp(-a)))
    }
  ),', '    mu_eta  = function(eta) 1 / (pi * (1 + eta^2)),
    # The ordinal families\' log odds. F(eta) = 2 atan(v) / pi with
    # v = exp(asinh(eta)), and 1 - F(eta) = 2 atan(1 / v) / pi. v is
    # eta + sqrt(1 + eta^2) without that sum\'s cancellation below zero,
    # so each tail is read directly, as brms 2.24.0\'s log_inv_cauchit()
    # reads them through atan2(). It is ord_logit_eta and not logit_eta
    # because only a difference of two values needs it: one value keeps
    # 8 digits to 3.2e9 through the plain form, which costs one atan
    # where this costs six transcendental operations
    # (dev/ordinal-r87-fx-prof2.R).
    ord_logit_eta = function(eta) {
      v <- exp(asinh(eta))
      log(atan(v)) - log(atan(1 / v))
    }
  ),')
writeLines(strsplit(s, "\n")[[1]], f)
cat("EDIT4 DONE\n")
