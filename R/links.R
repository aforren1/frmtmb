#' Link functions
#'
#' The links frmtmb accepts, what each one maps, and where each one may
#' be used. Every family constructor takes a `link` argument for the
#' mean and a `link_<dpar>` argument for each of its other
#' distributional parameters, so `student(link_sigma = "softplus")`
#' puts sigma on a softplus. The roster follows brms 2.24.0: a model
#' ported from brms is fitted through the same inverse link.
#'
#' A link is defined here over plain arithmetic that RTMB overloads,
#' not through [stats::make.link()], because `make.link()` clamps at C
#' level in ways the automatic differentiation tape cannot see.
#'
#' @section The roster:
#'
#' `g` is the link and `g^-1` its inverse. The inverse is the one that
#' does the work: it maps a linear predictor to the parameter, so its
#' RANGE is the parameter support the link fits. `eta` is the linear
#' predictor and `mu` the parameter.
#'
#' | Link | `g(mu)` | `g^-1(eta)` | Range | Robust field |
#' |---|---|---|---|---|
#' | `identity` | `mu` | `eta` | the real line | |
#' | `log` | `log(mu)` | `exp(eta)` | positive | `log_eta` |
#' | `softplus` | `log(expm1(mu))` | `log1p(exp(eta))` | positive | `log_eta` |
#' | `squareplus` | `(mu^2 - 1) / mu` | `(eta + sqrt(eta^2 + 4)) / 2` | positive | `log_eta` |
#' | `inverse` | `1 / mu` | `1 / eta` | positive | |
#' | `1/mu^2` | `1 / mu^2` | `1 / sqrt(eta)` | positive | |
#' | `sqrt` | `sqrt(mu)` | `eta^2` | non-negative | `log_eta` |
#' | `logit` | `log(mu / (1 - mu))` | `1 / (1 + exp(-eta))` | the unit interval | `logit_eta` |
#' | `probit` | `qnorm(mu)` | `pnorm(eta)` | the unit interval | `logit_eta` |
#' | `probit_approx` | `qnorm(mu)` | `plogis(0.07056 eta^3 + 1.5976 eta)` | the unit interval | `logit_eta` |
#' | `cloglog` | `log(-log(1 - mu))` | `1 - exp(-exp(eta))` | the unit interval | `logit_eta` |
#' | `cauchit` | `tan(pi (mu - 0.5))` | `0.5 + atan(eta) / pi` | the unit interval | |
#' | `softit` | `log(expm1(mu / (1 - mu)))` | `s / (1 + s)` for `s = log1p(exp(eta))` | the unit interval | `logit_eta` |
#' | `logm1` | `log(mu - 1)` | `1 + exp(eta)` | above one | |
#' | `log1p` | `log1p(mu)` | `expm1(eta)` | above minus one | |
#' | `power12` | `log((mu - 1) / (2 - mu))` | `1 + 1 / (1 + exp(-eta))` | between one and two | |
#' | `tan_half` | `tan(mu / 2)` | `2 atan(eta)` | the circle | |
#'
#' `probit_approx` is the one pair that is not an exact inverse, in
#' frmtmb and in brms alike. brms generates Stan code that uses
#' `Phi_approx()`, the logistic of a cubic, while its own R-side
#' `inv_link()` answers `pnorm()`. The Stan form is the one a ported
#' model was fitted with, so it is the form used here.
#'
#' `sqrt` is not injective on the whole line. brms allows it for a
#' count mean anyway, and so does frmtmb.
#'
#' @section Links for the mean:
#'
#' Each family constructor takes, for `mu`, the links brms 2.24.0 takes
#' for that family, and refuses the rest by name with the set it
#' allows: `bernoulli("sqrt")` is an error, as in brms, because a
#' probability on `eta^2` is not bounded by one. The sets are read out
#' of brms by a script rather than copied by hand. The first link
#' listed is the default.
#'
#' The link may be written unquoted, as in `student(identity)` or
#' `negbinomial(sqrt)`, as `stats::family()` and brms allow. Only the
#' link for the mean can be; a `link_<dpar>` argument is a string.
#'
#' A custom link object (see Custom links) is not held to the table:
#' brms has no such object, and a user who writes one has said what
#' range the mean has. [frmtmb_family()] checks no set at all, because
#' an extension family is free to mean something else by its own `mu`.
#'
#' `nbinom1`, `tweedie`, `huber` and `compois` have no brms family.
#' They take the set of the nearest brms family: `negbinomial`,
#' `Gamma`, `gaussian` and `com_poisson`, in that order.
#'
#' | Family | Links for `mu` |
#' |---|---|
#' | `gaussian`, `student`, `skew_normal` | `identity`, `log`, `inverse`, `softplus`, `squareplus`, and every unit-interval link |
#' | `lognormal`, `shifted_lognormal`, `hurdle_lognormal` | `identity`, `inverse` |
#' | `Gamma`, `weibull`, `exponential`, `hurdle_gamma` | `log`, `identity`, `inverse`, `softplus`, `squareplus` |
#' | `asym_laplace`, `exgaussian`, `zero_inflated_asym_laplace` | `identity`, `log`, `inverse`, `softplus`, `squareplus` |
#' | `poisson`, `negbinomial`, `negbinomial2` (through `brmsfamily()`), `geometric`, `compois`, `com_poisson` (through `brmsfamily()`), and the zero-inflated and hurdle counts | `log`, `identity`, `sqrt`, `softplus`, `squareplus` |
#' | `binomial`, `bernoulli`, `Beta`, `xbeta`, `zero_inflated_binomial`, `zero_inflated_beta`, `zero_inflated_beta_binomial`, `zero_one_inflated_beta` | `logit`, `probit`, `probit_approx`, `cloglog`, `cauchit`, `softit`, `identity`, `log` |
#' | `beta_binomial` | the same list WITHOUT `log`: brms's own table for this one family stops at `identity` |
#' | `inverse.gaussian` | `1/mu^2`, `inverse`, `identity`, `log`, `softplus`, `squareplus` |
#' | `von_mises` | `tan_half`, `identity` |
#' | `cumulative`, `hurdle_cumulative`, `acat` | `logit`, `probit`, `probit_approx`, `cloglog`, `cauchit`, `softit` |
#' | `sratio`, `cratio` | `logit`, `probit`, `probit_approx`, `cloglog`, `cauchit` |
#' | `ordbeta` | `logit`, `probit`, `probit_approx`, `cloglog`, `cauchit` |
#' | `categorical`, `multinomial`, `dirichlet_multinomial`, `dirichlet` | `logit` |
#' | `logistic_normal` | `identity` |
#' | `dirichlet2`, through `brmsfamily()` | `log`, `softplus`, `squareplus`, `identity`, `logm1` |
#' | `frechet` | `log`, `identity`, `inverse`, `softplus`, `squareplus` |
#' | `gen_extreme_value` | `identity`, `log`, `inverse`, `softplus`, `squareplus` |
#' | `discrete_weibull` | `logit`, `probit`, `probit_approx`, `cloglog`, `cauchit`, `softit`, `identity` |
#'
#' An ordinal family's `link` names the cumulative distribution
#' function the thresholds are read through, not a link on a mean, so
#' only a link whose inverse maps onto the unit interval can serve.
#'
#' `acat()` reads its link in two forms, as brms does
#' (`brms:::inv_link_acat()`). On the logit a category probability is
#' `c(1, cumprod(exp(x)))` normalized, the log-linear form. Off the
#' logit it is a product of distribution functions times a reversed
#' product of survivals, normalized. The second form agrees with the
#' first when the distribution function is logistic, so it generalizes
#' the same model rather than replacing it.
#'
#' @section Links for the other distributional parameters:
#'
#' `link_<dpar>` takes the values brms allows for that parameter, and
#' the set is fixed by what the parameter must stay inside. The first
#' link listed is the default.
#'
#' | Parameter | Argument | Links |
#' |---|---|---|
#' | `sigma`, `shape`, `phi`, `kappa`, `beta`, `ndt`, `disc`, and the `nu` of `compois` | `link_sigma` and so on | `log`, `identity`, `softplus`, `squareplus` |
#' | `nu` of `student` and `frechet` | `link_nu` | `logm1`, `identity` |
#' | `zi`, `hu`, `zoi`, `coi`, `quantile` | `link_zi`, `link_hu`, `link_zoi`, `link_coi`, `link_quantile` | `logit`, `identity` |
#' | `alpha` of `skew_normal` | `link_alpha` | `identity`, `log`, `softplus`, `squareplus` |
#' | `xi` of `gen_extreme_value` | `link_xi` | `log1p`, `identity` |
#' | `xi` of `ordbeta` | `link_xi` | `identity`, `log1p` |
#'
#' `identity` is in every one of those sets because brms puts it there.
#' It lets a parameter that must stay positive go negative, which the
#' density then reports as a `NaN` rather than as a bad link. It is
#' offered so that a brms model ports, not because it is a good choice.
#'
#' The `power` of `tweedie()` takes no argument. It is confined to the
#' open interval from one to two, `power12` is the only link in the
#' roster that maps onto it, and brms has no tweedie to port from.
#'
#' A prior class is a distributional parameter name, so changing a
#' parameter's link changes where its prior sits. `set_prior(class =
#' "sigma")` is a density on sigma itself, and the placement `frm()`
#' gives it is read from sigma's link, so changing `link_sigma` changes
#' the Jacobian that prior carries. See [set_prior()].
#'
#' @section What a robust field buys:
#'
#' An inverse link SATURATES. `plogis(40)` is exactly one in double
#' precision, and so is `1 - exp(-exp(4))`. A density written over
#' `1 - mu` then reads `log(0)`, which is `-Inf` with an unusable
#' gradient, where the true log density is an ordinary `-40`. The
#' linear predictor never saturated, so a link that carries a robust
#' field recovers the quantity the density actually needs from the
#' linear predictor directly: `logit_eta` gives the log odds and
#' `log_eta` the log mean.
#'
#' The field is present only where the plain round trip measurably
#' saturates AND an exact form exists. `cauchit` has no such field: its
#' tails are polynomial, so the plain round trip keeps eight digits out
#' to a linear predictor of 3.2e9. The difference of two of its values,
#' an ordinal category's probability, is lost from 1e8, so the ordinal
#' families read each tail of the Cauchy distribution function
#' directly.
#' `inverse` and `1/mu^2` cannot overflow or underflow at any
#' representable positive linear predictor.
#'
#' Nothing has to be done to use this. A family whose link carries the
#' field is put on the robust form of its density automatically:
#' `binomial()` on `dbinom_robust()`, `negbinomial()` on its density in
#' the log mean.
#'
#' @section Custom links:
#'
#' Wherever a link is taken, a list is taken instead of a name. It must
#' carry `name`, `linkfun`, `linkinv` and `mu_eta`, the derivative of
#' `linkinv`, which `frm_linpred(se.fit = TRUE)` and every delta-method
#' interval read. `logit_eta` and `log_eta` are optional; supply one
#' only if it is exact.
#'
#' @return A link is not a free-standing function. It is named to a
#'   family constructor, which resolves it against the registry and
#'   carries it on the fitted model, so the value a link contributes is
#'   the scale each distributional parameter is estimated on. Read it
#'   back with `$link` and `$link_<dpar>` on the family, and read a custom link's own fields with
#'   the list that was supplied. This page documents the roster.
#' @seealso [frmtmb-families] for the constructors that take these,
#'   [set_prior()] for what a link does to a prior.
#' @name frmtmb-links
#' @examples
#' set.seed(1)
#' d <- data.frame(x = rnorm(80))
#' d$y <- rbinom(80, 1, pnorm(0.4 + 0.8 * d$x))
#'
#' # the mean on a probit rather than a logit
#' fixef_by_dpar(frm(bf(y ~ x), family = bernoulli(link = "probit"),
#'                   data = d))$mu
#'
#' # a link on a parameter that is not the mean
#' d$z <- rnorm(80, 1 + d$x, exp(0.2 + 0.3 * d$x))
#' frm(bf(z ~ x, sigma ~ x), family = student(link_sigma = "log"), data = d)
NULL

# AD-safe link registry. stats::make.link clamps at C level in ways the AD
# tape cannot see, so link functions are defined explicitly over plain
# arithmetic that RTMB overloads.
#
# The roster follows brms, so that a model ported from it is fitted
# through the same inverse link. `pnorm` and `qnorm` are written
# RTMB-qualified because the `stats` versions have no advector method;
# everything else here is a base generic RTMB overloads.
#
# `logit_eta` and `log_eta` are the ROBUST fields, present only on the
# links whose plain round trip measurably saturates AND that admit an
# exact form. An inverse link saturates: plogis(40) is exactly 1 in
# double precision and 1 - exp(-exp(4)) is too, so a density written
# over `1 - mu` reads log(0) = -Inf with an unusable gradient where the
# true log-density is a perfectly ordinary -40. The linear predictor
# never saturated, so these recover the log-odds (`logit_eta`) or the
# log mean (`log_eta`) from it directly, which is the quantity every
# such density actually needs. A link with no exact form leaves the
# field absent and the family keeps the plain round trip. Each entry
# below states which it is and at what linear predictor the measurement
# put the boundary.
frmtmb_links <- list(
  identity = list(
    name    = "identity",
    linkfun = function(mu) mu,
    linkinv = function(eta) eta,
    mu_eta  = function(eta) rep(1, length(eta))
  ),
  log = list(
    name    = "log",
    linkfun = function(mu) log(mu),
    linkinv = function(eta) exp(eta),
    mu_eta  = function(eta) exp(eta),
    log_eta = function(eta) eta
  ),
  logit = list(
    name    = "logit",
    linkfun = function(mu) log(mu / (1 - mu)),
    linkinv = function(eta) 1 / (1 + exp(-eta)),
    mu_eta  = function(eta) {
      p <- 1 / (1 + exp(-eta))
      p * (1 - p)
    },
    logit_eta = function(eta) eta
  ),
  cloglog = list(
    name    = "cloglog",
    linkfun = function(mu) log(-log(1 - mu)),
    linkinv = function(eta) 1 - exp(-exp(eta)),
    mu_eta  = function(eta) exp(eta - exp(eta)),
    # log(mu) - log(1 - mu) with log(1 - mu) = -exp(eta) exactly and
    # log(mu) = log(1 - exp(-exp(eta))) through expm1, which keeps the
    # small-mu end. cloglog saturates far earlier than the logit - at
    # eta = 4 the round trip already gives mu = 1 - so this matters at
    # single-digit linear predictors.
    #
    # Below eta = -40 the log-odds is eta itself to double precision
    # (the rest is exp(eta) / 2, under 2.2e-18), and that is what is
    # used there, read at -40 and continued with slope one. The exact
    # form's derivative is 1 / t times t on the tape, and 1 / t
    # overflows once t = exp(eta) is subnormal: the derivative was NaN
    # below eta = -708 and the value -Inf below -745, where a degenerate
    # ordinal mixture component went (dev/optima-mix3.R,
    # dev/optima-cloglog.R). The clamp is exact above -40, where this
    # is the plain form in value; its derivative is not, by an ulp: the
    # tape's adjoint adds f'(e) + 1 - 1, so a fit's estimates move by
    # up to 3.6e-12 relative (the review's dev/optima-rev-links.R).
    logit_eta = function(eta) {
      lo <- -40
      e <- eta + 0.5 * ((lo - eta) + abs(lo - eta))
      t <- exp(e)
      log(-expm1(-t)) + t + (eta - e)
    },
    # The ordinal families' log odds: also read at 500 above and
    # continued with slope one. Past 709.78 exp(eta) overflows, and an
    # infinite log odds gave the derivative of log F, which is 0 there,
    # as 0 * Inf = NaN: a certain category, cumulative("cloglog") at
    # y = 1 and eta = -1000, had a NaN gradient (dev/ordinal-r87-probe.R).
    # Below 709.78 too, because the reverse sweep forms products of
    # exp(eta) with its own adjoints, which overflowed from 709.4 (the
    # review's dev/reviews/ordinal-rv-cll.R). And at 500 because the
    # clamp lands on the multiple of eta's ulp nearest its bound: from
    # 500 that is below 709.78 for every eta, where from 700 it is 768
    # at eta near 2^60. So log(1 - F) = -exp(eta) is exact down to
    # -1.4e217, and a finite stand-in below, where the derivative of a
    # certain category is 0 as it should be. Kept off logit_eta because
    # the binomial-type densities gain nothing from it and would pay for
    # it on every row (dev/ordinal-r87-fx-prof2.R).
    ord_logit_eta = function(eta) {
      lo <- -40
      hi <- 500
      e <- eta + 0.5 * ((lo - eta) + abs(lo - eta))
      h <- e - 0.5 * ((e - hi) + abs(e - hi))
      t <- exp(h)
      log(-expm1(-t)) + t + (eta - e) + (e - h)
    }
  ),
  # The standard normal CDF: probit regression, and signal detection
  # theory whenever it is written as a model rather than as d-prime.
  probit = list(
    name    = "probit",
    linkfun = function(mu) RTMB::qnorm(mu),
    linkinv = function(eta) RTMB::pnorm(eta),
    # the normal density, written out rather than taken from dnorm:
    # RTMB::pnorm's own AD derivative is this to the last bit
    mu_eta  = function(eta) exp(-0.5 * eta^2) / sqrt(2 * pi),
    # 1 - pnorm(eta) rounds to zero once pnorm(eta) rounds to one, and
    # the plain log(1 - mu) is past 1e-8 relative accuracy by eta = 6.4.
    # A difference of two pnorm logs cannot cancel. Taking the logs from
    # pnorm(log.p = TRUE) rather than log(pnorm()) keeps both tails: the
    # latter underflowed at |eta| = 38.2 to an infinite log-odds and a
    # NaN ordinal density, and its derivative was already NaN on 24 of
    # 2001 points of [-38, 38]. Against Rmpfr at 256 bits this form is
    # within 7e-16 relative in value on [-200, 200] and 3.6e-12 in
    # derivative, where log(pnorm()) erred by up to 4.3e-12 in value
    # inside its range (dev/optima-probit.R).
    #
    # Past |eta| = 1000 the pnorm() logs are read at +-1000 and the rest
    # continues as the leading term of the tail, +-(eta^2 - 1000^2) / 2,
    # because RTMB's derivative of pnorm(log.p = TRUE) degrades smoothly
    # from about 1e3: 4.8e-11 relative there, 1.3e-9 at 1e4, 2e-5 at
    # 1e6, 1.5e-3 at 9.4e6, exactly 0 from 1e9 on, and NaN on 137 of
    # 2001 points near 4.46e9, which a degenerate mixture component
    # reached and died on (the review's dev/optima-rev-links.R;
    # dev/optima-pnorm-scan.R). The clamps are exact inside
    # [-1000, 1000], where this is the plain difference of logs in
    # value. A probit fit's estimates move by up to 9e-10 relative from
    # the log(pnorm()) form, through its error of up to 4.3e-12.
    logit_eta = function(eta) {
      cap <- 1000
      e <- eta - 0.5 * ((eta - cap) + abs(eta - cap))
      e <- e + 0.5 * ((-cap - e) + abs(-cap - e))
      RTMB::pnorm(e, log.p = TRUE) - RTMB::pnorm(-e, log.p = TRUE) +
        0.5 * (eta - e) * (eta + e) * e / cap
    },
    # The ordinal families' log odds continues past 1000 with the tail's
    # asymptotic (Mills ratio) series, log pnorm(-a) = -a^2 / 2 - log(a)
    # - log(2 pi) / 2 + log1p(s(a)), written as its change from 1000:
    # the quadratic and the log term. The quadratic alone, logit_eta's,
    # is 2.3 off at eta = 1e4 (4.6e-8 relative), and its derivative 1e-6
    # off at 1000 (dev/ordinal-r87-probe.R); brms 2.24.0's log_Phi()
    # reads the same series. The rest, s(a) - s(1000) with
    # s(a) = -1 / a^2 + 3 / a^4 - ..., is under 1e-6 in value (2e-12
    # relative) and is left out. It is kept off logit_eta because the
    # binomial-type densities would pay for it on every row
    # (dev/ordinal-r87-fx-prof2.R). sign() rather than e / cap: the
    # tape's derivative of the clamped e is 0 only to rounding, 2e-17,
    # and times the quadratic that put 1e-4 into the derivative at
    # eta = 1e16.
    ord_logit_eta = function(eta) {
      cap <- 1000
      e <- eta - 0.5 * ((eta - cap) + abs(eta - cap))
      e <- e + 0.5 * ((-cap - e) + abs(-cap - e))
      # |eta| - 1000 outside, exactly 0 inside. Formed as sign(eta) times
      # eta - e rather than as abs(eta - e): the tape's derivative of
      # abs() at 0 is 1, which at eta = -1000 itself put the wrong sign
      # on the derivative (-1000.001 for +1000.001)
      s <- sign(eta)
      ad <- s * (eta - e)
      RTMB::pnorm(e, log.p = TRUE) - RTMB::pnorm(-e, log.p = TRUE) +
        s * (0.5 * ad * (ad + 2 * cap) + log1p(ad / cap))
    }
  ),
  # brms's probit_approx. Its Stan program uses Phi_approx(), which is
  # inv_logit(0.07056 x^3 + 1.5976 x), while brms's own R-side
  # inv_link() answers pnorm() for this link; the two disagree, and the
  # Stan form is the one a ported model was fitted with. linkfun is
  # qnorm, brms's choice, so the pair is not an exact inverse in either
  # package.
  probit_approx = list(
    name    = "probit_approx",
    linkfun = function(mu) RTMB::qnorm(mu),
    linkinv = function(eta) {
      1 / (1 + exp(-(0.07056 * eta^3 + 1.5976 * eta)))
    },
    mu_eta  = function(eta) {
      p <- 1 / (1 + exp(-(0.07056 * eta^3 + 1.5976 * eta)))
      p * (1 - p) * (0.21168 * eta^2 + 1.5976)
    },
    # the inverse link is a logistic OF the cubic, so the log-odds is
    # the cubic exactly and never saturates at any finite eta. The plain
    # round trip is past 1e-8 by eta = 5.9.
    logit_eta = function(eta) 0.07056 * eta^3 + 1.5976 * eta
  ),
  # The standard Cauchy CDF. Its tail is polynomial, 1 - mu is
  # 1 / (pi eta) to leading order, so the plain round trip saturates
  # late, but it does: 0.5 + atan(eta) / pi keeps only the absolute
  # precision of 0.5, so a category probability of an ordinal model
  # (a difference of two such values) was -Inf from |eta| = 1e8, where
  # its log is -37.6 (dev/ordinal-r87-probe.R).
  cauchit = list(
    name    = "cauchit",
    linkfun = function(mu) tan(pi * (mu - 0.5)),
    linkinv = function(eta) 0.5 + atan(eta) / pi,
    mu_eta  = function(eta) 1 / (pi * (1 + eta^2)),
    # The ordinal families read the Cauchy distribution through
    # atan2(), as brms 2.24.0's log_inv_cauchit() does: pi F(x) is
    # atan2(1, -x) and pi (1 - F(x)) is atan2(1, x), each exact in its
    # own small tail, with the derivative 1 / (1 + x^2) at every x,
    # 0 included. A category between two thresholds is one angle, the
    # one between (-b, 1) and (-a, 1):
    #   F(a) - F(b) = atan2(g, 1 + a b) / pi,  g = a - b,
    # where g is formed from the two thresholds themselves rather than
    # as a difference of a and b, so a category whose thresholds are
    # one ulp apart in tau - eta (|eta| = 1e16) is still exact. atan2()
    # takes the branch past 1 + a b < 0 (a and b of opposite sign and
    # both large) itself, and a crossed pair (g < 0) gives a negative
    # angle, an undefined category, as the other links' crossing does.
    # A category then costs one atan2, one log and eight cheap
    # operations, against two atan and one log for the plain difference
    # of CDF values, which loses a category from |eta| = 1e8
    # (dev/ordinal-r87-fx2-cauchy.R). These
    # are ord_* fields, not logit_eta: one probability keeps 8 digits to
    # 3.2e9 through the plain form, so the binomial-type densities keep
    # it.
    ord_logit_eta = function(eta) {
      log(RTMB::atan2(1, -eta)) - log(RTMB::atan2(1, eta))
    },
    ord_lF = function(eta) log(RTMB::atan2(1, -eta)) - log(pi),
    ord_l1mF = function(eta) log(RTMB::atan2(1, eta)) - log(pi),
    # atan2() ignores a common positive scale. Dividing both arguments
    # by 1 + |g| stops 1 + a b overflowing past |a b| = 1.8e308, where
    # the angle was lost (-Inf for a category near 1e-155), and keeps
    # x^2 + y^2 in atan2()'s derivative finite where one threshold is
    # near and the other 1e300 away (an O(1) derivative read as 0).
    ord_log_gap = function(a, b, g) {
      s <- 1 / (1 + abs(g))
      log(RTMB::atan2(g * s, s + (a * s) * b)) - log(pi)
    }
  ),
  # brms's softit: a softplus squashed onto (0, 1).
  softit = list(
    name    = "softit",
    # log(expm1(r)) as r + log(-expm1(-r)), the same number without
    # expm1 overflowing at r = 710
    linkfun = function(mu) {
      r <- mu / (1 - mu)
      r + log(-expm1(-r))
    },
    linkinv = function(eta) {
      y <- RTMB::logspace_add(0 * eta, eta)
      y / (1 + y)
    },
    mu_eta  = function(eta) {
      y <- RTMB::logspace_add(0 * eta, eta)
      1 / ((1 + exp(-eta)) * (1 + y)^2)
    },
    # mu / (1 - mu) is the softplus exactly, so the log-odds is its log.
    # The plain round trip loses the upper tail at eta = 3.2e10, where
    # y / (1 + y) rounds to one. Below eta = -40 the log-odds is eta to
    # double precision and is used as such, read at -40 with slope one,
    # as for the cloglog: the log of the softplus lost its derivative
    # below -708 and its value below -745, where the softplus underflows
    # (dev/optima-cloglog.R). Exact above -40 in value; the derivative
    # moves by an ulp, as the cloglog's does.
    logit_eta = function(eta) {
      lo <- -40
      e <- eta + 0.5 * ((lo - eta) + abs(lo - eta))
      log(RTMB::logspace_add(0 * e, e)) + (eta - e)
    }
  ),
  inverse = list(
    name    = "inverse",
    linkfun = function(mu) 1 / mu,
    linkinv = function(eta) 1 / eta,
    mu_eta  = function(eta) -1 / eta^2
  ),
  # log(x - 1): keeps student-t df above 1 (brms convention for nu)
  logm1 = list(
    name    = "logm1",
    linkfun = function(mu) log(mu - 1),
    linkinv = function(eta) 1 + exp(eta),
    mu_eta  = function(eta) exp(eta)
  ),
  # log(x + 1): brms offers it on one dpar only, the xi of
  # gen_extreme_value, whose support is (-1, Inf). Neither robust field
  # is meaningful for a dpar that may be negative.
  log1p = list(
    name    = "log1p",
    linkfun = function(mu) log1p(mu),
    linkinv = function(eta) expm1(eta),
    mu_eta  = function(eta) exp(eta)
  ),
  # tan of the half angle: maps the whole line onto the circle
  # (-pi, pi), which is the support of a von Mises mean direction
  # (brms's tan_half link)
  tan_half = list(
    name    = "tan_half",
    linkfun = function(mu) tan(mu / 2),
    linkinv = function(eta) 2 * atan(eta),
    mu_eta  = function(eta) 2 / (1 + eta^2)
  ),
  # logit onto (1, 2): the tweedie power parameter's valid range
  power12 = list(
    name    = "power12",
    linkfun = function(mu) log((mu - 1) / (2 - mu)),
    linkinv = function(eta) 1 + 1 / (1 + exp(-eta)),
    mu_eta  = function(eta) {
      p <- 1 / (1 + exp(-eta))
      p * (1 - p)
    }
  ),
  # brms's softplus, log1p(exp(eta)), for a strictly positive dpar.
  # Through logspace_add rather than log(1 + exp(eta)), which overflows
  # at eta = 710 where the answer is an ordinary 710.
  softplus = list(
    name    = "softplus",
    # log(expm1(mu)) without the overflow, as in softit above
    linkfun = function(mu) mu + log(-expm1(-mu)),
    linkinv = function(eta) RTMB::logspace_add(0 * eta, eta),
    mu_eta  = function(eta) 1 / (1 + exp(-eta)),
    # Exact wherever the softplus itself is, which is down to
    # eta = -745. It buys no accuracy in log(mu), which the round trip
    # has already; the count densities, which read the log mean, take
    # it from here as from every link that has one.
    log_eta = function(eta) log(RTMB::logspace_add(0 * eta, eta))
  ),
  # brms's squareplus, for a strictly positive dpar.
  squareplus = list(
    name    = "squareplus",
    linkfun = function(mu) (mu^2 - 1) / mu,
    linkinv = function(eta) (eta + sqrt(eta^2 + 4)) / 2,
    mu_eta  = function(eta) (1 + eta / sqrt(eta^2 + 4)) / 2,
    # (eta + sqrt(eta^2 + 4)) / 2 IS exp(asinh(eta / 2)), so the log
    # mean is asinh(eta / 2) exactly - and asinh has none of the
    # cancellation the sum has. Below eta = -1e5 the plain form has lost
    # 1e-8 of the tail, and it eventually returns zero, where asinh goes
    # on answering -log(-eta).
    log_eta = function(eta) asinh(eta / 2)
  ),
  # brms's sqrt link for a count mean. Not injective on the line; brms
  # allows it anyway and so does this.
  sqrt = list(
    name    = "sqrt",
    linkfun = function(mu) sqrt(mu),
    linkinv = function(eta) eta^2,
    mu_eta  = function(eta) 2 * eta,
    # log(eta^2) rather than 2 * log(abs(eta)), which is the same number
    # without a kink on the tape at eta = 0, and exact until eta^2
    # underflows at |eta| = 1e-160. Present for the same reason as
    # softplus's: it selects the robust density branch, which is what
    # keeps a count family honest at a mean near zero.
    log_eta = function(eta) log(eta^2)
  ),
  # The inverse Gaussian canonical link, in brms's spelling. Unrelated
  # to power12 above, which is the tweedie logit onto (1, 2). No
  # log_eta: 1 / sqrt(eta) can neither underflow nor overflow at any
  # representable positive eta, so the plain log(mu) never loses a digit
  # and -0.5 * log(eta) would buy nothing.
  `1/mu^2` = list(
    name    = "1/mu^2",
    linkfun = function(mu) 1 / mu^2,
    linkinv = function(eta) 1 / sqrt(eta),
    mu_eta  = function(eta) -0.5 * eta^(-1.5)
  )
)

#' `log(p)` from a log-odds, as `-log(1 + exp(-x))`. RTMB's
#' `logspace_add()` is exact at both ends and differentiable through
#' them, which `log(plogis(x))` is not: it loses the whole upper tail to
#' rounding.
#'
#' @noRd
log_inv_logit <- function(x) -RTMB::logspace_add(0 * x, -x)

#' `log(1 - p)` from a log-odds. The mirror of [log_inv_logit()], and the
#' term every saturating binomial-style density is actually missing.
#'
#' @noRd
log1m_inv_logit <- function(x) -RTMB::logspace_add(0 * x, x)

#' The fields every link object must carry. `linkfun` and `linkinv` move
#' between the scales; `mu_eta` is the derivative the delta method needs.
#' The robust fields (`logit_eta`, `log_eta`) are optional by design.
#'
#' @noRd
link_required_fields <- c("name", "linkfun", "linkinv", "mu_eta")

#' Look up a link by name in the AD-safe link registry. An already
#' resolved link list passes through, after the four required fields are
#' checked: a custom link used to be accepted untouched, and one missing
#' `mu_eta` fit, summarized and predicted happily before failing inside
#' `frm_linpred(se.fit = TRUE)`, a call site with nothing to say about the
#' family that caused it. `dpar` names that family slot when there is
#' one. An unknown name errors and lists the available links.
#'
#' @noRd
get_link <- function(name, dpar = NULL, family = NULL) {
  if (is.list(name)) {
    where <- if (is.null(dpar)) "" else paste0(" of dpar '", dpar, "'")
    if (!is.null(family)) where <- paste0(where, " given to ", family, "()")
    absent <- setdiff(link_required_fields, names(name))
    if (length(absent)) {
      frm_stop("The custom link", where, " has no ",
               paste0("`", absent, "`", collapse = ", "),
               ". A link object needs name, linkfun, linkinv and mu_eta ",
               "(the derivative of linkinv, which frm_linpred(se.fit = TRUE) ",
               "and every delta-method interval read)", call. = FALSE)
    }
    bad <- Filter(function(f) !is.function(name[[f]]),
                  c("linkfun", "linkinv", "mu_eta"))
    if (length(bad)) {
      frm_stop("The custom link", where, " has a non-function ",
               paste0("`", bad, "`", collapse = ", "),
               "; each must be a function of one vector", call. = FALSE)
    }
    # [[ ]]: `$` on a link list is how a partial match would silently
    # answer for a field that is not there
    nm_field <- name[["name"]]
    if (!is.character(nm_field) || length(nm_field) != 1L ||
        is.na(nm_field)) {
      frm_stop("The custom link", where, " must name itself with a single ",
               "string in `name`; it labels the link in summary() and in ",
               "every method that reports the scale", call. = FALSE)
    }
    return(name)
  }
  # `[[` on a list indexes RECURSIVELY when given a vector, so
  # frmtmb_links[[c("log", "name")]] is frmtmb_links$log$name, the string
  # "log", which is not a link at all and was handed back as one. An
  # integer index picks a link by position, so link = 1L silently became
  # the identity link. Neither reaches the "Unknown link" branch.
  if (!is.character(name) || length(name) != 1L || is.na(name)) {
    frm_stop("A link must be named by a single string, e.g. link = \"logit\", ",
             "not ", arg_desc(name), ". Available links: ",
             paste(names(frmtmb_links), collapse = ", "), call. = FALSE)
  }
  lk <- frmtmb_links[[name]]
  if (is.null(lk)) {
    frm_stop("Unknown link: '", name, "'. Available links: ",
             paste(names(frmtmb_links), collapse = ", "),
             ". See ?`frmtmb-links` for what each one maps and which ",
             "families take it", call. = FALSE)
  }
  lk
}

# The link sets a distributional parameter other than the mean may
# take, measured from brms:::links_dpars() in brms 2.23.0. The FIRST
# entry is brms's default and frmtmb's.
#
# Keyed by the parameter's SUPPORT and passed in from the call site,
# not looked up by the parameter's name. A name lookup gets `nu` wrong:
# brms answers `logm1` for it, which is student's degrees of freedom,
# but frmtmb's compois also calls its dispersion `nu` and that is an
# ordinary positive scale. The constructor knows which one it has.
dpar_links_positive <- c("log", "identity", "softplus", "squareplus")
dpar_links_unit     <- c("logit", "identity")
dpar_links_above1   <- c("logm1", "identity")
# alpha of skew_normal: the same four as a positive parameter, but the
# skewness is signed, so identity is the default rather than a way to
# break the density
dpar_links_signed   <- c("identity", "log", "softplus", "squareplus")

#' Resolve a `link_<dpar>` constructor argument to a link object.
#'
#' `choices` is what the parameter's support admits, so an out-of-range
#' link is refused HERE, with the parameter named, rather than at the
#' first `NaN` in the density where nothing says which link caused it.
#' A list still passes through to [get_link()], so an extension family
#' can supply a custom link for a dpar exactly as it can for the mean.
#'
#' The refusal opens with brms's own sentence, so a message a ported
#' script or test matches on reads the same in both packages.
#'
#' @noRd
dpar_link <- function(value, dpar, family, choices) {
  if (is.list(value)) return(get_link(value, dpar = dpar, family = family))
  allowed <- link_set_text(choices)
  if (!is.character(value) || length(value) != 1L || is.na(value)) {
    frm_stop(family, "(link_", dpar, " =) takes a single link name, not ",
             arg_desc(value), ". Supported links are: ", allowed,
             ". See ?`frmtmb-links`", call. = FALSE)
  }
  if (!value %in% choices) {
    frm_stop(family, "(link_", dpar, " =): '", value, "' is not a supported ",
             "link for parameter '", dpar, "'. Supported links are: ", allowed,
             ", the set brms allows, fixed by the range `", dpar,
             "` has to stay inside. See ?`frmtmb-links`", call. = FALSE)
  }
  get_link(value, dpar = dpar)
}

#' brms's way of listing a link set: each name single-quoted.
#'
#' @noRd
link_set_text <- function(choices) {
  paste0("'", choices, "'", collapse = ", ")
}

#' Resolve a family constructor's `link`, the link for the mean, against
#' the set brms allows for that family.
#'
#' Before this, `mu` was the one parameter nothing checked, so
#' `bernoulli("sqrt")` FITTED: a probability on `eta^2` is unbounded above
#' one, and `nlminb` returned coefficients after an "NA/NaN function
#' evaluation" warning (dev/famlink-findings.md, item 3). `choices` comes
#' from `brms_mu_links`, which dev/famlink-gen-links.R reads out of brms
#' rather than anyone typing it.
#'
#' A custom link object still passes, checked for its fields only. brms
#' has no such object, so there is no brms set to hold it to, and a user
#' who writes one has said what the mean's range is.
#'
#' @noRd
mu_link <- function(value, family, choices = brms_mu_links[[family]]) {
  if (is.list(value)) return(get_link(value, dpar = "mu", family = family))
  if (is.null(choices)) {
    frm_stop("mu_link(): no brms link set is recorded for family '", family,
             "'. Add it to dev/famlink-gen-links.R and regenerate ",
             "R/links-brms.R", call. = FALSE)
  }
  allowed <- link_set_text(choices)
  if (!is.character(value) || length(value) != 1L || is.na(value)) {
    frm_stop(family, "(link =) takes a single link name, not ",
             arg_desc(value), ". Supported links are: ", allowed,
             ". See ?`frmtmb-links`", call. = FALSE)
  }
  if (!value %in% choices) {
    frm_stop("'", value, "' is not a supported link for family '", family,
             "'. Supported links are: ", allowed, ". See ?`frmtmb-links`",
             call. = FALSE)
  }
  get_link(value, dpar = "mu")
}

#' The link a constructor was handed, as brms and `stats::family()` read
#' it: an UNQUOTED link name is taken as its name.
#'
#' `slink` is `substitute(link)` taken in the constructor. A bare name
#' that is a link the family allows is used without being evaluated,
#' because `student(identity)` would otherwise evaluate `identity`, which
#' is base R's identity FUNCTION, and `bernoulli(logit)` would evaluate a
#' symbol that exists nowhere. Anything else is evaluated: a string, a
#' variable holding one (`lk <- "probit"; bernoulli(lk)`) and a custom
#' link list all arrive by value. A value that is none of those comes
#' back as its deparsed text, so the refusal quotes what the user wrote.
#' `NULL` and `NA` mean the family's default, as they do in brms.
#'
#' This is brms's `.brmsfamily()` order of tests, kept so the two
#' packages resolve the same call to the same link, with one exception.
#' A bare name that is a link in frmtmb's roster but not in this
#' family's set, such as `negbinomial(inverse)`, is evaluated only if it
#' is bound; unbound, it comes back as its name and is refused as a link
#' the family does not take. brms evaluates it and fails with "object
#' 'inverse' not found", which says nothing about the link.
#'
#' @noRd
link_arg_value <- function(slink, link, choices, default) {
  if (is.character(slink) && length(slink) == 1L && !is.na(slink)) {
    return(slink)
  }
  text <- if (is.name(slink)) as.character(slink) else deparse1(slink)
  if (text %in% choices) return(text)
  if (is.name(slink) && text %in% names(frmtmb_links)) {
    link <- tryCatch(link, error = function(e) text)
  }
  if (is.null(link) || identical(link, NA)) return(default)
  if (is.character(link) || is.list(link)) return(link)
  text
}
