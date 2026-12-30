# ordbeta(): the ordered beta regression of Kubinec (2023), brms's
# `ordbeta` (brms 2.24.0, brms#1852). It lives in a file of its own so
# that families.R, which other work also edits, carries only its
# registry line.

#' Ordered beta regression
#'
#' `ordbeta()` fits a response in `[0, 1]` that has exact 0s and 1s,
#' with the ordered beta model of Kubinec (2023). It is brms's
#' `ordbeta` family: the same parameters, links, density, mean and
#' random draws.
#'
#' @section The model:
#' The parameters are `mu`, `phi`, `xi` and `kappa`. `mu` is the mean
#' and `phi` the precision of the beta distribution of the values
#' strictly between 0 and 1, as in [Beta()]. `xi` and `xi + kappa` are
#' two cutpoints on the logit scale of `mu`. Let
#' `m = qlogis(mu)`. Then
#'
#' - `P(Y = 0) = plogis(xi - m)`;
#' - `P(Y = 1) = 1 - plogis(xi + kappa - m)`;
#' - a value `y` strictly between 0 and 1 has the density
#'   `(plogis(xi + kappa - m) - plogis(xi - m)) dbeta(y, mu phi, (1 - mu) phi)`.
#'
#' `kappa` is positive, so the cutpoints are ordered and the three
#' probabilities are positive. The cutpoints are compared with
#' `qlogis(mu)` whatever the link of `mu`, as in brms: with
#' `link = "probit"`, `mu` is `pnorm(eta)` and the cutpoints are still
#' read on the logit scale of `mu`.
#'
#' `mu` is not the mean of the response. The mean, which `fitted()`
#' returns, is brms's `posterior_epred()`:
#' `mu (plogis(xi + kappa - m) - plogis(xi - m)) + P(Y = 1)`.
#'
#' The density is evaluated on the log scale throughout. The interior
#' probability is `plogis(b) (1 - plogis(a)) (1 - exp(-kappa))`, with
#' `a = xi - m` and `b = a + kappa`, which is exact for any cutpoints, so
#' a row far from the cutpoints keeps a finite log density where the
#' difference of the two probabilities rounds to 0.
#'
#' @section Links and defaults:
#' `mu` takes the links brms allows: `"logit"` (the default),
#' `"probit"`, `"probit_approx"`, `"cloglog"` and `"cauchit"`. `phi` and
#' `kappa` take the links of a positive parameter, `"log"` by default.
#' `xi` takes `"identity"` (the default) or `"log1p"`, as in brms. Each
#' parameter takes its own formula, as in `bf(y ~ x, phi ~ x, xi ~ 1)`,
#' or a fixed value, as in `bf(y ~ x, xi = -2)`.
#'
#' @section Data with no 0 or no 1:
#' The likelihood places `xi` on the rows at 0 and `xi + kappa` on the
#' rows at 1. Only the rows with a positive weight count. With no row at
#' 1, the likelihood rises with every row's `kappa`. With no row at 0,
#' it rises as every row's `xi` falls with `xi + kappa` held. When the
#' model can move the parameters that way, the likelihood has no maximum
#' (under a `log1p` link of `xi`, its supremum is at `xi = -1`): the fit
#' stops at a large `kappa` or a very negative `xi`, and `kappa`, and
#' `xi` with no row at 0, have no standard error: `NaN` in [summary()],
#' [vcov()] and [confint()]. With no row at 0 alone, the rows at 1 read
#' `xi + kappa`, so a coefficient of `xi` or `kappa` that does not move
#' it, such as a contrast of `xi ~ g` beside one `kappa`, keeps its
#' standard error.
#'
#' The fit warns when it can prove this from the designs: for `kappa`, a
#' design whose fixed effects can raise every row's `kappa` at once (an
#' intercept, a factor coded without one, a covariate of one sign); for
#' `xi`, one that can lower every row's `xi` by an amount that `kappa`
#' can add back, which holds for any two designs under identity links,
#' and otherwise for intercepts and factors in a `kappa` (and, under the
#' `log1p` link, an `xi`) with no group-level term, offset or smooth. A
#' model it cannot decide gives no warning: `kappa ~ 0 + x1 + x2` with a
#' combination of one sign, or `kappa ~ 1 + (1 | g)` under the log link
#' with no row at 0, which can have a finite maximum. The fit's message
#' about a parameter at the end of its range still names it.
#'
#' brms fits such data through its priors on `xi` and `kappa`, and so
#' does `frm()`: with a prior that has a density on `kappa` (or, with no
#' row at 0, on `xi`), the fit does not warn. Otherwise hold the
#' parameter at a value, as in `bf(y ~ x, kappa = 5)`, or use [Beta()] or
#' [zero_inflated_beta()] for a response with no exact 1 or 0.
#'
#' @section Addition terms:
#' `ordbeta()` takes `weights()`, `subset()` and `index()`, as in brms.
#' brms refuses `cens()`, `trunc()` and `mi()` for this family, and so
#' does frmtmb. It can be a component of [mixture()], as in brms.
#'
#' A `mixture()` with an `ordbeta()` component takes `cens()` when its
#' other components do. The censored rows read `ordbeta()`'s CDF:
#' left censoring at `y` is `P(Y <= y)`, which includes the mass at 0,
#' and right censoring `P(Y > y)`, which excludes the mass at 1. brms
#' 2.24.0 accepts the same model, but its Stan code calls
#' `ordbeta_lcdf()` and `ordbeta_lccdf()`, which it does not define, so
#' it does not compile.
#'
#' @references
#' Kubinec, R. (2023). Ordered beta regression: a parsimonious,
#' well-fitting model for continuous data with lower and upper bounds.
#' *Political Analysis*, 31(4), 519-536. \doi{10.1017/pan.2022.20}
#'
#' @param link Link for `mu`: `"logit"` (the default), `"probit"`,
#'   `"probit_approx"`, `"cloglog"` or `"cauchit"`. See [frmtmb-links].
#' @param link_phi,link_kappa Link for `phi` and `kappa`: `"log"` (the
#'   default), `"identity"`, `"softplus"` or `"squareplus"`.
#' @param link_xi Link for `xi`: `"identity"` (the default) or `"log1p"`.
#' @return A `frmtmb_family`.
#' @examples
#' set.seed(2)
#' n <- 300
#' dd <- data.frame(x = rnorm(n))
#' mu <- plogis(0.3 + 0.8 * dd$x)
#' m <- qlogis(mu)
#' p0 <- plogis(-2 - m)
#' p1 <- 1 - plogis(-2 + 4 - m)
#' u <- runif(n)
#' dd$y <- ifelse(u < p0, 0, ifelse(u >= 1 - p1, 1,
#'                rbeta(n, mu * 8, (1 - mu) * 8)))
#' fit <- frm(bf(y ~ x), family = ordbeta(), data = dd)
#' fixef(fit)
#' head(fitted(fit))
#' @export
ordbeta <- function(link = "logit", link_phi = "log", link_xi = "identity",
                    link_kappa = "log") {
  link <- link_arg_value(substitute(link), link, brms_mu_links[["ordbeta"]],
                         "logit")
  fam_ordbeta(link, link_phi, link_xi, link_kappa)
}

#' The ordered beta family object.
#'
#' @noRd
fam_ordbeta <- function(link = "logit", link_phi = "log",
                        link_xi = "identity", link_kappa = "log") {
  nm <- "ordbeta"
  lk_phi <- dpar_link(link_phi, "phi", nm, dpar_links_positive)
  lk_xi <- dpar_link(link_xi, "xi", nm, dpar_links_xi)
  lk_kappa <- dpar_link(link_kappa, "kappa", nm, dpar_links_positive)
  lk <- mu_link(link, nm)
  # identity is the one link of kappa's set that reaches kappa <= 0,
  # where the rows at 0 and 1 would keep a finite density of a model
  # whose interior probability is negative
  guard_kappa <- identical(lk_kappa[["name"]], "identity")
  frmtmb_family(
    nm,
    accepts_aterms = "weights",
    dpars = c("mu", "phi", "xi", "kappa"),
    links = list(mu = lk, phi = lk_phi, xi = lk_xi, kappa = lk_kappa),
    lpdf = function(y, dpars, aterms) {
      i0 <- as.numeric(y == 0)
      i1 <- as.numeric(y == 1)
      ib <- i0 + i1
      pr <- ordbeta_log_parts(dpars, lk)
      phi <- dpars[["phi"]]
      out <- i0 * pr[["l0"]] + i1 * pr[["l1"]] + (1 - ib) * pr[["lc"]]
      # the beta term on the interior rows alone: at mu = 1 it is -Inf,
      # and a row at 0 or 1 weighting it by 0 would read NaN
      w <- which(ib == 0)
      if (length(w)) {
        rows <- function(v) (v + 0 * y)[w]
        out[w] <- out[w] + dbeta_mean_log(
          y[w], rows(log(pr[["p"]])), rows(log(pr[["q"]])), rows(phi))
      }
      # added to the whole sum: a guard inside a term that a row weights
      # by a data 0 would be folded away on the tape
      if (guard_kappa) out <- out + nan_unless_pos(dpars[["kappa"]])
      out
    },
    cdf = function(q, dpars, aterms) {
      pr <- ordbeta_log_parts(dpars, lk)
      phi <- dpars[["phi"]]
      inside <- as.numeric(q > 0 & q < 1)
      qa <- q * inside + 0.5 * (1 - inside)
      above <- as.numeric(q >= 1)
      from0 <- as.numeric(q >= 0)
      pb <- RTMB::pbeta(qa, pr[["p"]] * phi, pr[["q"]] * phi)
      from0 * (1 - above) *
        (exp(pr[["l0"]]) + inside * exp(pr[["lc"]]) * pb) + above
    },
    valid_y = function(y, aterms) {
      if (any(y < 0) || any(y > 1)) {
        frm_stop(nm, ": the response must be in [0, 1], where 0 and 1 ",
                 "are read through the cutpoints", call. = FALSE)
      }
    },
    init_dpars = ordbeta_starts(lk_xi),
    type = "continuous",
    post = list(
      # brms's posterior_epred_ordbeta()
      mean_fn = function(dpars, aterms) {
        pr <- ordbeta_log_parts(dpars, lk)
        exp(pr[["lc"]]) * dpars[["mu"]] + exp(pr[["l1"]])
      },
      var_fn = function(dpars, aterms) {
        pr <- ordbeta_log_parts(dpars, lk)
        mu <- pr[["p"]]
        q <- pr[["q"]]
        p0 <- exp(pr[["l0"]])
        pc <- exp(pr[["lc"]])
        p1 <- exp(pr[["l1"]])
        m1 <- pc * mu + p1
        # the law of total variance over the three parts, each term
        # nonnegative: E[Y^2] - m1^2 lost every digit where the variance
        # is small next to m1^2. 1 - m1 is p0 + pc q and mu - m1 is
        # mu p0 - p1 q, with no difference of two near numbers but the
        # last, which is the quantity itself
        pc * mu * q / (1 + dpars[["phi"]]) + p0 * m1^2 +
          p1 * (p0 + pc * q)^2 + pc * (mu * p0 - p1 * q)^2
      },
      fit_check = ordbeta_fit_check
    ),
    sim = function(dpars, aterms, n) {
      mu <- rep(dpars[["mu"]], length.out = n)
      phi <- rep(dpars[["phi"]], length.out = n)
      pr <- ordbeta_log_parts(lapply(dpars[c("mu", "xi", "kappa")], rep,
                                     length.out = n), lk)
      p0 <- exp(pr[["l0"]])
      p1 <- exp(pr[["l1"]])
      # brms's rordbeta(): one uniform per row picks the part, then a
      # beta draw for the interior rows alone, so a seed gives brms's
      # draws
      u <- stats::runif(n)
      out <- rep(NA_real_, n)
      is0 <- u < p0
      is1 <- u >= 1 - p1
      isc <- !is0 & !is1
      out[is0] <- 0
      out[is1] <- 1
      if (any(isc)) {
        out[isc] <- stats::rbeta(sum(isc), mu[isc] * phi[isc],
                                 (1 - mu[isc]) * phi[isc])
      }
      out
    }
  )
}

#' The three log probabilities of the ordered beta, on the tape or off
#' it: `l0 = log P(Y = 0)`, `l1 = log P(Y = 1)` and `lc`, the log
#' probability of the interior; and `p` and `q`, `mu` and `1 - mu`.
#'
#' `lc` is `log(plogis(b) - plogis(a))` with `a = xi - m` and
#' `b = a + kappa`, written as the exact product
#' `plogis(b) (1 - plogis(a)) (1 - exp(-kappa))`. The difference rounds
#' to 0 once both cutpoints are far on one side of `m`, where the
#' product keeps every digit.
#'
#' `m` is the log odds of `mu`, `log(mu) - log(1 - mu)`. On the tape
#' each half is read from the linear predictor where the link allows it
#' (`ordbeta_mu_logs()`). `1 - mu` rounds to 0 at a cloglog predictor
#' of 3.6 and a probit one of 8.3, and `m` read from `mu` there is
#' `Inf`. Off the tape it is held to `+-1e300`, which gives the limits
#' brms's `dordbeta()` gives: a row at 1 has log density 0, a row at 0
#' `-Inf` (here `-1e300`).
#'
#' @noRd
ordbeta_log_parts <- function(dpars, lk) {
  ml <- ordbeta_mu_logs(dpars, lk)
  m <- ml[["m"]]
  if (!inherits(m, "advector")) m <- pmin(pmax(m, -1e300), 1e300)
  kap <- dpars[["kappa"]]
  a <- dpars[["xi"]] - m
  b <- a + kap
  list(l0 = log_inv_logit(a), l1 = log1m_inv_logit(b),
       lc = log_inv_logit(b) + log1m_inv_logit(a) + log(-expm1(-kap)),
       p = ml[["p"]], q = ml[["q"]])
}

#' The log odds `m` of `mu`, with `p = mu` and `q = 1 - mu`, read from
#' the linear predictor `.eta_mu` where the objective supplies it and
#' the link has an exact form: the log odds of a logit or
#' `probit_approx` link, `1 - mu = exp(-exp(eta))` under cloglog, and
#' `pnorm()`'s two log tails under probit. Otherwise from `mu`, which is
#' all a post-fit caller has.
#'
#' @noRd
ordbeta_mu_logs <- function(dpars, lk) {
  lo <- robust_logit(dpars, lk)
  if (!is.null(lo)) {
    return(list(m = lo, p = exp(log_inv_logit(lo)),
                q = exp(log1m_inv_logit(lo))))
  }
  e <- dpars[[".eta_mu"]]
  nm <- lk[["name"]]
  if (!is.null(e) && identical(nm, "cloglog")) {
    ee <- exp(e)
    return(list(m = log(-expm1(-ee)) + ee, p = -expm1(-ee), q = exp(-ee)))
  }
  if (!is.null(e) && identical(nm, "probit")) {
    lp <- RTMB::pnorm(e, log.p = TRUE)
    lq <- RTMB::pnorm(-e, log.p = TRUE)
    return(list(m = lp - lq, p = exp(lp), q = exp(lq)))
  }
  mu <- dpars[["mu"]]
  list(m = log(mu) - log1p(-mu), p = mu, q = 1 - mu)
}

#' Starting values: `mu` and `phi` from the interior rows, and the two
#' cutpoints from the shares of 0s and 1s around `qlogis(mu)`. A share
#' is held inside `[0.01, 0.45]`, so the start has both cutpoints
#' finite and `kappa` positive when one end has no row. Under the
#' `log1p` link `xi` cannot start below -1, which is outside the link's
#' range, so it starts at -0.5 or above there.
#'
#' @noRd
ordbeta_starts <- function(lk_xi) {
  xi_lo <- if (identical(lk_xi[["name"]], "log1p")) -0.5 else -Inf
  mu0 <- function(y) {
    yi <- y[y > 0 & y < 1]
    if (length(yi)) min(max(mean(yi), 0.05), 0.95) else 0.5
  }
  share <- function(p) min(max(p, 0.01), 0.45)
  list(
    mu = function(y, aterms) mu0(y),
    phi = function(y, aterms) {
      yi <- y[y > 0 & y < 1]
      if (length(yi) < 3L) return(5)
      m <- mean(yi)
      v <- stats::var(yi)
      if (!is.finite(v) || v <= 0) return(5)
      min(max(m * (1 - m) / v - 1, 0.5), 1e4)
    },
    xi = function(y, aterms) {
      max(stats::qlogis(mu0(y)) + stats::qlogis(share(mean(y == 0))), xi_lo)
    },
    kappa = function(y, aterms) {
      stats::qlogis(1 - share(mean(y == 1))) -
        stats::qlogis(share(mean(y == 0)))
    }
  )
}

#' The ordered beta's fit-end check: does the likelihood have a maximum
#' in the cutpoints?
#'
#' The check warns only on a proof that it has none: a direction in the
#' coefficients along which the log-likelihood rises at every point and
#' for ever. Only rows with a positive weight count.
#'
#' With no row at 1, a row at 0 does not read `kappa`, and an interior
#' row's probability `plogis(xi + kappa - m) - plogis(xi - m)` rises
#' with its own `kappa` under every link `kappa` takes. So a direction
#' `d` of `kappa`'s fixed coefficients with `X d > 0` on every interior
#' row is such a direction (`ordbeta_rising()`): an intercept, a factor
#' coded without one, a covariate of one sign.
#'
#' With no row at 0, the rows at 1 read only `xi + kappa`, and an
#' interior row's probability rises as `xi` falls with `xi + kappa`
#' held. So the direction is `xi` down by `u > 0` on every row and
#' `kappa` up by the same `u` (`ordbeta_xi_falls()`). Under identity
#' links it exists when such a `u` is in both designs' column spaces.
#' Under a log, softplus or squareplus `kappa`, `kappa + t u` stays
#' reachable for every `t` when `kappa`'s design is saturated in its
#' rows (one free value per distinct row) and `u` is constant on them.
#' Under a log1p `xi`, which stops at -1, `xi` and its decrement must
#' also be constant on those rows; then `xi` runs to -1 and `kappa`
#' rises by a bounded amount, and the likelihood's supremum is at that
#' end of the link. Those two branches read `kappa` (and under log1p
#' `xi`) off its fixed design, so they need the predictor to be that
#' design alone: no group-level term, offset or smooth.
#'
#' The no-1 direction needs no such condition: a fixed shift with
#' `X d > 0` raises every row's linear predictor, whatever else the
#' predictor holds, and every link of `kappa` is increasing.
#'
#' The check reads the likelihood, and `frm()`'s objective adds the
#' prior. A prior with a density on any coefficient
#' of `kappa`, or for the no-0 case of `xi`, can give that objective a
#' maximum, and then the direction proves nothing, so the check skips
#' the warning: brms fits such data through its priors, and the help
#' names this remedy.
#'
#' A design that passes neither test can still have no maximum
#' (`kappa ~ 0 + x1 + x2` whose combination is of one sign), and the
#' check says nothing there; the boundary message of the fit's standard
#' errors still names the parameter.
#'
#' @noRd
ordbeta_fit_check <- function(fit, resp) {
  y <- fit$frame[["y"]][[resp]]
  w <- fit$frame[["aterm_values"]][[resp]][["weights"]]
  pos <- if (is.null(w)) rep(TRUE, length(y)) else rep_len(w, length(y)) > 0
  inner <- pos & y > 0 & y < 1
  has0 <- any(pos & y == 0)
  has1 <- any(pos & y == 1)
  if (!any(inner) || (has0 && has1)) return(invisible(NULL))
  fam <- fit$spec$responses[[resp]]$family
  lk_name <- function(dp) fam[["links"]][[dp]][["name"]]
  lp_of <- function(dp) fit$frame[["linpreds"]][[linpred_key(resp, dp)]]
  X_of <- function(dp) {
    lpd <- lp_of(dp)
    if (is.null(lpd) || !is.null(lpd[["constant"]])) return(NULL)
    X <- lpd[["X"]]
    if (is.null(X) || !ncol(X) || nrow(X) != length(y)) return(NULL)
    as.matrix(X)
  }
  # a prior with a density on a coefficient the direction moves gives
  # the MAP objective a maximum; frmtmb's Intercept prior is on the
  # centered intercept, which a move of any column changes, so a prior
  # on any of the parameter's coefficients counts
  ent <- if (!is.null(fit$prior)) {
    tryCatch(resolve_prior_input(list(frame = fit$frame, spec = fit$spec),
                                 fit$prior)$entries,
             error = function(e) NULL)
  }
  held <- function(dp) {
    lpd <- lp_of(dp)
    !is.null(lpd) && any(vapply(ent, function(e) {
      identical(e[["comp"]], lpd[["par"]]) &&
        any(lpd[["idx"]] %in% e[["idx"]]) && ordbeta_prior_acts(e)
    }, NA))
  }
  Xk <- X_of("kappa")
  Xx <- X_of("xi")
  no1 <- !has1 && !is.null(Xk) && !held("kappa") &&
    ordbeta_rising(Xk[inner, , drop = FALSE])
  no0 <- !has0 && !is.null(Xk) && !is.null(Xx) && !held("kappa") &&
    !held("xi") &&
    ordbeta_xi_falls(Xx[pos, , drop = FALSE], Xk[pos, , drop = FALSE],
                     identical(lk_name("xi"), "log1p"),
                     identical(lk_name("kappa"), "identity"),
                     ordbeta_lp_plain(lp_of("xi")),
                     ordbeta_lp_plain(lp_of("kappa")))
  if (!no1 && !no0) return(invisible(NULL))
  xi_end <- if (identical(lk_name("xi"), "log1p")) {
    "-1, the end of its log1p link"
  } else "-Inf"
  what <- if (no0 && no1) {
    paste0("has no exact 0 and no exact 1, so xi runs to ", xi_end,
           " and kappa to Inf. Use Beta()")
  } else if (no1) {
    paste0("has no exact 1, so kappa runs to Inf. Use ",
           "zero_inflated_beta(), or hold kappa at a value with ",
           "bf(kappa = )")
  } else {
    paste0("has no exact 0, so xi runs to ", xi_end, ", and kappa rises ",
           "with it. Use zero_inflated_beta() on 1 - y, or hold xi at a ",
           "value with bf(xi = )")
  }
  runs <- c(if (no0) "xi", if (no0 || no1) "kappa")
  pars <- se_lp_pars(fit, resp, runs)
  # the directions the cutpoints run along. With no row at 1 each of
  # kappa's coefficients runs off alone, and with no exact 0 or 1 each of
  # xi's too. With no row at 0 alone the rows read xi + kappa, so the
  # directions that keep it on every row run off, and a coefficient off
  # them keeps its standard error: xi ~ g beside one kappa places the
  # contrasts of g (0.389 and 0.393)
  N <- NULL
  if (no0 && !no1) {
    rd <- ordbeta_runoff_dirs(fit, resp, pos)
    if (!is.null(rd)) {
      pars <- rd$pars
      N <- rd$N
    }
  }
  se_explain(fit, pars)
  # a verdict of the certificate, of level edge: the warning holds these
  # parameters from the standard-error check and the flat-direction test,
  # so as a plain warning it left the fit "certified"; the cutpoints run
  # off and have no standard error (the inverse of the Hessian gave xi
  # 677), as a separated coefficient has none
  # on its log1p link xi stops at -1, not at -Inf, so what a prediction
  # reads need not fall off along the run-off: only the links named in
  # se_runoff_decay_xi and se_runoff_decay_kappa take the relaxed test
  se_runoff_lose(fit, pars, N, decay =
                   (!no0 || isTRUE(lk_name("xi") %in% se_runoff_decay_xi)) &&
                   isTRUE(lk_name("kappa") %in% se_runoff_decay_kappa))
  cert_say("ordbeta: the response ",
           if (length(fit$spec$responses) > 1L) paste0(resp, " "),
           what, ". The likelihood has no maximum in the cutpoints, ",
           "and ", paste(runs, collapse = " and "), " ",
           if (length(runs) > 1L) "have" else "has", " no standard ",
           "error (NaN in summary(), vcov() and confint())",
           cert = "ordbeta_no_max", pars = pars)
  invisible(NULL)
}

#' With no row at 0, the directions of `xi`'s and `kappa`'s fixed
#' coefficients that keep `xi + kappa` on every row with a positive
#' weight (`pos`): the null space of its Jacobian, each design's rows
#' times its link's derivative there. `list(pars, N)`: the coefficients
#' that move along it (outer names) and the directions over every outer
#' parameter, or NULL where a design does not match its coefficients or
#' no such direction is found.
#'
#' @noRd
ordbeta_runoff_dirs <- function(fit, resp, pos) {
  fam <- fit$spec$responses[[resp]]$family
  jac <- function(dp) {
    lpd <- fit$frame[["linpreds"]][[linpred_key(resp, dp)]]
    X <- lpd[["X"]]
    nm <- se_lp_pars(fit, resp, dp)
    if (is.null(X) || ncol(X) != length(nm) || !length(nm)) return(NULL)
    X <- as.matrix(X)
    lk <- fam[["links"]][[dp]]
    # a link other than the identity is read off the fixed design alone,
    # which ordbeta_xi_falls() asks of the predictor there
    d <- if (identical(lk[["name"]], "identity")) 1 else {
      lk[["mu_eta"]](drop(X %*% fit$estimates[[lpd[["par"]]]][lpd[["idx"]]]))
    }
    list(A = (d * X)[pos, , drop = FALSE], nm = nm)
  }
  a <- jac("xi")
  k <- jac("kappa")
  if (is.null(a) || is.null(k)) return(NULL)
  A <- cbind(a$A, k$A)
  if (!all(is.finite(A))) return(NULL)
  s <- svd(A, nu = 0, nv = ncol(A))
  d <- c(s$d, rep(0, ncol(A) - length(s$d)))
  V <- s$v[, d <= 1e-10 * max(d), drop = FALSE]
  if (!ncol(V)) return(NULL)
  # a structural zero of the basis is a rounding of 1e-16
  load <- apply(abs(V), 1L, max) > 1e-8
  nm <- c(a$nm, k$nm)
  on <- outer_par_names(fit)
  j <- match(nm, on)
  if (anyNA(j)) return(NULL)
  N <- matrix(0, length(on), ncol(V))
  N[j, ] <- V
  list(pars = nm[load], N = N)
}

#' Whether some `d` gives `X d > 0` on every row of `X`. Tried at the
#' least-squares solution of `X d = 1` and at each column and its
#' negative, and each candidate is checked on the rows with a margin
#' (`min > 1e-8 max`), so `TRUE` is a proof and `FALSE` says only that
#' none of these directions works.
#'
#' @noRd
ordbeta_rising <- function(X) {
  if (!nrow(X)) return(FALSE)
  d <- qr.coef(qr(X), rep(1, nrow(X)))
  d[is.na(d)] <- 0
  if (ordbeta_all_pos(drop(X %*% d))) return(TRUE)
  for (j in seq_len(ncol(X))) {
    if (ordbeta_all_pos(X[, j]) || ordbeta_all_pos(-X[, j])) return(TRUE)
  }
  FALSE
}

#' Every entry finite and positive, with a margin of `1e-8` of the
#' largest, so that rounding cannot pass a zero.
#'
#' @noRd
ordbeta_all_pos <- function(v) {
  length(v) > 0L && all(is.finite(v)) && min(v) > 1e-8 * max(abs(v))
}

#' Whether `xi` can fall by some `u > 0` on every row while `kappa` rises
#' by the same `u`, for every `t` along the way (see
#' `ordbeta_fit_check()`). `Xx` and `Xk` are the two fixed designs on
#' the rows with a positive weight; `xi_plain` and `kappa_plain` say
#' that a predictor is its fixed design alone (`ordbeta_lp_plain()`).
#'
#' Under identity links the move is linear in the coefficients, so a
#' group-level term, an offset or a smooth of either predictor stays
#' where it is and the move holds whatever its value. Otherwise
#' `kappa`'s values are read off its distinct design rows, which only
#' a plain predictor allows: with `kappa = exp(X b + Z v)` no shift of
#' `b` adds the same amount to every row's `kappa` for every `v`. Under
#' a log1p `xi` its fall is `(1 + xi)(1 - exp(-t u))`, which is the same
#' within a design row only when `xi` is plain too.
#'
#' @noRd
ordbeta_xi_falls <- function(Xx, Xk, log1p_xi, identity_kappa,
                             xi_plain, kappa_plain) {
  d <- qr.coef(qr(Xx), rep(1, nrow(Xx)))
  d[is.na(d)] <- 0
  u <- drop(Xx %*% d)
  if (!ordbeta_all_pos(u)) return(FALSE)
  tol <- 1e-8 * max(abs(u))
  if (!log1p_xi && identity_kappa) {
    # kappa + t u is X_kappa (b + t e) when u is in kappa's column space
    return(max(abs(qr.resid(qr(Xk), u))) <= tol)
  }
  if (!kappa_plain || (log1p_xi && !xi_plain)) return(FALSE)
  # kappa's design must reach any value on each of its distinct rows,
  # and the fall must be the same within each
  g <- ordbeta_row_groups(Xk)
  U <- Xk[!duplicated(g), , drop = FALSE]
  if (nrow(U) != qr(U)$rank) return(FALSE)
  if (any(tapply(u, g, function(z) max(z) - min(z)) > tol)) return(FALSE)
  # under log1p the fall is the same within a row of kappa's design only
  # when xi is: xi's design row must be the same there too
  if (log1p_xi) {
    gx <- ordbeta_row_groups(Xx)
    if (max(ordbeta_row_groups(cbind(g, gx))) != max(g)) return(FALSE)
  }
  TRUE
}

#' The distinct rows of a numeric matrix as integer group codes, rows
#' equal entry by entry sharing one. Built a column at a time from
#' `match()` on the doubles, which compares exactly, and renumbered after
#' each column, so the running code stays below `n` and the product
#' below `n^2`, which doubles hold exactly up to `n` of 9e7.
#'
#' @noRd
ordbeta_row_groups <- function(X) {
  k <- rep(1, nrow(X))
  for (j in seq_len(ncol(X))) {
    cj <- match(X[, j], unique(X[, j]))
    k <- (k - 1) * max(cj) + cj
    k <- match(k, unique(k))
  }
  as.integer(k)
}

#' Whether a dpar's predictor is its fixed design alone: no group-level
#' term, offset, smooth, gp(), mo(), me(), mi() or cs() part.
#'
#' @noRd
ordbeta_lp_plain <- function(lpd) {
  if (is.null(lpd)) return(FALSE)
  Z <- lpd[["Z"]]
  (is.null(Z) || !ncol(Z)) && is.null(lpd[["offset"]]) &&
    !length(lpd[["Z_mo"]]) && !length(lpd[["smooths"]]) &&
    !length(lpd[["gps"]]) && !length(lpd[["mo"]]) &&
    !length(lpd[["me"]]) && !length(lpd[["mi"]]) && !length(lpd[["cs"]])
}

#' Whether a resolved prior entry stops a coefficient's run: a proper
#' density (every kind but `"flat"`). A flat prior with only a bound
#' resolves to no entry, so a bound alone does not count.
#'
#' @noRd
ordbeta_prior_acts <- function(e) {
  bnd <- suppressWarnings(as.numeric(c(e[["lb"]], e[["ub"]])))
  !identical(e[["dist"]][["kind"]], "flat") || any(is.finite(bnd))
}
