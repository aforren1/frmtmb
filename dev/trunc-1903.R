# Lane trunc, item 2 (brms #1903): the normalizer of a truncated integer
# response. For six count families under trunc(lb = 2) and
# trunc(lb = 2, ub = 8), at frmtmb's estimates:
#   hand  : sum log f(y) - n log P(2 <= Y <= ub), stats' own p-functions
#   tape  : logLik(fit), the fitted objective
#   rows  : frmtmb's pointwise log density (row_lpdf(exact = TRUE)),
#           the one log_lik() of draws reads
#   stan  : brms's Stan program's log density at the same point (rstan
#           log_prob, flat priors)
#   bll   : sum of brms::log_lik() of a Fixed_param fit at the point
# Each is printed as a difference from `hand`.
#   TRUNC_ARM=<lane|base|b223> Rscript dev/trunc-1903.R
source("C:/Users/adf44/source/r/frmtmb-wt-trunc/dev/trunc-common.R")
trunc_helpers()
set.seed(20261203)
n <- 120
x <- runif(n, -1, 1)
draw <- function(r, lb, ub) {
  # rejection from the family until every row lies in [lb, ub]
  y <- r()
  for (k in 1:200) {
    bad <- y < lb | y > ub
    if (!any(bad)) break
    y[bad] <- r()[bad]
  }
  y
}
mu_l <- exp(1 + 0.3 * x)
p_l <- plogis(0.2 + 0.5 * x)
tr <- rep(12L, n)
# not ifelse(): its length is the bound's, one, not the rows'
dw_q <- function(q, mu, k) (q >= 0) * (1 - mu^((pmax(q, -1) + 1)^k))
dw_d <- function(y, mu, k) mu^(y^k) - mu^((y + 1)^k)
fams <- list(
  poisson = list(frm = poisson(), brms = stats::poisson(),
                 r = function() rpois(n, mu_l),
                 d = function(y, m, dp) dpois(y, m),
                 p = function(q, m, dp) ppois(q, m), link = exp),
  negbinomial = list(frm = negbinomial(), brms = brms::negbinomial(),
                     r = function() rnbinom(n, size = 3, mu = mu_l),
                     d = function(y, m, dp) dnbinom(y, size = dp$shape, mu = m),
                     p = function(q, m, dp) pnbinom(q, size = dp$shape, mu = m),
                     link = exp),
  geometric = list(frm = geometric(), brms = brms::geometric(),
                   r = function() rnbinom(n, size = 1, mu = mu_l),
                   d = function(y, m, dp) dnbinom(y, size = 1, mu = m),
                   p = function(q, m, dp) pnbinom(q, size = 1, mu = m),
                   link = exp),
  binomial = list(frm = binomial(), brms = stats::binomial(), trials = TRUE,
                  r = function() rbinom(n, tr, p_l),
                  d = function(y, m, dp) dbinom(y, tr, m),
                  p = function(q, m, dp) pbinom(q, tr, m), link = plogis),
  beta_binomial = list(frm = beta_binomial(), brms = brms::beta_binomial(),
                       trials = TRUE,
                       r = function() {
                         pp <- rbeta(n, p_l * 5, (1 - p_l) * 5)
                         rbinom(n, tr, pp)
                       },
                       d = function(y, m, dp) {
                         brms::dbeta_binomial(y, tr, m, dp$phi)
                       },
                       p = function(q, m, dp) {
                         brms::pbeta_binomial(q, tr, m, dp$phi)
                       }, link = plogis),
  discrete_weibull = list(frm = discrete_weibull(),
                          brms = brms::brmsfamily("discrete_weibull"),
                          r = function() {
                            u <- runif(n)
                            m <- plogis(1.2 + 0.3 * x)
                            ceiling((log(1 - u) / log(m))^(1 / 1.3)) - 1
                          },
                          d = function(y, m, dp) dw_d(y, m, dp$shape),
                          p = function(q, m, dp) dw_q(q, m, dp$shape),
                          link = plogis))
cases <- list(c(lb = 2, ub = Inf), c(lb = 2, ub = 8))
fmt <- function(v) formatC(v, digits = 3, format = "e")
for (nm in names(fams)) {
  if (nzchar(Sys.getenv("TRUNC_ONLY")) && nm != Sys.getenv("TRUNC_ONLY")) next
  f <- fams[[nm]]
  for (cs in cases) {
    lb <- cs[["lb"]]
    ub <- cs[["ub"]]
    d <- data.frame(x = x, tr = tr)
    d$y <- draw(f$r, lb, min(ub, if (isTRUE(f$trials)) 12 else Inf))
    tt <- if (is.finite(ub)) sprintf("trunc(lb = %g, ub = %g)", lb, ub) else
      sprintf("trunc(lb = %g)", lb)
    lhs <- paste0("y | ", if (isTRUE(f$trials)) "trials(tr) + " else "", tt)
    fo <- stats::as.formula(paste(lhs, "~ x"))
    lab <- sprintf("%-16s %-22s", nm, tt)
    fit <- tryCatch(suppressWarnings(frm(fo, family = f$frm, data = d)),
                    error = function(e) e)
    if (inherits(fit, "error")) {
      cat(lab, "frm ERROR:", conditionMessage(fit), "\n")
      next
    }
    fe <- frmtmb:::fixef_by_dpar(fit)
    eta <- fe$mu[[1]] + fe$mu[[2]] * d$x
    m <- f$link(eta)
    dp <- lapply(fe[setdiff(names(fe), "mu")], function(v) {
      exp(v[[1]])
    })
    Pub <- if (is.finite(ub)) f$p(ub, m, dp) else 1
    hand <- sum(log(f$d(d$y, m, dp))) - sum(log(Pub - f$p(lb - 1, m, dp)))
    hand_gt <- sum(log(f$d(d$y, m, dp))) - sum(log(Pub - f$p(lb, m, dp)))
    tape <- as.numeric(logLik(fit))
    rows <- sum(frm_row_loglik(fit))
    if (nzchar(Sys.getenv("TRUNC_DEBUG"))) {
      hr <- log(f$d(d$y, m, dp)) - log(Pub - f$p(lb - 1, m, dp))
      print(utils::head(cbind(y = d$y, m = m, hand = hr,
                              frm = frm_row_loglik(fit)), 8))
      print(dp)
    }
    bf_ <- brms::bf(fo)
    stan <- tryCatch({
      prior <- brms_flat_prior(bf_, data = d, family = f$brms)
      code <- brms::make_stancode(bf_, data = d, family = f$brms,
                                  prior = prior)
      sdat <- brms_standata(bf_, data = d, family = f$brms, prior = prior)
      mod <- brms_stan_model(code)
      sf <- suppressMessages(rstan::sampling(mod, data = sdat, chains = 0))
      pars <- stan_pars_from_fit(fit, sdat, code, NULL)
      up <- rstan::unconstrain_pars(sf, pars)
      rstan::log_prob(sf, up, adjust_transform = FALSE, gradient = FALSE)
    }, error = function(e) e)
    bll <- tryCatch({
      bb <- suppressWarnings(brms_fixed_fit(bf_, f$brms, d, fit, ndraws = 2))
      sum(brms::log_lik(bb)[1, ])
    }, error = function(e) e)
    show <- function(v) {
      if (inherits(v, "error")) paste("ERROR", conditionMessage(v)) else
        fmt(v - hand)
    }
    cat(sprintf("%s hand %.10g | P(Y>lb) form %s | tape %s | rows %s | stan %s | bll %s\n",
                lab, hand, fmt(hand_gt - hand), show(tape), show(rows),
                show(stan), show(bll)))
  }
}
cat("DONE trunc-1903\n")
