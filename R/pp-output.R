# brms 2.24.0's posterior_predict(output = ) (brms#1857): besides random
# draws, the predictive CDF, a PIT value, the density and the quantiles,
# one value per draw and row. They are computed here: from R's own p and
# q functions (and d for a count's PIT) where the response is one of R's
# distributions, from a closed form for zero_one_inflated_beta and xbeta,
# and otherwise from the family's own slots, which cens() and trunc() read,
# so that every caller (predict() on a fit, posterior_predict() and
# predict() on draws) gets the same numbers at the same parameters.

#' The outputs brms 2.24.0's `posterior_predict()` takes.
#'
#' @noRd
pp_outputs <- c("random", "probability", "pit", "density", "quantile")

#' brms's `output`, `q`, `p`, `lower.tail`, `log.p` and `log`, checked
#' once per call. `q` and `p` are read per row later, when the row count
#' is known (`pp_output_len()`).
#'
#' An argument the chosen output does not read is refused rather than
#' ignored as brms ignores it: `posterior_predict(q = 3)` without an
#' `output` would otherwise return random draws, silently.
#'
#' @noRd
pp_output_spec <- function(output, q = NULL, p = NULL, lower.tail = TRUE,
                           log.p = FALSE, log = FALSE, what) {
  output <- frm_match_arg(output, pp_outputs)
  check_flag(lower.tail, "lower.tail")
  check_flag(log.p, "log.p")
  check_flag(log, "log")
  reads <- list(q = c("probability", "pit", "density"), p = "quantile",
                lower.tail = c("probability", "pit", "quantile"),
                log.p = c("probability", "pit", "quantile"),
                log = "density")
  given <- c(q = !is.null(q), p = !is.null(p), lower.tail = !lower.tail,
             log.p = log.p, log = log)
  for (nm in names(given)) {
    if (given[[nm]] && !output %in% reads[[nm]]) {
      frm_stop(what, ": `", nm, "` is read only when output is ",
               paste0("\"", reads[[nm]], "\"", collapse = " or "),
               ", and output is \"", output, "\"", call. = FALSE)
    }
  }
  if (!is.null(q) && (!is.numeric(q) || !length(q))) {
    frm_stop(what, ": `q` must be numeric, the value(s) at which to ",
             "evaluate the ", output, ", not ", arg_desc(q), call. = FALSE)
  }
  if (identical(output, "quantile")) {
    if (is.null(p)) {
      # brms's words
      frm_stop("Argument 'p' must be specified when output = 'quantile'.",
               call. = FALSE)
    }
    # brms returns NaN with a warning for a p outside [0, 1]; there is no
    # quantile to return, so it is refused
    ok <- is.numeric(p) && length(p) && !anyNA(p) &&
      if (log.p) all(p <= 0) else all(p >= 0 & p <= 1)
    if (!ok) {
      frm_stop(what, ": `p` must be ",
               if (log.p) "log probabilities, at most 0" else
                 "probabilities in [0, 1]",
               ", with no NA, not ", arg_desc(p), call. = FALSE)
    }
  }
  list(output = output, q = q, p = p, lower.tail = lower.tail,
       log.p = log.p, log = log)
}

#' `q` or `p` for `n` rows: one value for every row, or one per row.
#'
#' brms passes the whole vector to every row and recycles it over the
#' DRAWS, so its draw `s` of every row reads `q[s]`
#' (filed as upstream issue brms-60). That is not a quantity of any
#' row, so
#' a vector is read here as one value per row instead, and any other
#' length is refused.
#'
#' @noRd
pp_output_len <- function(x, n, arg, what) {
  if (length(x) == 1L) return(rep(x, n))
  if (length(x) == n) return(as.numeric(x))
  frm_stop(what, ": `", arg, "` must have length 1, or one value per ",
           "predicted row (", n, "), not length ", length(x),
           call. = FALSE)
}

#' Refuse an output a response cannot give, before any draw is read.
#'
#' `"random"` is the family's simulator and is never refused here. The
#' others need a scalar response with a density, and all but
#' `"density"` its CDF: a family slot (`cdf_log`, or `cdf` with
#' `lccdf`), a closed form (`pp_fast_families`), or the category
#' probabilities of an ordinal or categorical family, summed. brms
#' refuses the multivariate, autocorrelated,
#' compositional and mixture families and wiener; here a family is
#' refused exactly where it lacks what the output reads, so a mixture
#' whose components have CDFs is answered.
#'
#' @noRd
pp_output_support <- function(fit, rspec, output, what) {
  if (identical(output, "random")) return(invisible(NULL))
  fam <- rspec$family
  nm <- fam[["family"]]
  refuse <- function(why, left = "output = \"random\" is") {
    frm_stop(what, ": output \"", output, "\" is not available for ",
             "family '", nm, "': ", why, ". Only ", left, " ",
             "available for it", call. = FALSE,
             package = frm_family_package(fam))
  }
  pkg <- frm_family_package(fam)
  if (!identical(pkg, "frmtmb")) {
    # brms refuses its wiener and cox families too. An extension's
    # distribution slots may read the call for other purposes (the
    # frmtmb.eam boundary CDFs read the censoring codes), so they are
    # not taken as the response's CDF
    refuse(paste0("it is a family of ", pkg, ", whose distribution ",
                  "functions are not the response's own"))
  }
  # a structure whose likelihood does not factor by row (a group-level
  # mixture, a hidden state sequence) has no law per row; a rowwise
  # mixture's structure carries its class probabilities only
  if (!is.null(fam_sim_ctx(fam)) ||
        !is.null(fam[["structure"]][["loglik"]])) {
    refuse("its draws are structured, so a row has no law of its own")
  }
  if (!is.null(fam[["simplex"]]) ||
        nm %in% c("multinomial", "dirichlet_multinomial")) {
    refuse("its response is a row of values, not one number")
  }
  ac <- fit$frame[["autocor"]][[rspec$resp_name]]
  if (!is.null(ac) && !autocor_is_cond(ac)) {
    refuse(paste0("its residuals are correlated across rows, so a row ",
                  "has no distribution of its own, as brms refuses its ",
                  "_time, _lagsar, _errorsar and _fcor families"))
  }
  if (pp_finite_support(fam) || identical(output, "density")) {
    return(invisible(NULL))
  }
  if (is.null(fam[["cdf_log"]]) && is.null(fam_cdf_slot(fam)) &&
        !nm %in% pp_fast_families) {
    refuse("frmtmb has no CDF for it",
           "output = \"density\" and \"random\" are")
  }
  invisible(NULL)
}

#' Whether the family's response is one of a finite set of category
#' codes, whose CDF is the sum of their probabilities.
#'
#' @noRd
pp_finite_support <- function(fam) {
  isTRUE(fam[["type"]] %in% c("ordinal", "categorical"))
}

#' The category codes of a finite-support response: `1..K`, or `0..K`
#' for a hurdle family, as `predict_category_props()` counts them.
#'
#' @noRd
pp_cat_codes <- function(fit, rspec) {
  lv <- fit$frame[["y_levels"]][[rspec$resp_name]]
  K <- if (!is.null(lv)) {
    length(lv)
  } else if (identical(rspec$family[["type"]], "ordinal")) {
    ordinal_ncat(fit, rspec$resp_name)
  } else {
    max(fit$frame[["y"]][[rspec$resp_name]])
  }
  ord_code0(rspec$family) + seq_len(K) - 1L
}

#' The observed response of the predicted rows, which `q` defaults to as
#' in brms: the fitted rows (`NA` where an `mi()` response is missing),
#' or newdata's own response, coded as the fit codes it.
#'
#' @noRd
pp_output_y <- function(fit, rspec, newdata, what) {
  resp <- rspec$resp_name
  if (is.null(newdata)) {
    y <- fit$frame[["y"]][[resp]]
    mm <- fit$frame[["mi_map"]][[resp]]
    if (!is.null(mm) && !is.matrix(y)) {
      miss <- if (is.null(mm$obs)) mm$rows else setdiff(mm$rows, mm$obs)
      y[c(miss, mm$unread)] <- NA
    }
    return(as.numeric(y))
  }
  y <- tryCatch(eval(rspec$resp_expr, newdata, rspec$formula_env),
                error = function(e) NULL)
  if (is.null(y) || NROW(y) != nrow(newdata) || is.matrix(y)) {
    frm_stop(what, ": `q` defaults to the observed response, and newdata ",
             "does not supply '", deparse1(rspec$resp_expr), "' for its ",
             nrow(newdata), " rows. Add the response column to newdata, ",
             "or pass q =", call. = FALSE)
  }
  lv <- fit$frame[["y_levels"]][[resp]]
  if (!is.null(lv) && (is.factor(y) || is.character(y))) {
    return(match(as.character(y), lv) + ord_code0(rspec$family) - 1L)
  }
  as.numeric(response_codes_newdata(rspec, y, what))
}

#' Both log tails of a family's CDF at `x`, on doubles, one per row: the
#' `cdf_log` pair with what `log_window()` reads beside it, or the pair
#' built from `cdf` and `lccdf`. A `NaN` tail (an `x` outside a support
#' the slot does not guard) is read as the lower edge of the support; the
#' callers only evaluate inside the truncation window.
#'
#' @noRd
pp_pair <- function(fam, x, dp, av, extra, n, fast = NULL,
                    need = "both") {
  if (!is.null(fast)) return(fast$pair(x, need))
  if (!is.null(fam[["cdf_log"]])) {
    pr <- fam_log_pair(fam, x, dp, av, extra, n)
    pr[["lF"]] <- as.numeric(pr[["lF"]])
    pr[["lS"]] <- as.numeric(pr[["lS"]])
  } else {
    Fp <- as.numeric(fam_cdf(fam, x, dp, av, extra)) + numeric(n)
    lS <- if (has_lccdf(fam)) {
      as.numeric(fam_lccdf(fam, x, dp, av, extra)) + numeric(n)
    } else {
      log1p(-Fp)
    }
    pr <- list(lF = ifelse(Fp > 0.5, log(-expm1(lS)), log(Fp)), lS = lS)
  }
  pr$lF[is.nan(pr$lF)] <- -Inf
  pr$lS[is.nan(pr$lS)] <- 0
  pr
}

#' The response's distribution on doubles, for the families whose CDF R
#' or a closed form gives: a list of `pair(x)`, both log tails at `x`,
#' and `quant(p, lower.tail, log.p)`. Their `cdf_log` slots are written
#' for the AD tape, and on doubles a count's term loop dispatches
#' `RTMB::logspace_add()` per term, row and draw (69 percent of a
#' poisson PIT). The arguments are the
#' family simulator's own. `NULL` for any other family, which takes its
#' slots.
#'
#' `zero_one_inflated_beta()` and `xbeta()` are here in closed form on
#' R's `pbeta()`, as brms 2.24.0's `pzero_one_inflated_beta()` and
#' betareg's `pxbeta()`: the beta CDF beside the masses at 0 and 1, and
#' for xbeta the beta CDF at `(q + kappa) / (1 + 2 kappa)`.
#'
#' @noRd
pp_fast <- function(fam, dp, av, n) {
  g <- function(nm) rep_len(as.numeric(dp[[nm]]), n)
  r <- function(v) rep_len(as.numeric(v), n)
  nm <- fam[["family"]]
  if (identical(nm, "zero_one_inflated_beta")) {
    return(pp_fast_zoib(g("mu") * g("phi"), (1 - g("mu")) * g("phi"),
                        g("zoi"), g("coi")))
  }
  if (identical(nm, "xbeta")) {
    return(pp_fast_xbeta(g("mu") * g("phi"), (1 - g("mu")) * g("phi"),
                         g("kappa")))
  }
  st <- switch(nm,
    gaussian = list(d = "norm", a = list(mean = g("mu"),
      sd = r(resid_sd(dp[["sigma"]], av)))),
    student = list(d = "t", a = list(df = g("nu")), loc = g("mu"),
      sc = r(resid_sd(dp[["sigma"]], av))),
    lognormal = list(d = "lnorm", a = list(meanlog = g("mu"),
      sdlog = g("sigma"))),
    Gamma = list(d = "gamma", a = list(shape = g("shape"),
      scale = g("mu") / g("shape"))),
    exponential = list(d = "exp", a = list(rate = 1 / g("mu"))),
    weibull = list(d = "weibull", a = list(shape = g("shape"),
      scale = g("mu") / gamma(1 + 1 / g("shape")))),
    beta = list(d = "beta", a = list(shape1 = g("mu") * g("phi"),
      shape2 = (1 - g("mu")) * g("phi"))),
    poisson = list(d = "pois", a = list(lambda = r(rate_mean(dp, av)))),
    negbinomial = list(d = "nbinom", a = list(
      size = r(rate_shape(dp[["shape"]], av)), mu = r(rate_mean(dp, av)))),
    negbinomial2 = list(d = "nbinom", a = list(
      size = r(rate_shape(1 / dp[["sigma"]], av)),
      mu = r(rate_mean(dp, av)))),
    geometric = list(d = "nbinom", a = list(size = r(rate_shape(1, av)),
      mu = r(rate_mean(dp, av)))),
    binomial = list(d = "binom", a = list(
      size = r(aterm_trials(av, "binomial")), prob = g("mu"))),
    bernoulli = list(d = "binom", a = list(size = rep(1, n),
      prob = g("mu"))),
    NULL)
  if (is.null(st)) return(NULL)
  pf <- get(paste0("p", st$d), envir = asNamespace("stats"))
  qf <- get(paste0("q", st$d), envir = asNamespace("stats"))
  dfun <- get(paste0("d", st$d), envir = asNamespace("stats"))
  z <- function(x) if (is.null(st$loc)) x else (x - st$loc) / st$sc
  list(
    pair = function(x, need = "both") {
      # only the tail a caller reads: each is a full pass of R's CDF
      skip <- rep(NA_real_, length(x))
      list(lF = if (need == "S") skip else
             do.call(pf, c(list(z(x)), st$a, log.p = TRUE)),
           lS = if (need == "F") skip else
             do.call(pf, c(list(z(x)), st$a, lower.tail = FALSE,
                              log.p = TRUE)))
    },
    # a count's mass at x, for its PIT: one d-function call, exact to
    # an ulp, where F(x) - F(x - 1) cancels to 1e-10
    mass = if (identical(fam[["type"]], "discrete")) {
      function(x) do.call(dfun, c(list(x), st$a))
    },
    quant = function(p, lower.tail, log.p) {
      out <- do.call(qf, c(list(p), st$a, lower.tail = lower.tail,
                           log.p = log.p))
      if (is.null(st$loc)) out else st$loc + st$sc * out
    })
}

#' The families `pp_fast()` answers whatever their slots.
#'
#' @noRd
pp_fast_families <- c("zero_one_inflated_beta", "xbeta")

#' `zero_one_inflated_beta()`: `F(q) = zoi (1 - coi) + (1 - zoi) B(q)` on
#' `[0, 1)`, 0 below and 1 from 1 on; each tail on its own side. The
#' quantile is brms's `qzero_one_inflated_beta()`, with the tails read on
#' the log scale.
#'
#' @noRd
pp_fast_zoib <- function(a, b, zoi, coi) {
  m0 <- zoi * (1 - coi)
  m1 <- zoi * coi
  list(
    pair = function(x, need = "both") {
      xb <- pmin(pmax(x, 0), 1)
      lF <- log(m0 + (1 - zoi) * stats::pbeta(xb, a, b))
      lS <- log(m1 + (1 - zoi) * stats::pbeta(xb, a, b, lower.tail = FALSE))
      lF[x < 0] <- -Inf
      lS[x < 0] <- 0
      lF[x >= 1] <- 0
      lS[x >= 1] <- -Inf
      list(lF = lF, lS = lS)
    },
    quant = function(p, lower.tail, log.p) {
      if (log.p) p <- exp(p)
      if (!lower.tail) p <- 1 - p
      out <- rep(0, length(a))
      mid <- p > m0 & p < 1 - m1 & zoi < 1
      out[mid] <- stats::qbeta(((p - m0) / (1 - zoi))[mid], a[mid], b[mid])
      out[p >= 1 - m1] <- 1
      out
    })
}

#' `xbeta()`: the beta of `(1 + 2 kappa) Z - kappa` clamped to `[0, 1]`,
#' so `F(q) = B((q + kappa) / (1 + 2 kappa))` on `[0, 1)`, as betareg's
#' `pxbeta()` and `qxbeta()`.
#'
#' @noRd
pp_fast_xbeta <- function(a, b, kap) {
  list(
    pair = function(x, need = "both") {
      zb <- (pmin(pmax(x, 0), 1) + kap) / (1 + 2 * kap)
      lF <- stats::pbeta(zb, a, b, log.p = TRUE)
      lS <- stats::pbeta(zb, a, b, lower.tail = FALSE, log.p = TRUE)
      lF[x < 0] <- -Inf
      lS[x < 0] <- 0
      lF[x >= 1] <- 0
      lS[x >= 1] <- -Inf
      list(lF = lF, lS = lS)
    },
    quant = function(p, lower.tail, log.p) {
      z <- stats::qbeta(p, a, b, lower.tail = lower.tail, log.p = log.p)
      pmin(pmax(z * (1 + 2 * kap) - kap, 0), 1)
    })
}
#' What a call's outputs read that no draw changes, computed once per
#' call: the category codes of a finite-support response, the support of
#' a continuous response as its `valid_y` slot draws it, and whether
#' each row's `q` is a value the response can take.
#'
#' A family's density and CDF slots were written for its own data, which
#' `valid_y` has already checked, and some of them are not defined past
#' the support: `exponential()`'s density at -5 is positive and
#' `lognormal()`'s is `NaN`. So the outputs read the support from
#' `valid_y` instead: a density is 0 at a value `valid_y` refuses, and
#' the CDF is 0 below the support and 1 above it. `von_mises()` is the
#' one circular response, and a `q` outside `(-pi, pi]` is wrapped onto
#' it, as brms's `pvon_mises()` wraps it.
#'
#' @noRd
pp_output_prep <- function(fit, rspec, av, q, n) {
  fam <- rspec$family
  if (pp_finite_support(fam)) {
    return(list(codes = pp_cat_codes(fit, rspec), q = q))
  }
  vy <- fam[["valid_y"]]
  av <- av %||% list()
  av[["cens"]] <- NULL
  av[["cens_y2"]] <- NULL
  ok_at <- function(x, i) {
    is.null(vy) || isTRUE(tryCatch({
      vy(x, subset_obs(av, i, n))
      TRUE
    }, error = function(e) FALSE))
  }
  lo <- -Inf
  hi <- Inf
  if (!is.null(vy) && !identical(fam[["type"]], "discrete")) {
    y <- fit$frame[["y"]][[rspec$resp_name]]
    y <- if (is.matrix(y)) numeric(0) else y[is.finite(y)]
    good <- if (length(y)) stats::median(y)
    if (!is.null(good) && !ok_at(good, 1L)) good <- NULL
    if (!is.null(good)) {
      lo <- if (ok_at(-1e300, 1L)) -Inf else {
        pp_edge(function(x) ok_at(x, 1L), -1e300, good)
      }
      hi <- if (ok_at(1e300, 1L)) Inf else {
        pp_edge(function(x) ok_at(x, 1L), 1e300, good)
      }
    }
  }
  if (identical(fam[["family"]], "von_mises") && !is.null(q)) {
    out <- !is.na(q) & (q < -pi | q > pi)
    q[out] <- (q[out] + pi) %% (2 * pi) - pi
  }
  valid <- if (!is.null(q)) {
    vapply(seq_len(n), function(i) !is.na(q[i]) && ok_at(q[i], i), NA)
  }
  # a count with no largest value takes 2^53; a binomial's trials do not
  unbounded <- if (identical(fam[["type"]], "discrete")) {
    vapply(seq_len(n), function(i) ok_at(2^53, i), NA)
  }
  list(lo = lo, hi = hi, q = q, valid = valid, unbounded = unbounded)
}

#' The edge between a value `valid_y` refuses (`bad`) and one it takes
#' (`good`), by bisection: through 0 first, then geometrically while the
#' two are of one sign and far apart in ratio, so an edge at 0, 1 or pi
#' is found exactly in a few dozen calls.
#'
#' @noRd
pp_edge <- function(ok, bad, good) {
  for (k in seq_len(1200L)) {
    if ((bad == 0) != (good == 0)) {
      # an end at 0: halving toward it takes a thousand steps, so one
      # test at 1e-300 on the other side settles it
      o <- if (bad == 0) good else bad
      t <- sign(o) * 1e-300
      if (ok(t) != ok(0)) return(0)
      if (bad == 0) bad <- t else good <- t
    }
    mid <- if (bad < 0 && good > 0 || bad > 0 && good < 0) {
      0
    } else if (bad > 0 && good > 0 && max(bad, good) > 2 * min(bad, good)) {
      sqrt(bad) * sqrt(good)
    } else if (bad < 0 && good < 0 &&
                 max(-bad, -good) > 2 * min(-bad, -good)) {
      -sqrt(-bad) * sqrt(-good)
    } else {
      bad + (good - bad) / 2
    }
    if (mid == bad || mid == good) break
    if (ok(mid)) good <- mid else bad <- mid
  }
  bad / 2 + good / 2
}

#' A support that moves with the parameters, which `valid_y` cannot
#' state: the shift of `shifted_lognormal()` and the bound of
#' `gen_extreme_value()`, `mu - sigma / xi`, below for `xi > 0` and
#' above for `xi < 0`. Both ends, one per row.
#'
#' @noRd
pp_param_support <- function(fam, dp, n) {
  lo <- rep(-Inf, n)
  hi <- rep(Inf, n)
  nm <- fam[["family"]]
  if (identical(nm, "shifted_lognormal")) {
    lo <- rep_len(as.numeric(dp[["ndt"]]), n)
  } else if (identical(nm, "gen_extreme_value")) {
    xi <- rep_len(as.numeric(dp[["xi"]]), n)
    edge <- rep_len(as.numeric(dp[["mu"]]), n) -
      rep_len(as.numeric(dp[["sigma"]]), n) / xi
    lo[xi > 0] <- edge[xi > 0]
    hi[xi < 0] <- edge[xi < 0]
  }
  list(lo = lo, hi = hi)
}

#' One draw's outputs for every row of a response.
#'
#' `ctx` is the draw's `sim_context()`, `spec` the checked arguments of
#' `pp_output_spec()`, `q` and `p` one value per row, and `v` one
#' uniform per row for a discrete family's randomized PIT. The caller
#' draws `v` once for all draws, as brms draws it once per row, so the
#' PIT of a row averages over the draws to the randomized PIT of its
#' predictive mixture. `prep` is `pp_output_prep()`'s, once per call.
#'
#' `cens()` is not read, as brms does not read it here: these are
#' quantities of the response's distribution at `q`, not of the
#' censored observation. `trunc()` is: each output is that of the
#' truncated distribution, with the window `lb <= Y <= ub` that the
#' likelihood normalizes by (`trunc_edges()`), the lower bound inclusive
#' on a count as brms 2.24.0 reads it (brms#1923). Below the window the
#' CDF is 0 and above it 1, where brms's own difference of CDFs leaves
#' the unit interval (filed as upstream issue brms-61).
#'
#' @noRd
pp_output_draw <- function(ctx, spec, q = NULL, p = NULL, v = NULL,
                           prep = list()) {
  fam <- ctx[["family"]]
  n <- ctx[["n"]]
  dp <- ctx[["dpars"]]
  extra <- ctx[["extra"]]
  av <- ctx[["aterms"]] %||% list()
  av[["cens"]] <- NULL
  av[["cens_y2"]] <- NULL
  if (!is.null(q) && !is.null(prep$q)) q <- prep$q
  if (pp_finite_support(fam)) {
    return(pp_output_cats(fam, dp, av, extra, n, spec, q, p, v,
                          prep$codes))
  }
  tl <- pp_tails(fam, dp, av, extra, n, prep)
  tails <- tl$tails
  te <- tl$te
  disc <- tl$disc
  fast <- tl$fast
  # only the tail the output reads
  tail1 <- if (spec$lower.tail) "F" else "S"
  switch(spec$output,
    probability = pp_tail_out(tails(q, tail1), spec),
    pit = if (disc) {
      F1 <- exp(tails(q - 1, "F")$lF)
      if (!is.null(fast$mass) && !any(tl$on)) {
        pp_pit_out(F1, NULL, v, spec, mass = fast$mass(floor(q)))
      } else {
        pp_pit_out(F1, exp(tails(q, "F")$lF), v, spec)
      }
    } else {
      pp_tail_out(tails(q, tail1), spec)
    },
    density = {
      bad <- is.na(q) | q < tl$lbv | q > tl$ubv | (disc & q != round(q)) |
        q < tl$slo | q > tl$shi
      if (!is.null(prep$valid)) bad <- bad | !prep$valid
      bad[is.na(bad)] <- TRUE
      ll <- rep(-Inf, n)
      if (any(!bad)) {
        avd <- av
        avd[["trunc_lb"]] <- NULL
        avd[["trunc_ub"]] <- NULL
        x <- ifelse(bad, tl$inner, q)
        l <- as.numeric(row_lpdf(fam, x, x, dp, avd, extra, exact = TRUE)) +
          numeric(n)
        ll[!bad] <- l[!bad] - tl$lW[!bad]
      }
      ll[is.na(q)] <- NA
      if (spec$log) ll else exp(ll)
    },
    quantile = {
      # p = 0 and p = 1 are the ends of the support within the window:
      # read off it, because a search for where the computed CDF leaves
      # 0 stops where it underflows (about -1e154 for gaussian(), or
      # 0.44 for one frechet() row whose support starts at 0), and a
      # count's sum-based CDF at the top of an unbounded support runs
      # one term per count (compois())
      lt <- if (spec$log.p) p else log(p)
      at_lo <- if (spec$lower.tail) lt == -Inf else lt == 0
      at_hi <- if (spec$lower.tail) lt == 0 else lt == -Inf
      known <- rep(NA_real_, n)
      if (!disc) {
        known[at_lo] <- pmax(tl$slo, tl$lbv)[at_lo]
        known[at_hi] <- pmin(tl$shi, tl$ubv)[at_hi]
      } else if (!is.null(prep$unbounded)) {
        top <- at_hi & prep$unbounded & !is.finite(tl$ubv)
        known[top] <- Inf
      }
      # an untruncated row of a family with R's own quantile function
      # takes it, which is also what brms calls
      if (!is.null(fast)) {
        free <- !tl$on & is.na(known)
        if (any(free)) {
          known[free] <- fast$quant(p, spec$lower.tail, spec$log.p)[free]
        }
      }
      pp_quantile_out(tails, p, spec, disc, te, n, known)
    }
  )
}

#' Both log tails of each row's distribution inside its `trunc()` window,
#' as a function `tails(x, need)`, with what the outputs read beside it:
#' the window's edges `te`, bounds `lbv` and `ubv` and log mass `lW`, the
#' rows `on` that have one, the support `slo` to `shi`, and `pp_fast()`'s
#' functions `fast`.
#'
#' @noRd
pp_tails <- function(fam, dp, av, extra, n, prep = list()) {
  disc <- identical(fam[["type"]], "discrete")
  fast <- pp_fast(fam, dp, av, n)
  ps <- pp_param_support(fam, dp, n)
  slo <- pmax(ps$lo, prep$lo %||% -Inf)
  shi <- pmin(ps$hi, prep$hi %||% Inf)
  te <- trunc_edges(fam, av, n)
  lbv <- if (is.null(av[["trunc_lb"]])) rep(-Inf, n) else
    rep_len(as.numeric(av[["trunc_lb"]]), n)
  ubv <- if (is.null(av[["trunc_ub"]])) rep(Inf, n) else
    rep_len(as.numeric(av[["trunc_ub"]]), n)
  # an absent edge is evaluated at a point inside every core family's
  # support and never read
  inner <- if (disc) 1 else 0.5
  on <- !(te$lo_abs & te$hi_abs)
  on[is.na(on)] <- FALSE
  lW <- rep(0, n)
  pl <- ph <- NULL
  if (any(on)) {
    pl <- pp_pair(fam, ifelse(te$lo_abs | is.na(te$lo), inner, te$lo), dp,
                  av, extra, n, fast)
    ph <- pp_pair(fam, ifelse(te$hi_abs | is.na(te$hi), inner, te$hi), dp,
                  av, extra, n, fast)
    lW[on] <- log_window(pl, ph, te$lo_abs, te$hi_abs, which(on))
  }
  none <- rep(FALSE, n)
  # both log tails of the truncated distribution at x
  tails <- function(x, need = "both") {
    if (disc) x <- floor(x)
    na <- is.na(x)
    below <- !na & (x <= te$lo | x < slo)
    above <- !na & (x >= te$hi | x > shi)
    mid <- !na & !below & !above
    px <- pp_pair(fam, ifelse(mid, x, inner), dp, av, extra, n, fast,
                  if (any(on)) "both" else need)
    lF <- px$lF
    lS <- px$lS
    rows <- which(mid & on)
    if (length(rows)) {
      lF[rows] <- log_window(pl, px, te$lo_abs, none, rows) - lW[rows]
      lS[rows] <- log_window(px, ph, none, te$hi_abs, rows) - lW[rows]
    }
    lF <- pmin(lF, 0)
    lS <- pmin(lS, 0)
    lF[below] <- -Inf
    lS[below] <- 0
    lF[above] <- 0
    lS[above] <- -Inf
    lF[na] <- NA
    lS[na] <- NA
    list(lF = lF, lS = lS)
  }
  list(tails = tails, te = te, disc = disc, fast = fast, inner = inner,
       lbv = lbv, ubv = ubv, slo = slo, shi = shi, lW = lW, on = on)
}

#' The probability output from both log tails.
#'
#' @noRd
pp_tail_out <- function(t, spec) {
  l <- if (spec$lower.tail) t$lF else t$lS
  if (spec$log.p) l else exp(l)
}

#' A discrete randomized PIT, `F(q - 1) + v (F(q) - F(q - 1))` (Czado,
#' Gneiting and Held 2009), as brms forms it.
#'
#' @noRd
pp_pit_out <- function(F1, F0, v, spec, mass = F0 - F1) {
  out <- F1 + v * mass
  if (!spec$lower.tail) out <- 1 - out
  if (spec$log.p) log(out) else out
}

#' The quantile at `p`, `inf{x : F(x) >= p}`, by bracketing and
#' `cdf_root()` on the truncated CDF that `tails()` gives, or bisection
#' for a count.
#'
#' On a continuous response `F(x) >= p` is compared on the log scale in
#' the tail where the probability is below one half, `S(x) <= 1 - p`
#' above it, so a quantile far in either tail keeps its digits. A count
#' compares in the tail `p` names, with R's 64-ulp fuzz, as `qpois()`
#' does. `p = 0` is the lower edge of the support (`inf{x : F(x) >
#' 0}`), as `qgamma(0)` is 0 and `qnorm(0)` is `-Inf`, and `p = 1` the
#' upper edge, the first `x` with `S(x) = 0`: the top of a bounded count
#' as `qbinom(1)` is, `Inf` for an unbounded one. A continuous bracket
#' is halved geometrically while its ends are of one sign and far apart
#' in ratio, so a quantile of 1e-200 in a bracket of `[1e-300, 1]` is
#' found in a few dozen steps, and 0 is tested on its own, because a
#' point mass at zero (a hurdle) is a quantile that halving only
#' approaches.
#'
#' @noRd
pp_quantile_out <- function(tails, p, spec, disc, te, n,
                            known = rep(NA_real_, n)) {
  # a row whose answer is already known takes no part in the search
  live <- is.na(known)
  if (!any(live)) return(known)
  lt <- if (spec$log.p) p else log(p)
  # log p and log(1 - p) of the LOWER tail, each to its own digits
  lpl <- if (spec$lower.tail) lt else log(-expm1(lt))
  lpu <- if (spec$lower.tail) log(-expm1(lt)) else lt
  # the ends of the support: p = 0 is where F leaves 0, p = 1 where S
  # reaches 0, exactly, the top of a bounded count as qbinom(1) is
  bot <- lpl == -Inf
  top <- lpu == -Inf
  if (disc) {
    # a count compares in the tail p names, as qpois() does: a 1 - p
    # formed from a lower-tail p carries 1e-16 / (1 - p) of relative
    # error, far wider than the fuzz. R's qpois() rule then holds: a p
    # within 64 ulps of an attained CDF value is that value, so
    # quantile(probability(k)) is k
    use_s <- rep(!spec$lower.tail, n)
    lpl <- lpl + log1p(-64 * .Machine$double.eps)
    lpu <- lpu + log1p(64 * .Machine$double.eps)
  } else {
    use_s <- lpl > log(0.5)
  }
  wS <- top | (use_s & !bot)
  wF <- bot | (!use_s & !top)
  need <- if (!any(wF)) "S" else if (!any(wS)) "F" else "both"
  # how far past the quantile x is, on the log scale: 0 or above there
  gap <- function(x) {
    t <- tails(x, need)
    ifelse(top, ifelse(t$lS == -Inf, 1, -1),
           ifelse(bot, ifelse(t$lF > -Inf, 1, -1),
                  ifelse(use_s, lpu - t$lS, t$lF - lpl)))
  }
  past <- function(x) gap(x) >= 0
  lo_f <- !te$lo_abs & is.finite(te$lo)
  hi_f <- !te$hi_abs & is.finite(te$hi)
  a <- ifelse(live, ifelse(lo_f, te$lo, ifelse(hi_f, te$hi - 1, 0)), 0)
  b <- ifelse(live, ifelse(hi_f, te$hi, a + 1), 0)
  # the step squares once past 4, so an end at 1e300 is reached in a
  # dozen steps where doubling took a thousand, and cdf_root() halves the
  # far bracket geometrically
  big <- 1e300
  grow <- function(s) ifelse(s < 4, 2 * s, s * s)
  step <- rep(1, n)
  for (k in seq_len(64L)) {
    up <- live & !past(b) & is.finite(b)
    if (!any(up)) break
    a[up] <- b[up]
    step[up] <- grow(step[up])
    b[up] <- ifelse(b[up] + step[up] > big, Inf, b[up] + step[up])
  }
  step <- rep(1, n)
  for (k in seq_len(64L)) {
    down <- live & past(a) & is.finite(a)
    if (!any(down)) break
    b[down] <- a[down]
    step[down] <- grow(step[down])
    a[down] <- ifelse(a[down] - step[down] < -big, -Inf, a[down] - step[down])
  }
  # an infinite end is the answer itself: no finite x reaches p
  fin <- live & is.finite(a) & is.finite(b)
  if (disc) {
    a[fin] <- floor(a[fin])
    b[fin] <- ceiling(b[fin])
    for (k in seq_len(4000L)) {
      open <- fin & b - a > 1
      if (!any(open)) break
      far <- a > 0 & b > 4 * a
      mid <- ifelse(far, floor(sqrt(pmax(a, 0)) * sqrt(pmax(b, 0))),
                    floor(a / 2 + b / 2))
      mid <- ifelse(open, pmin(pmax(mid, a + 1), b - 1), b)
      ps <- past(mid)
      b <- ifelse(open & ps, mid, b)
      a <- ifelse(open & !ps, mid, a)
    }
    return(ifelse(live, b, known))
  }
  tiny <- 1e-300
  z <- fin & a < 0 & b > 0
  if (any(z)) {
    pz <- past(ifelse(z, 0, b))
    b[z & pz] <- 0
    a[z & !pz] <- 0
  }
  # an end at zero: one more test settles whether the answer is zero
  zb <- fin & b == 0 & a < 0
  za <- fin & a == 0 & b > 0
  if (any(zb | za)) {
    x <- ifelse(zb, -tiny, ifelse(za, tiny, b))
    px <- past(x)
    # past at -tiny: the answer is below it; otherwise it is 0, and the
    # bracket closes there
    b[zb & px] <- -tiny
    a[zb & !px] <- 0
    # past at tiny: the answer is in (0, tiny], and 0 is within tiny of
    # it, the lower edge of a support that starts at 0 (qgamma(0) is 0);
    # otherwise tiny is below it
    b[za & px] <- 0
    a[za & !px] <- tiny
  }
  ifelse(live, cdf_root(gap, a, b, fin), known)
}

#' The first point past a root of `gap()`, one per row, from brackets with
#' `gap(a) < 0 <= gap(b)` on the rows `on`; `b` on the others.
#'
#' Chandrupatla's method (1997): inverse quadratic interpolation where the
#' three last points allow it, and halving where they do not, at a jump of
#' the CDF too. It takes about a dozen calls where halving down to
#' neighboring doubles took 60, and each call is a pass of the family's CDF
#' over every row. A bracket of one sign whose ends are far apart in ratio
#' is halved geometrically first.
#'
#' @noRd
cdf_root <- function(gap, a, b, on) {
  # x1 the newest point, x2 the end of the bracket across from it, x3 the
  # point x1 or x2 replaced
  rows <- on
  x1 <- x3 <- a
  x2 <- b
  f1 <- f3 <- gap(a)
  f2 <- gap(b)
  t <- rep(0.5, length(a))
  for (k in seq_len(4000L)) {
    lo <- pmin(x1, x2)
    hi <- pmax(x1, x2)
    width <- hi - lo
    # to two ulps of the root, or a point exactly on it
    tl <- 2 * .Machine$double.eps * pmax(-lo, hi) / width
    on <- on & width > 0 & tl < 0.5 & f1 != 0
    on[is.na(on)] <- FALSE
    if (!any(on)) break
    x <- x1 + pmin(pmax(t, tl), 1 - tl) * (x2 - x1)
    geo_p <- lo > 0 & hi > 2 * lo
    geo_n <- hi < 0 & lo < 2 * hi
    x[geo_p] <- sqrt(lo[geo_p]) * sqrt(hi[geo_p])
    x[geo_n] <- -sqrt(-lo[geo_n]) * sqrt(-hi[geo_n])
    x <- ifelse(on, x, x1)
    f <- gap(x)
    same <- (f < 0) == (f1 < 0)
    x3 <- ifelse(on, ifelse(same, x1, x2), x3)
    f3 <- ifelse(on, ifelse(same, f1, f2), f3)
    x2 <- ifelse(on & !same, x1, x2)
    f2 <- ifelse(on & !same, f1, f2)
    x1 <- x
    f1 <- ifelse(on, f, f1)
    xi <- (x1 - x2) / (x3 - x2)
    ph <- (f1 - f2) / (f3 - f2)
    t <- f1 / (f2 - f1) * f3 / (f2 - f3) +
      (x3 - x1) / (x2 - x1) * f1 / (f3 - f1) * f2 / (f3 - f2)
    half <- is.na(t) | !(ph^2 < xi & (1 - ph)^2 < 1 - xi)
    t[half | is.na(half)] <- 0.5
  }
  ifelse(rows & f1 >= 0, x1, x2)
}

#' The outputs of a finite-support response (ordinal, categorical) from
#' its category probabilities, the family's own density at each code.
#' The CDF at `q` is the sum over the codes at or below it, as brms's
#' `pordinal()` and `pcategorical()` sum them, and each tail is summed on
#' the log scale on its own side. The sums are formed once per draw for
#' every row and code, as two matrix products, so no row is looped over.
#'
#' @noRd
pp_output_cats <- function(fam, dp, av, extra, n, spec, q, p, v, codes) {
  K <- length(codes)
  L <- matrix(vapply(codes, function(k) {
    as.numeric(row_lpdf(fam, rep(k, n), rep(k, n), dp, av, extra,
                        exact = TRUE)) + numeric(n)
  }, numeric(n)), n, K)
  m <- do.call(pmax, c(lapply(seq_len(K), function(k) L[, k]),
                       na.rm = TRUE))
  m[!is.finite(m)] <- 0
  E <- exp(L - m)
  up <- upper.tri(diag(K), diag = TRUE)
  # LF[, k]: log P(Y <= code k); LS[, k]: log P(Y > code k)
  LF <- m + log(E %*% up)
  LS <- m + log(E %*% !up)
  LF[] <- pmin(LF, 0)
  LS[] <- pmin(LS, 0)
  tails <- function(x) {
    j <- findInterval(floor(x), codes)
    na <- is.na(x)
    jj <- cbind(seq_len(n), pmax(j, 1L))
    lF <- ifelse(j == 0L, -Inf, LF[jj])
    lS <- ifelse(j == 0L, 0, LS[jj])
    lF[na] <- NA
    lS[na] <- NA
    list(lF = lF, lS = lS)
  }
  switch(spec$output,
    probability = pp_tail_out(tails(q), spec),
    pit = pp_pit_out(exp(tails(q - 1)$lF), exp(tails(q)$lF), v, spec),
    density = {
      j <- match(q, codes)
      ll <- L[cbind(seq_len(n), ifelse(is.na(j), 1L, j))]
      ll[is.na(j)] <- -Inf
      ll[is.na(q)] <- NA
      if (spec$log) ll else exp(ll)
    },
    quantile = {
      lt <- if (spec$log.p) p else log(p)
      lpl <- if (spec$lower.tail) lt else log(-expm1(lt))
      lpu <- if (spec$lower.tail) log(-expm1(lt)) else lt
      # as on a count (pp_quantile_out()): the support's ends exactly,
      # else the tail p names, with R's qpois() fuzz
      bot <- matrix(lpl == -Inf, n, K)
      top <- matrix(lpu == -Inf, n, K)
      lpl <- lpl + log1p(-64 * .Machine$double.eps)
      lpu <- lpu + log1p(64 * .Machine$double.eps)
      hit <- if (spec$lower.tail) LF >= lpl else LS <= lpu
      hit <- ifelse(top, LS == -Inf, ifelse(bot, LF > -Inf, hit))
      hit[is.na(hit)] <- FALSE
      # F is nondecreasing in the code, so the hits are a suffix
      k <- pmin(K + 1L - rowSums(hit), K)
      codes[k]
    }
  )
}
