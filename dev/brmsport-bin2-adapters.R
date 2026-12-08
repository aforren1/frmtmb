# The bin-2P adapters: brms 2.23.0's internal per-family helpers
# log_lik_<fun>(i, prep) and posterior_predict_<fun>(i, prep), and its
# ordinal densities d<ordinal>(x, eta, thres, link), answered by
# frmtmb's own family objects. dev/brmsport-bin2-run.R stages this file
# as helper-brms-bin2-adapters.R beside the package's test helpers;
# dev/brmsport-bin2-adapters-spec.R says which blocks reach it.
#
# The adapter is THIN on purpose. A pass must be frmtmb's answer, so the
# adapter only moves numbers: it names the family as brms names it, reads
# column i of brms's prep, and hands frmtmb's row composition the
# result. The density is frmtmb's row_lpdf(), which the objective and
# log_lik() run (it folds cens() and trunc() into the family's lpdf; with
# exact = TRUE, as log_lik() of draws reads it),
# and the draw is frmtmb's sim_draw(), which every simulation entry
# point runs (it adds trunc() rejection to the family's sim). An ordinal
# family's density and draw are its exported ord_lpdf_make() and
# ord_sim_make(). Anything brms's prep carries that this mapping does
# not read is refused rather than dropped, so an assertion can never
# hold on a model the adapter silently simplified.
#
# One thing the adapter computes itself: brms's log_lik_weight(), the
# case weight times the row's log-likelihood. frmtmb applies weights
# outside the family too (in the objective and in log_lik() of a fit),
# so a row that asserts the weighted value tests this line and not
# frmtmb; its verdict says so (log_lik:32).

# A frmtmb dpar whose brms name differs, per frmtmb family name, as
# c(<frmtmb name> = "<brms name>"). None differs since com_poisson got
# a family of its own with brms's `shape` (round of 2026-12-03).
brms_adapt_dpar_names <- list()

# The prep fields a univariate, independent-row family reads, plus an
# ordinal family's thresholds (thres). The rest (ac: autocorrelation;
# mvpars: multivariate) change what a row's density is.
#
# lncor is allowed at the top level because brms 2.23.0 does not read it
# there: get_Sigma(prep, cor_name = "lncor") reads prep$dpars$lncor,
# which is where the adapter reads it too (brms_adapt_cat_lncor()).
# brms's logistic-normal test blocks set prep$lncor, so brms evaluates
# them with uncorrelated log ratios (dev/bin2port-probe1.R shows brms's
# value does not move with prep$lncor and does with prep$dpars$lncor);
# reading prep$lncor here would evaluate a different model from brms's.
brms_adapt_prep_fields <- c("dpars", "data", "family", "ndraws", "nobs",
                            "refcat", "thres", "lncor")

# The ordinal families. Their exported family object builds its row
# density and its draw from given thresholds, ord_lpdf_make(tmap) and
# ord_sim_make(tmap), where tmap maps the free parameters to the
# thresholds; identity takes brms's thresholds as they are.
brms_adapt_ordinal <- c("cumulative", "sratio", "cratio", "acat",
                        "hurdle_cumulative")

# brms's addition-term data, under frmtmb's aterm names; dec is
# frmtmb.eam's dec() for the wiener family, brms's dec() too
brms_adapt_aterm_names <- c(trials = "trials", cens = "cens",
                            cens_y2 = "rcens", trunc_lb = "lb",
                            trunc_ub = "ub", dec = "dec")
brms_adapt_data_fields <- c("Y", "weights", "ncat", brms_adapt_aterm_names)

# frmtmb's own refusal names a family it does not have, so the message
# a not-holding row records is frmtmb's. An ordinal family takes brms's
# link (prep$family$link: logit, probit, ...), the CDF of its latent
# variable. brms's wiener family is frmtmb.eam's, whose namespace
# registers it, and its dec() term, with core when it loads.
brms_adapt_family <- function(fun, prep = NULL) {
  if (identical(fun, "wiener")) loadNamespace("frmtmb.eam")
  fun <- brms_adapt_fun_name(fun, prep)
  link <- prep[["family"]][["link"]]
  # brms's ordbeta helpers read the link of mu from the prep too
  if (fun %in% c(brms_adapt_ordinal, "ordbeta") && !is.null(link)) {
    return(frmtmb::brmsfamily(fun, link = link))
  }
  frmtmb::brmsfamily(fun)
}

# brms's posterior_predict_ordinal() serves the four ordinal families and
# reads which one from prep$family$family; so does the adapter
brms_adapt_fun_name <- function(fun, prep) {
  if (!identical(fun, "ordinal")) return(fun)
  fam <- prep[["family"]][["family"]]
  if (!is.character(fam) || length(fam) != 1L ||
      !fam %in% brms_adapt_ordinal) {
    stop("brms_adapt: posterior_predict_ordinal() needs ",
         "prep$family$family, one of ",
         paste(brms_adapt_ordinal, collapse = ", "), call. = FALSE)
  }
  fam
}

brms_adapt_check_prep <- function(prep, fun) {
  if (!is.null(prep[["thres"]]) && !fun %in% brms_adapt_ordinal) {
    stop("brms_adapt: prep$thres on a family that is not ordinal",
         call. = FALSE)
  }
  extra <- setdiff(names(prep), brms_adapt_prep_fields)
  if (length(extra)) {
    stop("brms_adapt: the prep carries ", paste(extra, collapse = ", "),
         ", which this adapter does not map", call. = FALSE)
  }
  extra <- setdiff(names(prep[["data"]]), brms_adapt_data_fields)
  if (length(extra)) {
    stop("brms_adapt: prep$data carries ", paste(extra, collapse = ", "),
         ", which this adapter does not map", call. = FALSE)
  }
}

# brms's get_dpar(): column i of a draws x observations matrix, else the
# per-draw vector or scalar as it is; recycled to the number of draws,
# which is prep$ndraws when brms set it and the longest dpar otherwise
brms_adapt_dpars <- function(fam, i, prep) {
  rn <- brms_adapt_dpar_names[[fam[["family"]]]]
  out <- list()
  for (d in fam[["dpars"]]) {
    b <- if (d %in% names(rn)) rn[[d]] else d
    x <- prep[["dpars"]][[b]]
    if (is.null(x)) {
      stop("brms_adapt: prep$dpars has no '", b, "', which frmtmb's ",
           fam[["family"]], " dpar '", d, "' reads", call. = FALSE)
    }
    out[[d]] <- if (is.null(dim(x))) x else x[, i]
  }
  n <- prep[["ndraws"]] %||% max(lengths(out))
  list(dpars = lapply(out, rep_len, length.out = n), n = n)
}

# brms reads every addition term at [i], as log_lik_censor() and
# log_lik_truncate() do, so a scalar bound is NA past the first row in
# brms and here alike.
#
# A term the frmtmb family does not declare in accepts_aterms: brms's
# helper for a family without trials never reads prep$data$trials (the
# zero-inflated block hands one prep to every family), so trials is
# dropped; brms's helpers DO apply cens and trunc, so those are refused
# by the family's own declaration rather than handed to a density that
# has no CDF to apply them with. An uncensored row (cens 0) is brms's
# plain density, which needs no CDF, so it is not refused.
brms_adapt_aterms <- function(fam, i, prep, n) {
  acc <- fam[["accepts_aterms"]]
  term <- c(trials = "trials", cens = "cens", cens_y2 = "cens",
            trunc_lb = "trunc", trunc_ub = "trunc", dec = "dec")
  av <- list()
  for (k in names(brms_adapt_aterm_names)) {
    v <- prep[["data"]][[brms_adapt_aterm_names[[k]]]]
    if (is.null(v)) next
    if (!is.null(acc) && !term[[k]] %in% acc) {
      if (identical(k, "trials")) next
      if (identical(k, "cens") && isTRUE(v[i] == 0)) next
      stop("brms_adapt: frmtmb's ", fam[["family"]], " does not accept ",
           term[[k]], "() (accepts_aterms: ", paste(acc, collapse = ", "),
           ")", call. = FALSE)
    }
    av[[k]] <- rep_len(v[i], n)
  }
  av
}

# The ordinal path: the thresholds differ per draw, so the family's row
# function runs once per draw with that draw's dpars and thresholds
brms_adapt_ordinal_draws <- function(dp, prep, make, call) {
  th <- matrix(prep[["thres"]][["thres"]], nrow = dp$n)
  f <- make(identity)
  vapply(seq_len(dp$n), function(s) {
    as.numeric(call(f, s, lapply(dp$dpars, `[`, s), th[s, ]))
  }, numeric(1))
}

# The categorical-like families: one predictor per category. brms's
# prep holds them as mu1, mu2, ... (get_Mu() takes every dpar whose
# name starts with "mu", in the prep's order) and inserts the reference
# category's zero at prep$refcat (insert_refcat()); frmtmb's family
# names its predictors after the categories (mu2, mu3 with category 1
# the reference). The map is by position, as brms's own read is.
brms_adapt_catlike <- c("categorical", "multinomial",
                        "dirichlet_multinomial", "dirichlet",
                        "dirichlet2", "logistic_normal")

# frmtmb's family as frm() builds it: the bare constructor brms's block
# names, resolved through its own `defer` slot on a response of
# prep$data$ncat categories, which is brms's count. The response only
# names the categories (1..K, as brms's seq_len(ncat)); its values are
# placeholders. A multinomial() without K is refused by frmtmb 0.71.0
# ("needs the number of categories"), and the row records that refusal.
brms_adapt_cat_family <- function(fun, prep) {
  K <- prep[["data"]][["ncat"]]
  if (is.null(K)) {
    stop("brms_adapt: prep$data has no ncat, the category count brms ",
         "reads", call. = FALSE)
  }
  Y <- prep[["data"]][["Y"]]
  if (is.matrix(Y) && ncol(Y) != K) {
    stop("brms_adapt: prep$data$Y has ", ncol(Y), " columns and ncat is ",
         K, call. = FALSE)
  }
  ref <- prep[["refcat"]]
  args <- list(fun)
  if (fun %in% c("dirichlet", "logistic_normal")) {
    # category k of 1..K is labeled "k", so the index names it
    args$refcat <- if (isTRUE(is.na(ref))) NA else as.character(ref)
  }
  if (identical(fun, "categorical") && !identical(as.integer(ref), 1L)) {
    stop("brms_adapt: frmtmb's categorical() takes the first category as ",
         "the reference; the prep has refcat = ", format(ref),
         call. = FALSE)
  }
  fam <- do.call(frmtmb::brmsfamily, args)
  if (!is.null(fam[["defer"]])) {
    d <- data.frame(row = seq_len(K))
    d$Y <- switch(fun,
                  categorical = seq_len(K),
                  multinomial = ,
                  dirichlet_multinomial = matrix(1L, K, K),
                  matrix(1 / K, K, K))
    fam <- fam[["defer"]](Y ~ 1, d)
  }
  fam
}

# The dpars of a categorical-like family at observation i: brms's mu*
# (and logistic_normal's sigma*) by position onto frmtmb's per-category
# names, every other dpar of the frmtmb family by its own name
brms_adapt_cat_dpars <- function(fam, i, prep) {
  sx <- fam[["simplex"]]
  pos <- function(pat, f_names) {
    b <- grep(pat, names(prep[["dpars"]]), value = TRUE)
    if (length(b) != length(f_names)) {
      stop("brms_adapt: the prep has ", length(b), " '", pat, "' dpars (",
           paste(b, collapse = ", "), ") and frmtmb's ", fam[["family"]],
           " has ", length(f_names), " (", paste(f_names, collapse = ", "),
           ")", call. = FALSE)
    }
    stats::setNames(b, f_names)
  }
  # the per-category predictors only: a dirichlet_multinomial also has
  # phi, read by its own name below
  mu_f <- if (is.null(sx)) fam[["primary_dpars"]] else sx[["mu"]]
  map <- pos("^mu", mu_f)
  if (!is.null(sx[["sigma"]])) map <- c(map, pos("^sigma", sx[["sigma"]]))
  out <- list()
  for (d in fam[["dpars"]]) {
    b <- if (d %in% names(map)) map[[d]] else d
    x <- prep[["dpars"]][[b]]
    if (is.null(x)) {
      stop("brms_adapt: prep$dpars has no '", b, "', which frmtmb's ",
           fam[["family"]], " dpar '", d, "' reads", call. = FALSE)
    }
    out[[d]] <- if (is.null(dim(x))) x else x[, i]
  }
  n <- prep[["ndraws"]] %||% max(lengths(out))
  list(dpars = lapply(out, rep_len, length.out = n), n = n)
}

# The logistic-normal correlations, per draw, as frmtmb's chart
# (lncor_raw, the row-normalized Cholesky chart of its correlation
# matrix). brms reads prep$dpars$lncor, a draws x D(D-1)/2 matrix filled
# as get_cov_matrix() fills it (for i in 2..D, j in 1..i-1), and none
# means uncorrelated. us_theta_cor() is frmtmb's own inverse of the
# chart its density reads, so this moves numbers into frmtmb's
# coordinates and nothing else.
brms_adapt_cat_lncor <- function(fam, prep, n) {
  D <- length(fam[["simplex"]][["pred"]])
  cors <- prep[["dpars"]][["lncor"]]
  chart <- function(C) frmtmb:::us_theta_cor(C)
  if (D < 2L) return(NULL)
  if (is.null(cors)) return(list(chart(diag(D))))
  cors <- matrix(cors, nrow = n)
  lapply(seq_len(n), function(s) {
    C <- diag(D)
    k <- 0L
    for (a in 2:D) for (b in seq_len(a - 1L)) {
      k <- k + 1L
      C[a, b] <- C[b, a] <- cors[s, k]
    }
    chart(C)
  })
}

# Run a categorical-like family's row function over the draws: once for
# all of them, or once per draw where the logistic-normal correlation
# differs per draw, with that draw's dpars and chart
brms_adapt_cat_run <- function(fam, prep, dp, f) {
  th <- if (identical(fam[["family"]], "logistic_normal")) {
    brms_adapt_cat_lncor(fam, prep, dp$n)
  }
  if (length(th) <= 1L) {
    return(f(dp$dpars, seq_len(dp$n), list(lncor_raw = th[[1L]])))
  }
  out <- lapply(seq_len(dp$n), function(s) {
    f(lapply(dp$dpars, `[`, s), s, list(lncor_raw = th[[s]]))
  })
  if (is.matrix(out[[1L]])) do.call(rbind, out) else unlist(out)
}

brms_adapt_cat_log_lik <- function(fun, i, prep) {
  fam <- brms_adapt_cat_family(fun, prep)
  dp <- brms_adapt_cat_dpars(fam, i, prep)
  Y <- prep[["data"]][["Y"]]
  av <- brms_adapt_aterms(fam, i, prep, dp$n)
  brms_adapt_cat_run(fam, prep, dp, function(dps, rows, extra) {
    y <- if (is.matrix(Y)) {
      matrix(Y[i, ], length(rows), ncol(Y), byrow = TRUE)
    } else {
      rep_len(Y[i], length(rows))
    }
    avs <- lapply(av, `[`, rows)
    as.numeric(frmtmb::row_lpdf(fam, y, y, dps, avs,
                                if (length(extra[[1L]])) extra,
                                exact = TRUE))
  })
}

brms_adapt_cat_posterior_predict <- function(fun, i, prep) {
  fam <- brms_adapt_cat_family(fun, prep)
  dp <- brms_adapt_cat_dpars(fam, i, prep)
  av <- brms_adapt_aterms(fam, i, prep, dp$n)
  out <- brms_adapt_cat_run(fam, prep, dp, function(dps, rows, extra) {
    frmtmb::sim_draw(list(family = fam, dpars = dps,
                          aterms = lapply(av, `[`, rows), n = length(rows),
                          autocor = NULL,
                          extra = if (length(extra[[1L]])) extra,
                          max_iter = NULL))
  })
  # brms's draws carry no category names
  if (is.matrix(out)) unname(out) else as.vector(out)
}

# One log-likelihood value per draw at observation i, weighted as brms's
# log_lik_weight() weights it (and as frmtmb's log_lik() does, outside
# the row density)
brms_adapt_log_lik <- function(fun, i, prep) {
  if (fun %in% brms_adapt_ac_funs) return(brms_adapt_ac_log_lik(fun, i, prep))
  if (fun %in% brms_adapt_mv_funs) return(brms_adapt_mv_log_lik(fun, i, prep))
  brms_adapt_check_prep(prep, fun)
  if (fun %in% brms_adapt_catlike) {
    ll <- brms_adapt_cat_log_lik(fun, i, prep)
    w <- prep[["data"]][["weights"]]
    if (!is.null(w)) ll <- ll * w[i]
    return(ll)
  }
  fam <- brms_adapt_family(fun, prep)
  dp <- brms_adapt_dpars(fam, i, prep)
  y <- rep_len(prep[["data"]][["Y"]][i], dp$n)
  if (fun %in% brms_adapt_ordinal) {
    ll <- brms_adapt_ordinal_draws(dp, prep, fam[["ord_lpdf_make"]],
                                   function(lp, s, dps, th) {
      lp(y[s], dps, list(), list(tau_raw = th))
    })
  } else {
    av <- brms_adapt_aterms(fam, i, prep, dp$n)
    ll <- frmtmb::row_lpdf(fam, y, y, dp$dpars, av, NULL, exact = TRUE)
  }
  w <- prep[["data"]][["weights"]]
  if (!is.null(w)) ll <- ll * w[i]
  as.numeric(ll)
}

# One predictive draw per posterior draw at observation i. brms ignores
# weights here, and so does frmtmb's simulator.
#
# brms 2.24.0's helpers take output = "probability", "pit", "density" or
# "quantile" too, with q, p, lower.tail, log.p and log; any of those
# goes to brms_adapt_pp_output(), frmtmb's own predictive outputs.
# ntrys is brms's spelling of the simulator's max_iter, as predict()
# reads it.
#
# p is a formal of its own: passed through the dots as `p = NULL`, as
# brms's posterior_predict.brmsprep() passes it, it partially matched
# `prep` and the prep became NULL (brms's own regression rows,
# posterior_predict:487 and :495, are about exactly this).
brms_adapt_posterior_predict <- function(fun, i, prep, output = "random",
                                         ntrys = NULL, p = NULL, ...) {
  if (fun %in% brms_adapt_ac_funs) {
    brms_adapt_random_only(output, p = p, ...)
    return(brms_adapt_ac_posterior_predict(fun, i, prep))
  }
  if (fun %in% brms_adapt_mv_funs) {
    brms_adapt_random_only(output, p = p, ...)
    return(brms_adapt_mv_posterior_predict(fun, i, prep))
  }
  fun <- brms_adapt_fun_name(fun, prep)
  brms_adapt_check_prep(prep, fun)
  if (!identical(output, "random")) {
    return(brms_adapt_pp_output(fun, i, prep, output, p = p, ...))
  }
  brms_adapt_random_only(output, p = p, ...)
  if (fun %in% brms_adapt_catlike) {
    return(brms_adapt_cat_posterior_predict(fun, i, prep))
  }
  fam <- brms_adapt_family(fun, prep)
  dp <- brms_adapt_dpars(fam, i, prep)
  if (fun %in% brms_adapt_ordinal) {
    return(brms_adapt_ordinal_draws(dp, prep, fam[["ord_sim_make"]],
                                    function(sm, s, dps, th) {
      sm(dps, list(), 1L, list(tau_raw = th))
    }))
  }
  ctx <- list(family = fam, dpars = dp$dpars,
              aterms = brms_adapt_aterms(fam, i, prep, dp$n), n = dp$n,
              autocor = NULL, extra = NULL, max_iter = ntrys)
  out <- as.vector(frmtmb::sim_draw(ctx))
  # the adapter answers brms's helper, and of brms's helpers
  # posterior_predict_wiener() alone returns its draws as an ndraws x 1
  # matrix (rcontinuous(types = "q")); the values are frmtmb.eam's
  if (identical(fun, "wiener")) out <- matrix(out, ncol = 1L)
  out
}

# ---------------------------------------------------------------------
# brms 2.24.0's posterior_predict(output = ) (brms#1857) at the family
# helpers' level: the predictive CDF ("probability"), a PIT value, the
# density and the quantile at observation i, one per draw. frmtmb
# computes them in pp_output_draw(), which predict() of a fit and
# posterior_predict() and predict() of draws all run, after the refusal
# pp_output_support() makes for a family that cannot give the output.
# The adapter calls the two with brms's prep moved into frmtmb's
# arguments, as it calls sim_draw() for output = "random"; both are
# internal, read as frmtmb:::, like us_theta_cor() above.
#
# What brms's helpers read and the adapter keeps: q defaults to the
# observed response prep$data$Y[i] (predict_continuous_helper() and
# predict_discrete_helper()), and a discrete PIT draws ONE uniform per
# call, runif(length(q)) with a scalar q in brms's pp_cdf(), shared by
# every draw of the row; frmtmb's posterior_predict() of draws draws one
# per row too, so the adapter recycles one uniform over the draws.
# ---------------------------------------------------------------------

# brms refuses arguments it does not read only by ignoring them; the
# adapter refuses any it does not map, so a row cannot hold on an
# argument dropped on the way
brms_adapt_random_only <- function(output, ...) {
  dots <- Filter(Negate(is.null), list(...))
  if (!identical(output, "random") || length(dots)) {
    stop("brms_adapt: output = \"", output, "\" with ",
         paste(names(dots), collapse = ", "),
         " is not mapped for this helper", call. = FALSE)
  }
  invisible(NULL)
}

# The family the outputs read. An ordinal family's row density takes
# brms's thresholds as they are through ord_lpdf_make(identity), the
# hook the ordinal log_lik path above uses, so a copy of the family
# carries it as its lpdf; the thresholds go in as the family's extra
# parameter tau_raw.
brms_adapt_pp_family <- function(fun, prep) {
  if (fun %in% brms_adapt_catlike) return(brms_adapt_cat_family(fun, prep))
  fam <- brms_adapt_family(fun, prep)
  if (fun %in% brms_adapt_ordinal) {
    stopifnot(!is.null(fam[["extra_pars"]]))
    fam[["lpdf"]] <- fam[["ord_lpdf_make"]](identity)
  }
  fam
}

brms_adapt_pp_output <- function(fun, i, prep, output, q = NULL, p = NULL,
                                 lower.tail = TRUE, log.p = FALSE,
                                 log = FALSE) {
  what <- "posterior_predict()"
  if (output %in% c("probability", "pit", "density") && is.null(q)) {
    q <- prep[["data"]][["Y"]][i]
  }
  spec <- frmtmb:::pp_output_spec(output, q, p, lower.tail, log.p, log,
                                  what)
  fam <- brms_adapt_pp_family(fun, prep)
  frmtmb:::pp_output_support(NULL, list(family = fam, resp_name = "y"),
                             spec$output, what)
  dp <- if (fun %in% brms_adapt_catlike) {
    brms_adapt_cat_dpars(fam, i, prep)
  } else {
    brms_adapt_dpars(fam, i, prep)
  }
  n <- dp$n
  av <- brms_adapt_aterms(fam, i, prep, n)
  qn <- if (!is.null(q)) rep_len(as.numeric(q), n)
  pn <- if (!is.null(p)) rep_len(as.numeric(p), n)
  fin <- frmtmb:::pp_finite_support(fam)
  v <- if (identical(spec$output, "pit") &&
             (fin || identical(fam[["type"]], "discrete"))) {
    rep(stats::runif(1L), n)
  }
  if (fin) {
    th <- prep[["thres"]][["thres"]]
    K <- if (fun %in% brms_adapt_ordinal) {
      NCOL(th) + 2L - frmtmb:::ord_code0(fam)
    } else {
      prep[["data"]][["ncat"]]
    }
    pprep <- list(codes = frmtmb:::ord_code0(fam) + seq_len(K) - 1L,
                  q = qn)
  } else {
    fit <- list(frame = list(y = list(y = prep[["data"]][["Y"]])))
    pprep <- frmtmb:::pp_output_prep(fit, list(family = fam,
                                                resp_name = "y"),
                                     av, qn, n)
  }
  run <- function(rows, extra) {
    sub <- function(x) if (is.null(x)) NULL else x[rows]
    pp <- pprep
    for (nm in c("q", "valid", "unbounded")) pp[[nm]] <- sub(pp[[nm]])
    ctx <- list(family = fam, dpars = lapply(dp$dpars, `[`, rows),
                aterms = lapply(av, `[`, rows), n = length(rows),
                autocor = NULL, extra = extra, max_iter = NULL)
    frmtmb:::pp_output_draw(ctx, spec, sub(qn), sub(pn), sub(v), pp)
  }
  if (!fun %in% brms_adapt_ordinal) return(run(seq_len(n), NULL))
  # the thresholds differ per draw, so each draw is its own call
  th <- matrix(th, nrow = n)
  vapply(seq_len(n), function(s) {
    as.numeric(run(s, list(tau_raw = th[s, ])))
  }, numeric(1))
}

# brms's posterior_predict.brmsprep(prep, output = ): the helper of
# prep$family$fun at every observation, one column each, after brms's
# own support check, which the adapter's output path makes per call
brms_adapt_pp_prep <- function(object, output = "random", p = NULL, ...) {
  fun <- object[["family"]][["fun"]]
  if (!is.character(fun) || length(fun) != 1L) {
    stop("brms_adapt: the prep names no family$fun", call. = FALSE)
  }
  N <- object[["nobs"]]
  out <- lapply(seq_len(N), function(i) {
    brms_adapt_posterior_predict(fun, i, object, output = output, p = p,
                                 ...)
  })
  out <- do.call(cbind, out)
  colnames(out) <- rownames(out) <- NULL
  out
}

# brms's validate_pp_output_support(family_fun, output): frmtmb's refusal
# of an output a family cannot give, for the family of that name
brms_adapt_validate_pp_output_support <- function(family_fun, output) {
  fam <- brms_adapt_family(family_fun)
  frmtmb:::pp_output_support(NULL, list(family = fam, resp_name = "y"),
                             output, "posterior_predict()")
}

# brms's pp_cdf(), pp_density() and pp_quantile(): the outputs of a
# distribution named as R names it, at one row, with optional
# truncation bounds. The rows of brms's suite name three: "pois", "binom"
# and "norm", which are frmtmb's poisson(), binomial() and gaussian()
# with brms's arguments mapped onto their dpars and trials; any other
# name is refused. The values are pp_output_draw()'s, as above.
#
# int_response is brms's switch between an exclusive lower bound (its
# default, FALSE) and an inclusive one on a count. frmtmb has one
# convention, the family's: a count's lower bound is inclusive, as brms's
# own posterior_predict(), log_lik() and Stan code read it (brms#1923;
# predict_discrete_helper() always passes TRUE). The shim does not read
# int_response, so a row that calls brms's helper with a count and its
# FALSE default meets frmtmb's inclusive bound, and records it.
brms_pp_dist <- function(distribution, args) {
  map <- switch(distribution,
    pois = list(fam = "poisson", dp = c(mu = "lambda")),
    binom = list(fam = "binomial", dp = c(mu = "prob"),
                 at = c(trials = "size")),
    norm = list(fam = "gaussian", dp = c(mu = "mean", sigma = "sd")),
    stop("brms_pp: the shim maps pois, binom and norm, not '",
         distribution, "'", call. = FALSE))
  extra <- setdiff(names(args), c(map$dp, map$at, "int_response"))
  if (length(extra)) {
    stop("brms_pp: ", distribution, " does not map ",
         paste(extra, collapse = ", "), call. = FALSE)
  }
  fam <- frmtmb::brmsfamily(map$fam)
  dp <- lapply(map$dp, function(a) as.numeric(args[[a]]))
  av <- lapply(map$at, function(a) as.numeric(args[[a]]))
  list(fam = fam, dp = dp, av = av)
}

brms_pp_run <- function(output, x, distribution, lb, ub, args, spec_args,
                        randomized = FALSE) {
  d <- brms_pp_dist(distribution, args)
  n <- max(lengths(c(list(x), d$dp, d$av, list(lb), list(ub))))
  dp <- lapply(d$dp, rep_len, length.out = n)
  av <- lapply(d$av, rep_len, length.out = n)
  if (!is.null(lb)) av$trunc_lb <- rep_len(as.numeric(lb), n)
  if (!is.null(ub)) av$trunc_ub <- rep_len(as.numeric(ub), n)
  x <- rep_len(as.numeric(x), n)
  spec <- do.call(frmtmb:::pp_output_spec, c(list(
    output, q = if (output != "quantile") x, p = if (output == "quantile") x),
    spec_args, list(what = "pp_cdf()")))
  v <- if (randomized && identical(d$fam[["type"]], "discrete")) {
    # brms's runif(length(q))
    stats::runif(n)
  }
  fit <- list(frame = list(y = list(y = x)))
  pprep <- frmtmb:::pp_output_prep(fit, list(family = d$fam,
                                              resp_name = "y"),
                                   av, if (output != "quantile") x, n)
  ctx <- list(family = d$fam, dpars = dp, aterms = av, n = n,
              autocor = NULL, extra = NULL, max_iter = NULL)
  as.numeric(frmtmb:::pp_output_draw(
    ctx, spec, if (output != "quantile") x, if (output == "quantile") x, v,
    pprep))
}

brms_pp_cdf <- function(q, distribution, lb, ub, randomized,
                        lower.tail = TRUE, log.p = FALSE,
                        int_response = FALSE, ...) {
  brms_pp_run(if (isTRUE(randomized)) "pit" else "probability", q,
              distribution, lb, ub, list(...),
              list(lower.tail = lower.tail, log.p = log.p),
              randomized = isTRUE(randomized))
}

brms_pp_density <- function(q, distribution, lb, ub, log = FALSE,
                            int_response = FALSE, ...) {
  brms_pp_run("density", q, distribution, lb, ub, list(...),
              list(log = log))
}

brms_pp_quantile <- function(p, distribution, lb, ub, lower.tail = TRUE,
                             log.p = FALSE, int_response = FALSE, ...) {
  brms_pp_run("quantile", p, distribution, lb, ub, list(...),
              list(lower.tail = lower.tail, log.p = log.p))
}

# brms's warn_infinite_log_lik(x), the check log_lik.brmsfit() runs on
# its matrix: frmtmb.sample's draws_warn_infinite(), which log_lik() of
# draws runs on its matrices, with brms's message (#1899)
brms_adapt_warn_infinite_log_lik <- function(x) {
  frmtmb.sample:::draws_warn_infinite(list(x))
}

# brms's helper-distributions.R and helper-posterior-predict.R (its
# family registry and the expect_pp_*() contract checks), read from the
# brms release the port names and evaluated as brms's own tests
# evaluate them, in an environment whose parent is brms's namespace, so
# their references (brms's d, p and q functions, brms:::pp_cdf()) are
# brms's. One thing is replaced: each entry's pp_fun, brms's
# posterior_predict_<family>() helper, which is the row's subject,
# becomes the adapter for that family. The names the rows call are
# bound into `env`.
brms_adapt_pp_fun <- function(fun) {
  force(fun)
  function(i, prep, p = NULL, ...) {
    brms_adapt_posterior_predict(fun, i, prep, p = p, ...)
  }
}

brms_adapt_pp_helpers <- function(env) {
  ref <- new.env(parent = asNamespace("brms"))
  ref$brms_adapt_pp_fun <- brms_adapt_pp_fun
  for (f in c("helper-distributions.R", "helper-posterior-predict.R")) {
    txt <- readLines(file.path(brms_adapt_suite_dir, f), warn = FALSE)
    rx <- "brms:::posterior_predict_([A-Za-z0-9_.]+)"
    hit <- grepl(rx, txt)
    txt[hit] <- gsub(rx, "brms_adapt_pp_fun(\"\\1\")", txt[hit])
    eval(parse(text = txt, keep.source = FALSE), ref)
  }
  for (nm in c("pp_test_entries", "dist_registry_get",
               "expect_pp_output_matches_dist", "expect_pp_pit_contract",
               "expect_pp_truncation", "expect_pp_log_tail_flags")) {
    assign(nm, get(nm, envir = ref, inherits = FALSE), envir = env)
  }
  invisible(env)
}

# brms's d<ordinal>(x, eta, thres, link): the probability of each
# category in x, one row per draw. eta is a vector (one linear predictor
# per draw) or a draws x thresholds matrix (category-specific effects).
# These four families read eta only through thres - eta per threshold,
# so a matrix eta is passed as mu = 0 with the thresholds thres - eta:
# the same numbers in frmtmb's arguments, not a different model.
brms_adapt_dord <- function(fun, x, eta, thres, link = "logit") {
  fam <- frmtmb::brmsfamily(fun, link = link)
  lp <- fam[["ord_lpdf_make"]](identity)
  thres <- as.matrix(thres)
  out <- matrix(NA_real_, nrow(thres), length(x))
  for (s in seq_len(nrow(thres))) {
    if (is.matrix(eta)) {
      mu <- 0
      th <- thres[s, ] - eta[s, ]
    } else {
      mu <- eta[s]
      th <- thres[s, ]
    }
    for (k in seq_along(x)) {
      out[s, k] <- exp(as.numeric(lp(x[k], list(mu = mu, disc = 1),
                                     list(), list(tau_raw = th))))
    }
  }
  out
}

# brms's tests source reference helpers from tests/testthat/helpers of
# the brms release dev/brmsport-suite.R names, read from that file so
# the adapters and the generator cannot read two releases. Without
# FRMTMB_PORT_ROOT the tree is the nearest directory above the run's
# that holds dev/brmsport-suite.R: a fixed "../../" held only for a
# stage two levels under dev/, and a stage at another depth failed four
# rows with "object 'ndraws_vec' not found" instead of saying where the
# suite was. With neither, the path names the variable, so the source()
# that reads it fails with the cure.
brms_adapt_suite_dir <- local({
  key <- "dev/brmsport-suite.R"
  root <- Sys.getenv("FRMTMB_PORT_ROOT", unset = "")
  if (!nzchar(root)) {
    d <- normalizePath(getwd(), winslash = "/")
    repeat {
      if (file.exists(file.path(d, key))) {
        root <- d
        break
      }
      up <- dirname(d)
      if (identical(up, d)) break
      d <- up
    }
  }
  if (!nzchar(root)) {
    return(paste0("<no ", key, " above ", getwd(),
                  ": set FRMTMB_PORT_ROOT>"))
  }
  e <- new.env()
  sys.source(file.path(root, key), envir = e)
  tt <- e$brms_suite_tests
  if (grepl("^([A-Za-z]:)?[/\\\\]", tt)) tt else file.path(root, tt)
})

# Stands in for brms's skip_if_not_installed() on a package that only
# brms's own implementation of the family needs (extraDistr behind
# brms's beta-binomial density, betareg behind its xbeta). frmtmb's
# families need neither, so the port runs; a REFERENCE density that
# needs the package still fails on its own line, and that row records
# the failure.
brms_adapt_brms_needs <- function(pkg) invisible(pkg)

# brms 2.23.0 skips its wiener posterior_predict block outright ('skip
# as long as RWiener fails on R-devel for 3.6.0'): a fault of brms's
# RWiener backend, which frmtmb.eam's simulator does not use, so the
# port runs the block and the row records frmtmb.eam's answer
brms_adapt_brms_skip <- function(why) invisible(why)

# G1, fix round 2: brms's exported d and r functions of the families
# frmtmb has, answered by the same thin read as the ordinal densities.
# Each shim keeps brms's signature, maps its arguments onto the frmtmb
# family's dpars (and trials), and calls row_lpdf() or sim_draw(); the
# density and the draw are frmtmb's. A p shim reads the family's CDF as
# row_lpdf() of a left-censored row (log F) or a right-censored one
# (log S): pinv_gaussian() here, and since lane cdfs the p functions of
# brms_cdfs_shims below. Every q function is left unbound, so its row
# records "could not find function" and takes its verdict from
# dev/brmsport-bin2-verdicts-2p.R.
brms_g1_d <- function(fun, x, dp, av = list(), log = FALSE, cens = NULL) {
  fam <- frmtmb::brmsfamily(fun)
  n <- max(lengths(c(list(x), dp, av)))
  x <- rep_len(x, n)
  dp <- lapply(dp, rep_len, length.out = n)
  av <- lapply(av, rep_len, length.out = n)
  if (!is.null(cens)) av$cens <- rep_len(cens, n)
  ll <- as.numeric(frmtmb::row_lpdf(fam, x, x, dp, av, NULL, exact = TRUE))
  if (log) ll else exp(ll)
}
brms_g1_r <- function(fun, n, dp, av = list()) {
  fam <- frmtmb::brmsfamily(fun)
  dp <- lapply(dp, rep_len, length.out = n)
  av <- lapply(av, rep_len, length.out = n)
  as.vector(frmtmb::sim_draw(list(family = fam, dpars = dp, aterms = av,
                                  n = n, autocor = NULL, extra = NULL,
                                  max_iter = NULL)))
}
brms_g1_shims <- list(
  dstudent_t = function(x, df, mu = 0, sigma = 1, log = FALSE) {
    brms_g1_d("student", x, list(mu = mu, sigma = sigma, nu = df),
              log = log)
  },
  rstudent_t = function(n, df, mu = 0, sigma = 1) {
    brms_g1_r("student", n, list(mu = mu, sigma = sigma, nu = df))
  },
  dvon_mises = function(x, mu, kappa, log = FALSE) {
    brms_g1_d("von_mises", x, list(mu = mu, kappa = kappa), log = log)
  },
  rvon_mises = function(n, mu, kappa) {
    brms_g1_r("von_mises", n, list(mu = mu, kappa = kappa))
  },
  dskew_normal = function(x, mu = 0, sigma = 1, alpha = 0, log = FALSE) {
    brms_g1_d("skew_normal", x, list(mu = mu, sigma = sigma, alpha = alpha),
              log = log)
  },
  rskew_normal = function(n, mu = 0, sigma = 1, alpha = 0) {
    brms_g1_r("skew_normal", n, list(mu = mu, sigma = sigma, alpha = alpha))
  },
  dexgaussian = function(x, mu, sigma, beta, log = FALSE) {
    brms_g1_d("exgaussian", x, list(mu = mu, sigma = sigma, beta = beta),
              log = log)
  },
  rexgaussian = function(n, mu, sigma, beta) {
    brms_g1_r("exgaussian", n, list(mu = mu, sigma = sigma, beta = beta))
  },
  dinv_gaussian = function(x, mu = 1, shape = 1, log = FALSE) {
    brms_g1_d("inverse.gaussian", x, list(mu = mu, shape = shape),
              log = log)
  },
  pinv_gaussian = function(q, mu = 1, shape = 1, lower.tail = TRUE,
                           log.p = FALSE) {
    lp <- brms_g1_d("inverse.gaussian", q, list(mu = mu, shape = shape),
                    log = TRUE, cens = if (lower.tail) -1 else 1)
    if (log.p) lp else exp(lp)
  },
  rinv_gaussian = function(n, mu = 1, shape = 1) {
    brms_g1_r("inverse.gaussian", n, list(mu = mu, shape = shape))
  },
  dbeta_binomial = function(x, size, mu, phi, log = FALSE) {
    brms_g1_d("beta_binomial", x, list(mu = mu, phi = phi),
              list(trials = size), log = log)
  },
  rbeta_binomial = function(n, size, mu, phi) {
    brms_g1_r("beta_binomial", n, list(mu = mu, phi = phi),
              list(trials = size))
  },
  dasym_laplace = function(x, mu = 0, sigma = 1, quantile = 0.5,
                           log = FALSE) {
    brms_g1_d("asym_laplace", x, list(mu = mu, sigma = sigma,
                                      quantile = quantile), log = log)
  },
  rasym_laplace = function(n, mu = 0, sigma = 1, quantile = 0.5) {
    brms_g1_r("asym_laplace", n, list(mu = mu, sigma = sigma,
                                      quantile = quantile))
  },
  dzero_inflated_poisson = function(x, lambda, zi, log = FALSE) {
    brms_g1_d("zero_inflated_poisson", x, list(mu = lambda, zi = zi),
              log = log)
  },
  dzero_inflated_negbinomial = function(x, mu, shape, zi, log = FALSE) {
    brms_g1_d("zero_inflated_negbinomial", x,
              list(mu = mu, shape = shape, zi = zi), log = log)
  },
  dzero_inflated_binomial = function(x, size, prob, zi, log = FALSE) {
    brms_g1_d("zero_inflated_binomial", x, list(mu = prob, zi = zi),
              list(trials = size), log = log)
  },
  dzero_inflated_beta_binomial = function(x, size, mu, phi, zi,
                                          log = FALSE) {
    brms_g1_d("zero_inflated_beta_binomial", x,
              list(mu = mu, phi = phi, zi = zi), list(trials = size),
              log = log)
  },
  # brms's (shape1, shape2) is frmtmb's mean-precision (mu, phi)
  dzero_inflated_beta = function(x, shape1, shape2, zi, log = FALSE) {
    brms_g1_d("zero_inflated_beta", x,
              list(mu = shape1 / (shape1 + shape2), phi = shape1 + shape2,
                   zi = zi), log = log)
  },
  dhurdle_poisson = function(x, lambda, hu, log = FALSE) {
    brms_g1_d("hurdle_poisson", x, list(mu = lambda, hu = hu), log = log)
  },
  dhurdle_negbinomial = function(x, mu, shape, hu, log = FALSE) {
    brms_g1_d("hurdle_negbinomial", x, list(mu = mu, shape = shape,
                                            hu = hu), log = log)
  },
  # brms's (shape, scale) is frmtmb's mean-shape (mu = shape * scale)
  dhurdle_gamma = function(x, shape, scale, hu, log = FALSE) {
    brms_g1_d("hurdle_gamma", x, list(mu = shape * scale, shape = shape,
                                      hu = hu), log = log)
  },
  dhurdle_lognormal = function(x, mu, sigma, hu, log = FALSE) {
    brms_g1_d("hurdle_lognormal", x, list(mu = mu, sigma = sigma,
                                          hu = hu), log = log)
  },
  # bin2port: brms's frechet functions take (loc, scale, shape); frmtmb's
  # frechet(), like brms's frechet family, takes the mean mu and the
  # shape nu (brms_g1_frechet_dp())
  dfrechet = function(x, loc = 0, scale = 1, shape = 1, log = FALSE) {
    brms_g1_d("frechet", x - loc, brms_g1_frechet_dp(scale, shape),
              log = log)
  },
  pfrechet = function(q, loc = 0, scale = 1, shape = 1, lower.tail = TRUE,
                      log.p = FALSE) {
    brms_g1_p("frechet", q - loc, brms_g1_frechet_dp(scale, shape),
              lower.tail, log.p)
  },
  rfrechet = function(n, loc = 0, scale = 1, shape = 1) {
    loc + brms_g1_r("frechet", n, brms_g1_frechet_dp(scale, shape))
  },
  dgen_extreme_value = function(x, mu = 0, sigma = 1, xi = 0, log = FALSE) {
    brms_g1_d("gen_extreme_value", x, list(mu = mu, sigma = sigma, xi = xi),
              log = log)
  },
  pgen_extreme_value = function(q, mu = 0, sigma = 1, xi = 0,
                                lower.tail = TRUE, log.p = FALSE) {
    brms_g1_p("gen_extreme_value", q, list(mu = mu, sigma = sigma, xi = xi),
              lower.tail, log.p)
  },
  rgen_extreme_value = function(n, mu = 0, sigma = 1, xi = 0) {
    brms_g1_r("gen_extreme_value", n, list(mu = mu, sigma = sigma, xi = xi))
  })

# A p function through the family's CDF, as pinv_gaussian() reads it: a
# left-censored row is log F, a right-censored one log S
brms_g1_p <- function(fun, q, dp, lower.tail, log.p, av = list()) {
  lp <- brms_g1_d(fun, q, dp, av, log = TRUE,
                  cens = if (lower.tail) -1 else 1)
  if (log.p) lp else exp(lp)
}

# The same for a count, which frmtmb censors as brms does: the upper
# tail P(Y > q) is the row right-censored at q and the lower tail
# P(Y <= q) the row left-censored at q. brms's p functions floor q.
brms_g1_pd <- function(fun, q, dp, lower.tail, log.p, av = list()) {
  q <- floor(q)
  lp <- brms_g1_d(fun, q, dp, av, log = TRUE,
                  cens = if (lower.tail) -1 else 1)
  if (log.p) lp else exp(lp)
}

# lane cdfs: brms's p functions of the families that gained a CDF, each
# through that family's own cdf and lccdf
brms_cdfs_shims <- list(
  pstudent_t = function(q, df, mu = 0, sigma = 1, lower.tail = TRUE,
                        log.p = FALSE) {
    brms_g1_p("student", q, list(mu = mu, sigma = sigma, nu = df),
              lower.tail, log.p)
  },
  pvon_mises = function(q, mu, kappa, lower.tail = TRUE, log.p = FALSE,
                        acc = 1e-20) {
    brms_g1_p("von_mises", q, list(mu = mu, kappa = kappa), lower.tail,
              log.p)
  },
  pskew_normal = function(q, mu = 0, sigma = 1, alpha = 0, xi = NULL,
                          omega = NULL, lower.tail = TRUE, log.p = FALSE) {
    if (!is.null(xi) || !is.null(omega)) {
      stop("brms_cdfs: the shim takes brms's (mu, sigma, alpha) only",
           call. = FALSE)
    }
    brms_g1_p("skew_normal", q, list(mu = mu, sigma = sigma, alpha = alpha),
              lower.tail, log.p)
  },
  pexgaussian = function(q, mu, sigma, beta, lower.tail = TRUE,
                         log.p = FALSE) {
    brms_g1_p("exgaussian", q, list(mu = mu, sigma = sigma, beta = beta),
              lower.tail, log.p)
  },
  pbeta_binomial = function(q, size, mu, phi, lower.tail = TRUE,
                            log.p = FALSE) {
    brms_g1_pd("beta_binomial", q, list(mu = mu, phi = phi), lower.tail,
               log.p, list(trials = size))
  },
  pasym_laplace = function(q, mu = 0, sigma = 1, quantile = 0.5,
                           lower.tail = TRUE, log.p = FALSE) {
    brms_g1_p("asym_laplace", q, list(mu = mu, sigma = sigma,
                                      quantile = quantile), lower.tail, log.p)
  },
  pzero_inflated_poisson = function(q, lambda, zi, lower.tail = TRUE,
                                    log.p = FALSE) {
    brms_g1_pd("zero_inflated_poisson", q, list(mu = lambda, zi = zi),
               lower.tail, log.p)
  },
  pzero_inflated_negbinomial = function(q, mu, shape, zi, lower.tail = TRUE,
                                        log.p = FALSE) {
    brms_g1_pd("zero_inflated_negbinomial", q,
               list(mu = mu, shape = shape, zi = zi), lower.tail, log.p)
  },
  pzero_inflated_binomial = function(q, size, prob, zi, lower.tail = TRUE,
                                     log.p = FALSE) {
    brms_g1_pd("zero_inflated_binomial", q, list(mu = prob, zi = zi),
               lower.tail, log.p, list(trials = size))
  },
  pzero_inflated_beta_binomial = function(q, size, mu, phi, zi,
                                          lower.tail = TRUE, log.p = FALSE) {
    brms_g1_pd("zero_inflated_beta_binomial", q,
               list(mu = mu, phi = phi, zi = zi), lower.tail, log.p,
               list(trials = size))
  },
  pzero_inflated_beta = function(q, shape1, shape2, zi, lower.tail = TRUE,
                                 log.p = FALSE) {
    brms_g1_p("zero_inflated_beta", q,
              list(mu = shape1 / (shape1 + shape2), phi = shape1 + shape2,
                   zi = zi), lower.tail, log.p)
  },
  phurdle_poisson = function(q, lambda, hu, lower.tail = TRUE,
                             log.p = FALSE) {
    brms_g1_pd("hurdle_poisson", q, list(mu = lambda, hu = hu), lower.tail,
               log.p)
  },
  phurdle_negbinomial = function(q, mu, shape, hu, lower.tail = TRUE,
                                 log.p = FALSE) {
    brms_g1_pd("hurdle_negbinomial", q, list(mu = mu, shape = shape,
                                             hu = hu), lower.tail, log.p)
  },
  phurdle_gamma = function(q, shape, scale, hu, lower.tail = TRUE,
                           log.p = FALSE) {
    brms_g1_p("hurdle_gamma", q, list(mu = shape * scale, shape = shape,
                                      hu = hu), lower.tail, log.p)
  },
  phurdle_lognormal = function(q, mu, sigma, hu, lower.tail = TRUE,
                               log.p = FALSE) {
    brms_g1_p("hurdle_lognormal", q, list(mu = mu, sigma = sigma, hu = hu),
              lower.tail, log.p)
  })
brms_g1_shims <- c(brms_g1_shims, brms_cdfs_shims)

# frmtmb's frechet() is parameterized by its mean, mu = scale *
# gamma(1 - 1 / nu), which is finite only for shape > 1. A shape at or
# below 1 has no mean, so there is no frmtmb parameter to hand the
# density: it is refused here rather than passed on as mu = Inf, where
# a length-only assertion would hold on NaN values.
brms_g1_frechet_dp <- function(scale, shape) {
  if (any(shape <= 1)) {
    stop("brms_g1: frmtmb's frechet() takes the mean mu = scale * ",
         "gamma(1 - 1 / nu), which is infinite at shape <= 1 (here ",
         "shape = ", paste(utils::head(shape[shape <= 1], 3), collapse = ", "),
         "); brms's d/p/r functions take the scale and answer there",
         call. = FALSE)
  }
  list(mu = scale * gamma(1 - 1 / shape), nu = shape)
}

# bin2port: brms's dcategorical(x, eta) and inv_link_categorical(x,
# refcat = 1), the category probabilities of each draw (and observation),
# answered by frmtmb's categorical family of K categories. frmtmb's
# reference category is the first, with its predictor at 0; the softmax
# is unchanged by a common shift, so brms's full eta (dcategorical() is
# called with refcat = NULL, every column given) becomes the predictors
# eta_k - eta_1. The family's row density at y = k is log P(Y = k).
brms_g2_cat_probs <- function(eta) {
  K <- ncol(eta)
  fam <- frmtmb::categorical(K = K)
  dp <- stats::setNames(lapply(seq_len(K)[-1L], function(k) {
    eta[, k] - eta[, 1L]
  }), fam[["dpars"]])
  n <- nrow(eta)
  vapply(seq_len(K), function(k) {
    y <- rep(k, n)
    exp(as.numeric(frmtmb::row_lpdf(fam, y, y, dp, list(), NULL)))
  }, numeric(n))
}
brms_g2_cat_shims <- list(
  dcategorical = function(x, eta, log = FALSE) {
    if (is.null(dim(eta))) eta <- matrix(eta, nrow = 1)
    p <- matrix(brms_g2_cat_probs(eta), nrow = nrow(eta))[, x, drop = FALSE]
    if (log) log(p) else p
  },
  # an array of draws x observations x (K - 1), category 1 the reference,
  # which is brms's default refcat = 1
  inv_link_categorical = function(x, log = FALSE, refcat = 1) {
    if (!identical(refcat, 1)) {
      stop("brms_g2: the shim takes brms's default refcat = 1 only",
           call. = FALSE)
    }
    d <- dim(x)
    out <- array(NA_real_, c(d[1], d[2], d[3] + 1L))
    for (j in seq_len(d[2])) {
      eta <- cbind(0, matrix(x[, j, ], nrow = d[1]))
      out[, j, ] <- brms_g2_cat_probs(eta)
    }
    if (log) log(out) else out
  })

# G2, fix 2b: brms's inv_link_<ordinal>(x, link) on a draws x
# observations x thresholds array, the category probabilities of each
# draw and observation. brms's x is thres - eta for cumulative and
# sratio and eta - thres for cratio and acat (as its own d<ordinal>()
# calls them), so each slice goes through brms_adapt_dord() with mu = 0
# and the thresholds x, or -x. The same ordinal family objects answer.
brms_adapt_ilord <- function(fun, x, link) {
  d <- dim(x)
  ncat <- d[3] + 1L
  sgn <- if (fun %in% c("cratio", "acat")) -1 else 1
  out <- array(NA_real_, c(d[1], d[2], ncat))
  for (j in seq_len(d[2])) {
    th <- matrix(sgn * x[, j, ], nrow = d[1])
    out[, j, ] <- brms_adapt_dord(fun, seq_len(ncat), rep(0, d[1]), th,
                                  link = link)
  }
  out
}
brms_g2_shims <- lapply(
  stats::setNames(nm = c("cumulative", "sratio", "cratio", "acat")),
  function(f) {
    force(f)
    function(x, link = "logit") brms_adapt_ilord(f, x, link)
  })

# Value checks (lane bin2port). brms wrote most of the blocks above as
# "runs without errors" and asserts a length or a dim; the value a line
# computed through the adapter is then never compared with anything.
# Where the line before a shape assertion computed a log density or a
# CDF, dev/brmsport-bin2-gen.R adds a check after the assertion: the
# same line, as brms wrote it, evaluated against brms's OWN function
# (brms:::log_lik_<family>(), or brms's d/p function under the name the
# header binds to a shim), on the same arguments, compared with what
# the adapter returned. The check is recorded as kind "value" under the
# brms row's id and is never part of that row's verdict.
#
# brms_value_mark() saves the random number state before the line, so a
# line that draws its arguments (dvon_mises(runif(n, -pi, pi), ...))
# draws the same ones for brms; brms_value_check() restores the state
# the block was in afterwards, so the rows after it see the stream they
# see without the check.
brms_value_state <- new.env(parent = emptyenv())
brms_value_mark <- function() {
  brms_value_state$seed <- get0(".Random.seed", envir = globalenv(),
                                inherits = FALSE)
  invisible(NULL)
}

# The reference environment: brms's own functions under the names the
# header binds to shims, and a prep whose family is brms's family of the
# same name where the block's family call reached frmtmb's constructor
# (brms's block calls brms's categorical(); the port calls frmtmb's)
brms_value_env <- function(env) {
  ref <- new.env(parent = env)
  ns <- asNamespace("brms")
  for (nm in c(names(brms_g1_shims), names(brms_g2_cat_shims))) {
    if (exists(nm, envir = env) && exists(nm, envir = ns)) {
      assign(nm, get(nm, envir = ns), envir = ref)
    }
  }
  prep <- get0("prep", envir = env)
  if (is.list(prep) && inherits(prep[["family"]], "frmtmb_family")) {
    prep$family <- brms::brmsfamily(prep[["family"]][["family"]])
    assign("prep", prep, envir = ref)
  }
  ref
}

brms_value_compare <- function(cur, ref) {
  cur <- as.numeric(unlist(cur))
  ref <- as.numeric(unlist(ref))
  if (length(cur) != length(ref)) {
    return(list(held = FALSE, msg = sprintf(
      "DIFFERS: %d values from the adapter, %d from brms", length(cur),
      length(ref))))
  }
  if (!identical(is.na(cur), is.na(ref))) {
    return(list(held = FALSE, msg = sprintf(
      "DIFFERS: NA in %d values from the adapter, %d from brms",
      sum(is.na(cur)), sum(is.na(ref)))))
  }
  ok <- !is.na(cur) & is.finite(ref)
  d <- abs(cur[ok] - ref[ok])
  same_inf <- identical(cur[!is.finite(ref) & !is.na(ref)],
                        ref[!is.finite(ref) & !is.na(ref)])
  rel <- if (length(d)) max(d / pmax(abs(ref[ok]), .Machine$double.xmin))
  # all.equal() is a MEAN relative difference, so one small entry far
  # off hides among large ones (review 2026-10-14, finding 2: 0.01 on an
  # entry of 0.263 among values to 5.8e6 held); every entry must also
  # be within testthat's tolerance of its own size, or of 1 below 1
  bound <- sqrt(.Machine$double.eps) * pmax(abs(ref[ok]), 1)
  held <- same_inf && isTRUE(all.equal(ref, cur)) && all(d <= bound)
  list(held = held, msg = sprintf(
    "%s: %d values (%d NA, %d infinite), max abs diff %.3g, max rel %.3g",
    if (held) "HOLDS" else "DIFFERS", length(cur), sum(is.na(cur)),
    sum(!is.finite(ref) & !is.na(ref)), if (length(d)) max(d) else 0,
    if (length(d)) rel else 0))
}

# `expected` is the outcome the ledger recorded ("holds", "differs" or
# "error"; "" before the first ledger run); a tier run asserts it. A
# check that does not hold also carries `msg_has`, the text its manual
# verdict was written for (dev/brmsport-bin2-valuechecks-manual.tsv),
# and the tier asserts that too: a defect fixed while the label stays
# "differs" must not keep its verdict.
#
# `adapted` is given where brms's call sits inside the assertion itself
# (expect_equal(length(brms:::log_lik_wiener(i, prep)), ns)): the
# adapter's value is then that call as the port runs it, evaluated here
# from the same random number state as brms's
brms_value_check <- function(id, var, expected, code, adapted = NULL,
                             msg_has = "") {
  call <- substitute(code)
  acall <- substitute(adapted)
  env <- parent.frame()
  now <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
  res <- list(held = FALSE, vacuous = FALSE, msg = "", caught = "",
              raw_held = FALSE)
  if (is.null(acall)) {
    cur <- get0(var, envir = env, inherits = FALSE)
    stale <- brms_stale_reads(as.name(var), env)
  } else {
    if (!is.null(brms_value_state$seed)) {
      assign(".Random.seed", brms_value_state$seed, envir = globalenv())
    }
    a_env <- new.env(parent = env)
    cur <- tryCatch(suppressWarnings(suppressMessages({
      eval(acall, a_env)
      get(var, envir = a_env, inherits = FALSE)
    })), error = function(e) NULL)
    stale <- brms_stale_reads(acall, env)
  }
  if (length(stale) || is.null(cur)) {
    res$msg <- "NOT CHECKED: the adapter's value does not exist"
    res$vacuous <- TRUE
  } else {
    ref_env <- brms_value_env(env)
    if (!is.null(brms_value_state$seed)) {
      assign(".Random.seed", brms_value_state$seed, envir = globalenv())
    }
    out <- tryCatch(
      suppressWarnings(suppressMessages({
        eval(call, ref_env)
        list(ok = TRUE, value = get(var, envir = ref_env, inherits = FALSE))
      })),
      error = function(e) list(ok = FALSE, msg = conditionMessage(e)))
    if (out$ok) {
      cmp <- brms_value_compare(cur, out$value)
      res$held <- cmp$held
      res$raw_held <- cmp$held
      res$msg <- cmp$msg
    } else {
      res$msg <- brms_port_clean(paste("REFERENCE ERROR:", out$msg))
    }
  }
  if (!is.null(now)) assign(".Random.seed", now, envir = globalenv())
  brms_value_state$seed <- NULL
  outcome <- if (res$held) "holds" else if (grepl("^DIFFERS", res$msg)) {
    "differs"
  } else {
    "error"
  }
  if (nzchar(Sys.getenv("FRMTMB_BRMSPORT_RECORD"))) {
    brms_port_record("value", id, expected, res)
    testthat::succeed()
  } else if (!identical(outcome, expected)) {
    testthat::fail(sprintf(
      "brms %s value check is recorded as '%s' and is now '%s': %s", id,
      expected, outcome, res$msg))
  } else if (nzchar(msg_has) && !grepl(msg_has, res$msg, fixed = TRUE)) {
    # the same label for a different reason: the manual verdict was
    # written for the message it names, so it is stale
    testthat::fail(sprintf(paste(
      "brms %s value check is still '%s', but its message no longer",
      "contains '%s', for which its verdict was written: %s"), id,
      outcome, msg_has, res$msg))
  } else {
    testthat::succeed()
  }
  invisible(res)
}

# ---------------------------------------------------------------------
# Residual correlation terms: brms's log_lik_<family>_<term>(i, prep)
# and posterior_predict_<family>_<term>(i, prep) for the lag and error
# SAR (frmtmb.spatial's sar()) and fcor(), which read every row at once
# (i is 1 and stands for all of them, as brms's own stopifnot(i == 1)
# says). The adapter moves brms's prep onto a frmtmb model of the same
# shape: a response Y, a mean free per row and per draw (one coefficient
# per row, set to brms's mu of that draw), the term over brms's matrix,
# and brms's sigma, nu and rho per draw. The values are frmtmb's:
# autocor_row_loglik() for log_lik, which frmtmb.sample's log_lik() runs
# per draw, and sim_draw() for posterior_predict, which every simulation
# entry point runs.
#
# brms's sar() blocks use Msar = diag(10), whose I - rho M makes rho and
# the scale one parameter, and frmtmb refuses it by design ("'M' needs a
# negative and a positive eigenvalue"). The port substitutes the
# row-standardized path graph over the same 10 rows
# (brms_adapt_sar_path()), as dev/sarfcor-brmsrows.R did; the value
# checks then run brms's own function on that same matrix
# (dev/brmsport-bin2-adapters-spec.R).

brms_adapt_ac_funs <- c("gaussian_lagsar", "student_lagsar",
                        "gaussian_errorsar", "student_errorsar",
                        "gaussian_fcor", "student_fcor",
                        "gaussian_time", "student_time")

# brms's gaussian_time and student_time: the covariance form of a
# first-order ar(), ma() or arma() over the rows begin_tg[i]:end_tg[i]
# of group i, with brms's sigma, the innovation sd, which is frmtmb's
# too. The frmtmb model is one group over those rows, time 1..k, a mean
# free per row, and arma(), ar() or ma() by which of prep$ac$ar and
# prep$ac$ma the prep carries. Two maps, both exact: an |ma| above 1 is
# the invertible ma 1 / ma with sigma |ma|, the same covariance, which
# is the only one frmtmb's parameterization holds; and brms's ar and ma
# go to frmtmb's partial autocorrelation chart. brms's preps in these
# blocks also carry known standard errors, prep$data$se, which brms
# 2.23.0 adds to a cov = TRUE covariance and frmtmb refuses there (a
# parity gap); the port leaves them out of the prep
# (brms_adapt_time_subst in dev/brmsport-bin2-adapters-spec.R), and the
# adapter refuses a prep that still has them rather than drop them.
brms_adapt_time_model <- function(fun, i, prep) {
  allowed <- c("ar", "ma", "begin_tg", "end_tg", "acframe")
  extra <- setdiff(names(prep[["ac"]]), allowed)
  if (length(extra)) {
    stop("brms_adapt: prep$ac carries ", paste(extra, collapse = ", "),
         ", which this adapter does not map", call. = FALSE)
  }
  extra <- c(setdiff(names(prep), c("dpars", "data", "ac", "ndraws",
                                    "nobs", "family")),
             setdiff(names(prep[["data"]]), "Y"))
  if (length(extra)) {
    stop("brms_adapt: the prep carries ", paste(extra, collapse = ", "),
         ", which this adapter does not map (frmtmb refuses se() beside ",
         "a cov = TRUE term)", call. = FALSE)
  }
  student <- startsWith(fun, "student_")
  obs <- prep[["ac"]][["begin_tg"]][i]:prep[["ac"]][["end_tg"]][i]
  k <- length(obs)
  ns <- prep[["ndraws"]]
  ar <- prep[["ac"]][["ar"]]
  ma <- prep[["ac"]][["ma"]]
  y <- prep[["data"]][["Y"]]
  y <- if (is.null(y)) numeric(k) else as.numeric(y)[obs]
  d <- data.frame(y = y, r = factor(seq_len(k)), t = seq_len(k))
  fo <- if (!is.null(ar) && !is.null(ma)) {
    y ~ 0 + r + arma(t, cov = TRUE)
  } else if (!is.null(ar)) {
    y ~ 0 + r + ar(t, cov = TRUE)
  } else {
    y ~ 0 + r + ma(t, cov = TRUE)
  }
  fam <- if (student) frmtmb::student() else stats::gaussian()
  fit <- frmtmb::frm(fo, family = fam, data = d, dry_run = "objective")
  class(fit) <- setdiff(class(fit), "frmtmb_unfitted")
  mu <- prep[["dpars"]][["mu"]]
  pinv <- function(r) r / sqrt(1 - r^2)
  at <- function(s) {
    f <- fit
    f$estimates$beta[] <- if (is.matrix(mu)) mu[s, obs] else mu
    sg <- brms_adapt_ac_par(prep[["dpars"]][["sigma"]], s)
    th <- numeric(0)
    if (!is.null(ar)) th <- c(th, pinv(brms_adapt_ac_par(ar, s)))
    if (!is.null(ma)) {
      m <- brms_adapt_ac_par(ma, s)
      if (abs(m) > 1) {
        sg <- sg * abs(m)
        m <- 1 / m
      }
      th <- c(th, pinv(m))
    }
    nu <- if (student) brms_adapt_ac_par(prep[["dpars"]][["nu"]], s)
    if (student && !(nu > 1)) {
      stop("brms_adapt: frmtmb's student() takes nu > 1, and the prep's ",
           "draw ", s, " has nu = ", format(nu), call. = FALSE)
    }
    f$estimates$betad[] <- c(log(sg), if (student) log(nu - 1))
    f$estimates$thetaac[] <- th
    f
  }
  list(at = at, ns = ns, n = k)
}

# The row-standardized adjacency of the path 1 - 2 - ... - n: a zero
# diagonal and real eigenvalues in [-1, 1], so rho lives on (-1, 1)
brms_adapt_sar_path <- function(n) {
  P <- matrix(0, n, n)
  P[cbind(seq_len(n - 1L), 2:n)] <- 1
  P <- P + t(P)
  P / rowSums(P)
}

# brms's per-draw parameter: a draws x 1 matrix, a vector or a scalar
brms_adapt_ac_par <- function(x, s) {
  x <- as.numeric(x)
  if (length(x) == 1L) x else x[s]
}

# The frmtmb model for brms's prep, as a function of the draw: a fit
# assembled for sampling, read at that draw's parameters as
# frmtmb.sample reads one draw
brms_adapt_ac_model <- function(fun, prep) {
  allowed <- c("lagsar", "errorsar", "Msar", "Mfcor", "acframe")
  extra <- setdiff(names(prep[["ac"]]), allowed)
  if (length(extra)) {
    stop("brms_adapt: prep$ac carries ", paste(extra, collapse = ", "),
         ", which this adapter does not map", call. = FALSE)
  }
  extra <- setdiff(names(prep), c("dpars", "data", "ac", "ndraws", "nobs"))
  if (length(extra)) {
    stop("brms_adapt: the prep carries ", paste(extra, collapse = ", "),
         ", which this adapter does not map", call. = FALSE)
  }
  student <- startsWith(fun, "student_")
  term <- sub("^(gaussian|student)_", "", fun)
  n <- prep[["nobs"]]
  ns <- prep[["ndraws"]]
  M <- if (term == "fcor") prep[["ac"]][["Mfcor"]] else prep[["ac"]][["Msar"]]
  rho <- prep[["ac"]][[term]]
  if (term != "fcor") loadNamespace("frmtmb.spatial")
  y <- prep[["data"]][["Y"]]
  if (is.null(y)) y <- numeric(n)
  d <- data.frame(y = as.numeric(y), r = factor(seq_len(n)))
  fo <- switch(term,
               lagsar = y ~ 0 + r + sar(M, type = "lag"),
               errorsar = y ~ 0 + r + sar(M, type = "error"),
               fcor = y ~ 0 + r + fcor(M))
  fam <- if (student) frmtmb::student() else stats::gaussian()
  fit <- frmtmb::frm(fo, family = fam, data = d, data2 = list(M = M),
                     dry_run = "objective")
  class(fit) <- setdiff(class(fit), "frmtmb_unfitted")
  mu <- prep[["dpars"]][["mu"]]
  at <- function(s) {
    f <- fit
    f$estimates$beta[] <- if (is.matrix(mu)) mu[s, ] else mu
    sg <- brms_adapt_ac_par(prep[["dpars"]][["sigma"]], s)
    nu <- if (student) brms_adapt_ac_par(prep[["dpars"]][["nu"]], s)
    if (student && !(nu > 1)) {
      stop("brms_adapt: frmtmb's student() takes nu > 1, and the prep's ",
           "draw ", s, " has nu = ", format(nu), call. = FALSE)
    }
    f$estimates$betad[] <- c(log(sg), if (student) log(nu - 1))
    if (term != "fcor") {
      aux <- f$frame[["autocor"]][["y"]][["aux"]]
      r <- brms_adapt_ac_par(rho, s)
      f$estimates$thetaac[] <- stats::qlogis((r - aux$lo) /
                                               (aux$hi - aux$lo))
    }
    f
  }
  list(at = at, ns = ns, n = n)
}

# brms's acframe naming one autocorrelation class, the one field of it
# that brms's has_ac_class() reads in get_cov_matrix_ac(), so that
# brms's own helpers build the ARMA covariance for a hand-made prep
brms_adapt_acframe <- function(class) {
  structure(data.frame(class = class, cov = TRUE),
            class = c("acframe", "data.frame"))
}

# A time-series term reads one group, i its index; the SAR and FCOR
# terms read every row at once, as brms's own stopifnot(i == 1) says
brms_adapt_ac_any <- function(fun, i, prep) {
  if (endsWith(fun, "_time")) return(brms_adapt_time_model(fun, i, prep))
  stopifnot(i == 1)
  brms_adapt_ac_model(fun, prep)
}

brms_adapt_ac_log_lik <- function(fun, i, prep) {
  m <- brms_adapt_ac_any(fun, i, prep)
  out <- t(vapply(seq_len(m$ns), function(s) {
    f <- m$at(s)
    frmtmb::autocor_row_loglik(f, frmtmb::eval_dpars(f), "y")
  }, numeric(m$n)))
  out
}

brms_adapt_ac_posterior_predict <- function(fun, i, prep) {
  m <- brms_adapt_ac_any(fun, i, prep)
  t(vapply(seq_len(m$ns), function(s) {
    f <- m$at(s)
    ctx <- frmtmb::sim_context(f, f$spec$responses[["y"]],
                               frmtmb::eval_dpars(f)[["y"]])
    as.numeric(frmtmb::sim_draw(ctx))
  }, numeric(m$n)))
}

# ---------------------------------------------------------------------
# Multivariate gaussian and student-t responses with residual
# correlation (lane mointerop): brms's log_lik_<family>_mv(i, prep) and
# posterior_predict_<family>_mv(i, prep), whose prep carries mvpars$Mu
# (draws x rows x responses), mvpars$Sigma (draws x responses x
# responses) and, for student, dpars$nu (one per draw). The adapter
# moves the prep onto a frmtmb model of the same shape:
# mvbf(y1 ~ 0 + r, ..., yK ~ 0 + r) + set_rescor(TRUE), one coefficient
# per row of each response set to brms's Mu of the draw, each sigma the
# root of Sigma's diagonal, the residual correlation Sigma's (its
# parameters through the exported us_theta()), and nu the draw's. The
# values are frmtmb's: rescor_row_loglik(), which frmtmb.sample's
# log_lik() runs per draw, and one replicate of predict(summary =
# FALSE, propagate_error = FALSE), the joint draw of the responses that
# frmtmb's predict() makes from the model at the given parameters.

brms_adapt_mv_funs <- c("gaussian_mv", "student_mv")

brms_adapt_mv_model <- function(fun, prep, y = NULL) {
  extra <- setdiff(names(prep), c("mvpars", "dpars", "data", "ndraws"))
  if (length(extra)) {
    stop("brms_adapt: the prep carries ", paste(extra, collapse = ", "),
         ", which this adapter does not map", call. = FALSE)
  }
  extra <- setdiff(names(prep[["mvpars"]]), c("Mu", "Sigma"))
  if (length(extra)) {
    stop("brms_adapt: prep$mvpars carries ", paste(extra, collapse = ", "),
         ", which this adapter does not map", call. = FALSE)
  }
  student <- identical(fun, "student_mv")
  # brms's block hands one prep to both helpers, and
  # log_lik_gaussian_mv() never reads its nu, so neither does this
  extra <- setdiff(names(prep[["dpars"]]), "nu")
  if (length(extra)) {
    stop("brms_adapt: prep$dpars carries ", paste(extra, collapse = ", "),
         ", which ", fun, " does not read", call. = FALSE)
  }
  Mu <- prep[["mvpars"]][["Mu"]]
  Sg <- prep[["mvpars"]][["Sigma"]]
  ns <- dim(Mu)[1L]
  K <- dim(Mu)[3L]
  # brms reads row i of Y and of Mu, so the rows are Y's where the prep
  # has a response (brms's log_lik block gives Y 4 rows and Mu 12)
  n <- if (is.null(y)) dim(Mu)[2L] else nrow(y)
  rs <- paste0("y", seq_len(K))
  # the simulator does not read the response; a constant one would only
  # draw frm()'s warning about a sigma start of 0
  if (is.null(y)) y <- matrix(stats::qnorm(stats::ppoints(n * K)), n, K)
  d <- as.data.frame(stats::setNames(lapply(seq_len(K), function(k) {
    as.numeric(y[, k])
  }), rs))
  d$r <- factor(seq_len(n))
  bfs <- lapply(rs, function(r) {
    frmtmb::bf(stats::as.formula(paste(r, "~ 0 + r")))
  })
  fo <- do.call(frmtmb::mvbf, bfs) + frmtmb::set_rescor(TRUE)
  fam <- if (student) frmtmb::student() else stats::gaussian()
  fit <- frmtmb::frm(fo, family = fam, data = d, dry_run = "objective")
  class(fit) <- setdiff(class(fit), "frmtmb_unfitted")
  lps <- fit$frame[["linpreds"]]
  at <- function(s) {
    f <- fit
    S <- matrix(Sg[s, , ], K, K)
    sds <- sqrt(diag(S))
    for (k in seq_len(K)) {
      mu <- lps[[paste0(rs[k], ".mu")]]
      f$estimates[[mu$par]][mu$idx] <- Mu[s, seq_len(n), k]
      sg <- lps[[paste0(rs[k], ".sigma")]]
      f$estimates[[sg$par]][sg$idx] <- log(sds[k])
    }
    f$estimates$thetar[] <- frmtmb::us_theta(S)[-seq_len(K)]
    if (student) {
      nu <- brms_adapt_ac_par(prep[["dpars"]][["nu"]], s)
      if (!(nu > 1)) {
        stop("brms_adapt: frmtmb's student() takes nu > 1, and the ",
             "prep's draw ", s, " has nu = ", format(nu), call. = FALSE)
      }
      lp <- lps[[paste0(f$spec$rescor_nu, ".nu")]]
      f$estimates[[lp$par]][lp$idx] <- lp$link$linkfun(nu)
    }
    f
  }
  list(at = at, ns = ns, n = n, K = K, rs = rs)
}

brms_adapt_mv_log_lik <- function(fun, i, prep) {
  y <- prep[["data"]][["Y"]]
  extra <- setdiff(names(prep[["data"]]), "Y")
  if (length(extra) || is.null(y)) {
    stop("brms_adapt: ", fun, " reads prep$data$Y alone", call. = FALSE)
  }
  m <- brms_adapt_mv_model(fun, prep, y = y)
  vapply(seq_len(m$ns), function(s) {
    f <- m$at(s)
    frmtmb::rescor_row_loglik(f, frmtmb::eval_dpars(f))[i]
  }, numeric(1))
}

brms_adapt_mv_posterior_predict <- function(fun, i, prep) {
  # brms reads N and N_trait for a multivariate model's shape alone
  extra <- setdiff(names(prep[["data"]]), c("N", "N_trait"))
  if (length(extra)) {
    stop("brms_adapt: prep$data carries ", paste(extra, collapse = ", "),
         ", which ", fun, " does not read", call. = FALSE)
  }
  m <- brms_adapt_mv_model(fun, prep)
  t(vapply(seq_len(m$ns), function(s) {
    p <- stats::predict(m$at(s), summary = FALSE, ndraws = 1L,
                        propagate_error = FALSE)
    # draws x rows x responses, as brms's posterior_predict() of a
    # multivariate model
    as.numeric(p[1L, i, m$rs])
  }, numeric(m$K)))
}
