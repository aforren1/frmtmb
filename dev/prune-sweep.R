# Each path's effect on generated models. A model is fitted once with a
# recorder; where a path changed the fit it is fitted again with only that
# path off. Off against on on one model, so a reference that also goes
# through frm() cannot hide a loss.
#   Rscript dev/prune-sweep.R <lib> <out> <set> <shard> <shards>
# <set>: fuzz (the grammar fuzz plan, four plan seeds), saddle, poly, recov,
# multi (nonlinear models with more than one body).
# JOINT=<path,path> fits, with all of those paths off at once, only the
# models a path acted in (read from <out>'s earlier rows): one path can
# cover for another, and a model no path acted in cannot change.
# STARTS0=1 fits with the start check off.
a <- commandArgs(TRUE)
.libPaths(c(a[1], "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
source("dev/prune-lib.R")
ns <- asNamespace("frmtmb")
orig <- mget(c(pr_paths, "nl_restart_round"), envir = ns)
put <- function(p, f) { unlockBinding(p, ns); assign(p, f, ns); lockBinding(p, ns) }
pr_watch()
watched <- mget(names(pr_act_of), envir = ns)

if (nzchar(Sys.getenv("STARTS0"))) {
  f0 <- get("frmtmb_control", ns)
  g0 <- f0
  formals(g0)$starts <- 0
  environment(g0) <- ns
  put("frmtmb_control", g0)
  frmtmb_control <- g0
}
fit1 <- function(call) {
  rm(list = ls(pr_acts), envir = pr_acts)
  w <- character(0)
  t0 <- proc.time()[[3]]
  f <- withCallingHandlers(tryCatch(call(), error = function(e) e),
    warning = function(c) { w <<- c(w, class(c)[1]); invokeRestart("muffleWarning") },
    message = function(c) invokeRestart("muffleMessage"))
  err <- inherits(f, "error")
  list(ll = if (err) NA_real_ else suppressWarnings(as.numeric(logLik(f))),
       obj = if (err) NA_real_ else f$opt$objective %||% NA_real_,
       code = if (err) NA else f$opt$convergence %||% NA,
       err = if (err) substr(gsub("[\t\n]", " ", conditionMessage(f)), 1, 90) else "",
       w = paste(unique(w), collapse = ";"), acts = names(pr_acted()),
       sec = proc.time()[[3]] - t0)
}
designs <- list()
add <- function(tag, call) designs[[length(designs) + 1L]] <<- list(tag = tag, call = call)
if (a[3] == "fuzz") {
  fz <- new.env(parent = globalenv())
  sys.source("tests/testthat/helper-fuzz.R", envir = fz)
  for (ps in 20260901L + 0:3) {
    pl <- fz$fuzz_plan(seed = ps, size = 300L)
    for (i in seq_len(nrow(pl))) local({
      sp <- as.list(pl[i, ])
      add(paste0("fuzz", ps, "-", i, " ", tryCatch(fz$fuzz_spec_key(sp), error = function(e) "")),
          function() {
            d <- fz$fuzz_data(sp)
            if (is.null(d)) stop("no data")
            ma <- fz$fuzz_mode_args(sp)
            ctl <- eval(parse(text = ma$control))
            bform <- eval(parse(text = fz$fuzz_bf_text(sp)))
            frm(bform, data = d, REML = ma$reml == "TRUE",
                quadrature = ma$quad == "TRUE", control = ctl)
          })
    })
  }
}
if (a[3] == "saddle") {
  g <- expand.grid(fam = c("cumulative", "sratio", "acat", "cratio", "bernoulli",
                           "poisson", "gaussian", "student", "Gamma"),
                   n = c(80, 300), b2 = c(0.6, -0.4), seed = 1:12, prior = c(FALSE, TRUE))
  for (i in seq_len(nrow(g))) local({
    r <- g[i, ]
    add(paste(r$fam, r$n, r$b2, r$seed, r$prior), function() {
      set.seed(1000 * r$seed + r$n)
      x <- round(rnorm(r$n), 3); e <- 1.5 * exp(r$b2 * x)
      y <- switch(as.character(r$fam), bernoulli = rbinom(r$n, 1, plogis(e - 1.5)),
        poisson = rpois(r$n, exp(pmin(e - 1, 4))), gaussian = e + rnorm(r$n),
        student = e + rt(r$n, 3), Gamma = rgamma(r$n, 3, 3 / exp(pmin(e, 4))),
        as.integer(cut(e + rlogis(r$n), c(-Inf, 0.5, 1.5, 3, Inf))))
      d <- data.frame(x, y)
      fam <- switch(as.character(r$fam), cumulative = cumulative(), sratio = sratio(),
        acat = acat(), cratio = cratio(), bernoulli = bernoulli(), poisson = poisson(),
        gaussian = gaussian(), student = student(), Gamma = Gamma("log"))
      frm(bf(y ~ b1 * exp(b2 * x), b1 + b2 ~ 1, nl = TRUE), data = d, family = fam,
          prior = if (r$prior) prior(normal(0, 2), nlpar = "b1") + prior(normal(0, 2), nlpar = "b2"))
    })
  })
}
if (a[3] == "poly") {
  g <- expand.grid(deg = 4:9, at = c(1, 10), re = c(FALSE, TRUE),
                   fam = c("gaussian", "poisson", "slope"), seed = 1:6)
  for (i in seq_len(nrow(g))) local({
    r <- g[i, ]
    add(paste(r$deg, r$at, r$re, r$fam, r$seed), function() {
      set.seed(r$seed)
      n <- 200; x <- runif(n, r$at, r$at + 1); f <- factor(rep(1:20, 10))
      e <- sin(3 * (x - r$at)) + rnorm(20, 0, 0.3)[f]
      d <- data.frame(g = f, x = x, y = if (r$fam == "poisson") rpois(n, exp(e)) else e + rnorm(n, 0, 0.2))
      if (r$fam == "slope") {
        # a year slope under a prior, the corpus case the path decides
        d$x <- 2000 + 0.03 * r$deg * rnorm(n)
        return(frm(y ~ x + (1 + x | g), data = d,
                   prior = set_prior("normal(0, 0.1)", class = "b", coef = "x")))
      }
      for (k in seq_len(r$deg)) d[[paste0("x", k)]] <- d$x^k
      fo <- reformulate(c(paste0("x", seq_len(r$deg)), if (r$re) "(1 | g)"), "y")
      frm(fo, data = d, family = if (r$fam == "poisson") poisson() else gaussian())
    })
  })
}
if (a[3] == "recov") {
  g <- expand.grid(kind = c("gamprof", "ar1prof", "wide", "gamid", "nlhill", "gev"), seed = 1:40)
  for (i in seq_len(nrow(g))) local({
    r <- g[i, ]
    add(paste(r$kind, r$seed), function() {
      set.seed(r$seed); n <- 120
      x <- rnorm(n); f <- factor(rep(1:12, 10)); u <- rnorm(12, 0, 0.5)[f]
      switch(as.character(r$kind),
        gamprof = frm(y ~ x + (1 | f), family = Gamma("log"), control = frmtmb_control(profile = TRUE),
          data = data.frame(x, f, y = rgamma(n, 50 * r$seed, 50 * r$seed / exp(0.3 * x + u)))),
        ar1prof = { d <- data.frame(x, f, t = rep(1:10, each = 12)); d$y <- 0.3 * x + u + as.numeric(arima.sim(list(ar = 0.8), n)) * 0.5
          frm(y ~ x + ar1(t + 0 | f), data = transform(d, t = factor(t)), control = frmtmb_control(profile = TRUE)) },
        wide = frm(y ~ s(z, k = 30) + s(x, k = 10), data = data.frame(x, z = 1e4 * runif(n), y = sin(x) * 100 + rnorm(n))),
        gamid = { a0 <- 60 + 5 * x; frm(bf(y ~ a, a ~ x, nl = TRUE), family = Gamma("identity"),
          data = data.frame(x = a0, y = rgamma(n, 5, 5 / (2 + 0.02 * a0))), prior = prior(normal(2, 2), nlpar = "a")) },
        nlhill = { z <- exp(x); frm(bf(y ~ m * z^h / (k^h + z^h), m + h + k ~ 1, nl = TRUE),
          data = data.frame(z, y = 5 * z^2 / (1 + z^2) + rnorm(n, 0, 0.3)), prior = prior(normal(5, 5), nlpar = "m") + prior(normal(1, 1), nlpar = "h", lb = 0) + prior(normal(1, 1), nlpar = "k", lb = 0)) },
        gev = frm(y ~ x, family = gen_extreme_value(), data = data.frame(x, y = 0.3 * x + (1 - runif(n)^(0.7 + r$seed / 60)) * 2)))
    })
  })
}
if (a[3] == "multi") {
  g <- expand.grid(kind = c("sigma", "mv", "disc", "mix", "re", "prod3"), n = c(120, 300), seed = 1:12)
  for (i in seq_len(nrow(g))) local({
    r <- g[i, ]
    add(paste(r$kind, r$n, r$seed), function() {
      set.seed(500 * r$seed + r$n); n <- r$n
      x <- round(rnorm(n), 3); z <- round(rnorm(n), 3); f <- factor(rep_len(1:15, n))
      cp <- c(-Inf, 0.5, 1.5, 3, Inf)
      co <- function(e) as.integer(cut(e + rlogis(n), cp))
      one <- function(...) Reduce(`+`, lapply(c(...), function(v) lf(as.formula(paste(v, "~ 1")))))
      d <- data.frame(x, z, f)
      switch(as.character(r$kind),
        sigma = { d$y <- 1 + 0.8 * x + rnorm(n) * exp(-0.5 + 0.4 * z)
          frm(bf(y ~ 1) + nlf(mu ~ a + b1 * c1 * x) + nlf(sigma ~ exp(s0 + s1 * s2 * z)) +
                lf(a ~ 1) + lf(b1 ~ 1) + lf(c1 ~ 1) + lf(s0 ~ 1) + lf(s1 ~ 1) + lf(s2 ~ 1), data = d) },
        mv = { d$y1 <- co(1.5 * exp(0.6 * x)); d$y2 <- co(1.2 * exp(-0.5 * z))
          frm(mvbf(bf(y1 ~ b1 * exp(b2 * x), b1 + b2 ~ 1, nl = TRUE),
                   bf(y2 ~ c1 * exp(c2 * z), c1 + c2 ~ 1, nl = TRUE), rescor = FALSE),
              family = cumulative(), data = d) },
        disc = { d$y <- co(1.5 * exp(0.6 * x) + 0.7 * z)
          frm(bf(y ~ 1) + nlf(mu ~ b1 * exp(b2 * x)) + nlf(disc ~ exp(d1 * d2 * z)) +
                lf(b1 ~ 1) + lf(b2 ~ 1) + lf(d1 ~ 1) + lf(d2 ~ 1), family = cumulative(), data = d) },
        mix = { d$y <- ifelse(runif(n) < 0.4, -2 + 0.8 * x, 2 - 0.6 * x) + rnorm(n, 0, 0.5)
          frm(bf(y ~ 1) + nlf(mu1 ~ a1 + b1 * c1 * x) + nlf(mu2 ~ a2 + b2 * c2 * x) + lf(a1 ~ 1) +
                lf(b1 ~ 1) + lf(c1 ~ 1) + lf(a2 ~ 1) + lf(b2 ~ 1) + lf(c2 ~ 1),
              family = mixture(gaussian(), gaussian()), data = d) },
        re = { d$y <- co((1.5 + rnorm(15, 0, 0.5)[f]) * exp(0.6 * x))
          frm(bf(y ~ b1 * exp(b2 * x), b1 ~ 1 + (1 | f), b2 ~ 1, nl = TRUE), family = cumulative(), data = d) },
        prod3 = { d$y <- rpois(n, exp(0.2 + 0.5 * x - 0.4 * z))
          frm(bf(y ~ a + b1 * b2 * x + c1 * c2 * z, a + b1 + b2 + c1 + c2 ~ 1, nl = TRUE), family = poisson(), data = d) })
    })
  })
}
joint <- Sys.getenv("JOINT")
if (nzchar(joint)) {
  joint <- strsplit(joint, ",", fixed = TRUE)[[1]]
  old <- do.call(rbind, lapply(Sys.glob(sprintf("%s-%s-*.tsv", a[2], a[3])), read.delim, quote = "", colClasses = "character"))
  old <- old[!duplicated(old$tag), ]
  designs <- Filter(function(D) D$tag %in% old$tag, designs)
  for (p in joint) { f <- orig[[p]]; body(f) <- pr_off[[p]]; put(p, f) }
}
mine <- which(seq_along(designs) %% as.integer(a[5]) == as.integer(a[4]))
out <- list()
tot <- 0; n_err <- 0
for (i in mine) {
  D <- designs[[i]]
  if (nzchar(joint[1])) {
    o <- old[old$tag == D$tag, ]
    off <- fit1(D$call)
    out[[length(out) + 1L]] <- transform(o, path = "joint", ll_off = off$ll, obj_off = off$obj,
      code_off = off$code, err_off = off$err, w_off = off$w, sec_off = off$sec)
    next
  }
  on <- fit1(D$call)
  tot <- tot + 1; n_err <- n_err + nzchar(on$err)
  for (p in unique(sub("nl_restart_round", "nl_fit_off_saddle", on$acts))) {
    f <- orig[[p]]; body(f) <- pr_off[[p]]
    put(p, f)
    off <- fit1(D$call)
    put(p, watched[[p]] %||% orig[[p]])
    out[[length(out) + 1L]] <- data.frame(set = a[3], tag = D$tag, path = p, ll_on = on$ll,
      ll_off = off$ll, obj_on = on$obj, obj_off = off$obj, code_on = on$code, code_off = off$code,
      err_on = on$err, err_off = off$err, w_on = on$w, w_off = off$w, sec_on = on$sec, sec_off = off$sec)
  }
}
if (length(out)) write.table(do.call(rbind, out), sprintf("%s-%s-%s.tsv", if (nzchar(joint[1])) paste0(a[2], Sys.getenv("TAG", "joint")) else a[2], a[3], a[4]), sep = "\t", row.names = FALSE, quote = FALSE)
cat("SWEEP", a[3], "models", tot, "errors on", n_err, "acted rows", length(out), "\n")
