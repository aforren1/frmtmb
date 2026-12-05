# Consolidation 0.87.0, merge step 3: does posterior_predict(output = ) /
# predict(output = ) give the right CDF, PIT, density and quantile for
# the families other lanes added or changed: brms's com_poisson (mode
# form), compois() (mean form, no brms counterpart), ordbeta() (brms
# 2.24.0 returns random draws for every output, brms-56), and a
# truncated count and continuous response (inclusive count lower bound,
# F(ub) - F(lb - 1)).
#
# Part A evaluates frmtmb's core path (pp_output_draw(), the function
# predict() and frmtmb.sample's posterior_predict() both call) at KNOWN
# parameters on a q (or p) grid of one value per row, against
#   direct: the log masses or closed form, normalized here, renormalized
#           over a trunc() window, tails summed on the log scale;
#   brms:   brms 2.24.0's own pp_cdf()/pp_density()/pp_quantile() (the
#           body of posterior_predict_com_poisson() etc.) where brms has
#           the family, and brms's p/d/qordbeta() for ordbeta.
# Part B checks that public predict(output = ) at a fit's estimates
# equals the core path at eval_dpars() (the plumbing).
# Part C runs a short frm_sample() chain per com_poisson case and
# compares frmtmb.sample's posterior_predict(output = ) with brms's
# posterior_predict.brmsprep() on the SAME per-draw parameters
# (lane ppout's parity approach, dev/rel087-kt/ppout-ppout-parity.R).
#
# Usage (Git Bash, one R process):
#   . dev/rel087-env.sh
#   Rscript dev/rel087-kt/ms3-probe.R > dev/rel087-kt/out/ms3-probe.txt 2>&1
# Seeds: 20261204 data and p grid, 11 PIT uniforms, 7 chain.
.libPaths(c("C:/Users/adf44/source/r/rellib-r26",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
Sys.setenv(R_MAKEVARS_USER = "C:/Users/adf44/Documents/.R/Makevars.win")
suppressPackageStartupMessages({
  library(frmtmb)
  library(frmtmb.sample)
})
pv <- function(p) paste(p, as.character(packageVersion(p)),
                        dirname(find.package(p)))
cat("ms3-probe |", pv("frmtmb"), "|", pv("frmtmb.sample"), "|", pv("brms"),
    "|", pv("RTMB"), "|", R.version.string, "\n")
T0 <- proc.time()[["elapsed"]]
F_ <- function(nm) getFromNamespace(nm, "frmtmb")
B_ <- function(nm) getFromNamespace(nm, "brms")

N <- 30L
set.seed(20261204)
pg <- c(0, 1e-10, sort(runif(N - 4L)), 1 - 1e-10, 1)
set.seed(11)
vv <- runif(N)

# ---- core path at given dpars -------------------------------------
ppo_int <- function(fit, dp, output, q = NULL, p = NULL, lower.tail = TRUE,
                    log.p = FALSE, log = FALSE, v = NULL) {
  rspec <- fit$spec$responses[[1L]]
  resp <- rspec$resp_name
  av <- fit$frame[["aterm_values"]][[resp]]
  n <- fit$frame[["n_obs"]]
  F_("pp_output_support")(fit, rspec, output, "ms3")
  spec <- F_("pp_output_spec")(output, q, p, lower.tail, log.p, log, "ms3")
  if (!is.null(q)) q <- F_("pp_output_len")(q, n, "q", "ms3")
  if (!is.null(p)) p <- F_("pp_output_len")(p, n, "p", "ms3")
  dpn <- lapply(dp, function(x) rep_len(as.numeric(x), n))
  ctx <- F_("sim_context")(fit, rspec, dpn, aterms = av, n = n,
                           extra = F_("fit_extras")(fit, resp))
  prep <- F_("pp_output_prep")(fit, rspec, av, q, n)
  as.numeric(F_("pp_output_draw")(ctx, spec, q, p, v, prep))
}

# ---- comparison ---------------------------------------------------
# kind "p": plain relative (probabilities, densities); "l": log scale,
# abs / max(1, |b|); "q": quantile, abs / max(1, |b|)
cmp <- function(a, b, kind, mask = rep(TRUE, length(b))) {
  a <- as.numeric(a)[mask]
  b <- as.numeric(b)[mask]
  fa <- is.finite(a)
  fb <- is.finite(b)
  nf <- all(fa == fb & (fa | (is.na(a) == is.na(b) & (is.na(a) | a == b))))
  ok <- fa & fb
  d <- rep(0, length(a))
  d[ok] <- if (kind == "p") {
    ifelse(a[ok] == b[ok], 0, abs(a[ok] - b[ok]) / abs(b[ok]))
  } else {
    abs(a[ok] - b[ok]) / pmax(1, abs(b[ok]))
  }
  w <- if (length(d)) which.max(d) else NA
  list(d = if (length(d)) max(d) else NA, nf = nf, nfin = sum(ok),
       n = length(a), wa = a[w], wb = b[w], wi = which(mask)[w],
       bad_nf = which(mask)[which(!(fa == fb))])
}
REC <- list()
report <- function(case, var, ref, r) {
  flag <- if (!r$nf || (!is.na(r$d) && r$d > 1e-8)) " <<" else ""
  extra <- if (nzchar(flag)) {
    sprintf(" worst row %d: frmtmb=%.17g ref=%.17g%s", r$wi, r$wa, r$wb,
            if (length(r$bad_nf)) paste0(" nonfinite-mismatch rows ",
              paste(head(r$bad_nf, 6), collapse = ",")) else "")
  } else ""
  cat(sprintf("A %-18s %-13s %-6s maxdiff=%.3e nonfinite_same=%s nfin=%d/%d%s%s\n",
              case, var, ref, r$d, r$nf, r$nfin, r$n, flag, extra))
  REC[[length(REC) + 1L]] <<- data.frame(case = case, var = var, ref = ref,
                                         d = r$d, nf = r$nf)
}

# ---- direct references --------------------------------------------
lse2 <- function(a, b) {
  m <- pmax(a, b)
  ifelse(m == -Inf, -Inf, m + log(exp(a - m) + exp(b - m)))
}
lcum <- function(l) {
  out <- numeric(length(l))
  acc <- -Inf
  for (i in seq_along(l)) {
    acc <- lse2(acc, l[i])
    out[i] <- acc
  }
  out
}
# a count law from log masses at 0..K (normalized here), optionally
# truncated to lb <= Y <= ub
count_ref <- function(lm, lb = NULL, ub = NULL) {
  K <- length(lm) - 1L
  k <- 0:K
  lo <- if (is.null(lb)) 0 else lb
  hi <- if (is.null(ub)) Inf else ub
  lm[k < lo | k > hi] <- -Inf
  lm <- lm - lcum(lm)[K + 1L]
  lF <- lcum(lm)
  lr <- rev(lcum(rev(lm)))          # log P(Y >= k)
  lS <- c(lr[-1L], -Inf)            # log P(Y > k)
  at <- function(vec, q, below, above) {
    q <- floor(q)
    ifelse(q < 0, below, ifelse(q > K, above, vec[pmin(pmax(q, 0), K) + 1L]))
  }
  list(
    lF = function(q) at(lF, q, -Inf, 0),
    lS = function(q) at(lS, q, 0, -Inf),
    ld = function(q) ifelse(q != round(q), -Inf, at(lm, q, -Inf, -Inf)),
    quant = function(p, lower.tail = TRUE, log.p = FALSE) {
      lp <- if (log.p) p else log(p)
      vapply(lp, function(l) {
        # the support's ends: p = 0 its first count, p = 1 its last
        if (lower.tail && l == -Inf || !lower.tail && l == 0) {
          return(k[which(lm > -Inf)[1L]])
        }
        if (lower.tail && l == 0 || !lower.tail && l == -Inf) {
          return(if (is.finite(hi)) hi else Inf)
        }
        j <- if (lower.tail) which(lF >= l)[1L] else which(lS <= l)[1L]
        k[j]
      }, 0)
    })
}
cont_ref <- function(pf, df, qf, lb = -Inf, ub = Inf) {
  Flb <- pf(lb)
  Fub <- pf(ub)
  Slb <- pf(lb, lower.tail = FALSE)
  Z <- Fub - Flb
  list(
    lF = function(q) {
      ifelse(q <= lb, -Inf, ifelse(q >= ub, 0, log((pf(q) - Flb) / Z)))
    },
    lS = function(q) {
      ifelse(q <= lb, 0, ifelse(q >= ub, -Inf,
             log((pf(q, lower.tail = FALSE) - pf(ub, lower.tail = FALSE)) / Z)))
    },
    ld = function(q) ifelse(q < lb | q > ub, -Inf, log(df(q) / Z)),
    quant = function(p, lower.tail = TRUE, log.p = FALSE) {
      if (log.p) p <- exp(p)
      if (lower.tail) qf(Flb + p * Z) else qf(Fub - p * Z)
    })
}
# ordbeta, Kubinec: P(0) = plogis(xi - m), P(1) = 1 - plogis(xi + kappa - m)
ordbeta_ref <- function(mu, phi, xi, kappa) {
  m <- qlogis(mu)
  p0 <- plogis(xi - m)
  p1 <- plogis(xi + kappa - m, lower.tail = FALSE)
  pc <- 1 - p0 - p1
  a <- mu * phi
  b <- (1 - mu) * phi
  list(
    lF = function(q) log(ifelse(q < 0, 0, ifelse(q >= 1, 1, ifelse(q == 0, p0,
                     p0 + pc * pbeta(pmin(pmax(q, 0), 1), a, b))))),
    lS = function(q) log(ifelse(q < 0, 1, ifelse(q >= 1, 0, ifelse(q == 0,
                     pc + p1, p1 + pc * pbeta(pmin(pmax(q, 0), 1), a, b,
                                              lower.tail = FALSE))))),
    ld = function(q) log(ifelse(q == 0, p0, ifelse(q == 1, p1,
                     ifelse(q > 0 & q < 1, pc * dbeta(pmin(pmax(q, 1e-300),
                       1 - 1e-16), a, b), 0)))),
    quant = function(p, lower.tail = TRUE, log.p = FALSE) {
      if (log.p) p <- exp(p)
      if (!lower.tail) p <- 1 - p
      ifelse(p <= p0, 0, ifelse(p >= 1 - p1, 1,
             qbeta(pmin(pmax((p - p0) / pc, 0), 1), a, b)))
    })
}
pit_ref <- function(R, q, v, disc) {
  if (!disc) return(exp(R$lF(q)))
  F1 <- exp(R$lF(q - 1))
  F1 + v * (exp(R$lF(q)) - F1)
}

variants <- function(qg) list(
  prob = list(output = "probability", q = qg),
  prob_log = list(output = "probability", q = qg, log.p = TRUE),
  prob_up_log = list(output = "probability", q = qg, lower.tail = FALSE,
                     log.p = TRUE),
  pit = list(output = "pit", q = qg),
  pit_up = list(output = "pit", q = qg, lower.tail = FALSE),
  dens = list(output = "density", q = qg),
  dens_log = list(output = "density", q = qg, log = TRUE),
  quant = list(output = "quantile", p = pg),
  quant_up = list(output = "quantile", p = pg, lower.tail = FALSE),
  quant_up_log = list(output = "quantile", p = log(pg), lower.tail = FALSE,
                      log.p = TRUE))
direct_val <- function(R, v, disc) {
  lt <- v$lower.tail %||% TRUE
  lp <- isTRUE(v$log.p)
  switch(v$output,
    probability = { l <- if (lt) R$lF(v$q) else R$lS(v$q)
                    if (lp) l else exp(l) },
    pit = { x <- pit_ref(R, v$q, vv, disc); if (!lt) x <- 1 - x
            if (lp) log(x) else x },
    density = if (isTRUE(v$log)) R$ld(v$q) else exp(R$ld(v$q)),
    quantile = R$quant(v$p, lt, lp))
}
# an upper-tail PIT is 1 - (F(q - 1) + v mass) by definition (brms's
# form), so its digits near 0 are cancellation on both sides: absolute
kind_of <- function(v) {
  if (v$output == "quantile") "q" else if (isTRUE(v$log.p) ||
    isTRUE(v$log) || v$output == "pit" && isFALSE(v$lower.tail)) "l" else "p"
}
`%||%` <- function(a, b) if (is.null(a)) b else a

# brms 2.24.0's own pipeline for one parameter set (com_poisson, poisson,
# gaussian); NULL bounds where untruncated
brms_val <- function(v, dist, lb, ub, int, args) {
  lt <- v$lower.tail %||% TRUE
  lp <- isTRUE(v$log.p)
  r <- switch(v$output,
    probability = do.call(B_("pp_cdf"), c(list(q = v$q, distribution = dist,
      lb = lb, ub = ub, randomized = FALSE, lower.tail = lt, log.p = lp,
      int_response = int), args)),
    pit = { set.seed(11)
      do.call(B_("pp_cdf"), c(list(q = v$q, distribution = dist, lb = lb,
        ub = ub, randomized = int, lower.tail = lt, log.p = lp,
        int_response = int), args)) },
    density = do.call(B_("pp_density"), c(list(q = v$q, distribution = dist,
      lb = lb, ub = ub, log = isTRUE(v$log), int_response = int), args)),
    quantile = do.call(B_("pp_quantile"), c(list(p = v$p,
      distribution = dist, lb = lb, ub = ub, lower.tail = lt, log.p = lp,
      int_response = int), args)))
  as.numeric(r)
}

# ---- cases --------------------------------------------------------
fitq <- function(form, fam, y) {
  suppressWarnings(suppressMessages(
    frm(bf(stats::as.formula(form)), family = fam,
        data = data.frame(y = y))))
}
K <- 1000L
kk <- 0:K
cp_lm <- function(mu, s) s * (kk * log(mu) - lgamma(kk + 1))
ytr <- function(y, lb, ub) pmin(pmax(y, lb), ub)
set.seed(20261204)
ycp2 <- B_("rcom_poisson")(N, 3, 2)
ycp03 <- B_("rcom_poisson")(N, 3, 0.3)
qc <- as.numeric(0:(N - 1L))
cases <- list(
  com_poisson_s2 = list(fam = brmsfamily("com_poisson"), y = ycp2,
    form = "y ~ 1", dp = list(mu = 3, shape = 2), disc = TRUE, qg = qc,
    R = count_ref(cp_lm(3, 2)), brms = list(d = "com_poisson",
      a = list(mu = 3, shape = 2))),
  com_poisson_s2_t = list(fam = brmsfamily("com_poisson"),
    y = ytr(ycp2, 1, 8), form = "y | trunc(lb = 1, ub = 8) ~ 1",
    dp = list(mu = 3, shape = 2), disc = TRUE, qg = qc, lb = 1, ub = 8,
    R = count_ref(cp_lm(3, 2), 1, 8), brms = list(d = "com_poisson",
      a = list(mu = 3, shape = 2))),
  com_poisson_s03 = list(fam = brmsfamily("com_poisson"), y = ycp03,
    form = "y ~ 1", dp = list(mu = 3, shape = 0.3), disc = TRUE, qg = qc,
    R = count_ref(cp_lm(3, 0.3)), brms = list(d = "com_poisson",
      a = list(mu = 3, shape = 0.3))),
  com_poisson_s03_t = list(fam = brmsfamily("com_poisson"),
    y = ytr(ycp03, 1, 8), form = "y | trunc(lb = 1, ub = 8) ~ 1",
    dp = list(mu = 3, shape = 0.3), disc = TRUE, qg = qc, lb = 1, ub = 8,
    R = count_ref(cp_lm(3, 0.3), 1, 8), brms = list(d = "com_poisson",
      a = list(mu = 3, shape = 0.3))),
  compois_nu2 = list(fam = compois(), y = ycp2, form = "y ~ 1",
    dp = list(mu = 3, nu = 2), disc = TRUE, qg = qc,
    R = count_ref(as.numeric(RTMB::dcompois2(kk, 3, 2, log = TRUE)))),
  compois_nu03 = list(fam = compois(), y = ycp03, form = "y ~ 1",
    dp = list(mu = 3, nu = 0.3), disc = TRUE, qg = qc,
    R = count_ref(as.numeric(RTMB::dcompois2(kk, 3, 0.3, log = TRUE)))),
  compois_nu03_t = list(fam = compois(), y = ytr(ycp03, 1, 8),
    form = "y | trunc(lb = 1, ub = 8) ~ 1", dp = list(mu = 3, nu = 0.3),
    disc = TRUE, qg = qc, lb = 1, ub = 8,
    R = count_ref(as.numeric(RTMB::dcompois2(kk, 3, 0.3, log = TRUE)),
                  1, 8)),
  poisson_t = list(fam = poisson(), y = ytr(rpois(N, 4), 2, 10),
    form = "y | trunc(lb = 2, ub = 10) ~ 1", dp = list(mu = 4), disc = TRUE,
    qg = qc, lb = 2, ub = 10, R = count_ref(dpois(kk, 4, log = TRUE), 2, 10),
    brms = list(d = "pois", a = list(lambda = 4))),
  gaussian_t = list(fam = gaussian(), y = ytr(rnorm(N, 1, 1), 0.01, 2.99),
    form = "y | trunc(lb = 0, ub = 3) ~ 1", dp = list(mu = 1, sigma = 1),
    disc = FALSE, qg = seq(-0.5, 3.5, length.out = N), lb = 0, ub = 3,
    R = cont_ref(function(x, ...) pnorm(x, 1, 1, ...),
                 function(x) dnorm(x, 1, 1), function(p) qnorm(p, 1, 1),
                 0, 3),
    brms = list(d = "norm", a = list(mean = 1, sd = 1))),
  ordbeta = list(fam = ordbeta(),
    y = { set.seed(5); brms::rordbeta(N, 0.6, 5, -1.5, 3) },
    form = "y ~ 1", dp = list(mu = 0.6, phi = 5, xi = -1.5, kappa = 3),
    disc = FALSE, qg = c(-0.1, 0, 1e-10, seq(0.02, 0.98, length.out = N - 6),
                         1 - 1e-10, 1, 1.1),
    R = ordbeta_ref(0.6, 5, -1.5, 3), obeta = TRUE)
)

cat("\n== Part A: core output path at known parameters ==\n")
fits <- list()
for (cn in names(cases)) {
  cs <- cases[[cn]]
  t0 <- proc.time()[["elapsed"]]
  fit <- tryCatch(fitq(cs$form, cs$fam, cs$y), error = function(e) e)
  if (inherits(fit, "error")) {
    cat("A", cn, "FIT-ERROR", conditionMessage(fit), "\n")
    next
  }
  fits[[cn]] <- fit
  for (vn in names(vs <- variants(cs$qg))) {
    v <- vs[[vn]]
    a <- tryCatch(do.call(ppo_int, c(list(fit, cs$dp), v,
                                     list(v = if (cs$disc) vv))),
                  error = function(e) e)
    if (inherits(a, "error")) {
      cat(sprintf("A %-18s %-13s ERROR %s\n", cn, vn, conditionMessage(a)))
      next
    }
    report(cn, vn, "direct", cmp(a, direct_val(cs$R, v, cs$disc), kind_of(v)))
    if (!is.null(cs$brms)) {
      b <- tryCatch(suppressWarnings(brms_val(v, cs$brms$d, cs$lb, cs$ub,
                                              cs$disc, cs$brms$a)),
                    error = function(e) e)
      if (inherits(b, "error")) {
        cat(sprintf("A %-18s %-13s brms   ERROR %s\n", cn, vn,
                    conditionMessage(b)))
      } else {
        # inside the window only for q-outputs of a truncated case
        # (brms-61); the lower/upper tail on brms's 1 - F (brms-63)
        mask <- if (!is.null(cs$lb) && !is.null(v$q)) {
          v$q >= cs$lb & v$q <= cs$ub
        } else rep(TRUE, N)
        report(cn, vn, if (!is.null(cs$lb) && !is.null(v$q)) "brmsIn"
               else "brms", cmp(a, b, kind_of(v), mask))
      }
    }
    if (isTRUE(cs$obeta) && vn %in% c("prob", "dens", "quant", "quant_up")) {
      b <- switch(v$output,
        probability = brms::pordbeta(v$q, 0.6, 5, -1.5, 3),
        density = brms::dordbeta(v$q, 0.6, 5, -1.5, 3),
        quantile = brms::qordbeta(v$p, 0.6, 5, -1.5, 3,
                                  lower.tail = v$lower.tail %||% TRUE))
      report(cn, vn, "brmsPDQ", cmp(a, b, kind_of(v)))
    }
  }
  # a non-integer count is not in the support: density 0 (brms's
  # dcom_poisson() rounds x)
  if (cs$disc) {
    a <- ppo_int(fit, cs$dp, "density", q = 2.5)
    cat(sprintf("A %-18s dens_q2.5     frmtmb=%s (direct 0)\n", cn,
                format(unique(a))))
  }
  cat(sprintf("TIME A %-18s %.1f s\n", cn, proc.time()[["elapsed"]] - t0))
}

cat("\n== Part B: public predict(output = ) vs core path at eval_dpars() ==\n")
for (cn in names(fits)) {
  fit <- fits[[cn]]
  cs <- cases[[cn]]
  dp <- eval_dpars(fit)[[1L]]
  worst <- 0
  bad <- character(0)
  for (vn in setdiff(names(vs <- variants(cs$qg)), c("pit", "pit_up"))) {
    v <- vs[[vn]]
    a <- tryCatch(as.numeric(do.call(predict, c(list(fit, summary = FALSE,
                    ndraws = 1, propagate_error = FALSE), v))),
                  error = function(e) e)
    if (inherits(a, "error")) {
      bad <- c(bad, paste0(vn, ": ", conditionMessage(a)))
      next
    }
    b <- do.call(ppo_int, c(list(fit, dp), v))
    r <- cmp(a, b, kind_of(v))
    if (!r$nf) bad <- c(bad, paste0(vn, ": nonfinite differ"))
    worst <- max(worst, r$d, na.rm = TRUE)
  }
  # PIT: within [F(q - 1), F(q)] of the fit's own law
  pit <- as.numeric(predict(fit, summary = FALSE, ndraws = 1,
                            propagate_error = FALSE, output = "pit",
                            q = cs$qg))
  lo <- ppo_int(fit, dp, "probability", q = if (cs$disc) cs$qg - 1 else
    cs$qg)
  hi <- ppo_int(fit, dp, "probability", q = cs$qg)
  inb <- all(pit >= lo - 1e-15 & pit <= hi + 1e-15)
  cat(sprintf("B %-18s maxdiff=%.3e pit_in_bracket=%s %s\n", cn, worst, inb,
              paste(bad, collapse = "; ")))
}

cat("\n== Part C: com_poisson chain, frmtmb.sample vs brms on the same draws ==\n")
rel <- function(a, b) cmp(a, b, "p")
pp_b <- function(.obj, ...) B_("posterior_predict.brmsprep")(.obj, ...)
n <- 40L
set.seed(20261204)
yc2 <- B_("rcom_poisson")(n, 3, 2)
yc03 <- B_("rcom_poisson")(n, 3, 0.3)
# s03_t is filtered to the window, not clamped: the clamped sample is
# near uniform on 1..8 and its fit runs to mu 1e-318, shape 6.5e-5,
# where frm_sample() fails (dev/rel087-kt/ms3-chain.R)
set.seed(3)
yy03 <- B_("rcom_poisson")(2000, 3, 0.3)
ccases <- list(
  s2 = list(y = yc2), s2_t = list(y = ytr(yc2, 1, 8), lb = 1, ub = 8),
  s03 = list(y = yc03),
  s03_t = list(y = yy03[yy03 >= 1 & yy03 <= 8][seq_len(n)], lb = 1, ub = 8))
for (cn in names(ccases)) {
  cs <- ccases[[cn]]
  t0 <- proc.time()[["elapsed"]]
  d <- data.frame(y = cs$y)
  form <- if (is.null(cs$lb)) y ~ 1 else
    stats::as.formula(sprintf("y | trunc(lb = %g, ub = %g) ~ 1", cs$lb,
                              cs$ub))
  res <- tryCatch({
    fit <- suppressWarnings(suppressMessages(
      frm(bf(form), family = brmsfamily("com_poisson"), data = d)))
    # rstan can fail a chain at initialization ("no more scalars to
    # read"); the next seed is tried, and the seed used is printed
    ds <- NULL
    for (sd in 7:10) {
      ds <- tryCatch(suppressWarnings(suppressMessages(
        frm_sample(fit, chains = 1, iter = 46, warmup = 40, refresh = 0,
                   seed = sd))), error = function(e) NULL)
      if (!is.null(ds)) break
    }
    if (is.null(ds)) stop("frm_sample failed for seeds 7 to 10")
    cat(sprintf("C %-6s chain seed %d\n", cn, sd))
    S_ <- nrow(ds$draws)
    idx <- frmtmb.sample:::draws_index(ds)
    dps <- lapply(seq_len(S_), function(k) {
      eval_dpars(frmtmb.sample:::draws_fit_at(ds, k, idx))[[1L]]
    })
    prep <- structure(list(ndraws = S_, nobs = n), class = "brmsprep")
    prep$dpars <- lapply(c(mu = "mu", shape = "shape"), function(dn) {
      t(vapply(dps, function(dp) rep_len(as.numeric(dp[[dn]]), n),
               numeric(n)))
    })
    prep$family <- brms::brmsfamily("com_poisson")
    prep$family$fun <- "com_poisson"
    prep$data <- list(Y = d$y, lb = if (!is.null(cs$lb)) rep(cs$lb, n),
                      ub = if (!is.null(cs$lb)) rep(cs$ub, n))
    list(ds = ds, prep = prep, mu = range(prep$dpars$mu),
         shape = range(prep$dpars$shape))
  }, error = function(e) e)
  if (inherits(res, "error")) {
    cat("C", cn, "SETUP-ERROR", conditionMessage(res), "\n")
    next
  }
  cat(sprintf("C %-6s draws=%d mu in [%.3f, %.3f] shape in [%.3f, %.3f]\n",
              cn, nrow(res$ds$draws), res$mu[1], res$mu[2], res$shape[1],
              res$shape[2]))
  cv <- list(
    prob_y = list(output = "probability"),
    prob_q4 = list(output = "probability", q = 4),
    prob_up_log = list(output = "probability", lower.tail = FALSE,
                       log.p = TRUE),
    pit = list(output = "pit"),
    dens_y = list(output = "density"),
    dens_log_q4 = list(output = "density", q = 4, log = TRUE),
    quant_03 = list(output = "quantile", p = 0.3),
    quant_up02 = list(output = "quantile", p = 0.2, lower.tail = FALSE),
    quant_logp = list(output = "quantile", p = log(0.75), log.p = TRUE),
    quant_0 = list(output = "quantile", p = 0),
    quant_1 = list(output = "quantile", p = 1))
  for (vn in names(cv)) {
    v <- cv[[vn]]
    set.seed(11)
    a <- tryCatch(suppressWarnings(do.call(posterior_predict,
                                           c(list(res$ds), v))),
                  error = function(e) e)
    set.seed(11)
    b <- tryCatch(suppressWarnings(do.call(pp_b, c(list(res$prep), v))),
                  error = function(e) e)
    if (inherits(a, "error") || inherits(b, "error")) {
      cat(sprintf("C %-6s %-12s frmtmb=%s | brms=%s\n", cn, vn,
                  if (inherits(a, "error")) conditionMessage(a) else "ok",
                  if (inherits(b, "error")) conditionMessage(b) else "ok"))
      next
    }
    r <- cmp(a, b, kind_of(v))
    flag <- if (!r$nf || r$d > 1e-8) sprintf(
      " << worst cell %d: frmtmb=%.17g brms=%.17g", r$wi, r$wa, r$wb) else ""
    cat(sprintf("C %-6s %-12s maxdiff=%.3e nonfinite_same=%s nfin=%d/%d%s\n",
                cn, vn, r$d, r$nf, r$nfin, r$n, flag))
  }
  cat(sprintf("TIME C %-6s %.1f s\n", cn, proc.time()[["elapsed"]] - t0))
}

cat("\n== Summary of Part A: max difference per case x output group ==\n")
R <- do.call(rbind, REC)
R$out <- sub("_.*", "", R$var)
agg <- aggregate(d ~ case + out + ref, R, max)
nfa <- aggregate(nf ~ case + out + ref, R, all)
agg <- merge(agg, nfa)
agg <- agg[order(agg$case, agg$out, agg$ref), ]
for (i in seq_len(nrow(agg))) {
  cat(sprintf("S %-18s %-6s %-8s %.3e nonfinite_same=%s\n", agg$case[i],
              agg$out[i], agg$ref[i], agg$d[i], agg$nf[i]))
}
cat(sprintf("TOTAL %.1f s\n", proc.time()[["elapsed"]] - T0))
