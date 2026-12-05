# Lane ordinal, round of 2026-12-03: the softmax of the categorical,
# multinomial, dirichlet and dirichlet_multinomial families at large
# linear predictors (brms 2.24.0 #1951, log_softmax() factoring out the
# largest category).
#
# For each family, at category predictors (0 for the reference, then
# m + c(0, 0.5) and -m) with m from 1 to 1e6: the density on doubles,
# the taped density and its gradient against a 256-bit Rmpfr reference,
# brms 2.24.0's R side where it has one (dcategorical(log = TRUE)), the
# expected value (post$mean_fn) and the simulator.
#
# Usage: ORD_ARM=before|after Rscript dev/ordinal-r87-softmax.R
arm <- Sys.getenv("ORD_ARM", "before")
LIB <- "C:/Users/adf44/source/r/wt-ordinal-lib"
.libPaths(c(if (arm == "after") LIB,
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({
  library(frmtmb)
  library(Rmpfr)
})
cat("arm:", arm, "\nlib: frmtmb", format(packageVersion("frmtmb")),
    find.package("frmtmb"), "| brms", format(packageVersion("brms")),
    find.package("brms"), "\n")
ns <- asNamespace("frmtmb")
PREC <- 256
mp <- function(x) mpfr(x, PREC)
set.seed(20261203)

cats <- c("a", "b", "c", "d")
ms <- c(1, 10, 100, 700, 710, 800, 1e4, 1e6)
# category 1 is the reference (0); the others m, m + 0.5, -m
eta_of <- function(m) c(0, m, m + 0.5, -m)
mp_log_softmax <- function(e) {
  E <- mp(e)
  mx <- max(e)
  s <- sum(exp(E - mx))
  E - mx - log(s)
}

rel <- function(v, r) abs(v - r) / pmax(1, abs(r))
rows <- list()
add <- function(...) rows[[length(rows) + 1L]] <<- data.frame(...)

tape_check <- function(f, x) {
  tp <- RTMB::MakeTape(f, x)
  list(v = as.numeric(tp(x)), g = as.numeric(tp$jacobian(x)))
}

# --- categorical --------------------------------------------------------
fc <- ns$fam_categorical_impl(cats)
dpn <- fc$dpars
for (m in ms) {
  e <- eta_of(m)
  ref <- mp_log_softmax(e)
  # the reference gradient of log p_y in the predictors 2..4:
  # indicator(y) - softmax
  sm <- asNumeric(exp(ref))
  for (y in 1:4) {
    dp <- stats::setNames(as.list(e[-1]), dpn)
    v <- suppressWarnings(fc$lpdf(y, dp, list()))
    tc <- tape_check(function(x) {
      fc$lpdf(y, stats::setNames(list(x[1], x[2], x[3]), dpn), list())
    }, e[-1])
    gref <- (seq_len(4) == y)[-1] - sm[-1]
    br <- brms:::dcategorical(y, eta = matrix(e, 1), log = TRUE)
    add(fam = "categorical", m = m, y = y, ref = asNumeric(ref[y]),
        frm = v, tape = tc$v, brms = as.numeric(br),
        e_v = rel(v, asNumeric(ref[y])),
        e_g = max(rel(tc$g, gref)), g_finite = all(is.finite(tc$g)))
  }
  # the expected category probabilities and a draw
  P <- tryCatch(fc$post$mean_fn, error = function(e) NULL)
  s <- tryCatch(fc$sim(stats::setNames(as.list(e[-1]), dpn), list(), 5L),
                error = function(err) conditionMessage(err))
  add(fam = "categorical-sim", m = m, y = NA, ref = NA, frm = NA,
      tape = NA, brms = NA, e_v = NA, e_g = NA,
      g_finite = is.numeric(s) && all(is.finite(s)))
}

# --- multinomial and dirichlet_multinomial -----------------------------
for (dm in c(FALSE, TRUE)) {
  fm <- ns$fam_multinomial_impl(cats, link_phi = if (dm) "log")
  nm <- fm$family
  dpn <- setdiff(fm$dpars, "phi")
  Y <- matrix(c(3, 1, 0, 2), 1)
  phi <- 7
  for (m in ms) {
    e <- eta_of(m)
    lp <- mp_log_softmax(e)
    T <- sum(Y)
    if (!dm) {
      ref <- lgamma(mp(T + 1)) - sum(lgamma(mp(Y + 1))) + sum(mp(Y) * lp)
    } else {
      a <- phi * exp(lp)
      ref <- lgamma(mp(phi)) + lgamma(mp(T + 1)) - lgamma(mp(T + phi)) +
        sum(lgamma(Y + a) - lgamma(a) - lgamma(mp(Y + 1)))
    }
    dp <- stats::setNames(as.list(e[-1]), dpn)
    if (dm) dp$phi <- phi
    v <- suppressWarnings(fm$lpdf(Y, dp, list()))
    tc <- tape_check(function(x) {
      d <- stats::setNames(list(x[1], x[2], x[3]), dpn)
      if (dm) d$phi <- phi
      fm$lpdf(Y, d, list())
    }, e[-1])
    add(fam = nm, m = m, y = NA, ref = asNumeric(ref), frm = v,
        tape = tc$v, brms = NA, e_v = rel(v, asNumeric(ref)), e_g = NA,
        g_finite = all(is.finite(tc$g)))
    mu <- tryCatch(fm$post$mean_fn(dp, list(trials = T)),
                   error = function(err) NA)
    s <- tryCatch(fm$sim(dp, list(trials = rep(T, 5)), 5L),
                  error = function(err) conditionMessage(err))
    add(fam = paste0(nm, "-mean+sim"), m = m, y = NA, ref = NA, frm = NA,
        tape = NA, brms = NA, e_v = NA, e_g = NA,
        g_finite = all(is.finite(as.numeric(mu))) && is.numeric(s) &&
          all(is.finite(s)))
  }
}

# --- dirichlet -----------------------------------------------------------
fd <- ns$fam_dirichlet_impl(cats, 1L)
dpn <- setdiff(fd$dpars, "phi")
Yd <- matrix(c(0.1, 0.2, 0.3, 0.4), 1)
phi <- 7
for (m in ms) {
  e <- eta_of(m)
  lp <- mp_log_softmax(e)
  a <- phi * exp(lp)
  ref <- lgamma(mp(phi)) + sum((a - 1) * log(mp(Yd)) - lgamma(a))
  dp <- c(stats::setNames(as.list(e[-1]), dpn), list(phi = phi))
  v <- suppressWarnings(fd$lpdf(Yd, dp, list()))
  tc <- tape_check(function(x) {
    fd$lpdf(Yd, c(stats::setNames(list(x[1], x[2], x[3]), dpn),
                  list(phi = phi)), list())
  }, e[-1])
  # the reference itself overflows once phi * p underflows to a
  # subnormal: lgamma(a) is then -log(a), finite
  add(fam = "dirichlet", m = m, y = NA, ref = asNumeric(ref), frm = v,
      tape = tc$v, brms = NA, e_v = rel(v, asNumeric(ref)), e_g = NA,
      g_finite = all(is.finite(tc$g)))
  mu <- tryCatch(fd$post$mean_fn(dp, list()), error = function(err) NA)
  s <- tryCatch(fd$sim(dp, list(), 5L), error = function(err) NA)
  add(fam = "dirichlet-mean+sim", m = m, y = NA, ref = NA, frm = NA,
      tape = NA, brms = NA, e_v = NA, e_g = NA,
      g_finite = all(is.finite(as.numeric(mu))) &&
        all(is.finite(as.numeric(s))))
}

res <- do.call(rbind, rows)
options(width = 200)
print(res, digits = 6)
rep_ok <- is.finite(res$ref)
cat("\nSOFTMAX representable", sum(rep_ok), "non-finite frm",
    sum(rep_ok & !is.finite(res$frm)), "non-finite tape",
    sum(rep_ok & !is.finite(res$tape)), "non-finite grad or sim",
    sum(!res$g_finite, na.rm = TRUE), "max rel err",
    format(max(res$e_v, na.rm = TRUE), digits = 3), "max grad rel err",
    format(max(res$e_g, na.rm = TRUE), digits = 3), "\n")
cat("SOFTMAX DONE", arm, "\n")
