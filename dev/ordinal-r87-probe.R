# Lane ordinal, round of 2026-12-03: the ordinal densities where a
# category's probability underflows (brms 2.24.0 #1962, #1192).
#
# For each ordinal family x link, at linear predictors far beyond the
# thresholds, every category is scored four ways:
#   frmtmb's density on doubles (the path logLik() and log_lik() read),
#   its one-step (OSA) density on doubles, the taped density and its
#   derivative in eta, and brms 2.24.0's R-side log_lik_<family>() on a
#   hand-built prep (one draw per eta, one observation),
# against a 256-bit Rmpfr reference written in log space per tail.
#
# Usage: ORD_ARM=before|after Rscript dev/ordinal-r87-probe.R
#   before: frmtmb 0.86.0 from rellib-r25; after: the lane library.
# Output: dev/ordinal-r87-out/probe-<arm>.tsv (every point) and a summary
# on stdout.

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
out_dir <- "dev/ordinal-r87-out"
dir.create(out_dir, showWarnings = FALSE)

PREC <- 256
mp <- function(x) mpfr(x, PREC)
PI <- Const("pi", PREC)

# --- reference: log F and log(1 - F) per link, each from its own tail ---
# Every function takes an mpfr argument. The reference is read at the
# doubles tau_k - eta that frmtmb and brms both form, so a threshold gap
# that the double subtraction loses (eta = 1e16) is lost for it too.
mp_log_inv_logit <- function(c) {
  if (c < 0) c - log1p(exp(c)) else -log1p(exp(-c))
}
mp_logF <- function(X, link) {
  switch(link,
    logit = mp_log_inv_logit(X),
    probit_approx = mp_log_inv_logit(0.07056 * X^3 + 1.5976 * X),
    probit = {
      if (X < -100) {
        # the Mills-ratio series, 40 terms: below 1e-100 relative here
        z <- 1 / X^2
        s <- mp(0)
        term <- mp(1)
        for (k in 1:40) {
          term <- -term * (2 * k - 1) * z
          s <- s + term
        }
        -X^2 / 2 - log(-X) - 0.5 * log(2 * PI) + log1p(s)
      } else if (X > 100) {
        log1p(-exp(mp_logF(-X, "probit")))
      } else {
        log(pnorm(X))
      }
    },
    cloglog = if (X < -1000) X else log(-expm1(-exp(X))),
    cauchit = log(0.5 + atan(X) / PI),
    softit = {
      if (X < -1000) X else {
        s <- if (X > 1000) X + exp(-X) else log1p(exp(X))
        log(s) - log1p(s)
      }
    })
}
mp_logS <- function(X, link) {
  switch(link,
    cloglog = -exp(X),
    softit = {
      s <- if (X > 1000) X + exp(-X) else log1p(exp(X))
      -log1p(s)
    },
    # the other four are symmetric about 0
    mp_logF(-X, link))
}
mp_log1m_exp <- function(d) log(-expm1(d))
mp_log_softmax <- function(p, y) {
  m <- p[[1]]
  for (k in seq_along(p)) if (p[[k]] > m) m <- p[[k]]
  s <- mp(0)
  for (k in seq_along(p)) s <- s + exp(p[[k]] - m)
  p[[y]] - m - log(s)
}

# log P(Y = y), disc 1, in Rmpfr, from M[[k]] = tau_k - eta (a list of
# mpfr scalars)
mp_lp <- function(fam, link, M, y, hu) {
  K1 <- length(M)
  if (fam == "hurdle_cumulative") {
    if (y == 0) return(log(mp(hu)))
    return(log1p(-mp(hu)) + mp_lp("cumulative", link, M, y, hu))
  }
  if (fam == "cumulative") {
    if (y == 1) return(mp_logF(M[[1]], link))
    if (y == K1 + 1) return(mp_logS(M[[K1]], link))
    a <- M[[y]]
    b <- M[[y - 1]]
    lFb <- mp_logF(b, link)
    if (lFb < log(mp(0.5))) {
      lFa <- mp_logF(a, link)
      return(lFa + mp_log1m_exp(lFb - lFa))
    }
    lSb <- mp_logS(b, link)
    return(lSb + mp_log1m_exp(mp_logS(a, link) - lSb))
  }
  if (fam %in% c("sratio", "cratio")) {
    out <- mp(0)
    for (j in seq_len(min(y - 1, K1))) {
      out <- out + if (fam == "sratio") mp_logS(M[[j]], link) else
        mp_logF(-M[[j]], link)
    }
    if (y <= K1) {
      out <- out + if (fam == "sratio") mp_logF(M[[y]], link) else
        mp_logS(-M[[y]], link)
    }
    return(out)
  }
  # acat, read at x_j = eta - tau_j = -M[[j]]
  p <- vector("list", K1 + 1)
  if (link == "logit") {
    p[[1]] <- mp(0)
    for (k in seq_len(K1)) p[[k + 1]] <- p[[k]] - M[[k]]
  } else {
    lq <- lapply(M, function(m) mp_logF(-m, link))
    l1 <- lapply(M, function(m) mp_logS(-m, link))
    for (k in seq_len(K1 + 1)) {
      s <- mp(0)
      for (j in seq_len(K1)) s <- s + if (j < k) lq[[j]] else l1[[j]]
      p[[k]] <- s
    }
  }
  mp_log_softmax(p, y)
}

mp_M <- function(eta, tau) lapply(tau - eta, mp)
# the derivative in eta, a central difference at 256 bits: raising eta
# by h lowers every tau_k - eta by h
mp_dlp <- function(fam, link, eta, y, tau, hu) {
  M <- mp_M(eta, tau)
  h <- mp(1e-25) * max(1, abs(eta))
  (mp_lp(fam, link, lapply(M, function(m) m - h), y, hu) -
     mp_lp(fam, link, lapply(M, function(m) m + h), y, hu)) / (2 * h)
}

# --- brms 2.24.0's R-side log_lik on a hand-built prep -----------------
brms_ll <- function(fam, link, eta, y, tau, hu) {
  nd <- length(eta)
  prep <- structure(list(
    dpars = list(mu = matrix(eta, nd, 1), disc = matrix(1, nd, 1),
                 hu = matrix(hu, nd, 1)),
    thres = list(thres = matrix(tau, nd, length(tau), byrow = TRUE)),
    data = list(Y = y), family = list(link = link), ndraws = nd),
    class = "brmsprep")
  f <- get(paste0("log_lik_", fam), asNamespace("brms"))
  tryCatch(suppressWarnings(as.numeric(f(1, prep))), error = function(e) {
    rep(NA_real_, nd)
  })
}

# --- frmtmb ------------------------------------------------------------
ns <- asNamespace("frmtmb")
osa_cls <- methods::getClass("osa", where = asNamespace("RTMB"))
frm_parts <- function(fam, link, tau) {
  ff <- get(fam, ns)(link = link)
  ordered <- fam %in% c("cumulative", "hurdle_cumulative")
  list(ff = ff, raw = ns$ord_raw_from_tau(tau, ordered))
}
frm_ll <- function(p, eta, y, hu) {
  suppressWarnings(as.numeric(
    p$ff$lpdf(rep(y, length(eta)), list(mu = eta, hu = hu), list(),
              list(tau_raw = p$raw))))
}
frm_osa <- function(p, eta, y, hu) {
  n <- length(eta)
  ov <- methods::new(osa_cls, x = rep(as.numeric(y), n),
                     keep = matrix(1, n, 1))
  tryCatch(suppressWarnings(as.numeric(
    p$ff$lpdf(ov, list(mu = eta, hu = hu), list(),
              list(tau_raw = p$raw)))),
    error = function(e) rep(NA_real_, n))
}
frm_tape <- function(p, eta, y, hu) {
  f <- function(e) {
    p$ff$lpdf(rep(y, length(eta)), list(mu = e, hu = hu), list(),
              list(tau_raw = p$raw))
  }
  tp <- RTMB::MakeTape(f, eta)
  list(v = as.numeric(tp(eta)), g = diag(as.matrix(tp$jacobian(eta))))
}

# --- the grid ------------------------------------------------------------
tau <- c(-1, 0.5, 2)
hu <- 0.3
etas <- c(-1e16, -1e8, -1e4, -1000, -200, -60, -40, -20, 0, 20, 40, 60,
          200, 1000, 1e4, 1e8, 1e16)
fams <- c("cumulative", "sratio", "cratio", "acat", "hurdle_cumulative")
rows <- list()
for (fam in fams) {
  for (link in ns$brms_mu_links[[fam]]) {
    p <- frm_parts(fam, link, tau)
    ys <- if (fam == "hurdle_cumulative") 0:4 else 1:4
    for (y in ys) {
      v <- frm_ll(p, etas, y, hu)
      vo <- frm_osa(p, etas, y, hu)
      tp <- frm_tape(p, etas, y, hu)
      vb <- brms_ll(fam, link, etas, y, tau, hu)
      for (i in seq_along(etas)) {
        e <- etas[i]
        r <- mp_lp(fam, link, mp_M(e, tau), y, hu)
        dr <- mp_dlp(fam, link, e, y, tau, hu)
        rows[[length(rows) + 1L]] <- data.frame(
          fam = fam, link = link, y = y, eta = e,
          ref = asNumeric(r), dref = asNumeric(dr),
          frm = v[i], osa = vo[i], tape = tp$v[i], grad = tp$g[i],
          brms = vb[i])
      }
    }
  }
}
res <- do.call(rbind, rows)
utils::write.table(res, file.path(out_dir, paste0("probe-", arm, ".tsv")),
                   sep = "\t", row.names = FALSE, quote = FALSE)

# --- summary -------------------------------------------------------------
# relative error against the reference, with |ref| < 1 read absolutely;
# a non-finite reference matched by the same non-finite value is 0
rel <- function(v, r) {
  out <- ifelse(is.finite(v) & is.finite(r),
                abs(v - r) / pmax(1, abs(r)), NA_real_)
  out[!is.finite(r) & !is.na(v) & v == r] <- 0
  out
}
res$e_frm <- rel(res$frm, res$ref)
res$e_osa <- rel(res$osa, res$ref)
res$e_tape <- rel(res$tape, res$ref)
res$e_grad <- rel(res$grad, res$dref)
res$e_brms <- rel(res$brms, res$ref)
rep_ok <- is.finite(res$ref)
drep_ok <- is.finite(res$dref)
cat(sprintf("points %d, representable %d, derivative representable %d\n",
            nrow(res), sum(rep_ok), sum(drep_ok)))
mx <- function(v) suppressWarnings(max(v, na.rm = TRUE))
summ <- do.call(rbind, lapply(split(res, paste(res$fam, res$link)),
                              function(d) {
  ok <- is.finite(d$ref)
  dok <- is.finite(d$dref)
  data.frame(
    fam = d$fam[1], link = d$link[1], n = nrow(d), rep = sum(ok),
    nf_frm = sum(ok & !is.finite(d$frm)),
    nf_osa = sum(ok & !is.finite(d$osa)),
    nf_tape = sum(ok & !is.finite(d$tape)),
    nf_grad = sum(dok & !is.finite(d$grad)),
    nf_brms = sum(ok & !is.finite(d$brms)),
    max_frm = mx(d$e_frm), max_osa = mx(d$e_osa), max_tape = mx(d$e_tape),
    max_grad = mx(d$e_grad[dok]), max_brms = mx(d$e_brms))
}))
rownames(summ) <- NULL
options(width = 200)
cat("\nnf_* = non-finite where the reference is finite; max_* = max ",
    "relative error (|ref| < 1 absolute)\n", sep = "")
print(summ, digits = 3)
cat("\nTOTAL nf_frm", sum(summ$nf_frm), "nf_osa", sum(summ$nf_osa),
    "nf_tape", sum(summ$nf_tape), "nf_grad", sum(summ$nf_grad),
    "nf_brms", sum(summ$nf_brms), "\n")
cat("\nworst points (frm, tape or grad non-finite, or error > 1e-8):\n")
w <- res[(rep_ok & (!is.finite(res$frm) | !is.finite(res$tape))) |
           (drep_ok & !is.finite(res$grad)) |
           (!is.na(res$e_frm) & res$e_frm > 1e-8) |
           (drep_ok & !is.na(res$e_grad) & res$e_grad > 1e-8), ]
cat("count", nrow(w), "\n")
print(utils::head(w[, c("fam", "link", "y", "eta", "ref", "frm", "osa",
                        "tape", "dref", "grad", "brms")], 300),
      digits = 6)
# --- one tape over every category at once --------------------------------
# A fit tapes rows of every category together, so a term masked off on
# one row must not reach the gradient of the sum. Rows y = 1..K (0..K for
# the hurdle) at one eta; the reference is the sum of the categories'
# derivatives, compared only where every category's own value and
# derivative are representable.
cat("\none tape over every category (sum of rows), gradient in eta:\n")
mrows <- list()
for (fam in fams) {
  for (link in ns$brms_mu_links[[fam]]) {
    p <- frm_parts(fam, link, tau)
    ys <- if (fam == "hurdle_cumulative") 0:4 else 1:4
    for (e in etas) {
      d <- res[res$fam == fam & res$link == link & res$eta == e, ]
      ok <- all(is.finite(d$ref)) && all(is.finite(d$dref))
      f <- function(x) {
        sum(p$ff$lpdf(ys, list(mu = x + numeric(length(ys)), hu = hu),
                      list(), list(tau_raw = p$raw)))
      }
      tp <- RTMB::MakeTape(f, e)
      mrows[[length(mrows) + 1L]] <- data.frame(
        fam = fam, link = link, eta = e, ok = ok,
        v = as.numeric(tp(e)), g = as.numeric(tp$jacobian(e)),
        ref = sum(d$ref), dref = sum(d$dref))
    }
  }
}
mres <- do.call(rbind, mrows)
mres$bad_v <- mres$ok & !is.finite(mres$v)
mres$bad_g <- mres$ok & !is.finite(mres$g)
mres$e_g <- ifelse(mres$ok & is.finite(mres$g),
                   abs(mres$g - mres$dref) / pmax(1, abs(mres$dref)), NA)
cat("MULTI points", nrow(mres), "all-representable", sum(mres$ok),
    "non-finite value", sum(mres$bad_v), "non-finite gradient",
    sum(mres$bad_g), "max grad rel err",
    format(mx(mres$e_g), digits = 3), "\n")
print(mres[mres$bad_v | mres$bad_g | (!is.na(mres$e_g) & mres$e_g > 1e-8),
           c("fam", "link", "eta", "v", "ref", "g", "dref")], digits = 6)
cat("PROBE DONE", arm, "\n")
