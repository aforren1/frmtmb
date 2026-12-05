# Lane ordinal, fix round 2: cauchit's ordinal densities through atan2().
# The links carry the pieces a cumulative category needs
# (ord_cum_pieces()); cauchit's read a category as one angle,
# atan2(gap, 1 + a b) / pi, and each tail as atan2(1, -+x) / pi.
rep1 <- function(f, a, b) {
  s <- paste(readLines(f), collapse = "\n")
  hits <- gregexpr(a, s, fixed = TRUE)[[1]]
  if (length(hits) != 1L || hits[1] < 0) {
    stop("not exactly one match in ", basename(f), ": ", substr(a, 1, 70))
  }
  writeLines(strsplit(sub(a, b, s, fixed = TRUE), "\n")[[1]], f)
}
W <- "C:/Users/adf44/source/r/frmtmb-wt-ordinal/"
FA <- paste0(W, "R/families.R")
LI <- paste0(W, "R/links.R")
TH <- paste0(W, "R/thres.R")

# --- links: cauchit ----------------------------------------------------
rep1(LI, "    # The ordinal families' log odds. F(eta) = 2 atan(v) / pi with
    # v = exp(asinh(eta)), and 1 - F(eta) = 2 atan(1 / v) / pi. v is
    # eta + sqrt(1 + eta^2) without that sum's cancellation below zero,
    # so each tail is read directly, as brms 2.24.0's log_inv_cauchit()
    # reads them through atan2(). It is ord_logit_eta and not logit_eta
    # because only a difference of two values needs it: one value keeps
    # 8 digits to 3.2e9 through the plain form, which costs one atan
    # where this costs six transcendental operations
    # (dev/ordinal-r87-fx-prof2.R).
    ord_logit_eta = function(eta) {
      v <- exp(asinh(eta))
      log(atan(v)) - log(atan(1 / v))
    }
  ),", "    # The ordinal families read the Cauchy distribution through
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
    # A category then costs one atan2 and one log, against two atan and
    # one log for the plain difference of CDF values, which loses a
    # category from |eta| = 1e8 (dev/ordinal-r87-fx2-cauchy.R). These
    # are ord_* fields, not logit_eta: one probability keeps 8 digits to
    # 3.2e9 through the plain form, so the binomial-type densities keep
    # it.
    ord_logit_eta = function(eta) log(atan2(1, -eta)) - log(atan2(1, eta)),
    ord_lF = function(eta) log(atan2(1, -eta)) - log(pi),
    ord_l1mF = function(eta) log(atan2(1, eta)) - log(pi),
    ord_log_gap = function(a, b, g) log(atan2(g, 1 + a * b)) - log(pi)
  ),")

# --- families: the pieces, and their use -------------------------------
rep1(FA, "ord_cumulative_logpmf <- function(y, eta, tau, lk, disc = 1, cs = NULL,
                                  gap_floor = FALSE) {
  \"[<-\" <- RTMB::ADoverload(\"[<-\")
  n <- length(y)
  if (length(eta) < n) eta <- eta + numeric(n)
  if (length(disc) < n) disc <- disc + numeric(n)
  q <- ord_q(lk)
  K1 <- length(tau)
  out <- 0 * eta
  for (k in seq_len(K1 + 1L)) {
    rows <- which(y == k)
    if (!length(rows)) next
    out[rows] <- ord_cum_cat_lp(k, rows, eta, tau, cs, q, disc, K1,
                                gap_floor)
  }
  out
}", "ord_cumulative_logpmf <- function(y, eta, tau, lk, disc = 1, cs = NULL,
                                  gap_floor = FALSE) {
  \"[<-\" <- RTMB::ADoverload(\"[<-\")
  n <- length(y)
  if (length(eta) < n) eta <- eta + numeric(n)
  if (length(disc) < n) disc <- disc + numeric(n)
  pc <- ord_cum_pieces(lk)
  K1 <- length(tau)
  out <- 0 * eta
  for (k in seq_len(K1 + 1L)) {
    rows <- which(y == k)
    if (!length(rows)) next
    out[rows] <- ord_cum_cat_lp(k, rows, eta, tau, cs, pc, disc, K1,
                                gap_floor)
  }
  out
}

#' The three pieces a cumulative category is made of, for the link
#' `lk`: `lF(x)` and `l1mF(x)`, the log of F and of 1 - F at one
#' threshold, for the first and the last category, and
#' `mid(xa, xb, g, gap_floor, crossable)`, an interior category's log
#' probability from its upper and lower arguments and their gap
#' `g = xa - xb`, formed from the thresholds themselves.
#'
#' A link with `ord_log_gap` (cauchit) reads a category through it and
#' its tails through `ord_lF` and `ord_l1mF`; every other link through
#' its log odds `ord_q()` (`ord_log_interior()`), which never reads `g`,
#' so `g` is not formed on the tape for it.
#'
#' `gap_floor` holds a category of an ordinal mixture away from an
#' exact zero. `crossable` (the `cs()` case) makes a touch undefined
#' instead (`ord_touch_nan()`); see `ord_cum_cat_lp()`.
#'
#' @noRd
ord_cum_pieces <- function(lk) {
  gf <- lk[[\"ord_log_gap\"]]
  if (!is.null(gf)) {
    return(list(lF = lk[[\"ord_lF\"]], l1mF = lk[[\"ord_l1mF\"]],
                mid = function(xa, xb, g, gap_floor, crossable) {
                  if (gap_floor && !crossable && !ord_gap_exact(g)) {
                    g <- ord_gap_lo + 0.5 * ((g - ord_gap_lo) +
                                               abs(g - ord_gap_lo))
                  }
                  v <- gf(xa, xb, g)
                  if (gap_floor && crossable) v + ord_touch_nan(g) else v
                }))
  }
  q <- ord_q(lk)
  list(lF = function(x) log_inv_logit(q(x)),
       l1mF = function(x) log1m_inv_logit(q(x)),
       mid = function(xa, xb, g, gap_floor, crossable) {
         a <- q(xa)
         b <- q(xb)
         if (!crossable) return(ord_log_interior(a, b, gap_floor))
         v <- RTMB::logspace_sub(-b, -a) + log_inv_logit(a) +
           log_inv_logit(b)
         if (gap_floor) v + ord_touch_nan(a - b) else v
       })
}")
rep1(FA, "ord_cum_cat_lp <- function(k, rows, eta, tau, cs, q, disc, K1, gap_floor) {
  e <- eta[rows]
  dk <- disc[rows]
  th <- function(j) if (is.null(cs)) tau[j] else tau[j] - cs[rows, j]
  if (k == 1L) return(log_inv_logit(q(dk * (th(1L) - e))))
  if (k == K1 + 1L) return(log1m_inv_logit(q(dk * (th(K1) - e))))
  a <- q(dk * (th(k) - e))
  b <- q(dk * (th(k - 1L) - e))
  if (is.null(cs)) return(ord_log_interior(a, b, gap_floor))
  v <- RTMB::logspace_sub(-b, -a) + log_inv_logit(a) + log_inv_logit(b)
  if (gap_floor) v + ord_touch_nan(a - b) else v
}", "ord_cum_cat_lp <- function(k, rows, eta, tau, cs, pc, disc, K1, gap_floor) {
  e <- eta[rows]
  dk <- disc[rows]
  th <- function(j) if (is.null(cs)) tau[j] else tau[j] - cs[rows, j]
  if (k == 1L) return(pc$lF(dk * (th(1L) - e)))
  if (k == K1 + 1L) return(pc$l1mF(dk * (th(K1) - e)))
  # the gap is a promise: only a link that reads it forms it
  pc$mid(dk * (th(k) - e), dk * (th(k - 1L) - e),
         dk * (th(k) - th(k - 1L)), gap_floor, !is.null(cs))
}")
rep1(FA, "#' `log P(Y = k)` of a cumulative model on the rows `rows`, from the
#' log-odds form `q` of its link, with the `cs()` offsets `cs` (or
#' `NULL`) taken off each row's thresholds.", "#' `log P(Y = k)` of a cumulative model on the rows `rows`, from the
#' pieces `pc` of its link (`ord_cum_pieces()`), with the `cs()` offsets
#' `cs` (or `NULL`) taken off each row's thresholds. Below, `q` is the
#' log-odds form the pieces of every link but the cauchit read.")
rep1(FA, "ord_log_cdf_pair <- function(lk) {
  q <- ord_q(lk)
  list(", "ord_log_cdf_pair <- function(lk) {
  if (!is.null(lk[[\"ord_lF\"]])) {
    return(list(lF = lk[[\"ord_lF\"]], l1mF = lk[[\"ord_l1mF\"]]))
  }
  q <- ord_q(lk)
  list(")
rep1(FA, "#' The log hazard pair an ordinal family's densities read, from the
#' link's log odds `ord_q()`.", "#' The log hazard pair an ordinal family's densities read: the link's
#' own `ord_lF` and `ord_l1mF` where it has them (cauchit, each tail
#' through atan2()), otherwise from its log odds `ord_q()`.")
rep1(FA, "#' cauchit, cloglog and probit carry a form for the ordinal families
#' only, so the binomial-type densities, whose `robust_logit()` reads
#' `logit_eta`, do not pay for it on every row. cauchit's plain round
#' trip holds eight digits to |eta| = 3.2e9 for one probability; an
#' ordinal category, a difference of two, is lost from 1e8. cloglog's
#' upper clamp makes a certain category's derivative 0 rather than
#' NaN, and probit's reads the tail's log term past 1000
#' (dev/ordinal-r87-fx-prof2.R has the cost per row).", "#' cauchit, cloglog and probit carry a form for the ordinal families
#' only, so the binomial-type densities, whose `robust_logit()` reads
#' `logit_eta`, do not pay for it on every row. cauchit's plain round
#' trip holds eight digits to |eta| = 3.2e9 for one probability; an
#' ordinal category, a difference of two, is lost from 1e8. cloglog's
#' upper clamp makes a certain category's derivative 0 rather than
#' NaN, and probit's reads the tail's log term past 1000
#' (dev/ordinal-r87-fx-prof2.R has the cost per row). cauchit's
#' cumulative categories and sequential hazards do not go through the
#' log odds at all (`ord_cum_pieces()`, `ord_log_cdf_pair()`).")

# --- thres: the grouped cumulative reads the same pieces ---------------
rep1(TH, "thres_lpdf_cumulative <- function(y, eta, tau, s, nk, q, disc,
                                  gap_floor = FALSE) {
  \"[<-\" <- RTMB::ADoverload(\"[<-\")
  # each end category on its own rows, as ord_cumulative_logpmf() forms
  # them: a masked term that is not finite made the row NaN on doubles
  out <- 0 * eta
  r1 <- which(y == 1)
  if (length(r1)) {
    out[r1] <- log_inv_logit(q(disc[r1] * (tau[s[r1]] - eta[r1])))
  }
  rK <- which(y == nk + 1)
  if (length(rK)) {
    out[rK] <- log1m_inv_logit(q(disc[rK] *
                                   (tau[s[rK] + nk[rK] - 1L] - eta[rK])))
  }
  # the interior categories only on the rows that have one, so no row
  # evaluates a threshold pair outside its own slice
  rm <- which(y > 1 & y <= nk)
  if (length(rm)) {
    a <- q(disc[rm] * (tau[s[rm] + y[rm] - 1L] - eta[rm]))
    b <- q(disc[rm] * (tau[s[rm] + y[rm] - 2L] - eta[rm]))
    # written out in its old order when off, so a plain fit's tape is
    # the same to the bit
    out[rm] <- if (gap_floor) {
      out[rm] + ord_log_interior(a, b, TRUE)
    } else {
      out[rm] + RTMB::logspace_sub(-b, -a) +
        log_inv_logit(a) + log_inv_logit(b)
    }
  }
  out
}", "thres_lpdf_cumulative <- function(y, eta, tau, s, nk, pc, disc,
                                  gap_floor = FALSE) {
  \"[<-\" <- RTMB::ADoverload(\"[<-\")
  # each end category on its own rows, as ord_cumulative_logpmf() forms
  # them: a masked term that is not finite made the row NaN on doubles
  out <- 0 * eta
  r1 <- which(y == 1)
  if (length(r1)) {
    out[r1] <- pc$lF(disc[r1] * (tau[s[r1]] - eta[r1]))
  }
  rK <- which(y == nk + 1)
  if (length(rK)) {
    out[rK] <- pc$l1mF(disc[rK] * (tau[s[rK] + nk[rK] - 1L] - eta[rK]))
  }
  # the interior categories only on the rows that have one, so no row
  # evaluates a threshold pair outside its own slice
  rm <- which(y > 1 & y <= nk)
  if (length(rm)) {
    up <- tau[s[rm] + y[rm] - 1L]
    lo <- tau[s[rm] + y[rm] - 2L]
    out[rm] <- out[rm] + pc$mid(disc[rm] * (up - eta[rm]),
                                disc[rm] * (lo - eta[rm]),
                                disc[rm] * (up - lo), gap_floor, FALSE)
  }
  out
}")
rep1(TH, "  q <- ord_q(link)
  lg <- ord_log_cdf_pair(link)", "  pc <- ord_cum_pieces(link)
  lg <- ord_log_cdf_pair(link)")
rep1(TH, "      cumulative = thres_lpdf_cumulative(y, eta, tau, s, nk, q, disc,",
         "      cumulative = thres_lpdf_cumulative(y, eta, tau, s, nk, pc, disc,")
rep1(TH, "#' Grouped cumulative: `F(disc (tau_y - eta)) - F(disc (tau_{y-1} -
#' eta))` on the row's own slice, in log space through the link's log
#' odds `q`, like `fam_cumulative()`.", "#' Grouped cumulative: `F(disc (tau_y - eta)) - F(disc (tau_{y-1} -
#' eta))` on the row's own slice, from the link's pieces `pc`
#' (`ord_cum_pieces()`), like `fam_cumulative()`.")
cat("FX2 EDIT1 DONE\n")
