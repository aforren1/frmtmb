# Lane ordinal, fix round 1 (review findings 4 and 9): the dirichlet
# pair forms alpha as phi * exp(lp), and log(alpha) apart; ord_q()'s doc.
r <- function(s, a, b) {
  stopifnot(length(gregexpr(a, s, fixed = TRUE)[[1]]) == 1,
            gregexpr(a, s, fixed = TRUE)[[1]][1] > 0)
  sub(a, b, s, fixed = TRUE)
}
f <- "C:/Users/adf44/source/r/frmtmb-wt-ordinal/R/families-simplex.R"
s <- paste(readLines(f), collapse = "\n")
s <- r(s, "        # lgamma(a) as lgamma(1 + a) - log(a), with log(a) taken from the
        # log probability: a category whose softmax underflows has a = 0
        # and lgamma(0) = Inf, which made the density -Inf from a
        # predictor gap of about 745, where it is an ordinary -2098 at 1400
        # (dev/ordinal-r87-softmax.R)
        la <- lphi + lp
        a <- exp(la)", "        # lgamma(a) as lgamma(1 + a) - log(a), with log(a) taken from the
        # log probability: a category whose softmax underflows has a = 0,
        # and lgamma(0) = Inf made the density -Inf from a predictor gap
        # of about 745 (dev/ordinal-r87-softmax.R). a itself is phi times
        # the probability, as before: exp(log(phi) + lp) carries the ulp
        # of log(phi) into a, 1.2e-9 relative at phi = e^12 (the review's
        # dev/reviews/ordinal-rv-dm.R)
        la <- lphi + lp
        a <- phi * exp(lp)")
writeLines(strsplit(s, "\n")[[1]], f)
f <- "C:/Users/adf44/source/r/frmtmb-wt-ordinal/R/families.R"
s <- paste(readLines(f), collapse = "\n")
s <- r(s, "      la <- lphi + (if (is.na(j)) -lden else dpars[[dpn[j]]] - lden)
      a <- exp(la)", "      lp <- if (is.na(j)) -lden else dpars[[dpn[j]]] - lden
      la <- lphi + lp
      a <- phi * exp(lp)")
s <- r(s, "#' The log-odds form an ordinal family reads its thresholds through: the
#' link's `ord_logit_eta` where it has one, otherwise its `logit_eta`.
#' Every link `ord_link()` admits has one of the two.
#'
#' cauchit carries its exact log odds as `ord_logit_eta` only, so the
#' binomial-type densities, whose `robust_logit()` reads `logit_eta`,
#' keep the plain round trip: it holds eight digits to |eta| = 3.2e9 for
#' one probability, and the tail form costs six transcendental
#' operations a row (dev/ordinal-r87-fx-prof.R). An ordinal category is
#' a difference of two such probabilities, which the plain form loses
#' from |eta| = 1e8.", "#' The log-odds form an ordinal family reads its thresholds through: the
#' link's `ord_logit_eta` where it has one, otherwise its `logit_eta`.
#' Every link `ord_link()` admits has one of the two.
#'
#' cauchit and cloglog carry a form for the ordinal families only, so
#' the binomial-type densities, whose `robust_logit()` reads
#' `logit_eta`, do not pay for it on every row. cauchit's plain round
#' trip holds eight digits to |eta| = 3.2e9 for one probability; an
#' ordinal category, a difference of two, is lost from 1e8. cloglog's
#' upper clamp makes a certain category's derivative 0 rather than NaN
#' (dev/ordinal-r87-fx-prof2.R has the cost per row).")
writeLines(strsplit(s, "\n")[[1]], f)
cat("EDIT6 DONE\n")
