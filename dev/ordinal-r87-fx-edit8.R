# Lane ordinal, fix round 1 (review finding 3): cloglog's ordinal clamp
# at 500, where every eta's rounding stays below 709.78.
f <- "C:/Users/adf44/source/r/frmtmb-wt-ordinal/R/links.R"
s <- paste(readLines(f), collapse = "\n")
a <- "    # The ordinal families' log odds: also read at 700 above and
    # continued with slope one. Past 709.78 exp(eta) overflows, and an
    # infinite log odds gave the derivative of log F, which is 0 there,
    # as 0 * Inf = NaN: a certain category, cumulative(\"cloglog\") at
    # y = 1 and eta = -1000, had a NaN gradient and, through the masked
    # form of the density, a NaN value (dev/ordinal-r87-probe.R). At 700
    # rather than 709.78 because the reverse sweep forms products of
    # exp(eta) with its own adjoints, which overflowed from 709.4
    # (the review's dev/reviews/ordinal-rv-cll.R). So log(1 - F) =
    # -exp(eta) is exact down to -1.0e304 and a finite stand-in below.
    # The clamp lands within half an ulp of eta of 700, so it holds to
    # an eta of 1.4e17, where that ulp passes the 9 left before exp()
    # overflows. Kept off logit_eta because the binomial-type densities
    # gain nothing from it and would pay for it on every row
    # (dev/ordinal-r87-fx-prof2.R).
    ord_logit_eta = function(eta) {
      lo <- -40
      hi <- 700"
b <- "    # The ordinal families' log odds: also read at 500 above and
    # continued with slope one. Past 709.78 exp(eta) overflows, and an
    # infinite log odds gave the derivative of log F, which is 0 there,
    # as 0 * Inf = NaN: a certain category, cumulative(\"cloglog\") at
    # y = 1 and eta = -1000, had a NaN gradient (dev/ordinal-r87-probe.R).
    # Below 709.78 too, because the reverse sweep forms products of
    # exp(eta) with its own adjoints, which overflowed from 709.4 (the
    # review's dev/reviews/ordinal-rv-cll.R). And at 500 because the
    # clamp lands on the multiple of eta's ulp nearest its bound: from
    # 500 that is below 709.78 for every eta, where from 700 it is 768
    # at eta near 2^60. So log(1 - F) = -exp(eta) is exact down to
    # -1.4e217, and a finite stand-in below, where the derivative of a
    # certain category is 0 as it should be. Kept off logit_eta because
    # the binomial-type densities gain nothing from it and would pay for
    # it on every row (dev/ordinal-r87-fx-prof2.R).
    ord_logit_eta = function(eta) {
      lo <- -40
      hi <- 500"
stopifnot(length(gregexpr(a, s, fixed = TRUE)[[1]]) == 1,
          gregexpr(a, s, fixed = TRUE)[[1]][1] > 0)
writeLines(strsplit(sub(a, b, s, fixed = TRUE), "\n")[[1]], f)
cat("EDIT8 DONE\n")
