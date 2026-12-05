# Lane ordinal, fix round 1 (review finding 2): probit's logit_eta back
# to the 0.86.0 form, which the binomial-type densities read; the tail's
# log term goes to ord_logit_eta, which only the ordinal families read.
f <- "C:/Users/adf44/source/r/frmtmb-wt-ordinal/R/links.R"
s <- paste(readLines(f), collapse = "\n")
r <- function(s, a, b) {
  stopifnot(length(gregexpr(a, s, fixed = TRUE)[[1]]) == 1,
            gregexpr(a, s, fixed = TRUE)[[1]][1] > 0)
  sub(a, b, s, fixed = TRUE)
}
s <- r(s, "    # the log(pnorm()) form, through its error of up to 4.3e-12.
    #
    # The continuation is the tail's asymptotic (Mills ratio) series,
    # log pnorm(-a) = -a^2 / 2 - log(a) - log(2 pi) / 2 + log1p(s(a)),
    # from a = 1000 on, written as its change from 1000: the quadratic
    # and the log term. The leading quadratic alone, without log(a /
    # 1000), was 2.3 off at eta = 1e4 (4.6e-8 relative), and its
    # derivative 1e-6 off at 1000 (dev/ordinal-r87-probe.R); brms
    # 2.24.0's log_Phi() reads the same series. The rest, s(a) - s(1000)
    # with s(a) = -1 / a^2 + 3 / a^4 - ..., is under 1e-6 in value
    # (2e-12 relative) and is left out: each operation here is taped on
    # every row of every fit with the link, inside 1000 as well.
    # sign() rather than e / cap: the tape's derivative of the clamped e
    # is 0 only to rounding, 2e-17, and times the quadratic that put
    # 1e-4 into the derivative at eta = 1e16.
    logit_eta = function(eta) {", "    # the log(pnorm()) form, through its error of up to 4.3e-12.
    logit_eta = function(eta) {
      cap <- 1000
      e <- eta - 0.5 * ((eta - cap) + abs(eta - cap))
      e <- e + 0.5 * ((-cap - e) + abs(-cap - e))
      RTMB::pnorm(e, log.p = TRUE) - RTMB::pnorm(-e, log.p = TRUE) +
        0.5 * (eta - e) * (eta + e) * e / cap
    },
    # The ordinal families' log odds continues past 1000 with the tail's
    # asymptotic (Mills ratio) series, log pnorm(-a) = -a^2 / 2 - log(a)
    # - log(2 pi) / 2 + log1p(s(a)), written as its change from 1000:
    # the quadratic and the log term. The quadratic alone, logit_eta's,
    # is 2.3 off at eta = 1e4 (4.6e-8 relative), and its derivative 1e-6
    # off at 1000 (dev/ordinal-r87-probe.R); brms 2.24.0's log_Phi()
    # reads the same series. The rest, s(a) - s(1000) with
    # s(a) = -1 / a^2 + 3 / a^4 - ..., is under 1e-6 in value (2e-12
    # relative) and is left out. It is kept off logit_eta because the
    # binomial-type densities would pay for it on every row
    # (dev/ordinal-r87-fx-prof2.R). sign() rather than e / cap: the
    # tape's derivative of the clamped e is 0 only to rounding, 2e-17,
    # and times the quadratic that put 1e-4 into the derivative at
    # eta = 1e16.
    ord_logit_eta = function(eta) {")
writeLines(strsplit(s, "\n")[[1]], f)
cat("EDIT14 DONE\n")
