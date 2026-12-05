# Lane ordinal, fix round 1 (review finding 9): provenance out of code
# and test comments, the why stated instead.
r <- function(f, a, b) {
  s <- paste(readLines(f), collapse = "\n")
  stopifnot(length(gregexpr(a, s, fixed = TRUE)[[1]]) == 1,
            gregexpr(a, s, fixed = TRUE)[[1]][1] > 0)
  writeLines(strsplit(sub(a, b, s, fixed = TRUE), "\n")[[1]], f)
}
W <- "C:/Users/adf44/source/r/frmtmb-wt-ordinal/"
r(paste0(W, "R/families.R"), "#' term masked by a 0 is still evaluated, and where it is not finite
#' the mask's `0 * -Inf` makes the row NaN on doubles: through 0.86.0
#' the cloglog log-probability of continuing was `-Inf` past
#' eta = 709.8, and sratio(\"cloglog\") at y = 1 and eta = -1000 read NaN
#' where its log-probability is 0 (dev/ordinal-r87-probe.R). Each row
#' adds the same terms in the same order as the masked sum did, so a
#' finite value is the same to the bit.", "#' term masked by a 0 is still evaluated, and where it is not finite
#' the mask's `0 * -Inf` makes the row NaN on doubles: a log probability
#' of continuing that is not a double (cloglog's, -exp(eta), past
#' eta = 709.8) made sratio(\"cloglog\") at y = 1 and eta = -1000 NaN
#' where its log probability is 0 (dev/ordinal-r87-probe.R). Each row
#' adds the same terms in the same order as the masked sum, so a finite
#' value is the same to the bit.")
r(paste0(W, "R/families.R"), "      # log(a): once a underflows to 0, the shift from a itself was
      # -Inf where the density is an ordinary -2136 (a predictor gap of
      # about 745, dev/ordinal-r87-softmax.R). A count of 0 adds 0.", "      # log(a): once a underflows to 0, from a predictor gap of about
      # 745, the shift from a itself is -Inf where the density is an
      # ordinary number (-2136 at a gap of 1420; dev/ordinal-r87-softmax.R).
      # A count of 0 adds 0.")
r(paste0(W, "tests/testthat/test-nonfinite-gradient.R"), "  # since the user's decision of 2026-11-13. Where the run ends on the
  # degenerate component, some of its thresholds can be flat there too,
  # and the standard-error check names them: the lane build of
  # 2026-12-03 ends at logLik -539.24588 with two such, the base at
  # -539.24592 with none (dev/ordinal-r87-mix3.R)", "  # since the user's decision of 2026-11-13. Where the run ends on the
  # degenerate component, some of its thresholds can be flat there too,
  # and then the standard-error check names them. Both ends are valid:
  # one at logLik -539.24588 with two such thresholds, one at -539.24592
  # with none, which rounding in the gradient decides
  # (dev/ordinal-r87-mix3.R)")
r(paste0(W, "tests/testthat/test-ordinal-mixture.R"), "  # since the user's decision of 2026-11-13. Whether the standard-error
  # check also names a collapsed threshold is rounding too: under
  # OpenBLAS 0.3.26, 7 of 20 ulp-moved fits on 0.86.0 and 3 of 20 on the
  # build of 2026-12-03, all at logLik -380.1897 to 1e-6 relative
  # (dev/ordinal-r87-omx.R)", "  # since the user's decision of 2026-11-13. Whether the standard-error
  # check also names a collapsed threshold is rounding too: under
  # OpenBLAS 0.3.26, 7 and 3 of 20 ulp-moved fits on two builds that
  # differ only in the rounding of the ordinal density, all at logLik
  # -380.1897 to 1e-6 relative (dev/ordinal-r87-omx.R)")
cat("EDIT7 DONE\n")
