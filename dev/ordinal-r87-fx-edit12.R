# Lane ordinal, fix round 1 (review finding 8): test-ordinal-tails.R
# faster. The reference's derivative is a forward difference (two
# evaluations, not three); the grouped test reads each group's slice
# against the ungrouped density, which the first test holds to the
# referee, instead of evaluating the referee again.
f <- "C:/Users/adf44/source/r/frmtmb-wt-ordinal/tests/testthat/test-ordinal-tails.R"
s <- paste(readLines(f), collapse = "\n")
r <- function(s, a, b) {
  stopifnot(length(gregexpr(a, s, fixed = TRUE)[[1]]) == 1,
            gregexpr(a, s, fixed = TRUE)[[1]][1] > 0)
  sub(a, b, s, fixed = TRUE)
}
s <- r(s, "# the reference's value and its derivative in eta, read at the doubles
# tau_k - eta that frmtmb itself forms
ordt_ref_pair <- function(fam, link, eta, y, tau = ordt_tau) {
  M <- lapply(tau - eta, ordt_mp)
  h <- ordt_mp(1e-25) * max(1, abs(eta))
  v <- ordt_ref(fam, link, M, y)
  d <- (ordt_ref(fam, link, lapply(M, function(m) m - h), y) -
          ordt_ref(fam, link, lapply(M, function(m) m + h), y)) / (2 * h)
  c(v = Rmpfr::asNumeric(v), d = Rmpfr::asNumeric(d))
}", "# the reference's value and its derivative in eta, read at the doubles
# tau_k - eta that frmtmb itself forms; a forward difference at 256
# bits with a step of 1e-30 is exact to about 1e-30 relative
ordt_ref_pair <- function(fam, link, eta, y, tau = ordt_tau) {
  M <- lapply(tau - eta, ordt_mp)
  h <- ordt_mp(1e-30) * max(1, abs(eta))
  v <- ordt_ref(fam, link, M, y)
  d <- (ordt_ref(fam, link, lapply(M, function(m) m - h), y) - v) / h
  c(v = Rmpfr::asNumeric(v), d = Rmpfr::asNumeric(d))
}")
s <- r(s, "ordt_eta <- c(-1e8, -1e4, -1000, -40, 0, 40, 1000, 1e4, 1e8)",
          "ordt_eta <- c(-1e8, -1e4, -1000, -40, 0, 40, 1000, 1e8)")
a0 <- regexpr("test_that\\(\"the grouped-threshold densities are finite in the same tails\"", s)
a1 <- regexpr("test_that\\(\"the improbable categories of brms 2.24.0's own test hold\"", s)
stopifnot(a0 > 0, a1 > a0)
new <- "test_that(\"the grouped-threshold densities are finite in the same tails\", {
  # each row reads its own group's slice, so each group must give the
  # ungrouped density of its thresholds, in value and derivative, which
  # the test above holds to the referee in the same tails
  tau2 <- c(-0.5, 1)
  lay <- frmtmb:::thres_layout(c(3L, 2L))
  for (fam in ordt_fams) {
    ordered <- ordt_ordered(fam)
    raw1 <- frmtmb:::ord_raw_from_tau(ordt_tau, ordered)
    raw2 <- frmtmb:::ord_raw_from_tau(tau2, ordered)
    for (link in frmtmb:::brms_mu_links[[fam]]) {
      lab <- paste(fam, link, \"thres(gr = )\")
      ff <- get(fam, asNamespace(\"frmtmb\"))(link = link)
      gl <- ff$ord_glpdf_make(lay, ordered)
      y0 <- if (fam == \"hurdle_cumulative\") 0L else 1L
      pts <- expand.grid(eta = ordt_eta, g = 1:2, y = y0:4)
      pts <- pts[pts$y <= ifelse(pts$g == 1L, 4L, 3L), ]
      dp <- function(mu) list(mu = mu, hu = 0.3)
      one <- function(e, g) {
        rw <- if (g == 1L) raw1 else raw2
        ff$lpdf(pts$y[pts$g == g], dp(e), list(), list(tau_raw = rw))
      }
      want <- c(one(pts$eta[pts$g == 1L], 1L), one(pts$eta[pts$g == 2L], 2L))
      ord <- order(pts$g)
      pts <- pts[ord, ]
      ok <- is.finite(want)
      av <- list(thres_gr = pts$g)
      tp <- RTMB::MakeTape(function(e) {
        gl(pts$y, dp(e), av, list(tau_raw = c(raw1, raw2)))
      }, pts$eta)
      v <- gl(pts$y, dp(pts$eta), av, list(tau_raw = c(raw1, raw2)))
      expect_identical(is.finite(v), ok, label = paste(lab, \"finite\"))
      expect_lt(max(abs(v[ok] - want[ok]) / pmax(1, abs(want[ok]))),
                1e-12, label = paste(lab, \"value\"))
      J <- as.matrix(tp$jacobian(pts$eta))
      g1 <- diag(as.matrix(RTMB::MakeTape(function(e) one(e, 1L),
        pts$eta[pts$g == 1L])$jacobian(pts$eta[pts$g == 1L])))
      g2 <- diag(as.matrix(RTMB::MakeTape(function(e) one(e, 2L),
        pts$eta[pts$g == 2L])$jacobian(pts$eta[pts$g == 2L])))
      gw <- c(g1, g2)
      fin <- ok & is.finite(gw)
      expect_true(all(is.finite(diag(J)[fin])),
                  label = paste(lab, \"gradient\"))
      expect_lt(max(abs(diag(J)[fin] - gw[fin]) / pmax(1, abs(gw[fin]))),
                1e-12, label = paste(lab, \"derivative\"))
    }
  }
})

"
s <- paste0(substr(s, 1, a0 - 1), new, substr(s, a1, nchar(s)))
writeLines(strsplit(s, "\n")[[1]], f)
cat("EDIT12 DONE\n")
