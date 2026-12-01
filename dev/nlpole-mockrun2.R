# Lane nlpole, fix round 1: the test file on the lane's build with one
# rule taken out, to see that the test of that rule fails without it.
# MOCK =
#   rises      an end level toward a wall is kept (the lane's first build)
#   levelboth  an end level toward both walls is a wall end (fix round 0)
#   sepnopen   the separation certificate does not read the objective
#   held8      the refit's frmtmb_converged_at_max message is muffled
#   jumps      nl_pole_jumps() returns NULL
#   carried    nl_pole_carried() returns NULL (no carried warning)
#   twopoint   the certificate reads the objective at 2 and 1000 times only
#   share      the carried rule of fix round 1 (the top rows' share, 1/3)
#   bound      the top row must border the pole's gap (fix round 2)
#   nextgain   the second row is the second-largest gain (fix round 2)
#   samepoint  no "one piece" or "one point" check (fix round 2)
#   onerun     the refits run nlminb once (fix round 2)
#   toponly    the clause names the first row only (fix round 6)
#   MOCK=<name> Rscript dev/nlpole-mockrun2.R
mock <- Sys.getenv("MOCK", "rises")
.libPaths(c("C:/Users/adf44/source/r/wt-nlpole-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
Sys.setenv(NOT_CRAN = "true")
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("lib:", dirname(find.package("frmtmb")), "mock:", mock, "\n")
# replace `pat` (fixed text) in the deparsed body of `fn` by `rep`
patch <- function(fn, pat, rep) {
  f <- get(fn, ns)
  b <- paste(deparse(body(f)), collapse = "\n")
  b2 <- gsub(pat, rep, b, fixed = TRUE)
  stopifnot(!identical(b, b2))
  body(f) <- parse(text = b2)[[1]]
  assignInNamespace(fn, f, ns)
}
switch(mock,
  rises = patch("nl_wall_rises", "any(up) && !all(up)", "FALSE"),
  levelboth = patch("nl_wall_rises", "any(up) && !all(up)", "!all(up)"),
  sepnopen = patch("sep_certificate_nl", "if (!all(is.finite(v)) ||",
                   "if (FALSE &&"),
  held8 = patch("nl_refit_held",
                "c(\"frmtmb_boundary_fit\", \"frmtmb_converged_at_max\")",
                "\"frmtmb_boundary_fit\""),
  jumps = assignInNamespace("nl_pole_jumps", function(wr, yr) NULL, ns),
  carried = assignInNamespace("nl_pole_carried", function(...) NULL, ns),
  twopoint = {
    patch("sep_certificate_nl", "c(2, 10, 100, 1000)", "c(2, 1000)")
    patch("sep_certificate_nl", "diff(c(f0, v))", "(v - f0)")
  },
  bound = patch("nl_pole_carried", "    s <- which.max(d)\n",
                paste0("    s <- which.max(d)\n    w <- wl[[1L]]$wall_row\n",
                       "    if (sum(is.finite(w) & w > min(w[s], c1) & ",
                       "w < max(w[s], c1)) > 0) return(NULL)\n")),
  nextgain = patch("nl_pole_carried", "s <- c(s, which.max(dd))",
                   "s <- c(s, order(d, decreasing = TRUE)[2L])"),
  samepoint = {
    patch("nl_pole_carried", "if (c1 > p0[1L] && c1 < p0[2L])", "if (FALSE)")
    patch("nl_pole_carried", "if (isTRUE(all(abs(",
          "if (FALSE && isTRUE(all(abs(")
  },
  onerun = patch("nl_rows_refit", "for (k in 1:2)", "for (k in 1)"),
  toponly = patch("nl_rows_beside", "rows[d[rows] > 0 &",
                  "rows[seq_along(rows) == 1L & d[rows] > 0 &"),
  share = assignInNamespace("nl_pole_carried", function(fit0, fit1, resp,
                                                        ck, frame) {
    l0 <- ns$nl_row_loglik(fit0, resp); l1 <- ns$nl_row_loglik(fit1, resp)
    d <- l1 - l0; g <- sum(d); o <- order(d, decreasing = TRUE)
    for (r in 1:2) if (sum(d[o[seq_len(r)]]) >= g / 3) {
      return(list(rows = o[seq_len(r)], gain = g, lead = 0, n = length(d)))
    }
    NULL
  }, ns))
res <- testthat::test_file("tests/testthat/test-fit-restart.R",
                           package = "frmtmb",
                           env = testthat::test_env("frmtmb"),
                           reporter = "silent")
for (t in res) for (e in t$results) {
  if (inherits(e, c("expectation_failure", "expectation_error",
                    "expectation_warning"))) {
    cat("FAILED [", class(e)[1], "]", t$test, ":",
        substr(gsub("\\s+", " ", conditionMessage(e)), 1, 200), "\n")
  }
}
r <- as.data.frame(res)
cat(sprintf("RESULT mock %s pass=%d fail=%d err=%d skip=%d warn=%d\n", mock,
            sum(r$passed), sum(r$failed), sum(r$error), sum(r$skipped),
            sum(r$warning)))
