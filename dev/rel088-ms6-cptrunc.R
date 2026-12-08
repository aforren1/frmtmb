# Merge step 6 of the 0.88.0 consolidation: truncated and censored
# COM-Poisson rows, where the truncation edges of trunc_edges() /
# row_lpdf_prob() (a fractional count bound read as Y >= ceiling(lb),
# Y <= floor(ub)) meet the COM-Poisson sums and CDFs. Each row's
# row_lpdf() (as test-cens-trunc.R reads it) against:
#   own: a direct log-sum of the same family's untruncated masses
#        (row_lpdf() with no aterms) over the window;
#   brms: for the mode form, a direct log-sum of brms:::dcom_poisson().
# Both families: brmsfamily("com_poisson") (mode form, mu and shape) and
# compois() (mean form, mu and nu), at two dispersions each.
#   Rscript dev/rel088-ms6-cptrunc.R <lib>
args <- commandArgs(trailingOnly = TRUE)
.libPaths(c(strsplit(args[1], ";")[[1]],
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), " frmtmb",
    format(packageVersion("frmtmb")), " brms",
    format(packageVersion("brms")), " mice", format(packageVersion("mice")),
    "\n")
ns <- asNamespace("frmtmb")
lse <- function(v) { m <- max(v); m + log(sum(exp(v - m))) }
rl <- function(fam, y, dp, av) {
  as.numeric(ns$row_lpdf(fam, y, y, dp, av, NULL, exact = TRUE))
}
worst <- c(own = 0, brms = 0)
rows <- 0L
for (fn in c("com_poisson", "compois")) {
  fam <- if (fn == "com_poisson") brmsfamily("com_poisson") else compois()
  dn <- if (fn == "com_poisson") "shape" else "nu"
  for (disp in c(0.8, 1.6)) {
    dp <- list(mu = 3.7)
    dp[[dn]] <- disp
    ys <- 0:60
    lm <- vapply(ys, function(k) rl(fam, k, dp, list()), 0)
    bm <- if (fn == "com_poisson") {
      log(brms:::dcom_poisson(ys, 3.7, disp))
    }
    one <- function(lab, y, av, win) {
      got <- rl(fam, y, dp, av)
      own <- lm[y + 1] - if (is.null(win)) 0 else lse(lm[win + 1])
      eo <- abs(got - own) / abs(own)
      eb <- NA_real_
      if (!is.null(bm)) {
        ref <- bm[y + 1] - if (is.null(win)) 0 else lse(bm[win + 1])
        eb <- abs(got - ref) / abs(ref)
        worst[["brms"]] <<- max(worst[["brms"]], eb)
      }
      worst[["own"]] <<- max(worst[["own"]], eo)
      rows <<- rows + 1L
      cat(sprintf("%-11s %s=%.1f %-26s y %d: %.12f  own %.2e  brms %.2e\n",
                  fn, dn, disp, lab, y, got, eo, eb))
    }
    for (cs in list(c(2.5, 6.7), c(3, 6), c(1.999999, 5.000001), c(2, 5),
                    c(0.5, 12.2), c(1, 12))) {
      win <- ceiling(cs[1]):floor(cs[2])
      for (y in c(3L, 5L)) {
        one(sprintf("trunc [%s, %s]", format(cs[1]), format(cs[2])), y,
            list(trunc_lb = cs[1], trunc_ub = cs[2]), win)
      }
    }
    # censored rows: the window's log mass, against the same sums
    # brms reads a count right-censored at y as Y > y and an interval as
    # y < Y <= y2 (an lccdf and a difference of lcdfs); `den` is the
    # truncation window's, where there is one
    cen <- function(lab, y, av, win, den = NULL) {
      got <- rl(fam, y, dp, av)
      dl <- function(m) if (is.null(den)) 0 else lse(m[den + 1])
      own <- lse(lm[win + 1]) - dl(lm)
      eo <- abs(got - own) / abs(own)
      eb <- NA_real_
      if (!is.null(bm)) {
        ref <- lse(bm[win + 1]) - dl(bm)
        eb <- abs(got - ref) / abs(ref)
        worst[["brms"]] <<- max(worst[["brms"]], eb)
      }
      worst[["own"]] <<- max(worst[["own"]], eo)
      rows <<- rows + 1L
      cat(sprintf("%-11s %s=%.1f %-26s y %d: %.12f  own %.2e  brms %.2e\n",
                  fn, dn, disp, lab, y, got, eo, eb))
    }
    cen("interval (2, 4]", 2L, list(cens = 2, cens_y2 = 4), 3:4)
    cen("left y <= 3", 3L, list(cens = -1), 0:3)
    cen("right y > 5 (ub 12)", 5L,
        list(cens = 1, trunc_ub = 12), 6:12, 0:12)
    # right-censored inside a fractional truncation: [ceil(1.5), floor(9.9)]
    got <- rl(fam, 5L, dp, list(cens = 1, trunc_lb = 1.5, trunc_ub = 9.9))
    own <- lse(lm[(6:9) + 1]) - lse(lm[(2:9) + 1])
    eo <- abs(got - own) / abs(own)
    worst[["own"]] <- max(worst[["own"]], eo)
    rows <- rows + 1L
    eb <- NA_real_
    if (!is.null(bm)) {
      ref <- lse(bm[(6:9) + 1]) - lse(bm[(2:9) + 1])
      eb <- abs(got - ref) / abs(ref)
      worst[["brms"]] <- max(worst[["brms"]], eb)
    }
    cat(sprintf("%-11s %s=%.1f %-26s y %d: %.12f  own %.2e  brms %.2e\n",
                fn, dn, disp, "right y>5 in [1.5, 9.9]", 5L, got, eo, eb))
  }
}
cat(sprintf("MS6 rows %d worst rel own %.3g brms %.3g\n", rows,
            worst[["own"]], worst[["brms"]]))
cat("MS6 DONE\n")
