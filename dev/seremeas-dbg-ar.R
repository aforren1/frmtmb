# Lane seremeas: why in-sample fitted() of the bernoulli ar(cov = TRUE)
# fit at the ar limit (test-osa-cdf.R's data, seed 1) is NaN on the lane.
#   Rscript dev/seremeas-dbg-ar.R <base|lane>
arm <- commandArgs(trailingOnly = TRUE)[1]
.libPaths(c(if (arm == "lane") "C:/Users/adf44/source/r/wt-seremeas-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "arm", arm, "\n")
ns <- asNamespace("frmtmb")
trace("se_tier3", where = ns, print = FALSE, exit = quote({
  if (exists("tau", inherits = FALSE)) {
    cat("TIER3 tau", format(tau), "flat_tol", format(flat_tol), "capped",
        format(capped), "\n  proj", format(proj), "\n  mark", mark,
        "\n  ev", format(ev), "\n  nk", format(nk), "\n  thr", format(thr),
        "\n  keep", keep, "\n")
  }
}))
set.seed(1)
d <- data.frame(x = stats::rnorm(200), g = factor(rep(1:20, each = 10)))
d$t <- rep(1:10, 20)
d$bin <- stats::rbinom(200, 1, stats::plogis(0.2 + 0.4 * d$x +
                                               stats::rnorm(20, 0, 0.6)[d$g]))
fa <- suppressMessages(suppressWarnings(
  frm(bin ~ x + ar(t, g, cov = TRUE), family = bernoulli(), data = d)))
s <- frmtmb:::sdr_of(fa)
cat("lost", paste(names(s$se_lost), s$se_lost), "\n")
str(s$se_null_flat)
print(s$se_null)
jc <- frmtmb:::get_joint_cov(fa)
cat("jc lost_pos", jc$lost_pos, "why", jc$lost_why, "repaired", jc$repaired, "\n")
cat("V diag at lost", diag(as.matrix(jc$V))[jc$lost_pos], "\n")
lb <- frmtmb:::frm_lp_basis(fa)
cat("coef_pos", head(lb$coef_pos, 8), "... n", length(lb$coef_pos), "\n")
cat("names at coef_pos", unique(jc$names[lb$coef_pos]), "\n")
cat("se_nonest", sum(lb$se_nonest), "attrs", names(attributes(lb$se_nonest)), "\n")
nul <- frmtmb:::jc_nonest_null(jc, lb$A, lb$coef_pos)
nan <- frmtmb:::jc_nan_lost(jc, lb$A, lb$coef_pos)
cat("null rule", sum(nul), " nan rule", sum(nan), "\n")
fi <- suppressWarnings(fitted(fa))
cat("fitted NaN", sum(is.nan(fi[, "Est.Error"])), "\n")
