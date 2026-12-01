# Short check of lane cumse, fix round 1: a lost direction that is truly
# flat but curved, two group terms on the same partition, y ~ x + (1 | g) +
# (1 | g2) with g2 a relabeled copy of g. Only sd_g^2 + sd_g2^2 is
# identified; a straight step in the log sds off that ridge rises
# quadratically, so se_obj_curv() may "confirm" a curvature the likelihood
# does not have, and joint_cov_marginal() may put back a finite variance
# along a non-identified direction. Prints the lost parameters, the
# curvature, the change of Vf, and the SEs of a prediction through one of
# the two aliased terms (re_formula = ~ (1 | g)), which has none.
#   Rscript cumse-short-alias.R <base|lane> <seeds> [REML: 1|0]
a <- commandArgs(trailingOnly = TRUE)
arm <- a[1]
seeds <- eval(parse(text = a[2]))
reml <- if (length(a) > 2) a[3] == "1" else TRUE
lib <- if (arm == "lane") "C:/Users/adf44/source/r/wt-cumse-lib" else
  "C:/Users/adf44/source/r/rellib-r23"
.libPaths(c(lib, "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "arm", arm, "REML", reml, "\n")
quiet <- function(expr, tag) {
  withCallingHandlers(expr, warning = function(w) {
    cat("  ", tag, " W: ", substr(conditionMessage(w), 1, 220), "\n", sep = "")
    invokeRestart("muffleWarning")
  }, message = function(m) invokeRestart("muffleMessage"))
}
for (seed in seeds) {
  set.seed(seed)
  n <- 300L
  ng <- 30L
  d <- data.frame(x = stats::rnorm(n), g = factor(rep(seq_len(ng),
                                                       length.out = n)))
  d$g2 <- factor(paste0("h", d$g))
  d$y <- 1 + 0.5 * d$x + stats::rnorm(ng, 0, 0.7)[d$g] + stats::rnorm(n, 0, 0.5)
  fit <- quiet(frm(y ~ x + (1 | g) + (1 | g2), data = d, REML = reml), "fit")
  sdr <- frmtmb:::sdr_of(fit)
  U <- sdr$se_null
  p <- fit$opt$par
  curv <- NULL
  if (NCOL(U)) {
    sv <- frmtmb:::obj_state_save(fit$obj)
    curv <- vapply(seq_len(NCOL(U)), function(i) {
      as.numeric(frmtmb:::se_obj_curv(fit, p, U[, i]))
    }, 0)
    frmtmb:::obj_state_restore(fit$obj, sv)
  }
  chg <- NA_real_
  if (!is.null(sdr$cov_fixed_prop) && arm == "lane") {
    mg <- frmtmb:::joint_cov_marginal(fit, sdr, sdr$cov_fixed_prop,
                                      sdr$cov_fixed_root)
    chg <- max(abs(mg$Vf - sdr$cov_fixed_prop)) /
      max(abs(diag(sdr$cov_fixed_prop)))
  }
  cat(sprintf(paste("seed %d: lost [%s] theta %s | se_null cols %d,",
                    "se_obj_curv %s | marginal change of Vf %s\n"),
              seed, paste(names(sdr$se_lost), sdr$se_lost, collapse = ","),
              paste(format(fit$estimates$theta, digits = 4), collapse = " "),
              NCOL(U), paste(format(curv, digits = 4), collapse = ","),
              format(chg, digits = 4)))
  if (NCOL(U)) cat("  U:", format(U[, 1], digits = 4), "names",
                   paste(frmtmb:::outer_par_names(fit), collapse = " "), "\n")
  nd <- d[1:4, ]
  f1 <- quiet(fitted(fit, newdata = nd, re_formula = ~ (1 | g)), "fitted(~g)")
  f0 <- quiet(fitted(fit, newdata = nd), "fitted(all)")
  fn <- quiet(fitted(fit, newdata = nd, re_formula = NA), "fitted(NA)")
  cat(sprintf(paste("RESULT %s seed %d: SE via (1|g) only %s | via both %s |",
                    "re_formula NA %s\n"), arm, seed,
              paste(format(f1[, "Est.Error"], digits = 4), collapse = " "),
              paste(format(f0[, "Est.Error"], digits = 4), collapse = " "),
              paste(format(fn[, "Est.Error"], digits = 4), collapse = " ")))
  sm <- quiet(summary(fit), "summary")
  print(sm$random)
}
