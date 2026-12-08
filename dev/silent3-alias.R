# Two aliased group terms: y ~ x + (1 | g) + (1 | g2), g2 a relabeled g,
# so only sd_g^2 + sd_g2^2 and b_g + b_g2 are identified. Prints the lost
# directions, how far each moves the group effects' modes (J u, with
# J = -Qrr^-1 Qrf), and the SEs of fitted() through (1 | g) alone, through
# both terms, and with none.
#   Rscript dev/silent3-alias.R <before|after> <seeds> <REML 1|0>
a <- commandArgs(trailingOnly = TRUE)
arm <- a[1]
seeds <- eval(parse(text = a[2]))
reml <- a[3] == "1"
libs <- c("C:/Users/adf44/source/r/rellib-r27",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (arm == "after") libs <- c("C:/Users/adf44/source/r/wt-silent3-lib", libs)
.libPaths(libs)
suppressMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "frmtmb",
    format(packageVersion("frmtmb")), "arm", arm, "REML", reml, "\n")
quiet <- function(expr, tag) {
  withCallingHandlers(expr, warning = function(w) {
    cat("  ", tag, " W[", class(w)[1], "]: ",
        substr(conditionMessage(w), 1, 160), "\n", sep = "")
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
  d$y <- 1 + 0.5 * d$x + stats::rnorm(ng, 0, 0.7)[d$g] +
    stats::rnorm(n, 0, 0.5)
  fit <- quiet(frm(y ~ x + (1 | g) + (1 | g2), data = d, REML = reml), "fit")
  sdr <- frmtmb:::sdr_of(fit)
  U <- sdr$se_null
  cat(sprintf("seed %d: theta %s lost [%s] null cols %d boundary [%s]\n",
              seed, paste(format(fit$estimates$theta, digits = 4),
                          collapse = " "),
              paste(names(sdr$se_lost), sdr$se_lost, collapse = ","),
              NCOL(U),
              paste(frmtmb:::se_null_boundary(fit, sdr), collapse = ",")))
  if (NCOL(U)) {
    Q <- frmtmb:::joint_precision(fit)
    r <- fit$obj$env$random
    f <- setdiff(seq_len(nrow(Q)), r)
    J <- -as.matrix(Matrix::solve(Q[r, r], Q[r, f]))
    Nb <- J %*% U
    rb <- rownames(Q)[r] == "b"
    nb <- sum(rb) / 2
    # the data rows' level of each term: b holds g's block, then g2's,
    # each in its factor's level order
    ig <- as.integer(d$g)
    ig2 <- nb + as.integer(d$g2)
    for (k in seq_len(NCOL(U))) {
      mv <- Nb[rb, k]
      cat(sprintf(paste("  null col %d over [%s]: %s | move per row of",
                        "b_g %.3g, of b_g2 %.3g, of b_g + b_g2 %.3g",
                        "(max abs)\n"),
                  k, paste(frmtmb:::outer_par_names(fit), collapse = " "),
                  paste(format(U[, k], digits = 3), collapse = " "),
                  max(abs(mv[ig])), max(abs(mv[ig2])),
                  max(abs(mv[ig] + mv[ig2]))))
    }
  }
  nd <- d[1:4, ]
  f1 <- quiet(fitted(fit, newdata = nd, re_formula = ~ (1 | g)),
              "fitted(~g)")
  f0 <- quiet(fitted(fit, newdata = nd), "fitted(both)")
  fn <- quiet(fitted(fit, newdata = nd, re_formula = NA), "fitted(NA)")
  fi <- quiet(fitted(fit, re_formula = ~ (1 | g))[1:4, ],
              "fitted(in-sample ~g)")
  cat(sprintf(paste("RESULT %s REML %d seed %d: SE via (1|g) only %s |",
                    "via both %s | re_formula NA %s | in-sample (1|g) %s\n"),
              arm, reml, seed,
              paste(format(f1[, "Est.Error"], digits = 4), collapse = " "),
              paste(format(f0[, "Est.Error"], digits = 4), collapse = " "),
              paste(format(fn[, "Est.Error"], digits = 4), collapse = " "),
              paste(format(fi[, "Est.Error"], digits = 4), collapse = " ")))
}
