# Lane compoisk: the mean-form part of the accuracy table, with the
# ill-conditioned points apart. Reads dev/compoisk-out/acc-<arm>.rds
# (dev/compoisk-acc.R) and the reference ref.rds; no frmtmb.
# Where Var(Y) is tiny the mean hardly moves with log lambda
# (d log E / d log lambda = Var / E), so a double-precision mean fixes
# log lambda only to about eps E / Var: such a point is ill-conditioned
# for any solve in doubles, and its finite differences are noise.
#   Rscript dev/compoisk-acc2.R > dev/compoisk-out/acc2.txt
wt <- "C:/Users/adf44/source/r/frmtmb-wt-compoisk"
R <- readRDS(file.path(wt, "dev/compoisk-out/ref.rds"))
mx <- function(v) if (all(is.na(v))) NA else max(v, na.rm = TRUE)
for (arm in c("before", "after")) {
  A <- readRDS(file.path("C:/Users/adf44/source/r/frmtmb-wt-rel088/dev/rel088-kt/out/compoisk", sprintf("acc-%s.rds", arm)))
  ve <- vapply(A$i, function(i) {
    m <- R$out[[i]]$mean
    if (is.null(m)) NA else m$V / m$E1
  }, 0)
  ill <- !is.na(ve) & ve < 1e-8
  reg <- ifelse(ill, "ill-conditioned (Var/E < 1e-8)",
                ifelse(A$m_lap %in% TRUE, "TMB Laplace",
                       ifelse(A$m_wide %in% TRUE, "beyond 1e4 terms",
                              "series")))
  cat(sprintf("\n## %s: mean form (compois()), max error per region\n", arm))
  print(signif(do.call(rbind, lapply(split(A, reg), function(a) data.frame(
    n = sum(!is.na(a$m_lpmf)), lpmf = mx(a$m_lpmf), lF = mx(a$m_lF),
    lS = mx(a$m_lS), grad_vs_fd = mx(a$m_gfd),
    derivs_finite = sum(a$m_fin %in% TRUE)))), 3))
  cat("ill-conditioned points:",
      paste(sprintf("(%g, %g)", A$mu[ill], A$nu[ill]), collapse = " "), "\n")
  nf <- which(!(A$m_fin %in% TRUE) & !is.na(A$m_lpmf))
  cat("derivatives not finite at:",
      paste(sprintf("(%g, %g)", A$mu[nf], A$nu[nf]), collapse = " "), "\n")
  w <- which(!ill & !is.na(A$m_lpmf))
  for (col in c("m_lpmf", "m_lF", "m_lS", "m_gfd")) {
    k <- w[which.max(A[[col]][w])]
    cat(sprintf("well-conditioned worst %-7s %.3e at mu %.10g nu %.10g\n",
                col, A[[col]][k], A$mu[k], A$nu[k]))
  }
}
