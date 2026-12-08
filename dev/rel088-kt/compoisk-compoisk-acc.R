# Lane compoisk: the accuracy table. frmtmb's two COM-Poisson families
# (the family objects' lpdf and cdf_log slots, on doubles and on the
# tape) and brms 2.24.0's dcom_poisson() / pcom_poisson(), against the
# Rmpfr reference of dev/compoisk-ref.R (dev/compoisk-out/ref.rds).
#   COMPOISK_ARM=before Rscript dev/compoisk-acc.R > dev/compoisk-out/acc-before.txt
#   COMPOISK_ARM=after  Rscript dev/compoisk-acc.R > dev/compoisk-out/acc-after.txt
source("C:/Users/adf44/source/r/frmtmb-wt-rel088/dev/rel088-kt/compoisk-compoisk-libs.R")
compoisk_header()
suppressPackageStartupMessages(library(RTMB))
ns <- asNamespace("frmtmb")
cp <- ns$fam_com_poisson()
cm <- ns$fam_compois()
R <- readRDS(file.path(compoisk_wt, "dev/compoisk-out/ref.rds"))
rel <- function(got, ref) abs(got - ref) / pmax(1, abs(ref))
rows <- list()
for (i in seq_along(R$out)) {
  o <- R$out[[i]]
  if (is.null(o)) next
  mu <- o$mu; nu <- o$nu
  md <- o$mode
  mode <- floor(mu)
  # TMB's Laplace region and its 1e4-term limit, by the mode it reads
  lap <- function(m) m > 100 & m * nu > 200 & nu < 2 * m
  wide <- function(r, m) (r[2] - floor(m) > 1e4) | (floor(m) - r[1] > 1e4)
  gaunt <- mu * nu >= 200 & mu / nu >= 50
  dp <- list(mu = mu, shape = nu)
  lz <- -cp$lpdf(0, dp, NULL)
  lp <- cp$lpdf(o$ys, list(mu = rep(mu, length(o$ys)), shape = nu), NULL)
  cd <- cp$cdf_log(o$qs, list(mu = rep(mu, length(o$qs)), shape = nu), NULL)
  b_lp <- tryCatch(brms:::dcom_poisson(o$ys, mu, nu, log = TRUE),
                   error = function(e) rep(NaN, length(o$ys)))
  b_lF <- tryCatch(brms:::pcom_poisson(o$qs, mu, nu, log.p = TRUE),
                   error = function(e) rep(NaN, length(o$qs)))
  b_lS <- tryCatch(brms:::pcom_poisson(o$qs, mu, nu, lower.tail = FALSE,
                                       log.p = TRUE),
                   error = function(e) rep(NaN, length(o$qs)))
  # derivatives of log Z in (log lambda, nu) on the tape
  G <- function(p) -cp$lpdf(0, list(mu = exp(p[1] / p[2]), shape = p[2]),
                            NULL)
  p0 <- c(nu * log(mu), nu)
  dg <- tryCatch({
    F <- MakeTape(G, p0)
    J <- F$jacfun()
    H <- J$jacfun()
    T3 <- H$jacfun()
    list(g = as.vector(J(p0)), h = as.vector(H(p0)), t3 = as.vector(T3(p0)))
  }, error = function(e) list(g = c(NaN, NaN), h = rep(NaN, 4),
                              t3 = rep(NaN, 8)))
  gref <- c(md$E1, md$E2)
  href <- c(md$V, md$C, md$C, md$V2)
  r <- data.frame(i = i, mu = mu, nu = nu, terms = diff(md$range) + 1,
    lap = lap(mu), wide = wide(md$range, mu), gaunt = gaunt,
    logZ = abs(lz - md$logZ), logZ_rel = rel(lz, md$logZ),
    lpmf = max(rel(lp, md$lpmf)), lF = max(rel(cd$lF, md$lF)),
    lS = max(rel(cd$lS, md$lS)),
    b_lpmf = max(rel(b_lp, md$lpmf)), b_lF = max(rel(b_lF, md$lF)),
    b_lS = max(rel(b_lS, md$lS)), fb_lpmf = max(rel(lp, b_lp)),
    grad = max(abs(dg$g - gref) / pmax(1, abs(gref))),
    hess = max(abs(dg$h - href) / pmax(1, abs(href))),
    t3_finite = all(is.finite(dg$t3)))
  # the mean form
  mn <- o$mean
  if (!is.null(mn)) {
    mmode <- exp(mn$llam / nu)
    dq <- list(mu = mu, nu = nu)
    lp2 <- cm$lpdf(o$ys, list(mu = rep(mu, length(o$ys)), nu = nu), NULL)
    cd2 <- cm$cdf_log(o$qs, list(mu = rep(mu, length(o$qs)), nu = nu), NULL)
    G2 <- function(p) sum(cm$lpdf(o$ys, list(mu = exp(p[1]), nu = p[2]),
                                  NULL))
    q0 <- c(log(mu), nu)
    d2 <- tryCatch({
      F <- MakeTape(G2, q0)
      J <- F$jacfun()
      H <- J$jacfun()
      T3 <- H$jacfun()
      h <- 1e-6 * pmax(1, abs(q0))
      fd <- vapply(1:2, function(k) {
        e <- c(0, 0); e[k] <- h[k]
        (G2(q0 + e) - G2(q0 - e)) / (2 * h[k])
      }, 0)
      g <- as.vector(J(q0))
      list(gfd = max(abs(g - fd) / pmax(1, abs(fd))),
           fin = all(is.finite(c(g, H(q0), T3(q0)))))
    }, error = function(e) list(gfd = NaN, fin = FALSE))
    r$m_lap <- lap(mmode)
    r$m_wide <- wide(mn$range, mmode)
    r$m_lpmf <- max(rel(lp2, mn$lpmf))
    r$m_lF <- max(rel(cd2$lF, mn$lF))
    r$m_lS <- max(rel(cd2$lS, mn$lS))
    r$m_gfd <- d2$gfd
    r$m_fin <- d2$fin
  } else {
    r$m_lap <- NA; r$m_wide <- NA; r$m_lpmf <- NA; r$m_lF <- NA
    r$m_lS <- NA; r$m_gfd <- NA; r$m_fin <- NA
  }
  rows[[length(rows) + 1L]] <- r
}
A <- do.call(rbind, rows)
saveRDS(A, file.path("C:/Users/adf44/source/r/frmtmb-wt-rel088/dev/rel088-kt/out/compoisk", sprintf("acc-%s.rds",
                                          compoisk_arm)))
cat("points:", nrow(A), " skipped (no reference):",
    sum(vapply(R$out, is.null, TRUE)), "\n")
reg <- ifelse(A$lap, "TMB Laplace", ifelse(A$wide, "beyond 1e4 terms",
                                           "series"))
mreg <- ifelse(A$m_lap %in% TRUE, "TMB Laplace",
               ifelse(A$m_wide %in% TRUE, "beyond 1e4 terms", "series"))
mx <- function(v) if (all(is.na(v))) NA else max(v, na.rm = TRUE)
cat("\n## mode form (brmsfamily('com_poisson')): max error per region\n")
cat("## (log Z absolute; log mass, log F, log S relative where |ref| > 1)\n")
tab <- do.call(rbind, lapply(split(A, reg), function(a) data.frame(
  n = nrow(a), logZ = mx(a$logZ), lpmf = mx(a$lpmf), lF = mx(a$lF),
  lS = mx(a$lS), grad = mx(a$grad), hess = mx(a$hess),
  t3_finite = sum(a$t3_finite), brms_lpmf = mx(a$b_lpmf),
  brms_lF = mx(a$b_lF), brms_lS = mx(a$b_lS), frm_vs_brms = mx(a$fb_lpmf))))
print(signif(tab, 3))
cat("\n## brms's Gaunt region (mu shape >= 200, mu / shape >= 50)\n")
print(signif(do.call(rbind, lapply(split(A, A$gaunt), function(a) data.frame(
  n = nrow(a), lpmf = mx(a$lpmf), brms_lpmf = mx(a$b_lpmf),
  frm_vs_brms = mx(a$fb_lpmf)))), 3))
cat("\n## mean form (compois()): max error per region of the solved mode\n")
print(signif(do.call(rbind, lapply(split(A, mreg), function(a) data.frame(
  n = sum(!is.na(a$m_lpmf)), lpmf = mx(a$m_lpmf), lF = mx(a$m_lF),
  lS = mx(a$m_lS), grad_vs_fd = mx(a$m_gfd),
  derivs_finite = sum(a$m_fin %in% TRUE)))), 3))
cat("\n## worst points\n")
for (col in c("logZ", "lpmf", "lF", "lS", "grad", "hess", "m_lpmf", "m_lF",
              "m_lS")) {
  k <- which.max(A[[col]])
  if (length(k)) cat(sprintf("%-7s %.3e at mu %.10g nu %.10g\n", col,
                             A[[col]][k], A$mu[k], A$nu[k]))
}
cat("t3 not finite at:", if (any(!A$t3_finite))
  paste(sprintf("(%g, %g)", A$mu[!A$t3_finite], A$nu[!A$t3_finite]),
        collapse = " ") else "none", "\n")
cat("DONE acc\n")
