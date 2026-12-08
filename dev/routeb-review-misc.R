# Review of lane routeb: the boundary-route fit's readers.
# (a) se = TRUE against se = FALSE; (b) a fit read back from saveRDS();
# (c) the user-coordinate SEs of the intercept's sd and of the fixed
# intercept against the delta method from the standardized twin with the
# correlation held at its sign (independent of the lane's J); (d) REML.
# Usage: Rscript dev/routeb-review-misc.R <lib|r28>
a <- commandArgs(TRUE)
.libPaths(c(if (a[1] == "lib") "C:/Users/adf44/source/r/wt-routeb-lib",
            "C:/Users/adf44/source/r/rellib-r28",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("arm", a[1], "frmtmb", as.character(packageVersion("frmtmb")),
    "lib:", dirname(find.package("frmtmb")), "\n")
cond <- function(expr) {
  w <- character(0)
  m <- character(0)
  v <- withCallingHandlers(expr, warning = function(x) {
    w <<- c(w, class(x)[1])
    invokeRestart("muffleWarning")
  }, message = function(x) {
    m <<- c(m, class(x)[1])
    invokeRestart("muffleMessage")
  })
  list(v = v, w = w, m = m)
}
bnd <- function(seed) {
  set.seed(seed)
  g <- factor(rep(1:20, each = 15))
  z <- stats::rnorm(300)
  b0 <- stats::rnorm(20, 0, 0.6)
  data.frame(g = g, x = 2000 + 3 * z,
             y = 0.5 + b0[g] + 0.5 * b0[g] * z + 0.3 * z + stats::rnorm(300))
}
neg <- function(seed) {
  set.seed(seed)
  ng <- 25
  per <- 12
  g <- factor(rep(seq_len(ng), each = per))
  n <- ng * per
  z <- stats::rnorm(n)
  b0 <- stats::rnorm(ng, 0, 0.6)
  data.frame(g = g, x = 1990 + 5 * z,
             y = 1 + b0[g] - 0.7 * b0[g] * z + 0.2 * z + stats::rnorm(n))
}
rel <- function(x, y) max(abs(x - y)) / max(abs(y))
cases <- list(list("bnd", 1, bnd, y ~ x + (1 + x | g), FALSE),
              list("bnd", 3, bnd, y ~ x + (1 + x | g), FALSE),
              list("neg", 1, neg, y ~ x + (1 + x | g), FALSE),
              list("neg", 2, neg, y ~ x + (1 + x | g), FALSE),
              list("bnd", 1, bnd, y ~ x + (1 + x | g), TRUE),
              list("bnd", 3, bnd, y ~ x + (1 + x | g), TRUE),
              list("neg", 2, neg, y ~ x + (1 + x | g), TRUE))
for (cs in cases) {
  d <- cs[[3]](cs[[2]])
  fo <- cs[[4]]
  reml <- cs[[5]]
  m <- mean(d$x)
  s <- sd(d$x)
  dz <- d
  dz$x <- (d$x - m) / s
  f <- cond(frm(fo, data = d, REML = reml))
  fs <- cond(frm(fo, data = d, REML = reml, se = TRUE))
  z <- cond(frm(fo, data = dz, REML = reml))
  fv <- f$v
  zv <- z$v
  route <- if (is.null(fv$opt$prefit_point)) "none" else
    if (isTRUE(fv$opt$prefit_point$boundary)) "BND" else "int"
  vc <- function(v) suppressWarnings(VarCorr(v))
  se_vc <- function(v) {
    x <- vc(v)
    c(int = x$g$sd["Intercept", "Est.Error"], x = x$g$sd["x", "Est.Error"],
      sig = x$residual__$sd[1, "Est.Error"])
  }
  fe_se <- function(v) suppressWarnings(fixef(v))[, "Est.Error"]
  ff <- function(v) suppressWarnings(fitted(v))[, "Est.Error"]
  # (a) se = TRUE against se = FALSE
  a_vc <- rel(se_vc(fs$v), se_vc(fv))
  a_fe <- rel(fe_se(fs$v), fe_se(fv))
  a_ft <- rel(ff(fs$v), ff(fv))
  # (b) read back
  tf <- tempfile(fileext = ".rds")
  saveRDS(fv, tf)
  fr <- readRDS(tf)
  b_vc <- rel(se_vc(fr), se_vc(fv))
  b_ft <- rel(ff(fr), ff(fv))
  # (c) delta method from the twin, the correlation held at its sign
  c0 <- m / s
  xz <- vc(zv)
  sd0 <- xz$g$sd["Intercept", "Estimate"]
  sd1 <- xz$g$sd["x", "Estimate"]
  rho <- sign(xz$g$cor[1, "Estimate", 2])
  Vz <- ns$sdr_of(zv)$cov.fixed
  th <- grep("^theta", rownames(Vz))
  Vt <- Vz[th[1:2], th[1:2]]
  sdu <- abs(sd0 - rho * c0 * sd1)
  gr <- c(sd0, -rho * c0 * sd1) * sign(sd0 - rho * c0 * sd1) / sdu
  se_int_delta <- sdu * sqrt(drop(t(gr) %*% Vt %*% gr))
  se_int_lane <- vc(fv)$g$sd["Intercept", "Est.Error"]
  est_int_lane <- vc(fv)$g$sd["Intercept", "Estimate"]
  bz <- which(rownames(Vz) == "beta")
  Vb <- if (length(bz) == 2) Vz[bz, bz] else {
    vcov(zv)
  }
  se_b0_delta <- sqrt(Vb[1, 1] - 2 * c0 * Vb[1, 2] + c0^2 * Vb[2, 2])
  se_b0_lane <- fe_se(fv)[1]
  cat(sprintf(paste("%s seed %d REML %s route %-4s | W [%s] M [%s] | seTRUE W [%s]",
                    "| se=TRUE vs FALSE: vc %.1e fe %.1e fitted %.1e | readRDS:",
                    "vc %.1e fitted %.1e | sd_int est %.6g vs %.6g, SE lane %.6g",
                    "delta %.6g (rel %.1e) | b0 SE lane %.6g delta %.6g (rel",
                    "%.1e)\n"),
              cs[[1]], cs[[2]], reml, route, paste(f$w, collapse = ","),
              paste(f$m, collapse = ","), paste(fs$w, collapse = ","),
              a_vc, a_fe, a_ft, b_vc, b_ft, est_int_lane, sdu, se_int_lane,
              se_int_delta, se_int_lane / se_int_delta - 1, se_b0_lane,
              se_b0_delta, se_b0_lane / se_b0_delta - 1))
  if (cs[[1]] == "bnd" && cs[[2]] == 1 && !reml) {
    cat("--- diagnose():\n")
    print(tryCatch(diagnose(fv), error = function(e) conditionMessage(e)))
  }
}
cat("END\n")
