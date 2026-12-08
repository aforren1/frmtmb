# Review of lane slopes2, items 5798/6193: the centered joint covariance
# read above joint_root_limit() (forced with joint_root_max = 10) on models
# other than the lane's: poisson, REML, two slopes on one term. Per case:
# fitted() SEs against the twin on the standardized column, the warnings
# of fitted() and predict(), whether the probe ran; on the lane build also
# the SEs through the dense factor (default limit) on the same data, the
# whole sparse V against a dense K Qc^-1 K', and the loss of the drawer of
# predict() (conditional covariance of b from the mapped Q, as
# predict_b_drawer() factors it, against Krr Qc_rr^-1 Krr').
# Usage: Rscript dev/reviews/slopes2-rv-joint.R <base|lib>
a <- commandArgs(TRUE)
arm <- a[1]
.libPaths(c(if (arm == "lib") "C:/Users/adf44/source/r/wt-slopes2-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("arm", arm, "frmtmb", as.character(packageVersion("frmtmb")),
    "lib:", dirname(find.package("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
gen <- function(seed, s, kind) {
  set.seed(seed)
  g <- factor(rep(1:20, each = 15))
  z <- rnorm(300)
  z2 <- rnorm(300)
  eta <- 0.5 + rnorm(20, 0, 0.5)[g] + rnorm(20, 0, 0.5)[g] * z + 0.3 * z
  if (kind == "two") eta <- eta + rnorm(20, 0, 0.3)[g] * z2
  y <- if (kind == "pois") rpois(300, exp(eta / 2)) else eta + rnorm(300)
  data.frame(g = g, x = 2000 + s * z, x2 = 1 + z2, y = y)
}
forms <- list(gauss = y ~ x + (1 + x | g), pois = y ~ x + (1 + x | g),
              reml = y ~ x + (1 + x | g), two = y ~ x + x2 + (1 + x + x2 | g))
fam <- list(gauss = gaussian(), pois = poisson(), reml = gaussian(),
            two = gaussian())
fitk <- function(kind, d) {
  frm(forms[[kind]], data = d, family = fam[[kind]], REML = kind == "reml")
}
cls <- function(expr) {
  w <- character(0)
  v <- withCallingHandlers(expr, warning = function(c) {
    w <<- c(w, class(c)[1])
    invokeRestart("muffleWarning")
  }, message = function(m) invokeRestart("muffleMessage"))
  list(v = v, w = paste(unique(w), collapse = ","))
}
rel <- function(a, b) max(abs(a / b - 1))
for (kind in names(forms)) for (s in c(0.1, 0.03, 0.01)) for (seed in c(11, 12)) {
  d <- gen(seed, s, kind)
  dz <- d
  dz$x <- (d$x - mean(d$x)) / sd(d$x)
  fz <- suppressMessages(suppressWarnings(fitk(kind, dz)))
  ez <- fitted(fz)[, "Est.Error"]
  old <- options(frmtmb.joint_root_max = 10L)
  f <- cls(fitk(kind, d))
  t0 <- proc.time()[["elapsed"]]
  e <- cls(fitted(f$v)[, "Est.Error"])
  tf <- proc.time()[["elapsed"]] - t0
  set.seed(5)
  pr <- cls(predict(f$v, ndraws = 200))
  sp <- ns$jc_is_sparse(ns$get_joint_cov(f$v))
  probe <- isTRUE(f$v$cache$joint_checked)
  pl <- f$v$cache$joint_probe_loss
  options(old)
  extra <- ""
  if (arm == "lib") {
    # the same fit read through the dense factor
    f2 <- suppressMessages(suppressWarnings(fitk(kind, d)))
    e2 <- fitted(f2)[, "Est.Error"]
    same <- identical(f2$opt$par, f$v$opt$par)
    # whole V against K Qc^-1 K'
    sdr <- ns$sdr_joint_of(f$v)
    jc <- sdr$joint_center
    K <- as.matrix(jc[["K"]])
    Vd <- K %*% solve(as.matrix(jc$Qc)) %*% t(K)
    Vs <- as.matrix(ns$get_joint_cov(f$v)$V)
    sc <- sqrt(outer(diag(Vd), diag(Vd)))
    vrel <- max(abs(Vs - Vd) / sc)
    # predict()'s drawer: Q mapped, its b block factored in the user's
    # coordinates, against the exact conditional covariance
    Q <- ns$joint_precision(f$v)
    rn <- rownames(Q)
    map <- ns$fit_draw_space(f$v)$map
    pos_d <- unlist(lapply(unique(map$comp), function(cp) which(rn == cp)))
    pos_r <- setdiff(seq_len(nrow(Q)), pos_d)
    Qrr <- methods::as(Matrix::forceSymmetric(Q[pos_r, pos_r, drop = FALSE]),
                       "CsparseMatrix")
    ch <- Matrix::Cholesky(Qrr, perm = TRUE, LDL = FALSE)
    Wd <- as.matrix(Matrix::solve(ch, diag(length(pos_r)), system = "A"))
    Kr <- K[pos_r, pos_r, drop = FALSE]
    We <- Kr %*% solve(as.matrix(jc$Qc)[pos_r, pos_r, drop = FALSE]) %*% t(Kr)
    dvar <- max(abs(diag(Wd) / diag(We) - 1))
    # the drawer's mean shift per unit move of the drawn parameters
    Jd <- as.matrix(Matrix::solve(ch, Q[pos_r, pos_d, drop = FALSE], system = "A"))
    Je <- -as.matrix(K[pos_r, pos_r] %*% solve(as.matrix(jc$Qc)[pos_r, pos_r],
      as.matrix(jc$Qc)[pos_r, pos_d] %*% solve(K[pos_d, pos_d])))
    jrel <- max(abs(-Jd - Je)) / max(abs(Je))
    extra <- sprintf("| same fit %s, dense route vs sparse %.2e | V vs dense %.2e | drawer var %.2e, shift %.2e",
                     same, rel(e$v, e2), vrel, dvar, jrel)
  }
  cat(sprintf("%-5s s %-4g seed %d | fitted SE vs twin %.2e (%.2f s) sparse %-5s probe %-5s loss %s | warn fit [%s] fitted [%s] predict [%s] %s\n",
              kind, s, seed, rel(e$v, ez), tf, sp, probe,
              format(pl %||% NA, digits = 2), f$w, e$w, pr$w, extra))
}
cat("END\n")
