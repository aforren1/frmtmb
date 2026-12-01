# Second re-review of lane slopecenter (fix round 2, R1): does each
# reader of the joint covariance get the digits the centered tape has,
# and is a loss said? y ~ x + (1 + x | g), x = 2000 + s z. Reference:
# the same model on the standardized column (the twin), its own tape.
# Readers, each against the twin on loads that are invariant to the
# column's affine change:
#   fitted  in-sample fitted() SEs (joint_cov_whole() or the repair)
#   condsd  ranef(condVar = TRUE), the slope's conditional SD (x s)
#   coef    coef()'s slope Est.Error (x s)
#   drawer  predict()'s group-effect draws: z' Qrr^-1 z through the
#           sparse Cholesky of Qrr that predict_b_drawer() takes
#   interop interop_joint_from_outer(): a' V a with Vf = cov.fixed
# Arms: default; joint_root_max = 10 (above the dense limit); route (b)
# off in the session (the polish, a fit at the maximum without
# prefit_point); a prior on class b (no centered tape).
# Usage: Rscript slopecenter-rr2-readers.R <out.log>
setwd("C:/Users/adf44/source/r/frmtmb-wt-slopecenter")
.libPaths(c("C:/Users/adf44/source/r/wt-slopecenter-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("lib:", find.package("frmtmb"), "\n")
mkd <- function(seed, s) {
  set.seed(seed)
  g <- factor(rep(1:20, each = 15))
  z <- rnorm(300)
  eta <- 0.5 + rnorm(20, 0, 0.5)[g] + rnorm(20, 0, 0.5)[g] * z + 0.3 * z
  data.frame(g = g, x = 2000 + s * z, y = eta + rnorm(300))
}
rel <- function(a, b) max(abs(a - b) / abs(b))
swap <- function(name, value) {
  old <- get(name, envir = ns)
  unlockBinding(name, ns); assign(name, value, envir = ns); lockBinding(name, ns)
  old
}
quiet <- function(expr) {
  w <- character(0)
  v <- withCallingHandlers(tryCatch(expr, error = function(e) e),
    warning = function(c) { w <<- c(w, conditionMessage(c))
                            invokeRestart("muffleWarning") },
    message = function(c) invokeRestart("muffleMessage"))
  list(v = v, w = w)
}
# z' Qrr^-1 z for each in-sample row through the drawer's factor
drawer_var <- function(f) {
  Q <- ns$joint_precision(f)
  rn <- rownames(Q)
  r <- which(rn == "b")
  Qrr <- methods::as(Matrix::forceSymmetric(Q[r, r, drop = FALSE]),
                     "CsparseMatrix")
  ch <- Matrix::Cholesky(Qrr, perm = TRUE, LDL = FALSE)
  Z <- as.matrix(f$frame$linpreds[[1]]$Z)
  W <- as.matrix(Matrix::solve(ch, t(Z), system = "A"))
  colSums(t(Z) * W)
}
interop_var <- function(f) {
  V <- ns$interop_joint_from_outer(f, ns$sdr_of(f)$cov.fixed)$V
  Q <- ns$joint_precision(f)
  rn <- rownames(Q)
  lp <- f$frame$linpreds[[1]]
  A <- matrix(0, nrow(lp$X), length(rn))
  A[, which(rn == "b")] <- as.matrix(lp$Z)
  A[, which(rn == "beta")] <- as.matrix(lp$X[, seq_len(lp$n_param_cols), drop = FALSE])
  rowSums((A %*% V) * A)
}
condsd_slope <- function(f) {
  d <- as.data.frame(ranef(f, condVar = TRUE))
  col <- grep("condsd", names(d), value = TRUE)[1]
  term <- grep("term|coef", names(d), value = TRUE)[1]
  d[[col]][d[[term]] %in% c("x")]
}
coef_slope_se <- function(f) {
  co <- coef(f)$g
  co[, "Est.Error", "x"]
}
arms <- c("default", "root10", "norb", "prior")
for (arm in arms) {
  old <- NULL
  if (arm == "root10") options(frmtmb.joint_root_max = 10)
  if (arm == "norb") old <- swap("autoscale_route_b", function(...) NULL)
  for (s in c(1, 0.3, 0.1, 0.03, 0.01)) for (seed in c(11, 12)) {
    d <- mkd(seed, s)
    sx <- sd(d$x)
    dz <- d; dz$x <- (d$x - mean(d$x)) / sx
    pr <- if (arm == "prior") prior(normal(0, 100), class = b)
    fr <- quiet(frm(y ~ x + (1 + x | g), data = d, prior = pr))
    f <- fr$v
    fz <- frm(y ~ x + (1 + x | g), data = dz, prior = pr)
    llgap <- as.numeric(logLik(f)) - as.numeric(logLik(fz))
    # every reader, each with its own warnings
    rd <- list(
      fitted = quiet(rel(fitted(f)[, "Est.Error"], fitted(fz)[, "Est.Error"])),
      condsd = quiet(rel(condsd_slope(f) * sx, condsd_slope(fz))),
      coef = quiet(rel(coef_slope_se(f) * sx, coef_slope_se(fz))),
      drawer = quiet(rel(drawer_var(f), drawer_var(fz))),
      interop = quiet(rel(interop_var(f), interop_var(fz))))
    val <- vapply(rd, function(x) if (inherits(x$v, "error")) NA_real_ else
      as.numeric(x$v), 0)
    nw <- vapply(rd, function(x) length(x$w), 0L)
    lossy <- any(unlist(lapply(rd, `[[`, "w")) != "" &
                   grepl("joint covariance of this fit", unlist(lapply(rd, `[[`, "w"))))
    err <- names(rd)[vapply(rd, function(x) inherits(x$v, "error"), NA)]
    cat(sprintf("%-7s s %-4g seed %d rb %-5s ll-twin %+.1e | fitted %.1e condsd %.1e coef %.1e drawer %.1e interop %.1e | probe %s | lossy warn %-5s | fit warn %d reader warn %s%s\n",
                arm, s, seed, !is.null(f$opt$prefit_point), llgap,
                val[["fitted"]], val[["condsd"]], val[["coef"]], val[["drawer"]],
                val[["interop"]],
                format(signif(f$cache$joint_probe_loss %||% NA, 2)), lossy,
                length(fr$w), paste(nw, collapse = "/"),
                if (length(err)) paste(" ERR:", paste(err, collapse = ","),
                                       substr(conditionMessage(rd[[err[1]]]$v), 1, 80))
                else ""))
  }
  if (arm == "root10") options(frmtmb.joint_root_max = NULL)
  if (!is.null(old)) swap("autoscale_route_b", old)
}
