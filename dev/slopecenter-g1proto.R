# Lane slopecenter, fix round 4 (G1): marginaleffects in coordinates
# that hold no cancellation, prototyped in this session only. Arms:
#   user   the user's coordinates, gate off (the reviewer's "gate off")
#   cen    the centered coordinates, u = K^-1 v
#   cens   the centered coordinates scaled by their SEs and offset by
#          a0, u = a0 + D^-1 K^-1 (v - v_hat), so that marginaleffects'
#          step (sqrt(eps) |u|) is a fixed share of each SE
# SE error against the twin on the standardized column, per kind of row.
# Usage: Rscript dev/slopecenter-g1proto.R [a0]
setwd("C:/Users/adf44/source/r/frmtmb-wt-slopecenter")
.libPaths(c("C:/Users/adf44/source/r/wt-slopecenter-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({library(frmtmb); library(marginaleffects)})
a <- commandArgs(TRUE)
a0 <- if (length(a)) as.numeric(a[1]) else 2048
ns <- asNamespace("frmtmb")
mns <- asNamespace("marginaleffects")
orig <- list(gc = ns$get_coef.frmtmb_fit, sc = ns$set_coef.frmtmb_fit,
             gv = ns$get_vcov.frmtmb_fit)
arm <- "user"
cmap <- function(model, dots) {
  jc <- ns$sdr_joint_of(model)$joint_center
  if (is.null(jc)) return(NULL)
  rn <- names(model$obj$env$par)
  pos <- unlist(lapply(c("beta", "betad", ns$interop_extra_comps(model)),
                       function(cp) which(rn == cp)))
  rp <- ns$interop_re_part(model, dots)
  if (!is.null(rp)) {
    isb <- rp$comp == "b"
    rpos <- integer(length(rp$idx))
    rpos[isb] <- which(rn == "b")[rp$idx[isb]]
    rpos[!isb] <- which(rn == "theta")[rp$idx[!isb]]
    pos <- c(pos, rpos)
  }
  K <- jc$K
  M <- as.matrix(K[pos, pos, drop = FALSE])
  off <- K[pos, -pos, drop = FALSE]
  if (length(off) && max(abs(off)) > 1e-12 * max(abs(M))) return(NULL)
  E <- Matrix::sparseMatrix(i = pos, j = seq_along(pos), x = 1,
                            dims = c(nrow(K), length(pos)))
  L <- Matrix::Cholesky(Matrix::forceSymmetric(jc$Qc))
  Vc <- as.matrix(Matrix::solve(L, E))[pos, , drop = FALSE]
  Vc <- (Vc + t(Vc)) / 2
  D <- sqrt(diag(Vc))
  v0 <- orig$gc(model)
  if (!is.null(rp)) {
    v0 <- c(v0[seq_len(length(v0))])
  }
  list(pos = pos, M = M, Mi = solve(M), D = D, Vc = Vc)
}
gc_new <- function(model, ...) {
  v <- orig$gc(model, ...)
  if (arm == "user" || ns$interop_in_hypotheses()) return(v)
  cm <- cmap(model, list(...))
  if (is.null(cm) || length(cm$pos) != length(v)) return(v)
  model$cache$proto_v0 <- v
  model$cache$proto_cm <- cm
  if (arm == "cen") return(stats::setNames(drop(cm$Mi %*% v), names(v)))
  stats::setNames(rep(a0, length(v)), names(v))
}
sc_new <- function(model, coefs, ...) {
  cm <- model$cache$proto_cm
  if (arm != "user" && !is.null(cm) && length(coefs) == length(cm$pos) &&
      !ns$interop_in_hypotheses()) {
    v <- if (arm == "cen") drop(cm$M %*% coefs) else
      model$cache$proto_v0 + drop(cm$M %*% (cm$D * (coefs - a0)))
    coefs <- stats::setNames(v, names(coefs))
  }
  orig$sc(model, coefs, ...)
}
gv_new <- function(model, vcov = NULL, ...) {
  V <- orig$gv(model, vcov = vcov, ...)
  if (arm == "user" || ns$interop_in_hypotheses()) return(V)
  cm <- cmap(model, list(...))
  if (is.null(cm) || length(cm$pos) != nrow(V)) return(V)
  # a user's covariance is carried in; the default is the centered one
  Vc <- if (is.null(vcov) || isTRUE(vcov)) cm$Vc else
    cm$Mi %*% V %*% t(cm$Mi)
  W <- if (arm == "cen") Vc else Vc / outer(cm$D, cm$D)
  dimnames(W) <- dimnames(V)
  W
}
registerS3method("get_coef", "frmtmb_fit", gc_new, envir = mns)
registerS3method("set_coef", "frmtmb_fit", sc_new, envir = mns)
registerS3method("get_vcov", "frmtmb_fit", gv_new, envir = mns)
unlockBinding("centered_mfx_refused", ns)
assign("centered_mfx_refused", function(fit) FALSE, envir = ns)
lockBinding("centered_mfx_refused", ns)

mkd <- function(seed, s, ng = 20, yscale = 1, ylev = 0, fam = "gau") {
  set.seed(seed)
  g <- factor(rep(seq_len(ng), each = 15))
  n <- length(g)
  z <- rnorm(n)
  eta <- 0.5 + rnorm(ng, 0, 0.5)[g] + rnorm(ng, 0, 0.5)[g] * z + 0.3 * z
  y <- if (fam == "pois") rpois(n, exp(eta / 2)) else
    ylev + yscale * (eta + rnorm(n))
  data.frame(g = g, x = 2000 + s * z, y = y, z = z)
}
rel <- function(a, b) max(abs(a - b) / abs(b))
pr <- function(f, d, kind, sx = 1) {
  switch(kind,
    insample = predictions(f)$std.error,
    grid = predictions(f, newdata = d)$std.error,
    avg = avg_predictions(f)$std.error,
    slope = avg_slopes(f, variables = "x")$std.error / sx,
    grid_cl = predictions(f, newdata = d, vcov = ~ g)$std.error)
}
designs <- list(
  base = list(), y1000 = list(yscale = 1000, ylev = 5000),
  ng100 = list(ng = 100), pois = list(fam = "pois"))
for (dn in names(designs)) for (s in c(0.3, 0.1, 0.03, 0.01)) {
  for (seed in c(11, 12)) {
    d <- do.call(mkd, c(list(seed = seed, s = s), designs[[dn]]))
    m <- mean(d$x); sx <- sd(d$x)
    dz <- d; dz$x <- (d$x - m) / sx
    fam <- if (identical(designs[[dn]]$fam, "pois")) poisson() else gaussian()
    f <- suppressWarnings(frm(y ~ x + (1 + x | g), data = d, family = fam))
    fz <- suppressWarnings(frm(y ~ x + (1 + x | g), data = dz, family = fam))
    nd <- data.frame(g = d$g[c(1, 16, 31)], x = 2000 + s * c(-1, 0, 2))
    ndz <- nd; ndz$x <- (nd$x - m) / sx
    for (kind in c("insample", "grid", "avg", "slope", "grid_cl")) {
      ref <- suppressWarnings(tryCatch(pr(fz, ndz, kind, 1),
                                       error = function(e) NA_real_))
      out <- vapply(c("user", "cen", "cens"), function(ar) {
        arm <<- ar
        rm(list = intersect(c("proto_cm", "proto_v0"), ls(f$cache)),
           envir = f$cache)
        v <- suppressWarnings(tryCatch(pr(f, nd, kind, sx),
                                       error = function(e) NA_real_))
        rel(v, ref)
      }, 0)
      cat(sprintf("%-6s s %-4g seed %d %-8s | user %.1e  cen %.1e  cens %.1e\n",
                  dn, s, seed, kind, out[1], out[2], out[3]))
    }
  }
}
