# rel085 key-table copy (lane parity3) of dev/reviews/parity3-short-route.R.
# Edits to the lane script (paths, libraries and the lib: line only;
# every computation, seed and design is unchanged):
#   - .libPaths: c(rellib-r24, user lib) (was wt-parity3-lib, rellib-r23, user lib); frmtmb.spatial (esicar) now comes from rellib-r24
#   - added one cat("lib: frmtmb <version> from <library>") line (output only)
# ----- original script follows -----
# Short check of lane parity3, fix round 1: the "sparse" route of
# ranef() and coef() against the dense joint covariance (get_joint_cov(),
# what predictions read) on the same fit. The dense arm replaces
# re_cov_ctx() in the loaded namespace (this process only) by one that
# always returns route "jc" from get_joint_cov(). For each fit: the route
# the lane picks, the sdreport fields that decide it, and the largest
# |sparse / dense - 1| of Est.Error over every ranef() and coef() cell.
# Also (c): the size guard on the rows that read several modes.
#   Rscript dev/reviews/parity3-short-route.R > \
#     dev/reviews/parity3-short-route.txt 2>&1
.libPaths(c("C:/Users/adf44/source/r/rellib-r24",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib: frmtmb", format(packageVersion("frmtmb")), "from", dirname(find.package("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
orig_ctx <- get("re_cov_ctx", ns)
dense_ctx <- function(object) {
  jc <- get("get_joint_cov", ns)(object)
  if (!any(jc$names == "b")) return(list(route = "nob",
                                         names = character(0)))
  c(list(route = "jc"), jc)
}
set_ctx <- function(f) {
  unlockBinding("re_cov_ctx", ns)
  assign("re_cov_ctx", f, envir = ns)
  lockBinding("re_cov_ctx", ns)
}
cap <- function(e) {
  ws <- character()
  v <- withCallingHandlers(tryCatch(e, error = function(c) c),
    warning = function(w) {
      ws <<- c(ws, paste0("[", class(w)[1], "] ",
                          substr(conditionMessage(w), 1, 120)))
      invokeRestart("muffleWarning")
    }, message = function(m) invokeRestart("muffleMessage"))
  list(v = v, ws = unique(ws))
}
se_cells <- function(x) {
  if (inherits(x, "error")) return(NULL)
  unlist(lapply(unclass(x), function(a) as.vector(a[, "Est.Error", ])))
}
flags <- function(fit) {
  sdr <- get("sdr_of", ns)(fit)
  sprintf("se_lost %d prop %s root %s joint_root %s whiten %s",
          length(sdr$se_lost), !is.null(sdr$cov_fixed_prop),
          !is.null(sdr$cov_fixed_root), !is.null(sdr$joint_root),
          !is.null(fit$beta_whiten))
}
compare <- function(label, fit, coef_too = TRUE) {
  if (inherits(fit, "error")) {
    cat(sprintf("%-22s FIT ERROR %s\n", label, conditionMessage(fit)))
    return(invisible())
  }
  ctx <- cap(orig_ctx(fit))
  route <- if (inherits(ctx$v, "error")) paste("ERROR",
    conditionMessage(ctx$v)) else ctx$v$route %||% "NULL"
  set_ctx(orig_ctx)
  rs <- cap(ranef(fit))
  cs <- if (coef_too) cap(coef(fit))
  set_ctx(dense_ctx)
  rd <- cap(ranef(fit))
  cd <- if (coef_too) cap(coef(fit))
  set_ctx(orig_ctx)
  rat <- function(a, b) {
    if (is.null(a) || is.null(b)) return("n/a")
    ok <- is.finite(a) & is.finite(b) & b > 0
    sprintf("%.2e (finite %d/%d sparse, %d/%d dense)",
            if (any(ok)) max(abs(a[ok] / b[ok] - 1)) else NA,
            sum(is.finite(a)), length(a), sum(is.finite(b)), length(b))
  }
  cat(sprintf("%-22s route %-6s %s\n", label, route, flags(fit)))
  cat(sprintf("    ranef max|s/d-1| %s\n",
              rat(se_cells(rs$v), se_cells(rd$v))))
  if (inherits(rs$v, "error")) cat("    ranef ERROR", conditionMessage(rs$v),
                                   "\n")
  if (coef_too) {
    cat(sprintf("    coef  max|s/d-1| %s\n",
                rat(se_cells(cs$v), se_cells(cd$v))))
    if (inherits(cs$v, "error")) cat("    coef ERROR",
                                     conditionMessage(cs$v), "\n")
  }
  w <- unique(c(rs$ws, cs$ws))
  if (length(w)) cat("    sparse-arm warnings:", w, sep = "\n      ")
  if (length(w)) cat("\n")
}
`%||%` <- function(a, b) if (is.null(a)) b else a
fitq <- function(...) cap(frm(...))$v

data("sleepstudy", package = "lme4", envir = environment())
fs <- bf(Reaction ~ Days + (Days | Subject))
compare("sleep ML", fitq(fs, family = gaussian(), data = sleepstudy))
compare("sleep REML", fitq(fs, family = gaussian(), data = sleepstudy,
                           REML = TRUE))
compare("sleep profile", fitq(fs, family = gaussian(), data = sleepstudy,
                              control = frmtmb_control(profile = TRUE)))

set.seed(20261124)
n <- 240
g <- factor(rep(sprintf("g%02d", 1:24), each = 10))
x <- rnorm(n)
z <- rnorm(n)
u <- rnorm(24, 0, 0.7)[g]
v <- rnorm(24, 0, 0.3)[g]
dd <- data.frame(g, x, z,
                 y = 1 + 0.5 * x + u + rnorm(n, 0, exp(-0.2 + 0.3 * z + v)))
lat <- 0.8 * x + u + rlogis(n)
dd$ord <- factor(cut(lat, c(-Inf, -1, 0.5, 2, Inf), labels = FALSE),
                 ordered = TRUE)
dd$cnt <- rpois(n, exp(0.2 + 0.3 * x + u))
dd$xw <- runif(n, 0, 10)
dd$yp <- 1 + 0.3 * dd$xw - 0.02 * dd$xw^2 + u + rnorm(n, 0, 0.5)
dd$xs <- 1000 * x
dd$ys <- 1 + 0.5 * x + u + rnorm(24, 0, 0.4)[g] * x + rnorm(n)
compare("cumulative", fitq(bf(ord ~ x + (1 | g)), family = cumulative(),
                           data = dd))
compare("acat cs()", fitq(bf(ord ~ cs(x) + (1 | g)), family = acat(),
                          data = dd))
compare("dist mu+sigma", fitq(bf(y ~ x + (1 | g), sigma ~ z + (1 | g)),
                              family = gaussian(), data = dd))
compare("poisson slope", fitq(bf(cnt ~ x + (1 + x | g)),
                              family = poisson(), data = dd))
compare("autoscale x*1000", fitq(bf(ys ~ xs + (1 + xs | g)),
                                 family = gaussian(), data = dd))
fp <- bf(yp ~ poly(xw, 7, raw = TRUE) + (1 | g))
compare("poly7 ML", fitq(fp, family = gaussian(), data = dd))
compare("poly7 REML", fitq(fp, family = gaussian(), data = dd, REML = TRUE))
compare("poly7 profile", fitq(fp, family = gaussian(), data = dd,
                              control = frmtmb_control(profile = TRUE)))
compare("asym_laplace (1|g)", fitq(bf(y ~ x + (1 | g)),
                                   family = asym_laplace(), data = dd))
compare("short stop", fitq(bf(cnt ~ x + (1 + x | g)), family = poisson(),
                           data = dd,
                           control = frmtmb_control(eval.max = 4,
                                                    iter.max = 3)))
compare("rr d=1", fitq(bf(y ~ x + rr(0 + x + z | g, d = 1)),
                       family = gaussian(), data = dd))
dg <- dd[1:60, ]
compare("gp exact + (1|g)", fitq(bf(y ~ gp(x) + (1 | g)), family = gaussian(),
                                 data = dg))
# frm_multiple: the pooled answers are each fit's, so compare per fit
dl <- lapply(1:3, function(i) {
  di <- dd
  di$y <- di$y + rnorm(n, 0, 0.2)
  di
})
fm <- cap(frm_multiple(bf(y ~ x + (1 | g)), family = gaussian(),
                       data = dl))$v
if (!inherits(fm, "error")) {
  set_ctx(orig_ctx)
  ps <- se_cells(cap(coef(fm))$v)
  set_ctx(dense_ctx)
  pd <- se_cells(cap(coef(fm))$v)
  set_ctx(orig_ctx)
  cat(sprintf("%-22s pooled coef max|s/d-1| %.2e\n", "frm_multiple",
              max(abs(ps / pd - 1))))
}

# esicar (frmtmb.spatial), positions read through the centering
if (requireNamespace("frmtmb.spatial", quietly = TRUE)) {
  suppressPackageStartupMessages(library(frmtmb.spatial))
  r <- 4; c <- 4
  gr_ <- expand.grid(r = seq_len(r), c = seq_len(c))
  W <- outer(seq_len(16), seq_len(16), function(i, j) {
    as.numeric(abs(gr_$r[i] - gr_$r[j]) + abs(gr_$c[i] - gr_$c[j]) == 1)
  })
  dimnames(W) <- list(paste0("L", 1:16), paste0("L", 1:16))
  set.seed(42)
  loc <- factor(rep(rownames(W), each = 6), levels = rownames(W))
  ds <- data.frame(loc = loc, x = rnorm(96))
  ds$y <- 1 + 0.5 * ds$x + rnorm(16, 0, 1)[loc] + rnorm(96, 0, 0.5)
  fe_ <- fitq(bf(y ~ x + car(W, gr = loc, type = "esicar")),
              family = gaussian(), data = ds, data2 = list(W = W))
  compare("esicar", fe_)
}

# ---- (c) the size guard on rows that read several modes
cat("\n## frmtmb.ranef_dense_max = 5\n")
op <- options(frmtmb.ranef_dense_max = 5L)
guard <- function(label, fit) {
  if (inherits(fit, "error")) return(invisible())
  r <- cap(ranef(fit))
  cf <- cap(coef(fit))
  options(op)
  rr_ <- cap(ranef(fit))
  options(frmtmb.ranef_dense_max = 5L)
  a <- se_cells(r$v)
  b <- se_cells(rr_$v)
  same <- is.finite(a)
  cat(sprintf("%-18s ranef NA %d of %d; finite cells equal to unguarded: %s\n",
              label, sum(is.na(a)), length(a),
              if (any(same)) format(max(abs(a[same] / b[same] - 1)),
                                    digits = 3) else "none finite"))
  cat("   ranef warnings:", r$ws, "\n   coef warnings:", cf$ws, "\n")
  cat(sprintf("   coef NA %d of %d\n", sum(is.na(se_cells(cf$v))),
              length(se_cells(cf$v))))
}
guard("rr d=1", fitq(bf(y ~ x + rr(0 + x + z | g, d = 1)),
                     family = gaussian(), data = dd))
guard("gp exact", fitq(bf(y ~ gp(x) + (1 | g)), family = gaussian(),
                       data = dg))
if (exists("fe_")) guard("esicar", fe_)
guard("(1|g) positionwise", fitq(bf(y ~ x + (1 | g)), family = gaussian(),
                                 data = dd))
options(op)
cat("done\n")
