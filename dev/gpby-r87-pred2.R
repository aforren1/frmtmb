# Lane gpby (round of 2026-12-03), item 1, brms #1979 (second version of
# dev/gpby-r87-pred.R: the exact form on its own coarse-grid data, and the
# exact form's conditional_effects() at seen positions): the predictions of a
# gp(by = factor) term beside other gp() terms. brms 2.23.0's
# predictor_gp() ASSIGNED a by-level's field to its rows
# (eta[, Igp] <- ...), which dropped every gp() term before it on those
# rows; brms 2.24.0 adds it. This script compares, at frmtmb's estimates:
#   frmtmb  frm_linpred(), fitted(), predict() (mean), conditional_effects()
#   brms    posterior_epred() and conditional_effects() of a Fixed_param
#           brmsfit whose draws are frmtmb's estimates (helper-brms-methods.R)
#   direct  intercept + sum over blocks of multiplier * field, from each
#           block's coefficients alone (hsgp basis rebuilt here; the exact
#           field at seen positions, and its kriging mean at unseen ones
#           from a squared exponential kernel written here)
#   Rscript dev/gpby-r87-pred.R <arm>
#     arm = after   : wt-gpby-lib, uplib-r87 (brms 2.24.0), rellib-r25
#     arm = before  : uplib-r87, rellib-r25 (frmtmb 0.86.0, brms 2.24.0)
#     arm = brms223 : rellib-r25, user library (frmtmb 0.86.0, brms 2.23.0)
arm <- commandArgs(TRUE)[1]
libs <- switch(arm,
  after = c("C:/Users/adf44/source/r/wt-gpby-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25"),
  before = c("C:/Users/adf44/source/r/uplib-r87",
             "C:/Users/adf44/source/r/rellib-r25"),
  brms223 = c("C:/Users/adf44/source/r/rellib-r25"))
.libPaths(c(libs, "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
Sys.setenv(R_MAKEVARS_USER = "C:/Users/adf44/Documents/.R/Makevars.win",
           FRMTMB_STAN_CACHE = normalizePath("dev/stan-cache"))
suppressMessages({library(testthat); library(frmtmb)})
cat("ARM", arm, "| frmtmb", format(packageVersion("frmtmb")), "at",
    find.package("frmtmb"), "| brms", format(packageVersion("brms")), "at",
    find.package("brms"), "\n")
for (h in c("helper-brms.R", "helper-brms-methods.R")) {
  sys.source(file.path("tests/testthat", h), envir = globalenv())
}
coef_b <- frmtmb:::coef_b
hsgp_basis <- frmtmb:::hsgp_basis
cs_entry <- frmtmb:::cs_entry

set.seed(19790)
n <- 90
d <- data.frame(x = runif(n, 0, 10), z = runif(n, 0, 10),
                g = factor(rep(c("a", "b", "c"), length.out = n)))
d$y <- 1 + sin(d$x) * c(1, -1, 0.5)[d$g] + 0.8 * cos(d$z) +
  rnorm(n, 0, 0.3)
nd <- data.frame(x = rep(seq(0.25, 9.75, length.out = 7), 3),
                 z = rep(seq(0.5, 9.5, length.out = 7), 3),
                 g = factor(rep(c("a", "b", "c"), each = 7)))
# The exact form on a coarse grid of positions and a rough curve, so that
# the fitted kernels are well conditioned: the map from brms's zgp to the
# field amplifies a difference of the two programs' kernels (rounding, and
# the nugget, 1e-12 absolute in brms and relative in frmtmb) by the
# kernel's condition number, which on d's continuous positions read 1.8e-3
# of the field (dev/gpby-r87-out/pred-before.log of dev/gpby-r87-pred.R).
xg <- seq(0, 10, by = 1.25)
zg <- seq(0.5, 9.5, by = 1.5)
de <- data.frame(x = sample(xg, n, TRUE), z = sample(zg, n, TRUE),
                 g = factor(rep(c("a", "b", "c"), length.out = n)))
de$y <- 1 + sin(2.5 * de$x) * c(1, -1, 0.5)[de$g] +
  0.8 * cos(2.5 * de$z) + rnorm(n, 0, 0.3)
nde <- data.frame(x = rep(xg[-1] - 0.625, 3),
                  z = rep(zg[c(1:7, 1)] + 0.75, 3),
                  g = factor(rep(c("a", "b", "c"), each = 8)))
d0 <- d
nd0 <- nd

rel <- function(a, b) max(abs(a - b)) / max(abs(b))
fmt <- function(v) formatC(v, format = "e", digits = 3)

# the direct computation: each block's own coefficients, its rows through
# the by-factor's indicator, summed over the blocks
direct <- function(fit, data) {
  lp <- fit$frame[["linpreds"]][[1]]
  bks <- fit$frame[["re_blocks"]]
  eta <- rep(fit$estimates[["beta"]][[1]], nrow(data))
  gfit <- fit$data$g
  for (gi in lp[["gps"]]) {
    bk <- bks[[gi$block_id]]
    cf <- as.numeric(coef_b(fit)[bk[["c_idx"]]])
    xv <- as.matrix(data[, vapply(gi$exprs, deparse, ""), drop = FALSE])
    # the by-level of this block, from brms's sub-GP name (gpxga, ...)
    sfx <- bk[["gp_brms"]][["sfx1"]] %||% ""
    lev <- NA_character_
    if (!is.null(gi$by)) lev <- sub("^.*g", "", sfx)
    w <- if (is.na(lev)) rep(1, nrow(data)) else
      as.numeric(as.character(data$g) == lev)
    th <- fit$estimates[["theta"]][bk[["theta_idx"]]]
    if (gi$type == "hsgp") {
      Phi <- hsgp_basis(sweep(xv / gi$dmax, 2, gi$center), gi$omega, gi$L)
      eta <- eta + w * as.numeric(Phi %*% cf)
    } else {
      pos <- gi$positions
      l <- exp(th[2])
      kern <- function(a, b) exp(-outer(a[, 1], b[, 1], "-")^2 / (2 * l^2))
      K <- kern(pos, pos)
      Kfrm <- as.matrix(cs_entry("gp")$vcov(c(0, th[-1]), bk))
      kchk <- max(abs(K - Kfrm))
      j <- match(xv[, 1], pos[, 1])
      f <- numeric(nrow(data))
      f[!is.na(j)] <- cf[j[!is.na(j)]]
      un <- which(is.na(j))
      if (length(un)) {
        Ks <- kern(xv[un, , drop = FALSE], pos)
        f[un] <- as.numeric(Ks %*% solve(K + diag(1e-12, nrow(K)), cf))
      }
      attr(eta, "kchk") <- max(attr(eta, "kchk") %||% 0, kchk)
      attr(eta, "kappa") <- max(attr(eta, "kappa") %||% 0,
                                kappa(K, exact = TRUE))
      eta <- eta + w * f
    }
  }
  eta
}

specs <- list(
  hs_z_by = "y ~ gp(z, k = 20) + gp(x, by = g, k = 20)",
  hs_by_z = "y ~ gp(x, by = g, k = 20) + gp(z, k = 20)",
  hs_x_by = "y ~ gp(x, k = 20) + gp(x, by = g, k = 20)",
  hs_by_x = "y ~ gp(x, by = g, k = 20) + gp(x, k = 20)",
  ex_z_by = "y ~ gp(z) + gp(x, by = g)",
  ex_by_z = "y ~ gp(x, by = g) + gp(z)",
  ex_x_by = "y ~ gp(x) + gp(x, by = g)",
  ex_by_x = "y ~ gp(x, by = g) + gp(x)")

for (nm in names(specs)) {
  fo <- as.formula(specs[[nm]])
  exact <- grepl("^ex", nm)
  d <- if (exact) de else d0
  nd <- if (exact) nde else nd0
  t0 <- proc.time()[["elapsed"]]
  ws <- character()
  fit <- withCallingHandlers(frm(bf(fo), data = d, family = gaussian()),
    warning = function(w) {
      ws <<- c(ws, class(w)[1])
      invokeRestart("muffleWarning")
    })
  cat("==", nm, specs[[nm]], "| conv", fit$opt$convergence, "| logLik",
      format(as.numeric(logLik(fit)), digits = 10), "| warnings",
      if (length(ws)) paste(ws, collapse = ",") else "none", "\n")
  dir_in <- direct(fit, d)
  lp_in <- as.numeric(frm_linpred(fit))
  fi_in <- as.numeric(fitted(fit, summary = TRUE)[, "Estimate"])
  cat("  in-sample  frm_linpred vs direct rel", fmt(rel(lp_in, dir_in)),
      "| kernel check", fmt(attr(dir_in, "kchk") %||% 0),
      "| largest kappa(K)", fmt(attr(dir_in, "kappa") %||% NA_real_),
      "| fitted(Estimate) vs direct rel", fmt(rel(fi_in, dir_in)), "\n")
  bb <- tryCatch(brms_fixed_fit(brms::bf(fo), gaussian(), d, fit,
                                ndraws = if (exact) 4000 else 10),
                 error = function(e) e)
  if (inherits(bb, "error")) {
    cat("  brms ERROR:", conditionMessage(bb), "\n")
    next
  }
  ep_in <- brms::posterior_epred(bb)
  cat("  in-sample  brms epred (draw 1) vs direct rel",
      fmt(rel(ep_in[1, ], dir_in)), "| draws identical",
      isTRUE(all(apply(ep_in, 2, function(v) diff(range(v)) == 0))), "\n")
  # rows where the brms 2.23.0 overwrite would bite: by-term rows beside
  # an earlier gp term, i.e. every row
  dir_nd <- direct(fit, nd)
  lp_nd <- as.numeric(frm_linpred(fit, newdata = nd))
  cat("  newdata    frm_linpred vs direct rel", fmt(rel(lp_nd, dir_nd)), "\n")
  set.seed(1)
  ep_nd <- brms::posterior_epred(bb, newdata = nd)
  if (!exact) {
    cat("  newdata    brms epred (draw 1) vs direct rel",
        fmt(rel(ep_nd[1, ], dir_nd)), "\n")
  } else {
    # brms draws an unseen position from the conditional per draw; its
    # mean over 4000 identical parameter draws estimates the kriging mean
    m <- colMeans(ep_nd)
    se <- apply(ep_nd, 2, sd) / sqrt(nrow(ep_nd))
    zz <- (m - dir_nd) / se
    cat("  newdata    brms epred mean over", nrow(ep_nd),
        "draws vs direct: max |z|", format(max(abs(zz)), digits = 4),
        "| max |diff| / max |direct|", fmt(rel(m, dir_nd)), "\n")
  }
  # conditional_effects on x:g at the grid (z held at its mean by both)
  # the exact form at seen positions, z held at a seen one too, where
  # brms's field is the fitted one rather than a draw
  xs <- if (exact) xg[c(2, 5, 7)] else c(1.5, 4.5, 7.5)
  # (frmtmb refuses conditions = NULL, brms's default: filed)
  cond <- if (exact && grepl("gp(z", specs[[nm]], fixed = TRUE)) {
    data.frame(z = zg[3])
  }
  ce_b <- brms::conditional_effects(bb, "x:g", conditions = cond,
    int_conditions = list(x = xs))[[1]]
  ce_f <- suppressMessages(conditional_effects(fit, "x:g",
    conditions = cond %||% list(), int_conditions = list(x = xs))[[1]])
  key <- function(ce) paste(ce$x, ce$g)
  ce_f <- ce_f[match(key(ce_b), key(ce_f)), ]
  ndc <- data.frame(x = ce_b$x, g = ce_b$g)
  if (!is.null(ce_b$z)) ndc$z <- ce_b$z
  dir_ce <- direct(fit, ndc)
  cat("  CE x:g     brms z held", format(ce_b$z[1] %||% NA, digits = 10),
      "frm z held", format(ce_f$z[1], digits = 10), "\n")
  cat("  CE x:g     frm estimate vs direct rel",
      fmt(rel(ce_f$estimate__, dir_ce)),
      "| brms estimate vs direct rel", fmt(rel(ce_b$estimate__, dir_ce)),
      "\n")
  cat("  seconds", format(proc.time()[["elapsed"]] - t0, digits = 3), "\n")
}
cat("DONE\n")
