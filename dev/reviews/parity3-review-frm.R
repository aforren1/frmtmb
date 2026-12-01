# Review of lane parity3: frmtmb's ranef() and coef() on the ten review
# models (dev/reviews/parity3-review-data.R), saved for the side-by-side
# with brms (dev/reviews/parity3-review-cmp.R). Also an independent check
# of coef()'s Est.Error: fitted(scale = "linear") at covariates 0 on one
# level reads the same sum (fixed intercept plus that level's mode) by the
# prediction path, not by coef()'s own gradient.
#   Rscript dev/reviews/parity3-review-frm.R > \
#     dev/reviews/parity3-review-frm.txt 2>&1
.libPaths(c("C:/Users/adf44/source/r/wt-parity3-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), "from",
    dirname(system.file(package = "frmtmb")), "\n")
here <- "C:/Users/adf44/source/r/frmtmb-wt-parity3/dev/reviews"
source(file.path(here, "parity3-review-data.R"))
dd <- p3r_data()
models <- p3r_models(bf, gaussian, categorical, acat, gr = gr, mm = mm,
                     cs = cs, set_rescor = set_rescor)
res <- list()
fits <- list()
for (nm in names(models)) {
  m <- models[[nm]]
  t0 <- proc.time()[["elapsed"]]
  fit <- tryCatch(
    withCallingHandlers(
      if (is.null(m$fam)) frm(m$f, data = dd) else
        frm(m$f, family = m$fam, data = dd),
      warning = function(w) {
        cat("  fit warning:", conditionMessage(w), "\n")
        invokeRestart("muffleWarning")
      }),
    error = function(e) e)
  if (inherits(fit, "error")) {
    cat("\n####", nm, "FIT ERROR", conditionMessage(fit), "\n")
    res[[nm]] <- list(err = conditionMessage(fit))
    next
  }
  fits[[nm]] <- fit
  wrn <- character(0)
  grab <- function(e) withCallingHandlers(
    tryCatch(e, error = function(c) c),
    warning = function(w) {
      wrn <<- c(wrn, paste(class(w)[1], conditionMessage(w)))
      invokeRestart("muffleWarning")
    })
  re <- grab(ranef(fit))
  cf <- grab(coef(fit))
  res[[nm]] <- list(ranef = re, coef = cf, fixef = fixef(fit), warn = wrn)
  cat("\n####", nm, "secs", round(proc.time()[["elapsed"]] - t0),
      " logLik", format(as.numeric(logLik(fit)), digits = 10), "\n")
  if (length(wrn)) cat("  method warnings:", wrn, sep = "\n   ")
  for (w in c("ranef", "coef")) {
    x <- res[[nm]][[w]]
    if (inherits(x, "error")) {
      cat(w, "ERROR", conditionMessage(x), "\n")
      next
    }
    for (g in names(x)) {
      a <- unclass(x)[[g]]
      cat(w, " $", g, " [", paste(dim(a), collapse = " x "), "]\n", sep = "")
      cat("  levels:", paste(dimnames(a)[[1]], collapse = " "), "\n")
      cat("  stats:", paste(dimnames(a)[[2]], collapse = " "), "\n")
      cat("  coefs:", paste(dimnames(a)[[3]], collapse = " "), "\n")
      oth <- setdiff(names(attributes(a)), c("dim", "dimnames"))
      if (length(oth)) cat("  other attributes:", oth, "\n")
      q <- a[, "Estimate", , drop = FALSE] +
        qnorm(0.975) * a[, "Est.Error", , drop = FALSE]
      cat("  max |Q97.5 - (Est + 1.96 SE)|:",
          format(max(abs(a[, "Q97.5", ] - q[, 1, ]), na.rm = TRUE),
                 digits = 3),
          " NaN/NA Est.Error:", sum(!is.finite(a[, "Est.Error", ])), "\n")
    }
  }
}
saveRDS(res, file.path(here, "parity3-review-frm.rds"))

# ---- coef() Est.Error against fitted(scale = "linear") on one level
chk <- function(label, fit, arr, coefname, nd, ...) {
  wl <- character(0)
  fv <- withCallingHandlers(
    tryCatch(fitted(fit, newdata = nd, scale = "linear", ...),
             error = function(e) e),
    warning = function(w) {
      wl <<- c(wl, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  if (inherits(fv, "error")) {
    cat(label, "fitted ERROR", conditionMessage(fv), "\n")
    return(invisible())
  }
  fv <- as.matrix(fv)
  lv <- as.character(nd[[attr(nd, "grp")]])
  ce <- arr[lv, "Estimate", coefname]
  cs <- arr[lv, "Est.Error", coefname]
  cat(sprintf("%-28s est rel %.2e   se ratio coef/fitted: %s\n", label,
              max(abs(ce - fv[, "Estimate"]) / pmax(abs(ce), 1e-8)),
              paste(format(range(cs / fv[, "Est.Error"]), digits = 8),
                    collapse = " to ")))
  if (length(wl)) cat("   warnings:", unique(wl), "\n")
}
mk <- function(.grp, .lv, ...) {
  nd <- data.frame(..., stringsAsFactors = FALSE)
  if (nrow(nd) != length(.lv)) {
    nd <- nd[rep(1, length(.lv)), , drop = FALSE]
  }
  nd[[.grp]] <- factor(.lv, levels = levels(dd[[.grp]]))
  attr(nd, "grp") <- .grp
  nd
}
cat("\n#### coef() Est.Error against fitted(scale = 'linear')\n")
L <- levels(dd$g)
Lh <- levels(dd$h2)
base0 <- list(x = 0, z = 0, xn = 0, a = dd$a[1], b = dd$b[1],
              f = dd$f[1], g1 = dd$g1[1], g2 = dd$g2[1])
if (!is.null(fits$dbar)) {
  chk("dbar Intercept", fits$dbar, unclass(res$dbar$coef)$g, "Intercept",
      do.call(mk, c(list("g", L), base0[c("x")])))
}
if (!is.null(fits$multi)) {
  chk("multi g Intercept (re_form)", fits$multi, unclass(res$multi$coef)$g,
      "Intercept", do.call(mk, c(list("g", L), base0[c("x", "z")],
                                list(h2 = dd$h2[1]))),
      re_formula = ~ (1 + x | g))
  chk("multi h2 Intercept (re_form)", fits$multi,
      unclass(res$multi$coef)$h2, "Intercept",
      do.call(mk, c(list("h2", Lh), base0[c("x", "z")],
                    list(g = dd$g[1]))), re_formula = ~ (1 | h2))
}
if (!is.null(fits$nl)) {
  chk("nl A_Intercept", fits$nl, unclass(res$nl$coef)$g, "A_Intercept",
      do.call(mk, c(list("g", L), base0["xn"], list(h2 = dd$h2[1]))),
      nlpar = "A")
  chk("nl k_Intercept", fits$nl, unclass(res$nl$coef)$h2, "k_Intercept",
      do.call(mk, c(list("h2", Lh), base0["xn"], list(g = dd$g[1]))),
      nlpar = "k")
}
if (!is.null(fits$dsig)) {
  chk("dsig sigma_Intercept", fits$dsig, unclass(res$dsig$coef)$h2,
      "sigma_Intercept",
      do.call(mk, c(list("h2", Lh), base0[c("x", "z")], list(g = dd$g[1]))),
      dpar = "sigma")
  chk("dsig Intercept", fits$dsig, unclass(res$dsig$coef)$g, "Intercept",
      do.call(mk, c(list("g", L), base0[c("x", "z")], list(h2 = dd$h2[1]))))
}
if (!is.null(fits$cat)) {
  chk("cat muB_Intercept", fits$cat, unclass(res$cat$coef)$g,
      "muB_Intercept", do.call(mk, c(list("g", L), base0["x"])),
      dpar = "muB")
  chk("cat muC_Intercept", fits$cat, unclass(res$cat$coef)$g,
      "muC_Intercept", do.call(mk, c(list("g", L), base0["x"])),
      dpar = "muC")
}
if (!is.null(fits$mv)) {
  chk("mv y1_Intercept", fits$mv, unclass(res$mv$coef)$g, "y1_Intercept",
      do.call(mk, c(list("g", L), base0["x"])), resp = "y1")
  chk("mv y2_Intercept", fits$mv, unclass(res$mv$coef)$g, "y2_Intercept",
      do.call(mk, c(list("g", L), base0["x"])), resp = "y2")
}
if (!is.null(fits$grby)) {
  chk("grby Intercept", fits$grby, unclass(res$grby$coef)$g, "Intercept",
      do.call(mk, c(list("g", L), base0["x"],
                    list(f = dd$f[match(L, dd$g)]))))
}
if (!is.null(fits$nest)) {
  chk("nest a Intercept (re_form)", fits$nest, unclass(res$nest$coef)$a,
      "Intercept", do.call(mk, c(list("a", levels(dd$a)), base0["x"],
                                 list(b = dd$b[1]))), re_formula = ~ (1 | a))
}
saveRDS(fits, file.path(here, "parity3-review-frm-fits.rds"))
cat("\ndone\n")
