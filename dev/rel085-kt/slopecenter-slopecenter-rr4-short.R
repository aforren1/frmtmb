# rel085 key-table copy (lane slopecenter) of dev/reviews/slopecenter-rr4-short.R.
# Edits to the lane script (paths, libraries and the lib: line only;
# every computation, seed and design is unchanged):
#   - setwd(): frmtmb-wt-slopecenter -> frmtmb-wt-rel085
#   - od (the .rds directory, written by mfx/sand, read by cmp): "dev/reviews" -> "dev/rel085-log/kt"
#   - after arm .libPaths: c(rellib-r24, user lib) (was wt-slopecenter-lib, rellib-r23, user lib); before arm: c(rellib-r23, user lib) (unchanged)
#   - added one cat("lib: frmtmb <version> from <library>") line (output only)
# ----- original script follows -----
# Short check of lane slopecenter fix round 4.
#  mfx    : user-visible marginaleffects output on a centered fit (names,
#           terms, hypotheses by name, inferences(), a user vcov matrix
#           and function), against the twin on the standardized column,
#           and on a fit with no centering (names, values; saved for an
#           identical() comparison with the base build)
#  reml   : route (b) under REML and profile on designs where the
#           pre-fit may be unsound; the reported objective against the
#           user's tape (logLik, AIC, anova)
#  sand   : vcov_cluster() and sandwich on non-centered fits, saved for
#           an identical() comparison with the base build
#  cmp    : the identical() comparisons of the saved results
# Usage: Rscript slopecenter-rr4-short.R <part> <before|after>
a <- commandArgs(TRUE)
part <- a[1]; arm <- a[2]
setwd("C:/Users/adf44/source/r/frmtmb-wt-rel085")
od <- "dev/rel085-log/kt"
if (part == "cmp") {
  for (nm in c("mfxplain", "sand")) {
    b <- readRDS(file.path(od, sprintf("slopecenter-rr4-%s-before.rds", nm)))
    x <- readRDS(file.path(od, sprintf("slopecenter-rr4-%s-after.rds", nm)))
    for (k in names(x)) {
      cat(sprintf("%-9s %-28s identical: %s%s\n", nm, k, identical(b[[k]], x[[k]]),
                  if (!identical(b[[k]], x[[k]]) && is.numeric(unlist(x[[k]])) &&
                      length(unlist(x[[k]])) == length(unlist(b[[k]])))
                    sprintf("  (max rel diff %.1e)", max(abs(unlist(x[[k]]) - unlist(b[[k]])) /
                                                       pmax(abs(unlist(b[[k]])), 1e-300)))
                  else ""))
    }
  }
  quit("no")
}
.libPaths(c(if (arm == "after") "C:/Users/adf44/source/r/rellib-r24" else
              "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({library(frmtmb); library(marginaleffects)})
ns <- asNamespace("frmtmb")
cat("lib:", find.package("frmtmb"), "part", part, "\n")
cat("lib: frmtmb", format(packageVersion("frmtmb")), "from", dirname(find.package("frmtmb")), "\n")
mkd <- function(seed, c0, s, ng = 20) {
  set.seed(seed)
  g <- factor(rep(seq_len(ng), each = 15))
  z <- rnorm(length(g))
  eta <- 0.5 + rnorm(ng, 0, 0.5)[g] + rnorm(ng, 0, 0.5)[g] * z + 0.3 * z
  data.frame(g = g, x = c0 + s * z, y = eta + rnorm(length(g)))
}
rel <- function(a, b) max(abs(a - b) / abs(b))
q <- function(expr) {
  w <- character(0)
  v <- withCallingHandlers(tryCatch(expr, error = function(e) e),
    warning = function(c) { w <<- c(w, conditionMessage(c))
                            invokeRestart("muffleWarning") },
    message = function(c) invokeRestart("muffleMessage"))
  list(v = v, w = w)
}
show <- function(label, r, ref = NULL, col = "std.error") {
  if (inherits(r$v, "error")) {
    cat(sprintf("  %-34s ERROR %s\n", label, substr(conditionMessage(r$v), 1, 110)))
    return(invisible())
  }
  v <- r$v
  terms <- if (!is.null(v$term)) paste(unique(v$term), collapse = ",") else "-"
  err <- if (!is.null(ref) && !inherits(ref$v, "error")) tryCatch(rel(as.numeric(v[[col]]), as.numeric(ref$v[[col]])), error = function(e) NA_real_, warning = function(e) NA_real_) else NA
  cat(sprintf("  %-34s rows %d term [%s] NaN %d SE vs twin %.1e warn %d %s\n", label,
              nrow(v), substr(terms, 1, 40), sum(!is.finite(v[[col]])), err,
              length(r$w), substr(paste(unique(r$w), collapse = " || "), 1, 80)))
}
if (part == "mfx") {
  for (cs in list(c(2000, 3), c(2000, 1), c(40, 10), c(2000, 0.1))) {
    d <- mkd(11, cs[1], cs[2])
    m <- mean(d$x); sx <- sd(d$x)
    dz <- d; dz$x <- (d$x - m) / sx
    f <- frm(y ~ x + (1 + x | g), data = d)
    fz <- frm(y ~ x + (1 + x | g), data = dz)
    cat(sprintf("x = %g + %g z\n", cs[1], cs[2]))
    gc <- names(get_coef(f))
    cat("  get_coef names (first 4):", paste(head(gc, 4), collapse = ", "),
        "| twin:", paste(head(names(get_coef(fz)), 4), collapse = ", "), "\n")
    show("hypotheses(f)", q(hypotheses(f)))
    show("hypotheses(f, 'x = 0') alone", q(hypotheses(f, hypothesis = "x = 0")))
    show("hypotheses(fz, 'x = 0') twin alone", q(hypotheses(fz, hypothesis = "x = 0")))
    show("hypotheses(f, 'x = 0') vs twin/sx", q({
      h <- hypotheses(f, hypothesis = "x = 0"); h$std.error <- h$std.error * sx; h
    }), q(hypotheses(fz, hypothesis = "x = 0")))
    show("hypotheses(f, 'b2 = 0') vs twin/sx", q({
      h <- hypotheses(f, hypothesis = "b2 = 0"); h$std.error <- h$std.error * sx; h
    }), q(hypotheses(fz, hypothesis = "b2 = 0")))
    show("comparisons(f, variables = 'x')", q(avg_comparisons(f, variables = list(x = 1))),
         q({r <- avg_comparisons(fz, variables = list(x = 1 / sx)); r}))
    show("avg_slopes(f) (x scaled)", q({r <- avg_slopes(f); r$std.error <- r$std.error * sx; r}),
         q(avg_slopes(fz)))
    show("predictions(vcov = vcov(f))", q(predictions(f, vcov = vcov(f))),
         q(predictions(fz, vcov = vcov(fz))))
    show("predictions(vcov = function)", q(predictions(f, vcov = function(x) vcov(x))),
         q(predictions(fz, vcov = function(x) vcov(x))))
    set.seed(1)
    i1 <- q(inferences(avg_predictions(f), method = "simulation", R = 2000))
    set.seed(1)
    i2 <- q(inferences(avg_predictions(fz), method = "simulation", R = 2000))
    show("inferences(simulation, R = 2000)", i1, i2)
  }
  # a fit with no centering at all: saved for identical() with the base
  d <- mkd(11, 0, 1)
  f <- frm(y ~ x + (1 + x | g), data = d)
  out <- list(
    get_coef = get_coef(f),
    vcov_true = q(marginaleffects::get_vcov(f))$v,
    predictions = as.data.frame(predictions(f))[, c("estimate", "std.error")],
    avg_slopes = as.data.frame(avg_slopes(f))[, c("estimate", "std.error")],
    hyp = tryCatch(as.data.frame(hypotheses(f, hypothesis = "b2 = 0"))[, c("estimate", "std.error")], error = function(e) conditionMessage(e)))
  cat("no centering: basis", !is.null(tryCatch(ns$outer_re_basis(f), error = function(e) NULL)),
      "; get_coef names:", paste(head(names(out$get_coef), 4), collapse = ", "), "\n")
  saveRDS(out, file.path(od, sprintf("slopecenter-rr4-mfxplain-%s.rds", arm)))
}
if (part == "sand") {
  out <- list()
  for (cs in list(c(0, 1, 11), c(0, 1, 12), c(5, 3, 13))) {
    d <- mkd(cs[3], cs[1], cs[2])
    f <- frm(y ~ x + (1 + x | g), data = d)
    k <- sprintf("x%g_%g_s%g", cs[1], cs[2], cs[3])
    out[[paste0(k, "_cluster")]] <- q(vcov_cluster(f, cluster = ~ g))$v
    out[[paste0(k, "_cluster_full")]] <- q(vcov_cluster(f, cluster = ~ g, full = TRUE))$v
    out[[paste0(k, "_sandwich")]] <- q(sandwich::sandwich(f))$v
    out[[paste0(k, "_basis")]] <- if (arm == "after") {
      !is.null(ns$outer_re_basis(f)) } else FALSE
  }
  if (arm == "after") out <- out[!grepl("_basis$", names(out))] else
    out <- out[!grepl("_basis$", names(out))]
  saveRDS(out, file.path(od, sprintf("slopecenter-rr4-sand-%s.rds", arm)))
  for (k in names(out)) cat(k, class(out[[k]])[1], "\n")
}
if (part == "reml") {
  mk <- function(kind, seed, s) {
    set.seed(seed)
    g <- factor(rep(1:24, each = 15))
    n <- length(g)
    z <- rnorm(n)
    b0 <- rnorm(24, 0, 0.6)
    b1 <- switch(kind, cor1 = 0.98 * b0 + rnorm(24, 0, 0.12 * 0.6),
                 sd0 = rnorm(24, 0, 0.02), rnorm(24, 0, 0.4))
    d <- data.frame(g = g, x = if (kind == "plain") s * z else 2000 + s * z)
    d$y <- 0.5 + b0[g] + (0.3 + b1[g]) * z + rnorm(n)
    d
  }
  for (kind in c("plain", "year", "sd0", "cor1")) for (s in c(1, 0.1)) for (mode in c("REML", "profile")) {
    d <- mk(kind, 3, s)
    m <- mean(d$x); sx <- sd(d$x)
    dz <- d; dz$x <- (d$x - m) / sx
    reml <- mode == "REML"
    ctl <- frmtmb_control(profile = mode == "profile")
    r <- q(frm(y ~ x + (1 + x | g), data = d, REML = reml, control = ctl))
    f <- r$v
    fz <- suppressWarnings(frm(y ~ x + (1 + x | g), data = dz, REML = reml, control = ctl))
    if (inherits(f, "error")) { cat(kind, s, mode, "ERROR", conditionMessage(f), "\n"); next }
    # the fitted values are the same quantities in both parameterizations
    er <- q(rel(fitted(f)[, "Estimate"], fitted(fz)[, "Estimate"]))
    est <- if (is.numeric(er$v)) er$v else NA_real_
    fe0 <- er$w
    fe <- q(rel(fitted(f)[, "Est.Error"], fitted(fz)[, "Est.Error"]))
    ll <- as.numeric(logLik(f))
    user <- -as.numeric(f$obj$fn(f$opt$par))
    a1 <- q(AIC(f))
    an <- q(anova(f, frm(y ~ 1 + (1 + x | g), data = d, REML = reml, control = ctl)))
    cat(sprintf("%-4s s %-4g %-7s rb %-5s | fitted est vs twin %.1e, SE %.1e | logLik %.6f, -fn(par) %.6f, diff %.1e | AIC - (2k - 2 logLik) %s | anova %s | warn fit %d fitted %d %s\n",
                kind, s, mode, !is.null(f$opt$prefit_point), est,
                if (is.numeric(fe$v)) fe$v else NA, ll, user, ll - user,
                if (is.numeric(a1$v)) sprintf("%.1e", a1$v - (2 * attr(logLik(f), "df") - 2 * ll)) else "ERR",
                if (inherits(an$v, "error")) paste("ERR", substr(conditionMessage(an$v), 1, 50)) else "ok",
                length(r$w), length(fe0) + length(fe$w), substr(paste(c(r$w, fe0, fe$w), collapse = " || "), 1, 90)))
  }
}
