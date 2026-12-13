# Review of the defect fixes, A: a gp() record holds every block of its
# label. Two fields of one label on one response (c written two ways, so
# the basis and kernel are identical and their sds trade exactly), beside
# a second response whose gp(x, k = 6) ends at its white limit. With the
# standard-error check at the fit and waiting.
#   Rscript dev/rel089-flatfix/review/probe13.R
.libPaths(c(Sys.getenv("PROBE_LIB", "C:/Users/adf44/source/r/rellib-r30"), "C:/Users/adf44/source/r/rellib-r30",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
`%||%` <- function(x, y) if (is.null(x)) y else x
short <- function(x, n = 170) substr(gsub("[[:space:]]+", " ", x), 1, n)
cap <- function(expr) {
  w <- character(0); m <- character(0)
  v <- withCallingHandlers(tryCatch(expr, error = function(e) e),
    warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") },
    message = function(x) { m <<- c(m, conditionMessage(x)); invokeRestart("muffleMessage") })
  list(value = v, warn = w, msg = m)
}
real_at_fit <- get("se_check_at_fit", ns)
wait <- function(on) assignInNamespace("se_check_at_fit", if (on) function(fit) FALSE else real_at_fit, ns)
set.seed(5)
d <- data.frame(x = round(stats::runif(60, 0, 6), 1),
                f = factor(rep(c("a", "b", "c"), length.out = 60)))
set.seed(31)
d$y2 <- 1 + cos(d$x) * (d$f == "a") + stats::rnorm(60, 0, 0.4)
ys_of <- list(s1 = function(x) 1 + 2 * sin(x / 2), s2 = function(x) 1 + 0.5 * x, s3 = function(x) 2 * exp(-(x - 3)^2))
for (yk in names(ys_of)) {
  set.seed(41)
  d$ys <- ys_of[[yk]](d$x) + stats::rnorm(60, 0, 0.2)
  forms <- list(
    solo = bf(ys ~ gp(x, k = 6, c = 5/4) + gp(x, k = 6, c = 1.25)),
    mv = mvbf(bf(ys ~ gp(x, k = 6, c = 5/4) + gp(x, k = 6, c = 1.25)),
              bf(y2 ~ gp(x, k = 6))) + set_rescor(FALSE))
  for (fn in names(forms)) for (w in c(FALSE, TRUE)) {
    wait(w)
    cat(sprintf("\n== ys %s, %s, SE check %s\n", yk, fn, if (w) "WAITING" else "at fit"))
    r <- cap(frm(forms[[fn]], data = d, family = gaussian()))
    if (inherits(r$value, "error")) { cat("  ERROR", short(conditionMessage(r$value), 300), "\n"); next }
    fit <- r$value
    for (x in c(r$warn, r$msg)) cat("   fit:", short(x), "\n")
    ce <- fit$cert; fl <- ce$evidence$flat
    cat(sprintf("  level %s; se %s; flat %s ratio %.3g coords %s se_first %s\n", ce$level, ce$evidence$se,
                fl$flat, fl$ratio %||% NA, fl$coords %||% NA, format(fl$se_first %||% NA)))
    for (rr in names(ce$reasons)) cat("    record", rr, ce$reasons[[rr]]$level, "pars:", paste(ce$reasons[[rr]]$pars, collapse = ", "), "\n")
    lab <- ns$cert_flat_names(fit); p <- fit$opt$par
    cat("  held:", paste(lab[ns$cert_flat_explained(fit)], collapse = ", "), "\n")
    isd <- grep("^sdgp\\(", lab); isd <- isd[!grepl("y2", lab[isd])]
    il <- grep("^lscale\\(", lab); il <- il[!grepl("y2", lab[il])]
    cat("  ys fields: sds", signif(exp(p[isd]), 5), "lscales", signif(exp(p[il]), 5), "\n")
    T2 <- sum(exp(2 * p[isd]))
    f0 <- as.numeric(fit$obj$fn(p))
    dv <- vapply(c(0.1, 0.3, 0.5, 0.7, 0.9), function(u) {
      q <- p; q[isd[1]] <- 0.5 * log(u * T2); q[isd[2]] <- 0.5 * log((1 - u) * T2)
      as.numeric(fit$obj$fn(q)) - f0
    }, 0)
    cat("  objective along the ys sd circle, w = 0.1 .. 0.9:", paste(signif(dv, 3), collapse = " "), "\n")
    # the reading of everything but what other verdicts hold, gp terms not
    # mapped (the rule before A)
    on <- ns$outer_par_names(fit)
    H <- ns$cert_flat_hessian(fit$obj, p)$H
    cache <- fit$cache; an <- cache$se_fit_an %||% cache$se_analysis
    nms0 <- c(cache$cert_named, names(an$lost), names(cache$sdr$se_lost))
    free0 <- which(!(on %in% nms0 | lab %in% nms0))
    r0 <- ns$cert_flat_read(H[free0, free0, drop = FALSE])
    cat(sprintf("  reading without the gp term hold: %.3g flat %s over %s\n", r0$ratio, r0$flat, paste(lab[free0], collapse = ",")))
    v <- cap(vcov(fit, full = TRUE))
    for (x in c(v$warn, v$msg)) cat("   vcov:", short(x), "\n")
    se <- sqrt(abs(diag(v$value)))
    cat("  SE (full):", paste(names(se), signif(se, 4), collapse = "  "), "\n")
    gp <- tryCatch(suppressWarnings(summary(fit)$gp), error = function(e) NULL)
    if (!is.null(gp)) cat("  summary gp Est.Error:", paste(rownames(gp), signif(gp[, "Est.Error"], 4), collapse = "  "), "\n")
    fc <- ns$fit_cert(fit)
    cat("  after first use: level", fc$level, "records", paste(names(fc$reasons), collapse = ","), "\n")
  }
}
wait(FALSE)
cat("PROBE13 DONE\n")
