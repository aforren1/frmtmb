# Review of the flat fix, item 3: the SEs the flat verdict sets to NaN.
# On d-alias-ri-reml and d-nl-ridge-weakprior, draws 0 to 4, each fit is
# made twice in one process: as installed, and with cert_flat_check()
# stubbed to "did not run" (the SEs before the verdict existed). Per
# outer parameter: the SE both ways. For the alias: predictions through
# one term and through both, and confint().
#   Rscript dev/rel089-flatfix/review/probe3.R
.libPaths(c("C:/Users/adf44/source/r/rellib-r30",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")), "\n")
source("dev/fitcorpus/lib.R")
f_new <- ns$cert_flat_check
f_none <- function(fit, hess = NULL, explained = character(0)) {
  list(run = FALSE, ratio = NA_real_, flat = FALSE, pars = character(0),
       source = NA_character_, coords = NA_character_, seconds = 0)
}
set_arm <- function(f) {
  unlockBinding("cert_flat_check", ns)
  assign("cert_flat_check", f, envir = ns)
  lockBinding("cert_flat_check", ns)
}
q <- function(expr) suppressWarnings(suppressMessages(expr))
pse <- function(x) {
  v <- tryCatch(q(x), error = function(e) NULL)
  if (is.null(v)) return("ERR")
  paste(signif(v[, "Est.Error"], 5), collapse = " ")
}
for (id in c("d-alias-ri-reml", "d-nl-ridge-weakprior")) {
  cs <- fc_load_cases(id)[[1]]
  for (k in 0:4) {
    d <- fc_draw_data(cs, k)
    set_arm(f_new)
    a <- fc_capture(cs$fit(d))$value
    set_arm(f_none)
    b <- fc_capture(cs$fit(d))$value
    set_arm(f_new)
    if (!inherits(a, "frmtmb_fit") || !inherits(b, "frmtmb_fit")) {
      cat(id, k, "error\n"); next
    }
    sa <- q(sqrt(diag(vcov(a, full = TRUE))))
    sb <- q(sqrt(diag(vcov(b, full = TRUE))))
    same_par <- isTRUE(all.equal(a$opt$par, b$opt$par, tolerance = 0))
    named <- a$cert$reasons$flat$pars
    cat(sprintf("== %s draw %d level %s / stub %s  same estimates %s  named: %s\n",
                id, k, a$cert$level, b$cert$level, same_par,
                paste(named, collapse = "+")))
    cat("   se_lost:", paste(names(ns$sdr_of(a)$se_lost), ns$sdr_of(a)$se_lost,
                            sep = ":", collapse = " "), "\n")
    for (i in seq_along(sa)) {
      cat(sprintf("   %-28s fix %-12s stub %-12s %s\n", names(sa)[i],
                  signif(sa[i], 6), signif(sb[i], 6),
                  if (is.nan(sa[i])) "NaN" else if (identical(sa[[i]], sb[[i]]))
                    "identical" else sprintf("rel diff %.3g", sa[[i]] / sb[[i]] - 1)))
    }
    if (id == "d-alias-ri-reml") {
      nd <- d[1:4, ]
      cat("   fitted both terms  fix:", pse(fitted(a, newdata = nd)),
          "\n                      stub:", pse(fitted(b, newdata = nd)), "\n")
      cat("   fitted (1|g) only  fix:", pse(fitted(a, newdata = nd, re_formula = ~ (1 | g))),
          "\n                      stub:", pse(fitted(b, newdata = nd, re_formula = ~ (1 | g))), "\n")
      cat("   fitted no RE       fix:", pse(fitted(a, newdata = nd, re_formula = NA)),
          "\n                      stub:", pse(fitted(b, newdata = nd, re_formula = NA)), "\n")
      ci <- tryCatch(q(confint(a)), error = function(e) conditionMessage(e))
      cat("   confint(fix):\n"); print(ci)
      jc <- tryCatch(q(frm_joint_cov(a)), error = function(e) NULL)
      if (!is.null(jc)) {
        dv <- sqrt(diag(jc$V))
        cat("   frm_joint_cov: lost_pos", paste(jc$lost_pos, collapse = ","),
            " outer SE (theta rows):", paste(signif(dv[jc$names == "theta"], 4), collapse = " "),
            " finite elsewhere:", sum(is.finite(dv)), "of", length(dv), "
")
      }
      sm <- tryCatch(q(summary(a)), error = function(e) NULL)
      if (!is.null(sm)) { cat("   summary random:
"); print(sm$random) }
    }
  }
}
cat("PROBE3 DONE\n")
