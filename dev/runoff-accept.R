# Acceptance: every fixture of dev/runoff-fixtures.R on 20 ulp draws, one
# row per parameter: its standard error in vcov(full = TRUE), fixef(),
# summary() and confint(), its lost reason, and the fit's level.
# Usage: runoff-accept.R <before|after> <out.tsv>
args <- commandArgs(TRUE)
arm <- args[[1]]
out <- args[[2]]
.libPaths(c(if (arm == "after") "C:/Users/adf44/source/r/wt-runoff-lib",
            "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("arm:", arm, "frmtmb", format(packageVersion("frmtmb")),
    "RTMB", format(packageVersion("RTMB")), "brms",
    format(packageVersion("brms")), "lib:", find.package("frmtmb"), "\n")
source("dev/runoff-fixtures.R")
blas <- tryCatch(extSoftVersion()[["BLAS"]], error = function(e) "")
cat("BLAS:", blas, " LAPACK:", La_library(), "\n")
quiet <- function(expr) {
  w <- character()
  v <- withCallingHandlers(expr, warning = function(x) {
    w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning")
  }, message = function(x) invokeRestart("muffleMessage"))
  list(value = v, w = w)
}
rows <- list()
fxs <- c(runoff_fixtures, control_fixtures)
for (fx in names(fxs)) {
  for (k in 0:19) {
    r <- quiet(fxs[[fx]](k))
    fit <- r$value
    on <- frmtmb:::outer_par_names(fit)
    sdr <- frmtmb:::sdr_of(fit)
    se <- sqrt(diag(quiet(vcov(fit, full = TRUE))$value))
    lost <- sdr$se_lost
    reasons <- paste(names(fit$cert$reasons), collapse = ",")
    named <- unlist(lapply(fit$cert$reasons, `[[`, "pars"))
    # the inverse without the run-off directions (what predictions read,
    # cov_fixed_prop), against the one shown
    moved <- NA_real_
    Vp <- sdr$cov_fixed_prop
    if (is.matrix(Vp) && !is.null(fit$cache$se_runoff_named)) {
      kp <- !(on %in% c(named, names(lost))) & is.finite(diag(Vp)) &
        is.finite(diag(sdr$cov.fixed))
      if (any(kp)) {
        moved <- max(abs(sqrt(diag(Vp)[kp]) /
                           sqrt(diag(sdr$cov.fixed)[kp]) - 1))
      }
    }
    s <- quiet(summary(fit))$value
    tab <- rbind(s$fixed[, "Est.Error", drop = FALSE],
                 s$spec_pars[, "Est.Error", drop = FALSE])
    fe <- quiet(fixef(fit))$value
    ci <- quiet(confint(fit))$value
    rows[[length(rows) + 1L]] <- data.frame(
      fixture = fx, k = k, arm = arm, par = on, se = unname(se),
      lost = unname(ifelse(on %in% names(lost), lost[on], "")),
      isnan = is.nan(unname(se)), named = on %in% named, level = fit$cert$level, reasons = reasons,
      moved = moved, code = fit$opt$convergence,
      nwarn = length(r$w))
    # the brms-named displays: one row per name, column "se" from each
    disp <- data.frame(
      fixture = fx, k = k, arm = arm, name = rownames(tab),
      summary_se = tab[, "Est.Error"],
      fixef_se = if (!is.null(fe)) fe[match(rownames(tab), rownames(fe)),
                                      "Est.Error"] else NA_real_)
    write.table(disp, paste0(out, ".disp.txt"), sep = "\t", quote = FALSE,
                row.names = FALSE, append = file.exists(paste0(out, ".disp.txt")),
                col.names = !file.exists(paste0(out, ".disp.txt")))
    ci_d <- data.frame(fixture = fx, k = k, arm = arm, name = rownames(ci),
                       width = ci[, 2] - ci[, 1])
    write.table(ci_d, paste0(out, ".ci.txt"), sep = "\t", quote = FALSE,
                row.names = FALSE, append = file.exists(paste0(out, ".ci.txt")),
                col.names = !file.exists(paste0(out, ".ci.txt")))
  }
  cat(fx, "done\n")
}
res <- do.call(rbind, rows)
write.table(res, out, sep = "\t", quote = FALSE, row.names = FALSE)
cat("ACCEPT DONE\n")
