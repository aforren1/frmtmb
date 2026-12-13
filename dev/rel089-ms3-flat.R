# Semantic step 3 of the 0.89.0 consolidation: lane flat's
# cert_flat_check() in place of lane cert's stub.
#   Rscript dev/rel089-ms3-flat.R <libs separated by ;>
# Run from the release tree's root (reads dev/fitcorpus/).
# B  d-gp-hbypois draws 0..19 (0.88.0: SHORT-SILENT on every draw, gap
#    1.621): level, conditions with reasons, the flat evidence, and the
#    standard errors of the gp() rows summary() prints.
# C  d-gau1e5-sdzero draws 0..4: the flat evidence (run, ratio, asymmetry
#    bound), level and the text of every reason, so that "not computable"
#    and "indefinite" can be compared as a user reads them.
a <- commandArgs(TRUE)
.libPaths(c(strsplit(a[1], ";", fixed = TRUE)[[1L]],
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", find.package("frmtmb"), " frmtmb", format(packageVersion("frmtmb")),
    " brms", format(packageVersion("brms")), "\n")
ns <- asNamespace("frmtmb")
source("dev/fitcorpus/lib.R")
grab <- function(expr) {
  w <- list(); m <- list()
  v <- withCallingHandlers(expr,
    warning = function(x) { w[[length(w) + 1L]] <<- x
      invokeRestart("muffleWarning") },
    message = function(x) { m[[length(m) + 1L]] <<- x
      invokeRestart("muffleMessage") })
  list(value = v, w = w, m = m)
}
lab <- function(x) {
  r <- ns$cert_reason(x)
  paste0(class(x)[1L], if (length(r)) paste0("{", paste(r, collapse = "+"), "}"))
}
said <- function(r) paste0("w=[", paste(vapply(r$w, lab, ""), collapse = ","),
                           "] m=[", paste(vapply(r$m, lab, ""), collapse = ","), "]")
fl_str <- function(fl) {
  if (is.null(fl)) return("flat=NULL")
  paste0("run=", fl$run, " ratio=", signif(fl$ratio, 3), " flat=", fl$flat,
         " pars=", paste(fl$pars, collapse = "+"), " src=", fl$source)
}
cat("\n== B d-gp-hbypois\n")
cs <- fc_load_cases("d-gp-hbypois")[[1]]
tB <- character(0)
for (k in 0:19) {
  r <- grab(cs$fit(fc_draw_data(cs, k)))
  f <- r$value
  gp <- tryCatch(summary(f)$gp, error = function(e) NULL)
  se <- if (!is.null(gp)) {
    paste(paste0(rownames(gp), "=", signif(gp[, "Est.Error"], 3)),
          collapse = " ")
  } else "-"
  s <- paste0("level=", f$cert$level, " ", said(r))
  cat("B k", k, s, "|", fl_str(f$cert$evidence$flat), "| se", se, "\n")
  tB <- c(tB, s)
}
cat("B table:\n"); print(table(tB))
cat("\n== C d-gau1e5-sdzero\n")
cs <- fc_load_cases("d-gau1e5-sdzero")[[1]]
for (k in 0:4) {
  r <- grab(cs$fit(fc_draw_data(cs, k)))
  f <- r$value
  cat("C k", k, "level=", f$cert$level, said(r), "|",
      fl_str(f$cert$evidence$flat), "\n")
  for (nm in names(f$cert$reasons)) {
    cat("   reason", nm, ":", substr(f$cert$reasons[[nm]]$text, 1, 300), "\n")
  }
  cat("   checks:", paste(f$cert$scope$checks, collapse = ","), "\n")
  for (x in r$w) cat("   warning:", substr(conditionMessage(x), 1, 400), "\n")
}
cat("MS3 DONE\n")
