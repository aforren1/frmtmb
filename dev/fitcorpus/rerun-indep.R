# Recomputes route I's standard errors (column se_indep of
# data/refs/<id>.tsv) for the cases whose independent route is glmmTMB,
# with the parameters boundary.R put at a limit held in glmmTMB too
# (option fc.hold), so that I is the SE with the same parameters held as
# at the reference. The value (route B) is not changed: holding a
# parameter at its fitted value leaves glmmTMB's maximum where it is.
# Run after boundary.R and before settle.R.
#   Rscript dev/fitcorpus/rerun-indep.R <library> <subset>
a <- commandArgs(TRUE)
source("dev/fitcorpus/lib.R")
fc_setup(a[1])
cases <- fc_load_cases(if (length(a) >= 2) a[2] else "all")
refdir <- file.path(fc_root(), "data", "refs")
n <- 0
for (cs in cases) {
  mf <- file.path(refdir, paste0(cs$id, ".meta.tsv"))
  tf <- file.path(refdir, paste0(cs$id, ".tsv"))
  if (!file.exists(mf) || !file.exists(tf) || !is.function(cs$ref$indep)) next
  meta <- fc_read_tsv(mf)
  if (!grepl("^glmmTMB", meta$route_how %||% "")) next
  bf <- file.path(refdir, paste0(cs$id, ".bnd.tsv"))
  hk <- if (file.exists(bf)) {
    bt <- fc_read_tsv(bf)
    bt$key[bt$at_limit %in% c(TRUE, "TRUE")]
  } else character(0)
  for (p in cs$packages) suppressPackageStartupMessages(
    library(p, character.only = TRUE))
  old <- options(fc.hold = hk)
  r <- tryCatch(suppressWarnings(suppressMessages(cs$ref$indep(
    cs$data(cs$seed)))), error = function(e) NULL)
  options(old)
  if (is.null(r)) {
    cat(sprintf("%-32s INDEP ERROR\n", cs$id))
    next
  }
  tab <- fc_read_tsv(tf)
  newi <- if (length(r$se)) as.numeric(r$se[tab$key]) else rep(NA_real_,
                                                                nrow(tab))
  oldi <- suppressWarnings(as.numeric(tab$se_indep))
  same <- identical(is.na(newi), is.na(oldi)) &&
    all(is.na(newi) | (is.infinite(newi) & is.infinite(oldi)) |
          abs(newi - oldi) <= 1e-9 * pmax(1, abs(oldi)), na.rm = TRUE)
  tab$se_indep <- fc_num(newi)
  fc_write_tsv(tab, tf)
  n <- n + 1
  if (!same) {
    k <- which(!(is.na(newi) & is.na(oldi)) & (xor(is.na(newi), is.na(oldi)) |
      !(is.infinite(newi) & is.infinite(oldi)) &
        !(abs(newi - oldi) <= 1e-9 * pmax(1, abs(oldi)))))
    cat(sprintf("%-32s held %s | changed %s\n", cs$id,
                if (length(hk)) paste(hk, collapse = ";") else "none",
                paste(sprintf("%s %.4g -> %.4g", tab$key[k], oldi[k], newi[k]),
                      collapse = ", ")))
  }
}
cat("RERUN-INDEP DONE", n, "glmmTMB routes recomputed\n")
