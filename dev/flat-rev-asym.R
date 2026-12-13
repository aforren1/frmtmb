# Reviewer of lane flat: how accurate is the test's own Richardson
# Jacobian? Its asymmetry is a lower bound on its error. Per case at draw
# 0 (random-effect fits only, every case of lane dcert's [CERT 6.4] list):
# the scaled asymmetry max |S - t(S)| / 2 over max |eig(S)|, S the
# Jacobian at unit diagonal of its symmetric part; and the ratio. One
# process, corpus read-only from frmtmb-wt-dcorpus.
#   Rscript dev/flat-rev-asym.R <out.tsv>
a <- commandArgs(TRUE)
out <- normalizePath(a[1], winslash = "/", mustWork = FALSE)
setwd("C:/Users/adf44/source/r/frmtmb-wt-dcorpus")
source("dev/fitcorpus/lib.R")
.libPaths(c("C:/Users/adf44/source/r/wt-flat-lib",
            "C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), "at", find.package("frmtmb"),
    " pid", Sys.getpid(), "\n")
ns <- asNamespace("frmtmb")
ids <- c(readLines("C:/Users/adf44/source/r/frmtmb-wt-flat/dev/flat-ids-defect.txt"),
         readLines("C:/Users/adf44/source/r/frmtmb-wt-flat/dev/flat-ids-control.txt"))
ids <- trimws(ids[nzchar(trimws(ids))])
rows <- list()
for (id in ids) {
  r <- tryCatch({
    cs <- fc_load_cases(id)[[1]]
    for (p in cs$packages) suppressPackageStartupMessages(
      library(p, character.only = TRUE))
    fit <- fc_capture(cs$fit(fc_draw_data(cs, 0)))$value
    if (inherits(fit, "error") || !length(fit$obj$env$random) ||
          !length(fit$opt$par)) NULL else {
      obj <- fit$obj
      p <- as.numeric(fit$opt$par)
      st <- ns$obj_state_save(obj)
      J <- ns$cert_flat_jacobian(function(q) {
        g <- tryCatch(suppressWarnings(as.numeric(obj$gr(q))),
                      error = function(e) rep(NaN, length(q)))
        if (length(g) == length(q)) g else rep(NaN, length(q))
      }, p)
      ns$obj_state_restore(obj, st)
      res <- ns$cert_flat_check(fit)
      asym <- NA_real_
      if (!is.null(J) && all(is.finite(J))) {
        H <- (J + t(J)) / 2
        dg <- abs(diag(H))
        dg[dg == 0] <- NA
        s <- 1 / sqrt(dg)
        A <- abs(J - t(J)) / 2 * outer(s, s)
        S <- H * outer(s, s)
        ev <- if (anyNA(S)) NA else
          eigen(S, symmetric = TRUE, only.values = TRUE)$values
        asym <- max(A, na.rm = TRUE) / max(abs(ev))
      }
      data.frame(id = id, kind = cs$kind, np = length(p), asym = asym,
                 ratio = res$ratio, flat = res$flat, run = res$run,
                 source = res$source)
    }
  }, error = function(e) data.frame(id = id, kind = NA, np = NA, asym = NA,
                                    ratio = NA, flat = NA, run = NA,
                                    source = paste("error",
                                                   conditionMessage(e))))
  if (!is.null(r)) {
    rows[[length(rows) + 1L]] <- r
    cat(sprintf("%-28s asym %10.3g ratio %10.3g flat %s\n", r$id, r$asym,
                r$ratio, r$flat))
  }
}
df <- do.call(rbind, rows)
fc_write_tsv(df, out)
cat("ASYM DONE", nrow(df), "\n")
