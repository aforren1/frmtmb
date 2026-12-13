# rel089 flat fix: the flat test's cost on a control, the fix against the
# merged build before it, interleaved in one process (the method of
# dev/flat-timing.R).
#   Rscript dev/rel089-flatfix/timing.R <case-id> <out-dir>
# Draw 0. One discarded warm-up frm(). Then 3 rounds: frm() (slot a; the
# flat test runs inside it); on that fit, the fixed test as cert_build()
# calls it (the explained names of the fit's other records) and the
# before-fix function (dev/rel089-flatfix/cert-flat-before.R); frm()
# (slot b). Minimum over rounds. frm() includes one run of the fixed
# test, so the fit alone is frm - new; the cost of each arm is
# (fit + arm) / fit. The timing control is frm_a / frm_b.
a <- commandArgs(TRUE)
id <- a[1]
out <- normalizePath(a[2], winslash = "/", mustWork = FALSE)
dir.create(out, showWarnings = FALSE, recursive = TRUE)
.libPaths(c("C:/Users/adf44/source/r/rellib-r30",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
old <- new.env(parent = ns)
sys.source("dev/rel089-flatfix/cert-flat-before.R", envir = old)
source("dev/fitcorpus/lib.R")
cs <- fc_load_cases(id)[[1]]
for (p in cs$packages) suppressPackageStartupMessages(
  library(p, character.only = TRUE))
d <- fc_draw_data(cs, 0)
sec <- function(expr) {
  t0 <- as.numeric(Sys.time())
  force(expr)
  as.numeric(Sys.time()) - t0
}
invisible(fc_capture(cs$fit(d)))
R <- list()
for (r in 1:3) {
  fit <- NULL
  ta <- sec(fit <- fc_capture(cs$fit(d))$value)
  ok <- inherits(fit, "frmtmb_fit")
  rs <- if (ok) fit$cert$reasons
  rs <- rs[names(rs) != "flat" &
             !vapply(rs, function(x) x$level %in% c("short", "moved"), NA)]
  named <- unlist(lapply(rs, `[[`, "pars"))
  tn <- if (ok) sec(tryCatch(ns$cert_flat_check(fit, explained = named),
                             error = function(e) NULL)) else NA
  to <- if (ok) sec(tryCatch(old$cert_flat_check(fit),
                             error = function(e) NULL)) else NA
  tb <- sec(fc_capture(cs$fit(d)))
  R[[r]] <- c(frm_a = ta, new = tn, old = to, frm_b = tb)
}
M <- do.call(rbind, R)
m <- apply(M, 2, min)
frm <- min(m["frm_a"], m["frm_b"])
base <- frm - m["new"]
row <- data.frame(id = id, kind = cs$kind, frm_a = m["frm_a"],
                  frm_b = m["frm_b"], new = m["new"], old = m["old"],
                  control = m["frm_a"] / m["frm_b"],
                  cost_new = frm / base, cost_old = (base + m["old"]) / base,
                  row.names = NULL)
fc_write_tsv(row, file.path(out, paste0(id, ".tsv")))
cat(sprintf("%s control %.3f cost_new %.3g cost_old %.3g\n", id, row$control,
            row$cost_new, row$cost_old))
cat("TIMING DONE", id, "\n")
