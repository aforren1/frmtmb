# Lane flat (round R1): the flat test's cost on a control, with a timing
# control, interleaved in one process (the method of lane dsynth's
# dev/dsynth-timing.R in frmtmb-wt-dsynth, read-only).
#   Rscript dev/flat-timing.R <case-id> <out-dir>
# Run from the worktree root; writes <out-dir>/<id>.tsv.
#
# Draw 0 of the case. One discarded warm-up frm(). Then 3 rounds, each in
# this order: frm() (slot a); cert_flat_check(fit) on that fit (own);
# cert_flat_check(fit, hess = fit_outer_hessian(fit)$H) on the same fit
# (se: the SE check's Hessian, kept or built now, included in the time);
# frm() (slot b). Reported, each the minimum over the rounds. The timing
# control is frm_a / frm_b and must read near 1.0. The cost of each arm is
# (frm + arm) / frm with frm = min(frm_a, frm_b). Sys.time() (proc.time()
# ticks at 10 ms here).
a <- commandArgs(TRUE)
id <- a[1]
wt <- "C:/Users/adf44/source/r/frmtmb-wt-flat"
out <- normalizePath(a[2], winslash = "/", mustWork = FALSE)
dir.create(out, showWarnings = FALSE, recursive = TRUE)
setwd(wt)
source("dev/flat-corpus/lib.R")
fc_root <- function() file.path(wt, "dev/flat-corpus")
.libPaths(c("C:/Users/adf44/source/r/wt-flat-lib",
            "C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), "at", find.package("frmtmb"),
    " pid", Sys.getpid(), "\n")
ns <- asNamespace("frmtmb")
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
src <- NA_character_
for (r in 1:3) {
  fit <- NULL
  ta <- sec(fit <- fc_capture(cs$fit(d))$value)
  ok <- !inherits(fit, "error")
  to <- if (ok) sec(o <- ns$cert_flat_check(fit)) else NA
  if (ok) src <- o$source
  ts <- if (ok) sec(tryCatch(ns$cert_flat_check(
    fit, hess = ns$fit_outer_hessian(fit)$H), error = function(e) NULL)) else NA
  tb <- sec(fc_capture(cs$fit(d)))
  R[[r]] <- c(frm_a = ta, own = to, se = ts, frm_b = tb)
}
M <- do.call(rbind, R)
m <- apply(M, 2, min)
frm <- min(m["frm_a"], m["frm_b"])
row <- data.frame(id = id, kind = cs$kind, source = src,
                  frm_a = m["frm_a"], frm_b = m["frm_b"],
                  own = m["own"], se = m["se"],
                  control = m["frm_a"] / m["frm_b"],
                  cost_own = (frm + m["own"]) / frm,
                  cost_se = (frm + m["se"]) / frm, row.names = NULL)
fc_write_tsv(row, file.path(out, paste0(id, ".tsv")))
cat(sprintf("%s control %.3f cost_own %.3g cost_se %.3g\n", id,
            row$control, row$cost_own, row$cost_se))
cat("FLAT TIMING CASE DONE", id, "\n")
