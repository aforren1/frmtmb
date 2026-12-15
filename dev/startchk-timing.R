# Lane startchk: the start check's cost, interleaved in one process
# (dev/dsynth-timing.R's design: a discarded warm-up, three rounds, the
# minimum of each slot, a frm()/frm() timing control).
#   bash dev/fitcorpus/rscript.sh dev/startchk-timing.R <lib> <out-dir> <ids,comma>
# Run from the worktree root; one row per case in <out-dir>/<id>.tsv.
#
# Draw 0 of the case, on the lane's build. Each round, in this order:
#   a: frm() with the start check off by default (the namespace's
#      cert_starts_default set to 0: the fit 0.89.1 makes, since the check
#      is the only path the default count opens);
#   b: frm() as shipped (the check on where the tier asks for it);
#   c: frm() with the check off again.
# Reported: the minimum of each slot, the control a / c, the cost
# b / min(a, c), and from slot b's certificate the check's own seconds
# (the k starts, the reading of the ends, route B's refit), each the
# value of the round with the lowest b.
a <- commandArgs(TRUE)
lib <- a[1]
out <- a[2]
ids <- strsplit(a[3], ",", fixed = TRUE)[[1]]
source("dev/startchk-corpus/lib.R")
fc_setup(lib)
ns <- asNamespace("frmtmb")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
k_def <- get("cert_starts_default", ns)
set_k <- function(v) {
  unlockBinding("cert_starts_default", ns)
  assign("cert_starts_default", v, envir = ns)
  lockBinding("cert_starts_default", ns)
}
sec <- function(expr) {
  t0 <- as.numeric(Sys.time())
  v <- fc_capture(expr)$value
  list(s = as.numeric(Sys.time()) - t0, v = v)
}
for (id in ids) {
  cs <- fc_load_cases(id)[[1]]
  for (p in cs$packages) suppressPackageStartupMessages(
    library(p, character.only = TRUE))
  d <- fc_draw_data(cs, 0)
  set_k(0L)
  invisible(fc_capture(cs$fit(d)))
  R <- list()
  ev <- list()
  for (r in 1:3) {
    set_k(0L)
    ta <- sec(cs$fit(d))
    set_k(k_def)
    tb <- sec(cs$fit(d))
    set_k(0L)
    tc <- sec(cs$fit(d))
    R[[r]] <- c(a = ta$s, b = tb$s, c = tc$s)
    f <- tb$v
    e <- if (!inherits(f, "error")) f$cert$evidence$starts
    ev[[r]] <- c(starts = e$seconds[["starts"]] %||% 0,
                 read = e$seconds[["read"]] %||% 0,
                 refit = e$seconds[["refit"]] %||% 0)
    tier <- if (!inherits(f, "error")) f$cert$scope$tier %||% NA else NA
    ran <- !is.null(e)
    moved <- isTRUE(e$moved)
  }
  set_k(k_def)
  M <- do.call(rbind, R)
  m <- apply(M, 2, min)
  rb <- which.min(M[, "b"])
  frm <- min(m[["a"]], m[["c"]])
  row <- data.frame(id = id, kind = cs$kind, tier = tier, ran = ran,
                    moved = moved, a = m[["a"]], b = m[["b"]], c = m[["c"]],
                    control = m[["a"]] / m[["c"]], cost = m[["b"]] / frm,
                    s_starts = ev[[rb]][["starts"]],
                    s_read = ev[[rb]][["read"]],
                    s_refit = ev[[rb]][["refit"]], row.names = NULL)
  fc_write_tsv(row, file.path(out, paste0(id, ".tsv")))
  cat(sprintf("%s tier %s ran %s control %.3f cost %.3g starts %.3g read %.3g refit %.3g\n",
              id, tier, ran, row$control, row$cost, row$s_starts,
              row$s_read, row$s_refit))
}
cat("STARTCHK TIMING DONE", length(ids), "\n")
