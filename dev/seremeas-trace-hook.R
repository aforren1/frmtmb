# Lane seremeas: sourced by dev/seremeas-run-tests.R when SEREMEAS_TRACE
# names a directory. Wraps frmtmb's se_axis_remeasure() so that each call
# appends one line per outer parameter to <dir>/<test file>.tsv: the
# call, the row, its diagonal, its noise (largest entry of E in the row),
# the largest diagonal, the row's largest entry in the optimizer's units,
# the Hessian's best resolution (largest |d| / noise), whether the base's
# gate (0.87.1) would ask it, whether this build's gate asks it, whether
# the call changed the row, whether E was NULL, and the call's seconds.
local({
  out_dir <- Sys.getenv("SEREMEAS_TRACE")
  tf <- basename(Sys.getenv("SEREMEAS_TRACE_FILE"))
  out <- file.path(out_dir, paste0(tf, ".tsv"))
  ns <- asNamespace("frmtmb")
  orig <- get("se_axis_remeasure", ns)
  st <- new.env()
  st$n <- 0L
  wrap <- function(fit, H, E) {
    st$n <- st$n + 1L
    t0 <- proc.time()[["elapsed"]]
    r <- orig(fit, H, E)
    dt <- proc.time()[["elapsed"]] - t0
    np <- NROW(H)
    if (!np) return(r)
    E0 <- if (is.null(E)) matrix(0, np, np) else E
    d <- diag(H)
    ne <- apply(abs(E0), 1L, max)
    ok <- is.finite(d) & is.finite(ne) & apply(is.finite(H), 1L, all)
    big <- max(abs(d[is.finite(d)]), 0)
    u <- fit$par_units
    if (is.null(u) || length(u) != np) u <- rep(1, np)
    rmax <- apply(abs(H * outer(u, u)), 1L, max)
    res <- abs(d) / ne
    res <- max(res[ok & ne > 0], 0)
    precise <- res >= 1e4 || !any(ne[ok] > 0)
    old <- !is.null(E) & ok & ne > 0 & abs(d) <= 100 * ne & ne <= 1e-6 * big
    new <- (ok & ((ne > 0 & abs(d) <= 100 * ne) | d <= 0) & precise) |
      (ok & rmax <= 1e-6)
    ch <- if (is.null(r)) logical(np) else {
      vapply(seq_len(np), function(i) !identical(r$H[i, ], H[i, ]), NA)
    }
    nm <- rownames(H)
    if (is.null(nm)) nm <- rep("", np)
    lines <- sprintf(
      "%s\t%d\t%d\t%s\t%.4e\t%.4e\t%.4e\t%.4e\t%.4e\t%s\t%s\t%s\t%s\t%.3f",
      tf, st$n, seq_len(np), nm, d, ne, big, rmax, res, old, new, ch,
      is.null(E), dt)
    cat(lines, sep = "\n", file = out, append = TRUE)
    r
  }
  unlockBinding("se_axis_remeasure", ns)
  assign("se_axis_remeasure", wrap, envir = ns)
  lockBinding("se_axis_remeasure", ns)
})
