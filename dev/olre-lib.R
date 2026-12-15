# Helpers for the lane's probes: run a fit catching its conditions, and
# print its certificate, outer estimates and standard errors.
ns <- asNamespace("frmtmb")
olre_run <- function(expr) {
  w <- character(0)
  m <- character(0)
  t0 <- proc.time()[["elapsed"]]
  f <- tryCatch(withCallingHandlers(expr, warning = function(c) {
    w <<- c(w, paste0("[", class(c)[1], "] ", conditionMessage(c)))
    invokeRestart("muffleWarning")
  }, message = function(c) {
    m <<- c(m, paste0("[", class(c)[1], "] ", conditionMessage(c)))
    invokeRestart("muffleMessage")
  }), error = function(e) e)
  list(fit = f, w = w, m = m, sec = proc.time()[["elapsed"]] - t0)
}
olre_tab <- function(fit) {
  om <- ns$outer_par_map(fit)
  pe <- ns$par_est_se(fit)
  se <- rep(NA_real_, length(om$names))
  for (cp in unique(om$comp)) {
    i <- which(om$comp == cp)
    v <- pe$se[[cp]]
    if (cp == "betad" && length(fit$frame[["betad_fixed_idx"]])) {
      v <- v[-fit$frame[["betad_fixed_idx"]]]
    }
    if (length(v) == length(i)) se[i] <- as.numeric(v)
  }
  data.frame(key = paste0(om$comp, ":", om$names), est = fit$opt$par, se = se,
             row.names = NULL)
}
olre_show <- function(label, r, tab = TRUE) {
  cat("\n####", label, sprintf("(%.2f s)", r$sec), "\n")
  if (inherits(r$fit, "error")) {
    cat("ERROR:", conditionMessage(r$fit), "\n")
    return(invisible())
  }
  f <- r$fit
  cat("level:", f$cert$level, "| reasons:",
      paste(vapply(names(f$cert$reasons), function(k) {
        paste0(k, "[", paste(f$cert$reasons[[k]]$pars, collapse = ","), "]")
      }, ""), collapse = " "), "| logLik", format(as.numeric(logLik(f)), digits = 10),
      "| code", f$opt$convergence, "\n")
  for (x in r$w) cat("  W:", substr(gsub("\n", " ", x), 1, 160), "\n")
  if (tab) print(olre_tab(f), digits = 4)
  invisible()
}
olre_has <- function(r, reason) {
  !inherits(r$fit, "error") && reason %in% names(r$fit$cert$reasons)
}
olre_warned <- function(r, pattern) any(grepl(pattern, r$w, fixed = TRUE))
