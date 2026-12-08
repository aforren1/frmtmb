# Lane gpjoint: the mechanism of a short row. Per row: the default fit,
# the best of the reference's theta starts (as dev/gpjoint-grid.R), the
# marginal start (gp_marginal_max(), base start and joint maxima) and the
# marginal's value at the fit and at the reference; for a family off the
# marginal, the working start (gp_start_working()).
#   Rscript dev/gpjoint-probe.R <arm base|lane> <rows set:cl:cn:n:seed,...>
args <- commandArgs(TRUE)
arm <- args[1]
libs <- switch(arm,
  base = "C:/Users/adf44/source/r/rellib-r27",
  lane = c("C:/Users/adf44/source/r/wt-gpjoint-lib",
           "C:/Users/adf44/source/r/rellib-r27"))
.libPaths(c(libs, "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("ARM", arm, "| frmtmb", format(packageVersion("frmtmb")), "at",
    find.package("frmtmb"), "\n")
source("dev/gpjoint-data.R")
ns <- asNamespace("frmtmb")
rows <- strsplit(strsplit(args[2], ",")[[1]], ":")
fitq <- function(...) {
  w <- character(0)
  t0 <- proc.time()[[3]]
  f <- withCallingHandlers(tryCatch(frm(...), error = function(e) e),
    warning = function(c) {
      w <<- c(w, class(c)[1]); invokeRestart("muffleWarning")
    },
    message = function(c) invokeRestart("muffleMessage"))
  list(fit = f, warn = unique(w), el = proc.time()[[3]] - t0)
}
fmt <- function(v) paste(sprintf("%.3f", v), collapse = " ")
for (r in rows) {
  set <- r[1]; cl <- r[2]; cn <- r[3]; n <- as.integer(r[4])
  seed <- as.integer(r[5])
  m <- gpj_row(set, cl, cn, n, seed)
  rl <- fitq(m$fo, data = m$d, family = m$fam)
  fit <- rl$fit
  fr <- fit$frame
  ll <- as.numeric(logLik(fit))
  bks <- Filter(function(b) b$covstruct %in% c("gp", "hsgp"), fr$re_blocks)
  aniso <- any(vapply(bks, function(b) length(b$theta_idx) > 2L, NA))
  grid <- if (aniso) {
    expand.grid(r1 = c(0.1, 0.3, 1, 3, 8), r2 = c(0.3, 3, 30))
  } else data.frame(r1 = c(0.1, 0.3, 1, 3, 8), r2 = NA)
  ref <- -Inf
  best <- NULL
  for (sd0 in c(0.3, 1, 3)) for (i in seq_len(nrow(grid))) {
    th <- fit$estimates$theta
    for (b in bks) {
      li <- b$theta_idx[-1]
      th[b$theta_idx[1]] <- log(sd0)
      th[li] <- log(if (length(li) > 1L) c(grid$r1[i], grid$r2[i])[
        seq_along(li)] else grid$r1[i])
    }
    r2 <- fitq(m$fo, data = m$d, family = m$fam, start = list(theta = th))
    if (inherits(r2$fit, "error")) next
    v <- as.numeric(logLik(r2$fit))
    if (is.finite(v) && v > ref) { ref <- v; best <- r2$fit }
  }
  cat(sprintf("ROW %s %s %s %d %d | fit %.6f c%d [%s] | ref %.6f | gap %.4f\n",
              set, cl, cn, n, seed, ll, fit$opt$convergence,
              paste(rl$warn, collapse = ","), ref, ref - ll))
  cat("  blocks", paste(vapply(fr$re_blocks, function(b) {
    paste0(b$covstruct, "[", paste(b$theta_idx, collapse = ","), "]",
           if (!is.null(b$gp_brms$term)) gsub("\r", "/", b$gp_brms$term))
  }, ""), collapse = " "), "\n")
  cat("  fit theta", fmt(fit$estimates$theta), "| betad",
      fmt(fit$estimates$betad), "\n")
  if (!is.null(best)) {
    cat("  ref theta", fmt(best$estimates$theta), "| betad",
        fmt(best$estimates$betad), "\n")
  }
  mm <- ns$gp_marginal_max(fr)
  if (!is.null(mm)) {
    cat("  marginal start", sprintf("%.6f", -mm$value), "theta",
        fmt(mm$theta), "\n")
    for (jm in mm$joint) {
      cat("  joint start", sprintf("%.6f", -jm$value), "theta",
          fmt(jm$theta), "\n")
    }
    s <- ns$gp_marginal_setup(fr)
    nll <- ns$gp_marginal_nll(s)
    at <- function(f) {
      p <- list(theta = f$estimates$theta)
      if (ncol(s$X)) p$beta <- f$estimates$beta[s$idx]
      if (s$has_sigma) p$betad <- f$estimates$betad
      -nll(p)
    }
    cat("  marginal at fit", sprintf("%.6f", at(fit)), "| at ref",
        if (!is.null(best)) sprintf("%.6f", at(best)), "\n")
  } else {
    w <- ns$gp_start_working(fr)
    if (!is.null(w)) {
      cat("  working idx", paste(w$idx, collapse = ","), "theta",
          fmt(w$theta), "| alts", length(w$alts), "| joint",
          length(w$joint), "\n")
      for (a in w$alts) cat("    alt", fmt(a), "\n")
      for (a in w$joint) cat("    joint", fmt(a), "\n")
    }
  }
  flush.console()
}
cat("DONE\n")
