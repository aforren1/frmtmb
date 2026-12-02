# Reviewer of lane gp, 6390: on the gsigma rows the profile start does not
# move, is the fit the off arm's bit for bit (opt$par, estimates, logLik,
# vcov(full = TRUE), conditions)? And its cost there. gsigma rows of
# dev/gpstop-ng.R (seed 74000 + 31 seed + n), n 40 and 80, arms interleaved
# in one process as dev/gp-gscost.R. Args: seeds (R expr)
args <- commandArgs(TRUE)
seeds <- eval(parse(text = args[1]))
.libPaths(c("C:/Users/adf44/source/r/wt-gp-lib", "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), as.character(packageVersion("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
real <- ns$gp_profile_applies
put <- function(f) {
  unlockBinding("gp_profile_applies", ns)
  assign("gp_profile_applies", f, envir = ns)
  lockBinding("gp_profile_applies", ns)
}
fitq <- function(...) {
  w <- character(0)
  f <- withCallingHandlers(tryCatch(frm(...), error = function(e) e),
    warning = function(c) { w <<- c(w, class(c)[1]); invokeRestart("muffleWarning") },
    message = function(c) { w <<- c(w, paste0("M:", class(c)[1])); invokeRestart("muffleMessage") })
  list(fit = f, warn = w)
}
curves <- list(mix = function(x) 2 * sin(3 * x) + 0.5 * x,
               wig = function(x) sin(7 * x) + 0.2 * x,
               two = function(x) sin(x) + 0.4 * sin(10 * x),
               smooth = function(x) sin(x), step = function(x) 2 * (x > 5) - 1)
fo <- bf(y ~ gp(x), sigma ~ z)
row <- 0L
for (seed in seeds) for (cn in names(curves)) for (n in c(40L, 80L)) {
  set.seed(74000 + seed * 31 + n)
  x <- sort(round(runif(n, 0, 10), 4))
  d <- data.frame(x = x, z = rnorm(n), y = curves[[cn]](x) + 0.02 * rnorm(n))
  row <- row + 1L
  arms <- if (row %% 2L) c("lane", "off") else c("off", "lane")
  res <- list()
  for (a in arms) {
    put(if (a == "off") function(frame) FALSE else real)
    t0 <- proc.time()[[3]]
    q <- fitq(fo, data = d, family = gaussian())
    el <- proc.time()[[3]] - t0
    V <- tryCatch(suppressWarnings(vcov(q$fit, full = TRUE)), error = function(e) NULL)
    put(real)
    res[[a]] <- list(q = q, el = el, V = V)
  }
  L <- res$lane$q$fit; O <- res$off$q$fit
  if (inherits(L, "error") || inherits(O, "error")) { cat("IDENT ERROR", cn, n, seed, "\n"); next }
  dl <- as.numeric(logLik(L)) - as.numeric(logLik(O))
  moved <- !identical(L$opt$par, O$opt$par)
  gs <- L$opt$gp_second %||% c(runs = NA, gain = NA)
  cat(sprintf(paste("IDENT %s %d %d | dll %.3e | par %d est %d ll %d vcov %d cond %d",
                    "| lane [%s] off [%s] | runs %s | wall lane %.2f off %.2f\n"),
              cn, n, seed, dl, identical(L$opt$par, O$opt$par),
              identical(L$estimates, O$estimates),
              identical(as.numeric(logLik(L)), as.numeric(logLik(O))),
              identical(res$lane$V, res$off$V),
              identical(res$lane$q$warn, res$off$q$warn),
              paste(res$lane$q$warn, collapse = ","), paste(res$off$q$warn, collapse = ","),
              paste(gs, collapse = "/"), res$lane$el, res$off$el))
  if (!moved && !identical(res$lane$V, res$off$V) && !is.null(res$lane$V) &&
        !is.null(res$off$V)) {
    cat(sprintf("  VDIFF max|dV| %.3e  max|dV|/|V| %.3e se lane %s off %s\n",
                max(abs(res$lane$V - res$off$V), na.rm = TRUE),
                max(abs(res$lane$V - res$off$V) / pmax(abs(res$off$V), 1e-300), na.rm = TRUE),
                paste(signif(sqrt(diag(res$lane$V)), 6), collapse = ","),
                paste(signif(sqrt(diag(res$off$V)), 6), collapse = ",")))
  }
  flush.console()
}
cat("DONE\n")
