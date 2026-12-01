# Lane smoothsd: dev/equiv-measure.R for one pair, with every outermost
# fit_assembled() call timed (as dev/smoothsd-timed-tests.R does). Same
# arguments as dev/equiv-measure.R; FRMTMB_EQUIV_LIB picks the build.
# Prints one FIT line per fit:
#   FIT <id> <i> smooth=<0/1> t=<s> ssr_t=<s> moved=<gain or -> ll=<ll>
`%||%` <- function(x, y) if (is.null(x)) y else x
smoothsd_id <- commandArgs(trailingOnly = TRUE)[1]
smoothsd_instrument <- function(...) {
  ns <- asNamespace("frmtmb")
  st <- new.env()
  st$depth <- 0L
  st$i <- 0L
  fa <- get("fit_assembled", envir = ns)
  wrap_fa <- function(...) {
    st$depth <- st$depth + 1L
    on.exit(st$depth <- st$depth - 1L)
    if (st$depth > 1L) return(fa(...))
    st$ssr <- 0
    st$moved <- NULL
    t0 <- proc.time()[["elapsed"]]
    r <- fa(...)
    t <- proc.time()[["elapsed"]] - t0
    if (inherits(r, "frmtmb_fit")) {
      sm <- any(vapply(r$frame$re_blocks %||% list(), function(bk) {
        identical(bk$covstruct, "smooth")
      }, NA))
      st$i <- st$i + 1L
      ll <- tryCatch(suppressWarnings(as.numeric(logLik(r))),
                     error = function(e) NA_real_)
      cat(sprintf("FIT %s %d smooth=%d t=%.3f ssr_t=%.3f moved=%s ll=%.8f\n",
                  smoothsd_id, st$i, sm, t, st$ssr,
                  if (is.null(st$moved)) "-" else
                    format(st$moved, digits = 6), ll))
    }
    r
  }
  utils::assignInNamespace("fit_assembled", wrap_fa, "frmtmb")
  if (exists("smooth_sd_refit", envir = ns, inherits = FALSE)) {
    ssr <- get("smooth_sd_refit", envir = ns)
    utils::assignInNamespace("smooth_sd_refit", function(...) {
      t0 <- proc.time()[["elapsed"]]
      r <- ssr(...)
      st$ssr <- st$ssr + proc.time()[["elapsed"]] - t0
      if (!is.null(r)) st$moved <- c(st$moved, r$smooth_sd_refit$gain)
      r
    }, "frmtmb")
  }
}
setHook(packageEvent("frmtmb", "onLoad"), smoothsd_instrument)
source("dev/equiv-measure.R")
