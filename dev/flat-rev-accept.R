# Reviewer of lane flat (round R1): recompute the flat test on lane
# dcert's [CERT 6.4] draws with an independent reading, and probe the
# function's side effects.
#
#   Rscript dev/flat-rev-accept.R <case-id> <max-draws> <out-dir>
#
# Reads the corpus READ-ONLY from frmtmb-wt-dcorpus (its working directory,
# as dev/dcert-probe.R does). Library: wt-flat-lib over rellib-r29.
# Per draw:
#   ref_*   my reading: dcert's fc_hess_ad() (obj$he without random
#           effects, else numDeriv::jacobian(Richardson) of obj$gr), started
#           from the state the fit left; -Inf where a diagonal is <= 0; NA
#           where H is missing or not finite; ratio = min eig / max |eig| of
#           D^-1/2 H D^-1/2; flat in [-1e-6, 1e-6).
#   own_*   frmtmb:::cert_flat_check(fit), its warnings and messages counted
#   env_changed  names of non-function objects of fit$obj$env that differ
#           after the check (snapshot before the check)
#   cache_changed names in fit$cache that appeared or changed
#   names_ok length(cert_flat_names(fit)) == length(fit$opt$par), no NA
#   after_* cert_flat_check(fit) again after summary(fit) (draws 0 and 1)
#   zero_*  cert_flat_check(fit) with last.par.best's random part set to 0
#           (state restored after), random-effect fits, draws 0 and 1: does
#           the verdict depend on where the inner solve starts?
a <- commandArgs(TRUE)
id <- a[1]
maxd <- as.integer(a[2])
out <- normalizePath(a[3], winslash = "/", mustWork = FALSE)
dir.create(out, showWarnings = FALSE, recursive = TRUE)
setwd("C:/Users/adf44/source/r/frmtmb-wt-dcorpus")
source("dev/fitcorpus/lib.R")
.libPaths(c("C:/Users/adf44/source/r/wt-flat-lib",
            "C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), "at", find.package("frmtmb"),
    " pid", Sys.getpid(), "\n")
ns <- asNamespace("frmtmb")
stopifnot(exists("cert_flat_check", ns))
`%||%` <- function(a, b) if (is.null(a)) b else a
cs <- fc_load_cases(id)[[1]]
for (p in cs$packages) suppressPackageStartupMessages(
  library(p, character.only = TRUE))

snap <- function(env) {
  nm <- setdiff(ls(env, all.names = TRUE), "...")
  keep <- nm[!vapply(nm, function(n) {
    v <- get(n, envir = env)
    is.function(v) || is.environment(v) || typeof(v) == "externalptr"
  }, NA)]
  mget(keep, envir = env)
}
diffnames <- function(a, b) {
  n <- union(names(a), names(b))
  n[!vapply(n, function(x) identical(a[[x]], b[[x]]), NA)]
}
counted <- function(expr) {
  nw <- 0L
  nm <- 0L
  v <- withCallingHandlers(tryCatch(expr, error = function(e) e),
    warning = function(w) {
      nw <<- nw + 1L
      invokeRestart("muffleWarning")
    },
    message = function(m) {
      nm <<- nm + 1L
      invokeRestart("muffleMessage")
    })
  list(v = v, nw = nw, nm = nm)
}
ref_reading <- function(obj, p) {
  H <- NULL
  src <- "ad"
  if (!length(obj$env$random) && is.function(obj$he)) {
    H <- tryCatch(obj$he(p), error = function(e) NULL)
  }
  if (is.null(H)) {
    src <- "richardson"
    H <- tryCatch(numDeriv::jacobian(function(q) as.numeric(obj$gr(q)), p,
                                     method = "Richardson"),
                  error = function(e) NULL)
  }
  if (is.null(H) || !all(is.finite(H))) {
    return(list(ratio = NA_real_, src = src, pars = ""))
  }
  H <- (H + t(H)) / 2
  dg <- diag(H)
  if (!all(dg > 0)) return(list(ratio = -Inf, src = src, pars = ""))
  S <- H / sqrt(dg %o% dg)
  e <- eigen((S + t(S)) / 2, symmetric = TRUE)
  rel <- e$values / max(abs(e$values))
  fl <- min(rel) >= -1e-6 && min(rel) < 1e-6
  pars <- ""
  if (fl) {
    V <- e$vectors[, rel < 1e-6, drop = FALSE]
    pars <- paste(which(sqrt(rowSums(V^2)) > 0.1), collapse = ";")
  }
  list(ratio = min(rel), src = src, pars = pars)
}
put <- function(r, pre, x) {
  if (inherits(x$v, "error")) {
    r[[paste0(pre, "err")]] <- substr(conditionMessage(x$v), 1, 200)
    return(r)
  }
  r[[paste0(pre, "run")]] <- x$v$run
  r[[paste0(pre, "ratio")]] <- format(x$v$ratio, digits = 17)
  r[[paste0(pre, "flat")]] <- x$v$flat
  r[[paste0(pre, "pars")]] <- paste(x$v$pars, collapse = ";")
  r[[paste0(pre, "source")]] <- x$v$source
  r[[paste0(pre, "sec")]] <- x$v$seconds
  r[[paste0(pre, "nw")]] <- x$nw
  r[[paste0(pre, "nm")]] <- x$nm
  r
}

probe <- function(k) {
  d <- fc_draw_data(cs, k)
  t0 <- as.numeric(Sys.time())
  cap <- fc_capture(cs$fit(d))
  fit <- cap$value
  r <- list(id = cs$id, kind = cs$kind, k = k,
            fit_sec = as.numeric(Sys.time()) - t0)
  if (inherits(fit, "error")) {
    r$status <- "error"
    return(r)
  }
  r$status <- "fit"
  obj <- fit$obj
  p <- fit$opt$par
  r$np <- length(p)
  r$nre <- length(obj$env$random)
  nmz <- tryCatch(ns$cert_flat_names(fit), error = function(e) NULL)
  r$names_ok <- !is.null(nmz) && length(nmz) == length(p) && !anyNA(nmz)
  r$names_dup <- !is.null(nmz) && anyDuplicated(nmz) > 0
  st0 <- ns$obj_state_save(obj)
  e0 <- snap(obj$env)
  c0 <- if (is.environment(fit$cache)) snap(fit$cache) else list()
  opt0 <- fit$opt
  own <- counted(ns$cert_flat_check(fit))
  r <- put(r, "own_", own)
  e1 <- snap(obj$env)
  c1 <- if (is.environment(fit$cache)) snap(fit$cache) else list()
  r$env_changed <- paste(diffnames(e0, e1), collapse = ";")
  r$cache_changed <- paste(diffnames(c0, c1), collapse = ";")
  r$opt_same <- identical(opt0, fit$opt)
  # my reading from the same state
  ns$obj_state_restore(obj, st0)
  t1 <- as.numeric(Sys.time())
  rf <- tryCatch(ref_reading(obj, as.numeric(p)),
                 error = function(e) list(ratio = NA_real_, src = "error",
                                          pars = ""))
  r$ref_sec <- as.numeric(Sys.time()) - t1
  ns$obj_state_restore(obj, st0)
  r$ref_ratio <- format(rf$ratio, digits = 17)
  r$ref_src <- rf$src
  r$ref_pars_idx <- rf$pars
  r$ref_pars <- if (nzchar(rf$pars) && !is.null(nmz)) paste(nmz[as.integer(strsplit(rf$pars, ";")[[1]])], collapse = ";") else ""
  if (k <= 1L) {
    if (r$nre > 0L) {
      st <- ns$obj_state_save(obj)
      env <- obj$env
      lpb <- env$last.par.best
      lpb[env$random] <- 0
      assign("last.par.best", lpb, envir = env)
      z <- counted(ns$cert_flat_check(fit))
      ns$obj_state_restore(obj, st)
      r <- put(r, "zero_", z)
    }
    s <- tryCatch(fc_capture(summary(fit)), error = function(e) NULL)
    af <- counted(ns$cert_flat_check(fit))
    r <- put(r, "after_", af)
  }
  r
}
cols <- c("id", "kind", "k", "status", "fit_sec", "np", "nre", "names_ok",
          "names_dup", "own_run", "own_ratio", "own_flat", "own_pars",
          "own_source", "own_sec", "own_nw", "own_nm", "own_err",
          "env_changed", "cache_changed", "opt_same", "ref_sec",
          "ref_ratio", "ref_src", "ref_pars_idx", "ref_pars",
          "zero_ratio", "zero_flat", "zero_err", "zero_nw",
          "after_ratio", "after_flat", "after_err", "after_nw")
nd <- min(cs$draws, maxd)
rows <- lapply(seq_len(nd) - 1L, function(k) {
  r <- tryCatch(probe(k), error = function(e) {
    list(id = cs$id, kind = cs$kind, k = k, status = "harness",
         own_err = substr(conditionMessage(e), 1, 200))
  })
  x <- lapply(cols, function(cn) {
    v <- r[[cn]]
    if (is.null(v) || !length(v)) NA else v[1]
  })
  names(x) <- cols
  as.data.frame(x, stringsAsFactors = FALSE)
})
df <- do.call(rbind, rows)
fc_write_tsv(df, file.path(out, paste0(cs$id, ".tsv")))
cat("FLAT REV DONE", cs$id, nrow(df), "draws\n")
