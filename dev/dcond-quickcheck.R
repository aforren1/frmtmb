# Lane dcond (design round d089), punch round 2: does the quick path read
# the curvature the full scan reads? (dev/reviews/2026-12-09-dcond.md,
# Re-check 1, MINOR.) The quick path accepts the curvature at moves of
# 5e-4 to 1e-3 in the system's coordinates r when two scales and the
# jitters agree; the full scan reads the smallest natural step that
# resolves it to 10 percent. A core narrower than 5e-4 in r is read at
# the wrong scale by the quick path.
#
# Mode "sample": from the third harvest (dev/dcond-out/harvest2/*.rds),
# the frame is every quick-path direction of every system of every TEST
# fit, in the test files whose harvest took under 120 s (a stated limit
# on the rerun's cost). 40 fits holding such directions are drawn with
# set.seed(20261209), and every quick-path direction they hold is
# checked. Writes dev/dcond-out/quick-sample.txt (file, then indices).
#
# Mode "check" <test file> <comma idx> <out.tsv>: reruns the file with
# frm() traced and, at the drawn indices, measures the fit with
# dcond_measure() and then, for every direction the quick path accepted,
# runs the full scan on the same direction (dcond_dir() with no
# eigenvalue, which the quick path needs, so it is skipped). Per
# direction: c (quick), c_full, whether they agree within 25 percent,
# and the full-scan verdict against the matrix's eigenvalue.
.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
Sys.setenv(NOT_CRAN = "true")
args <- commandArgs(TRUE)
mode <- args[1L]
if (identical(mode, "sample")) {
  fs <- Sys.glob("dev/dcond-out/harvest2/test-*.rds")
  fr <- list()
  for (f in fs) {
    h <- readRDS(f)
    if (h$seconds >= 120) next
    for (id in names(h$detail)) {
      nq <- sum(vapply(h$detail[[id]], function(d) {
        if (is.data.frame(d)) sum(d$path == "quick") else 0L
      }, 0))
      if (nq > 0) fr[[id]] <- data.frame(id = id, nquick = nq)
    }
  }
  fr <- do.call(rbind, fr)
  set.seed(20261209)
  pick <- fr[sort(sample(nrow(fr), min(40L, nrow(fr)))), ]
  pick$src <- sub("#.*", "", pick$id)
  pick$k <- as.integer(sub(".*#", "", pick$id))
  cat("frame: fits with a quick-path direction in test files under 120 s:",
      nrow(fr), " quick directions:", sum(fr$nquick), "\n")
  cat("drawn:", nrow(pick), "fits,", sum(pick$nquick), "quick directions\n")
  agg <- tapply(pick$k, pick$src, function(x) paste(sort(x), collapse = ","))
  writeLines(paste(names(agg), agg), "dev/dcond-out/quick-sample.txt")
  quit(save = "no")
}
src <- args[2L]
want <- as.integer(strsplit(args[3L], ",")[[1L]])
out <- args[4L]
suppressPackageStartupMessages({
  library(frmtmb)
  library(testthat)
})
source("dev/dcond-measure-lib.R")
label <- sub("[.]R$", "", basename(src))
.v <- new.env()
.v$n <- 0L
.v$rows <- list()
check <- function(fit, id) {
  obj <- fit$obj
  p0 <- fit$opt$par
  gr <- function(p) as.numeric(obj$gr(p))
  m <- dcond_measure(fit, id)
  det <- attr(m, "detail")
  rr <- list()
  for (nm in names(det)) {
    d <- det[[nm]]
    if (!is.data.frame(d)) next
    V <- attr(d, "V")
    T <- attr(d, "T")
    grT <- function(r) drop(crossprod(T, gr(p0 + drop(T %*% r))))
    for (k in which(d$path == "quick")) {
      v <- V[, k]
      dcond_clock$deadline <- proc.time()[["elapsed"]] + 120
      f <- dcond_dir(grT, v, sqrt(sum((T %*% v)^2)), NA_real_, d$R[k])
      dcond_clock$deadline <- Inf
      ok <- is.finite(f$c) && abs(d$c[k] - f$c) <= 0.25 * abs(f$c)
      rr[[length(rr) + 1L]] <- data.frame(
        id = id, system = nm, k = k, lambda = signif(d$lambda[k], 4),
        c_quick = signif(d$c[k], 4), c_full = signif(f$c, 4),
        full_step = signif(f$s, 3),
        natural_move = signif(f$s * sqrt(sum((T %*% v)^2)), 3),
        agree = ok,
        full_verdict = if (!is.finite(f$c)) "unmeasured" else
          if (abs(f$c) <= f$u) "flat" else
            if (abs(d$lambda[k] - f$c) <= 0.25 * abs(f$c)) "resolved" else
              "below")
    }
  }
  fit$obj$fn(p0)
  do.call(rbind, rr)
}
.hook <- function(fit) {
  if (!inherits(fit, "frmtmb_fit")) return(invisible(NULL))
  .v$n <- .v$n + 1L
  if (!.v$n %in% want) return(invisible(NULL))
  id <- paste0(label, "#", .v$n)
  seed <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  saved <- dcond_fn("obj_state_save")(fit$obj)
  r <- tryCatch(suppressWarnings(suppressMessages(check(fit, id))),
                error = function(e) data.frame(id = id, system = NA, k = NA,
                  lambda = NA, c_quick = NA, c_full = NA, full_step = NA,
                  natural_move = NA, agree = NA,
                  full_verdict = paste("error:", conditionMessage(e))))
  dcond_fn("obj_state_restore")(fit$obj, saved)
  if (!is.null(seed)) assign(".Random.seed", seed, envir = globalenv())
  .v$rows[[id]] <- r
  invisible(NULL)
}
suppressMessages(trace("frm", exit = quote(.hook(returnValue())),
                       where = asNamespace("frmtmb"), print = FALSE))
invisible(tryCatch(testthat::test_file(src, reporter = "silent",
                                       package = "frmtmb",
                                       load_package = "none",
                                       stop_on_failure = FALSE),
                   error = function(e) NULL))
all <- do.call(rbind, .v$rows)
utils::write.table(all, out, sep = "\t", quote = FALSE, row.names = FALSE)
cat("DONE", src, "fits checked", length(.v$rows), "\n")
