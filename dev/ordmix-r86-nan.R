# Lane ordmix (round of 2026-11-30), backlog 5597: where an ordinal
# mixture with random effects stops with "NA/NaN gradient evaluation".
# Data and designs of dev/ordstarts-run.R (dev/ordmix-r86-defer.R). The
# fit's own optimizer runs unchanged; trace() wraps the gradient that
# run_optimizer() hands to nlminb so that the first point whose gradient
# is not finite is kept, with the objective it belongs to. There it
# prints the outer parameters, the objective and gradient, the inner
# modes, and the joint objective's gradient at those modes.
#   Rscript dev/ordmix-r86-nan.R <arm> <family> <re> <n> <G> <seed>
args <- commandArgs(trailingOnly = TRUE)
arm <- args[1]
famname <- args[2]
re <- args[3]
nobs <- as.integer(args[4])
G <- as.integer(args[5])
seed <- as.integer(args[6])
libs <- c("C:/Users/adf44/source/r/rellib-r23",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (arm == "lane") libs <- c("C:/Users/adf44/source/r/wt-ordmix-lib", libs)
.libPaths(libs)
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", find.package("frmtmb"), as.character(packageVersion("frmtmb")),
    "\n")
src <- readLines("dev/optima-csmix.R")
eval(parse(text = src[grep("^mk <- ", src):(grep("^one <- ", src) - 1L)]))
src <- readLines("dev/ordmix-r86-defer.R")
eval(parse(text = src[grep("^mkg <- ", src):(grep("^clean <- ", src) - 1L)]))
d <- mkg(seed)
rec <- new.env()
rec$bad <- NULL
rec$runs <- 0L
assign("rec", rec, globalenv())
trace("run_optimizer", where = asNamespace("frmtmb"), print = FALSE,
      tracer = quote({
        rec$runs <- rec$runs + 1L
        gr <- local({
          g0 <- gr
          f0 <- fn
          function(p) {
            v <- g0(p)
            if (!all(is.finite(v)) && is.null(rec$bad)) {
              rec$bad <- p
              rec$bad_g <- v
              rec$fn <- f0
              rec$gr <- g0
              rec$run <- rec$runs
            }
            v
          }
        })
      }))
f <- tryCatch(suppressWarnings(frm(form, family = fam(), data = d)),
              error = function(e) e)
cat("fit:", if (inherits(f, "error")) substr(conditionMessage(f), 1, 120) else
  paste("ll", as.numeric(logLik(f)), "code", f$opt$convergence), "\n")
cat("optimizer runs", rec$runs, "; first non-finite gradient in run",
    if (is.null(rec$bad)) "none" else rec$run, "\n")
if (!is.null(rec$bad)) {
  p <- rec$bad
  cat("\nouter parameters at the point:\n")
  print(round(p, 4))
  cat("\ngradient there:\n")
  print(signif(rec$bad_g, 4))
  fq <- rec$fn
  # fn here is nlminb_trial_fn's wrapper or optimize_obj's fn_q; walk to
  # the objective
  obj <- NULL
  en <- environment(fq)
  for (i in 1:6) {
    if (exists("obj", envir = en, inherits = FALSE)) {
      obj <- get("obj", envir = en)
      break
    }
    nx <- NULL
    for (nm in c("fn", "fn_c", "fn_q")) {
      if (exists(nm, envir = en, inherits = FALSE)) {
        nx <- environment(get(nm, envir = en))
        break
      }
    }
    if (is.null(nx)) en <- parent.env(en) else en <- nx
  }
  if (is.null(obj)) {
    cat("objective not found\n")
  } else {
    v <- obj$fn(p)
    g <- obj$gr(p)
    cat("\nobjective there:", v, "; gradient again non-finite:",
        sum(!is.finite(g)), "\n")
    e <- obj$env
    lp <- e$last.par
    rnd <- e$random
    b <- lp[rnd]
    cat("inner modes: n", length(b), "range", signif(range(b), 4),
        "any non-finite", any(!is.finite(b)), "\n")
    jg <- tryCatch(as.numeric(e$f(lp, order = 1)), error = function(e2) e2)
    if (!inherits(jg, "error")) {
      cat("joint gradient: non-finite entries", sum(!is.finite(jg)), "of",
          length(jg), "; max |grad in random|",
          signif(max(abs(jg[rnd][is.finite(jg[rnd])])), 4), "\n")
      if (any(!is.finite(jg))) {
        cat("non-finite joint gradient at:",
            paste(unique(names(lp)[!is.finite(jg)]), collapse = " "), "\n")
      }
    } else cat("joint gradient error:", conditionMessage(jg), "\n")
    # the joint objective and gradient at the inner modes, per random
    # effect versus 0: is the NaN in the inner solve or in the tape?
    lp0 <- lp
    lp0[rnd] <- 0
    jg0 <- tryCatch(as.numeric(e$f(lp0, order = 1)), error = function(e2) e2)
    if (!inherits(jg0, "error")) {
      cat("joint gradient with the random effects at 0: non-finite",
          sum(!is.finite(jg0)), "\n")
    }
    jf <- tryCatch(as.numeric(e$f(lp, order = 0)), error = function(e2) e2)
    cat("joint objective at the modes:", format(jf), "\n")
  }
  saveRDS(list(p = p, g = rec$bad_g, data = d),
          sprintf("dev/ordmix-r86-out/nan-%s-%s-%d-%d.rds", famname, re,
                  nobs, seed))
}
cat("DONE\n")
