# Review of lane gpby, short check of fix round 1, on the current lane build:
# every row of gpby-rv-grid.R's data for the given classes and seeds. Per
# row: logLik, code, warnings, the marginal values the gp proof reads
# (`.frmtmb_gp_marginal`), whether the proof fired (code != 0 and no
# frmtmb_conv_code), and, where it fired or the code is not 0, a reference
# (best of 15 theta starts) to tell whether the fit is short.
#   Rscript dev/reviews/gpby-rv-sc.R <classes> <seeds>
args <- commandArgs(TRUE)
.libPaths(c("C:/Users/adf44/source/r/wt-gpby-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("frmtmb", format(packageVersion("frmtmb")), "at", find.package("frmtmb"),
    "| brms", format(packageVersion("brms")),
    "| rename installed", any(grepl("cell <- NULL",
                                    deparse(ns$gp_marginal_joint))),
    "| gp_joint_steps", ns$gp_joint_steps, "\n")
ex <- parse("dev/reviews/gpby-rv-grid.R")
for (e in ex) {
  if (is.call(e) && identical(e[[1]], as.name("<-")) &&
      as.character(e[[2]]) %in% c("curves", "mk")) eval(e, globalenv())
}
fitq <- function(...) {
  w <- character(0)
  f <- withCallingHandlers(tryCatch(frm(...), error = function(e) e),
    warning = function(c) {
      w <<- c(w, class(c)[1]); invokeRestart("muffleWarning")
    },
    message = function(c) invokeRestart("muffleMessage"))
  list(fit = f, warn = unique(w))
}
classes <- strsplit(args[1], ",")[[1]]
seeds <- eval(parse(text = args[2]))
for (cl in classes) for (seed in seeds) for (cn in names(curves)) {
  for (n in c(40L, 80L)) {
    set.seed(91000 + seed * 37 + n)
    x <- sort(round(runif(n, 0, 10), 4))
    m <- mk(cl, x, curves[[cn]], n)
    t0 <- proc.time()[[3]]
    r <- fitq(m$fo, data = m$d, family = m$fam)
    el <- proc.time()[[3]] - t0
    if (inherits(r$fit, "error")) {
      cat(sprintf("SC %s %s %d %d ERROR %s\n", cl, cn, n, seed,
                  substr(conditionMessage(r$fit), 1, 100)))
      next
    }
    f <- r$fit
    ll <- as.numeric(logLik(f))
    gm <- f$obj$env$.frmtmb_gp_marginal
    code <- f$opt$convergence
    proof <- code != 0 && !("frmtmb_conv_code" %in% r$warn)
    which_val <- if (proof && length(gm)) {
      paste(which(abs(f$opt$objective - gm) <= 1e-3), collapse = ",")
    } else ""
    ref <- NA_real_
    if (code != 0) {
      ref <- -Inf
      for (r1 in c(0.1, 0.3, 1, 3, 8)) for (r2 in c(0.3, 3, 30)) {
        th <- f$estimates$theta
        for (bk in f$frame$re_blocks) {
          if (bk$covstruct %in% c("gp", "hsgp")) {
            li <- bk$theta_idx[-1]
            th[bk$theta_idx[1]] <- 0
            th[li] <- if (length(li) > 1L) log(c(r1, r2))[seq_along(li)] else log(r1)
          }
        }
        if (length(f$frame$re_blocks[[1]]$theta_idx) < 3L && r2 != 0.3) next
        f2 <- fitq(m$fo, data = m$d, family = m$fam, start = list(theta = th))
        if (!inherits(f2$fit, "error")) ref <- max(ref, as.numeric(logLik(f2$fit)))
      }
    }
    cat(sprintf("SC %s %s %d %d | ll %.6f conv %d w [%s] | marg %s | proof %s %s | ref %s | wall %.2f\n",
                cl, cn, n, seed, ll, code, paste(r$warn, collapse = ","),
                if (length(gm)) paste(sprintf("%.6f", -gm), collapse = " ") else "none",
                proof, which_val,
                if (is.na(ref)) "NA" else sprintf("%.6f", ref), el))
    flush.console()
  }
}
cat("SC DONE\n")
