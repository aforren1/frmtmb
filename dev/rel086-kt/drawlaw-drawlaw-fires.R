# Lane drawlaw, backlog 5478: the random-slope fires of the per-direction
# reading (dev/drawlaw-cases.R) on a built library, at 20000 draws, seed
# 1. Arms: "lane" (predict() as the library gives it) and "norm" (the
# verdict's fire set FALSE: the normal law with the side law, 0.84.0's
# draws on a warn-only fit). In-sample MAE of the predictive mean
# against the true conditional mean, the new level's 90% and 98%
# coverage under the known-parameter law and widths, what was said, the
# verdict, and the direction laws built. Compare with brms through
# dev/drawlaw-csum.sh.
# Usage: Rscript dev/drawlaw-fires.R <lib or "base"> <id> [...]
args <- commandArgs(TRUE)
lib <- args[1]
.libPaths(c(if (lib != "base") lib, "C:/Users/adf44/source/r/rellib-r24",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("lib:", dirname(find.package("frmtmb")), "\n")
source("dev/rel086-kt/drawlaw-drawlaw-cases.R")
ndr <- as.integer(Sys.getenv("DRAWLAW_NDRAWS", "20000"))
q <- function(expr) suppressMessages(suppressWarnings(expr))
for (id in args[-1]) {
  cs <- dl_case(id)
  fit <- cs$fit
  cat("==", id, "\n")
  arm <- function(lab) {
    t0 <- proc.time()[[3]]
    set.seed(1)
    s <- said_of(predict(fit, ndraws = ndr, summary = FALSE))
    line <- sprintf("  %-5s mae %.4f | %s", lab,
                    mean(abs(colMeans(s$val) - cs$mu)), s$said)
    if (!is.null(cs$oracle)) {
      set.seed(1)
      pn <- q(predict(fit, newdata = cs$nd, allow_new_levels = TRUE,
                      ndraws = ndr, summary = FALSE))[, 1]
      line <- paste(line, "| new", dl_cover(pn, cs$oracle))
    }
    chk <- fit$cache[["draw_check"]]
    dl <- fit$cache[["draw_dir_law"]]
    cat(line, sprintf("| fire %s warn_only %s dir %s (%s) say %s | maps %s | %.0f s\n",
                      chk$fire, chk$warn_only, format(chk$dir, digits = 4),
                      chk$dir_par, chk$say_par %||% "-",
                      if (is.list(dl)) length(dl) else "-",
                      proc.time()[[3]] - t0))
  }
  arm("lane")
  chk <- fit$cache[["draw_check"]]
  chk$fire <- FALSE
  assign("draw_check", chk, envir = fit$cache)
  arm("norm")
}
cat("DONE\n")
