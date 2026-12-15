# Lane startchk probe 18: the habit vignette's fits that the start check
# moves. Is the first fit quiet? Each per-participant fit, and the
# hierarchical fit_20, runs with starts = 0 (the first fit alone), with
# its warnings and messages caught; the per-participant fits run again
# with the default (16 starts) for the gain.
#   bash dev/fitcorpus/rscript.sh dev/startchk-probe18.R
.libPaths(c("C:/Users/adf44/source/r/wt-startchk-lib", "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("RTMB", as.character(packageVersion("RTMB")), "frmtmb",
    as.character(packageVersion("frmtmb")), "\n")
# the vignette's own objects, from its code
src <- knitr::purl("C:/Users/adf44/source/r/frmtmb-wt-startchk/vignettes/habit.Rmd",
                   output = tempfile(fileext = ".R"), quiet = TRUE)
want <- c("dat", "habit_model", "nohabit_model", "start_habit", "start_nohabit",
          "habit_hier", "d20")
for (e in parse(src)) {
  if (is.call(e) && identical(e[[1]], as.name("<-")) &&
        as.character(e[[2]])[1] %in% want) eval(e, globalenv())
}
caught <- function(expr) {
  w <- character(0)
  m <- character(0)
  v <- withCallingHandlers(expr,
    warning = function(c) {
      w <<- c(w, substr(conditionMessage(c), 1, 90))
      invokeRestart("muffleWarning")
    },
    message = function(c) {
      m <<- c(m, substr(conditionMessage(c), 1, 90))
      invokeRestart("muffleMessage")
    })
  list(fit = v, w = w, m = m)
}
off <- frmtmb_control(starts = 0)
cells <- unique(dat[c("group", "participant")])
cells <- cells[order(cells$group, cells$participant), ]
n_moved <- 0
n_quiet <- 0
for (i in seq_len(nrow(cells))) {
  s <- droplevels(dat[dat$group == cells$group[i] &
                      dat$participant == cells$participant[i], ])
  for (mdl in c("habit", "nohabit")) {
    f <- if (mdl == "habit") habit_model else nohabit_model
    st <- if (mdl == "habit") start_habit else start_nohabit
    a <- caught(frm(f, data = s, start = st, control = off))
    b <- caught(frm(f, data = s, start = st))
    g <- as.numeric(logLik(b$fit)) - as.numeric(logLik(a$fit))
    if (g > 1e-3) {
      n_moved <- n_moved + 1
      if (!length(a$w)) n_quiet <- n_quiet + 1
      cat(sprintf("MOVED %s %s %s | gain %.4f | first code %s | first warnings %d: %s\n",
                  cells$group[i], cells$participant[i], mdl, g,
                  a$fit$opt$convergence, length(a$w), paste(unique(a$w), collapse = " // ")))
    }
  }
}
cat(sprintf("per participant: moved %d, first fit quiet (no warning) %d\n", n_moved, n_quiet))
h <- caught(frm(habit_hier, data = d20, start = start_habit, control = off))
cat(sprintf("HIER first fit: logLik %.4f code %s | warnings %d: %s | messages %d\n",
            as.numeric(logLik(h$fit)), h$fit$opt$convergence, length(h$w),
            paste(unique(h$w), collapse = " // "), length(h$m)))
cat("PROBE18 DONE\n")
