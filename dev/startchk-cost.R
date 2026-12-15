# Lane startchk: the cost of the start check on the vignettes and the
# examples. One mode per process:
#   bash dev/fitcorpus/rscript.sh dev/startchk-cost.R on  <out.tsv>
#   bash dev/fitcorpus/rscript.sh dev/startchk-cost.R off <out.tsv>
# "off" sets the default number of starts to 0 (what starts = 0 does for
# a call that does not name it). Each vignette is knitted (eval = FALSE
# chunks stay off) in a copy of vignettes/ in a temporary directory, each
# example run from tools::Rd2ex() without \dontrun or \donttest, as
# R CMD check's examples step runs it. Rows: kind, name, seconds, the
# number of fits that ran the start check, and the seconds in it.
a <- commandArgs(TRUE)
mode <- a[1]
out <- a[2]
.libPaths(c("C:/Users/adf44/source/r/wt-startchk-lib", "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("RTMB", as.character(packageVersion("RTMB")), "frmtmb",
    as.character(packageVersion("frmtmb")), "mode", mode, "\n")
ns <- asNamespace("frmtmb")
if (identical(mode, "off")) {
  unlockBinding("cert_starts_default", ns)
  assign("cert_starts_default", 0L, envir = ns)
  lockBinding("cert_starts_default", ns)
}
acc <- new.env()
acc$n <- 0L
acc$sec <- 0
acc$t0 <- list()
suppressMessages(trace("cert_starts_route", where = ns, print = FALSE,
  tracer = quote({
    acc <- get("acc", envir = globalenv())
    acc$n <- acc$n + 1L
    acc$t0 <- c(acc$t0, list(proc.time()[["elapsed"]]))
  }),
  exit = quote({
    acc <- get("acc", envir = globalenv())
    k <- length(acc$t0)
    if (k) {
      acc$sec <- acc$sec + proc.time()[["elapsed"]] - acc$t0[[k]]
      acc$t0 <- acc$t0[-k]
    }
  })))
root <- "C:/Users/adf44/source/r/frmtmb-wt-startchk"
rows <- list()
row <- function(kind, name, sec, err) {
  rows[[length(rows) + 1L]] <<- data.frame(kind = kind, name = name,
    mode = mode, sec = round(sec, 2), checks = acc$n,
    check_sec = round(acc$sec, 2), error = err)
  cat(sprintf("%-8s %-40s %8.2f s  checks %3d  %8.2f s %s\n", kind, name, sec,
              acc$n, acc$sec, err))
}
# vignettes
wd <- file.path(tempdir(), "vig")
dir.create(wd)
file.copy(list.files(file.path(root, "vignettes"), full.names = TRUE), wd,
          recursive = TRUE)
for (v in sort(list.files(wd, pattern = "\\.Rmd$"))) {
  acc$n <- 0L
  acc$sec <- 0
  old <- setwd(wd)
  t0 <- proc.time()[["elapsed"]]
  err <- tryCatch({
    suppressWarnings(suppressMessages(knitr::knit(
      v, output = tempfile(fileext = ".md"), quiet = TRUE,
      envir = new.env(parent = globalenv()))))
    ""
  }, error = function(e) gsub("[\t\n]", " ", conditionMessage(e)))
  sec <- proc.time()[["elapsed"]] - t0
  setwd(old)
  row("vignette", v, sec, err)
}
# examples
ex <- file.path(tempdir(), "ex")
dir.create(ex)
for (rd in sort(list.files(file.path(root, "man"), pattern = "\\.Rd$"))) {
  f <- file.path(ex, sub("\\.Rd$", ".R", rd))
  tools::Rd2ex(file.path(root, "man", rd), f, commentDontrun = TRUE,
               commentDonttest = TRUE)
  if (!file.exists(f)) next
  acc$n <- 0L
  acc$sec <- 0
  set.seed(1)
  t0 <- proc.time()[["elapsed"]]
  err <- tryCatch({
    suppressWarnings(suppressMessages(utils::capture.output(
      source(f, local = new.env(parent = globalenv()), echo = FALSE))))
    ""
  }, error = function(e) gsub("[\t\n]", " ", conditionMessage(e)))
  sec <- proc.time()[["elapsed"]] - t0
  row("example", sub("\\.Rd$", "", rd), sec, err)
}
utils::write.table(do.call(rbind, rows), out, sep = "\t", quote = FALSE,
                   row.names = FALSE)
cat("COST", mode, "DONE\n")
