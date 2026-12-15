# smooth_sd_refit()'s design cases with the path on and off (round R2, lane
# r2cases; the design's retirement test for that path). Runs the corpus's
# run.R on each case twice in this process, every ulp draw: arm "on" as
# the library has it, then arm "off" with frmtmb's smooth_sd_refit()
# replaced by a function that returns NULL (what the fit does when the
# refit keeps nothing; no package change). Each arm is scored by the
# corpus's own rules against the case's reference. Prints one line per
# case and draw with both outcomes and gaps, then a count per case.
#   bash dev/fitcorpus/rscript.sh dev/startchk-smoothsd.R <lib> <out-dir> [ids]
# <lib>: a library path, or "<lane lib>;<base lib>". Run from the worktree
# root. Writes <out-dir>/on/ and <out-dir>/off/ (run.R's layout) and
# <out-dir>/onoff.tsv. The last line printed is "SMOOTHSD DONE ...".
a <- commandArgs(TRUE)
lib <- a[1]
out <- a[2]
ids <- if (length(a) >= 3) a[3] else paste(
  c("c-ssr-f11-s5", "c-ssr-f11-s8", "c-ssr-f11-s14", "c-ssr-f11-s46",
    "c-ssr-smre-s20"), collapse = ",")
source("dev/startchk-corpus/lib.R")
fc_setup(lib)
ns <- asNamespace("frmtmb")
has_path <- exists("smooth_sd_refit", envir = ns, inherits = FALSE)
cat("smooth_sd_refit in this build:", has_path, "\n")

run_arm <- function(arm) {
  od <- file.path(out, arm)
  unlink(file.path(od, "rows"), recursive = TRUE)
  dir.create(od, showWarnings = FALSE, recursive = TRUE)
  # run.R reads its arguments with commandArgs(TRUE); this one is found
  # first in the global environment, where source() evaluates run.R
  assign("commandArgs", function(trailingOnly = FALSE) c(lib, od, ids, "0"),
         envir = globalenv())
  on.exit(rm("commandArgs", envir = globalenv()), add = TRUE)
  cat("== arm", arm, "\n")
  source("dev/startchk-corpus/run.R", local = new.env(parent = globalenv()))
  fc_read_tsv(file.path(od, "results.tsv"))
}

on <- run_arm("on")
if (has_path) {
  orig <- get("smooth_sd_refit", envir = ns)
  unlockBinding("smooth_sd_refit", ns)
  assign("smooth_sd_refit", function(...) NULL, envir = ns)
  lockBinding("smooth_sd_refit", ns)
  off <- run_arm("off")
  unlockBinding("smooth_sd_refit", ns)
  assign("smooth_sd_refit", orig, envir = ns)
  lockBinding("smooth_sd_refit", ns)
} else {
  cat("the path is absent: arm off is arm on\n")
  off <- on
}

m <- merge(on[c("id", "k", "outcome", "gap", "wcls")],
           off[c("id", "k", "outcome", "gap", "wcls")],
           by = c("id", "k"), suffixes = c("_on", "_off"))
m <- m[order(m$id, as.integer(m$k)), ]
fc_write_tsv(m, file.path(out, "onoff.tsv"))
cat("\nid k outcome_on gap_on | outcome_off gap_off\n")
for (i in seq_len(nrow(m))) {
  cat(sprintf("%s %s %s %.6g | %s %.6g\n", m$id[i], m$k[i], m$outcome_on[i],
              as.numeric(m$gap_on[i]), m$outcome_off[i],
              as.numeric(m$gap_off[i])))
}
cat("\nper case: outcomes on / off\n")
for (id in unique(m$id)) {
  x <- m[m$id == id, ]
  f <- function(v) { t <- table(v); paste(names(t), t, sep = "=", collapse = " ") }
  cat(sprintf("%-18s on: %-28s off: %s\n", id, f(x$outcome_on),
              f(x$outcome_off)))
}
cat("SMOOTHSD DONE", length(unique(m$id)), "cases,", nrow(m), "draws per arm;",
    "path present:", has_path, "\n")
