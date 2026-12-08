# Reviewer: rerun survey, verdicts-2p, ledger and generator in a scratch
# copy of the port tooling (with the lane's committed tsv files and the
# lane's recorded runs) and compare every output with the worktree's.
.libPaths(c("C:/Users/adf44/source/r/wt-port224-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
S <- "C:/Users/adf44/AppData/Local/Temp/2/claude/ee0bfefdf562474c/7e21965d-23fa-4f24-9801-8cad9bc17105/scratchpad/rvroot"
W <- "C:/Users/adf44/source/r/frmtmb-wt-port224"
setwd(S)
Sys.setenv(FRMTMB_PORT_ROOT = S)
run <- function(f) {
  cat("== running", f, "\n")
  r <- tryCatch({ sys.source(f, envir = new.env(parent = globalenv())); "ok" },
                error = function(e) paste("ERROR:", conditionMessage(e)))
  cat("==", f, r, "\n")
}
run("dev/brmsport-bin2-survey.R")
run("dev/brmsport-bin2-verdicts-2p.R")
run("dev/brmsport-bin2-ledger.R")
run("dev/brmsport-bin2-gen.R")
files <- c("brmsport-bin2-survey.tsv", "brmsport-bin2-groups.tsv",
           "brmsport-bin2-verdicts-manual-2p.tsv", "brmsport-bin2-verdicts.tsv",
           "brmsport-bin2-ledger.tsv", "brmsport-bin2-summary.md",
           "brmsport-bin2-valuechecks.tsv",
           list.files(file.path(S, "dev/brmsport-bin2"), recursive = TRUE))
norm <- function(p) gsub("\r", "", readChar(p, file.size(p), useBytes = TRUE))
for (f in files) {
  a <- file.path(S, "dev", if (grepl("^brmsport", f)) f else file.path("brmsport-bin2", f))
  b <- file.path(W, "dev", if (grepl("^brmsport", f)) f else file.path("brmsport-bin2", f))
  same <- file.exists(a) && file.exists(b) && identical(norm(a), norm(b))
  cat(sprintf("%-60s %s\n", f, if (same) "identical (CR stripped)" else "DIFFERS"))
}
cat(tail(readLines(file.path(S, "dev/brmsport-bin2-summary.md")), 14), sep = "\n")
