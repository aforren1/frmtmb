# Lane gp, fix round 3: roxygen2 on R/gp-by.R alone, in memory, with
# markdown on as DESCRIPTION sets it. Prints every roxygen warning (an
# "@aliases" one is the defect) and compares the generated frmtmb-gp.Rd
# with the tracked one, header comment lines dropped.
.libPaths(c("C:/Users/adf44/source/r/wt-gp-lib", "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(roxygen2))
cat("lib: roxygen2", as.character(packageVersion("roxygen2")),
    dirname(find.package("roxygen2")), "\n")
wt <- "C:/Users/adf44/source/r/frmtmb-wt-gp"
src <- paste(readLines(file.path(wt, "R/gp-by.R"), warn = FALSE), collapse = "\n")
roxygen2:::roxy_meta_set("markdown", TRUE)
msgs <- character(0)
out <- withCallingHandlers(roc_proc_text(rd_roclet(), src),
  warning = function(w) { msgs <<- c(msgs, conditionMessage(w)); invokeRestart("muffleWarning") },
  message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") })
cat("ROXY conditions", length(msgs), "| aliases warnings",
    sum(grepl("@aliases", msgs, fixed = TRUE)), "\n")
for (m in msgs) cat("  ", gsub("\n", " ", m), "\n")
gen <- strsplit(format(out[["frmtmb-gp.Rd"]]), "\n")[[1]]
cur <- readLines(file.path(wt, "man/frmtmb-gp.Rd"), warn = FALSE)
drop <- function(x) x[!grepl("^%", x)]
gen <- drop(gen); cur <- drop(cur)
cat("lines generated", length(gen), "tracked", length(cur), "\n")
cat(if (identical(gen, cur)) "RDMATCH identical\n" else "RDDIFF\n")
cat("DONE\n")
