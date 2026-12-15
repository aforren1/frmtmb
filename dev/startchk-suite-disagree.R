# Lane startchk: every starts_disagree record the suite meets, with its
# test file and test. Runs tests/testthat on the lane's install with a
# tracer on cert_starts_records(); NOT_CRAN = true, so the skip_on_cran()
# tests run too.
#   bash dev/fitcorpus/rscript.sh dev/startchk-suite-disagree.R <out.tsv>
a <- commandArgs(TRUE)
.libPaths(c("C:/Users/adf44/source/r/wt-startchk-lib", "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
Sys.setenv(NOT_CRAN = "true")
suppressPackageStartupMessages({ library(testthat); library(frmtmb) })
cat("RTMB", as.character(packageVersion("RTMB")), "frmtmb",
    as.character(packageVersion("frmtmb")), "testthat",
    as.character(packageVersion("testthat")), "\n")
SD_OUT <- normalizePath(a[1], winslash = "/", mustWork = FALSE)  # test_dir() moves the working directory
cat("file\ttest\treasons\trefit\tgain\treach\tagree\tmoved\ttext\n", file = SD_OUT)
sd_where <- function() {
  file <- NA_character_; test <- NA_character_
  n <- sys.nframe()
  for (i in seq_len(n)) {
    cl <- sys.call(i)
    f <- if (is.call(cl)) deparse(cl[[1]])[1] else ""
    fr <- sys.frame(i)
    if (grepl("source_file$", f) && exists("path", envir = fr, inherits = FALSE))
      file <- basename(get("path", envir = fr))
    if (grepl("(^|:)test_that$", f) && length(cl) >= 2L && is.character(cl[[2]]))
      test <- cl[[2]]
  }
  c(file, test)
}
assign("sd_where", sd_where, globalenv())
ns <- asNamespace("frmtmb")
suppressMessages(trace("cert_starts_records", where = ns, print = FALSE,
  exit = quote({
    r <- returnValue()
    rn <- vapply(r, function(x) x$reason, "")
    if ("starts_disagree" %in% rn || identical(refit, "irregular")) {
      w <- get("sd_where", globalenv())()
      j <- which(rn %in% c("starts_disagree", "starts_refit"))[1]
      txt <- if (is.na(j)) "" else r[[j]]$text
      cat(paste(w[1], w[2], paste(rn, collapse = ","), refit, format(signif(sc$gain, 4)), sc$reach, sc$agree,
                sc$moved, gsub("[\t\n]", " ", substr(txt, 1, 200)), sep = "\t"),
          "\n", sep = "", file = get("SD_OUT", globalenv()), append = TRUE)
    }
  })))
t0 <- proc.time()[["elapsed"]]
flt <- if (length(a) >= 2) a[2] else NULL
res <- testthat::test_dir("tests/testthat", filter = flt, package = "frmtmb", load_package = "installed",
                          reporter = "summary", stop_on_failure = FALSE,
                          stop_on_warning = FALSE)
df <- as.data.frame(res)
cat("\nfiles", length(unique(df$file)), "tests", nrow(df), "failed", sum(df$failed),
    "warnings", sum(df$warning), "skipped", sum(df$skipped), "seconds",
    round(proc.time()[["elapsed"]] - t0), "\n")
cat("SUITE DISAGREE DONE\n")
