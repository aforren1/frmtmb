# Fills DRIVE_RESULTS of dev/olre-findings.md from the driver's logs.
fnd <- "dev/olre-findings.md"
txt <- readLines(fnd)
rd <- function(f) readLines(f, warn = FALSE)
fence <- function(x) c("```", x, "```")
su <- rd("dev/olre-out/suites.log")
res <- grep("^RESULT", su, value = TRUE)
num <- function(k) sum(as.integer(sub(".*=", "", regmatches(res, regexpr(paste0(k, "=[0-9]+"), res)))))
hdr <- unique(unlist(lapply(list.files("dev/olre-out/suites-files", full.names = TRUE)[1],
                            function(f) grep("^lib:|^upstream: RTMB", rd(f), value = TRUE))))
nlib <- sum(vapply(list.files("dev/olre-out/suites-files", full.names = TRUE), function(f) {
  any(grepl("frmtmb 0.89.1 C:/Users/adf44/source/r/wt-olre-lib", rd(f), fixed = TRUE))
}, NA))
se <- rd("dev/olre-out/sessions.log")
leak <- grep("^LEAK", se, value = TRUE)
untag <- leak[!grepl("\\[with load of|\\[extension session state\\]", leak)]
ck <- rd("dev/olre-out/check.log")
jc <- rd("dev/olre-join-compare.log")
out <- c(
  "Driver `dev/olre-drive.sh` (log `dev/olre-out/drive.log`):", "",
  fence(rd("dev/olre-out/drive.log")), "",
  "A. One file per process (`dev/olre-out/suites.log`, files in `dev/olre-out/suites-files/`):", "",
  fence(c(hdr, sprintf("files with frmtmb from wt-olre-lib: %d of %d", nlib, length(res)),
          sprintf("totals: pass=%d fail=%d err=%d skip=%d warn=%d", num("pass"), num("fail"),
                  num("err"), num("skip"), num("warn")),
          "files with a fail, err or warn:",
          grep("fail=[1-9]|err=[1-9]|warn=[1-9]", res, value = TRUE))), "",
  "B. Sessions (`dev/olre-out/sessions.log`):", "",
  fence(c(grep("^SESSION|^SESSIONS|^DETAIL", se, value = TRUE),
          sprintf("LEAK lines %d, untagged %d", length(leak), length(untag)), untag)), "",
  "C. [JOIN] sample on the build, scored, against rellib-r31's rows of the same draws (`dev/olre-join-compare.R`, log `dev/olre-join-compare.log`):", "",
  fence(jc), "",
  "D. R CMD check --as-cran, core (`dev/olre-out/check.log`, copied before `dev/olre-check/` was deleted):", "",
  fence(c(grep("checking tests|Running|\\] OK$|NOTE|Status:", ck, value = TRUE),
          grep("^Skipping", ck, value = TRUE))))
i <- which(txt == "DRIVE_RESULTS")
stopifnot(length(i) == 1L)
txt <- c(txt[seq_len(i - 1L)], out, txt[-seq_len(i)])
writeLines(txt, fnd)
cat("DRIVE_RESULTS filled\n")
