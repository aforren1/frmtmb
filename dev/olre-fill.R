# Replaces each placeholder line of dev/olre-findings.md whose logs exist
# with a fenced block of lines extracted from them, so that no count in
# the findings is typed by hand. Run from the worktree root, base R only.
fnd <- "dev/olre-findings.md"
txt <- readLines(fnd)
rd <- function(f) if (file.exists(f)) readLines(f, warn = FALSE) else character(0)
fence <- function(x) c("```", x, "```")
blocks <- function(lines, label_re) {
  # one line per probe block: label | level reasons | chosen SEs
  out <- character(0); lab <- NULL; lev <- ""; s <- ""
  flush <- function() if (!is.null(lab)) out <<- c(out, paste(lab, "|", lev, "|", s))
  for (l in lines) {
    if (startsWith(l, "#### ")) {
      flush(); lab <- sub(" \\([0-9.]+ s\\) *$", "", sub("^#### ", "", l)); lev <- ""; s <- ""
    } else if (startsWith(l, "level:")) {
      p <- strsplit(l, "|", fixed = TRUE)[[1]]
      lev <- trimws(paste(sub("level: ", "", p[1]), sub("reasons: ", "", p[2])))
    } else if (startsWith(l, "ERROR")) {
      lev <- substr(l, 1, 90)
    } else if (grepl(label_re, l)) {
      f <- strsplit(trimws(l), " +")[[1]]
      s <- paste0(s, " ", f[2], "=", f[3], " (SE ", f[4], ")")
    }
  }
  flush()
  out
}
fill <- list()
st <- rd("dev/olre-probe1-st-re-before.log")
if (length(st)) {
  b <- blocks(st, "betad:sigma_\\(Intercept\\)|betad:nu_\\(Intercept\\)|theta:theta_1 ")
  fill$STUDENT_TABLE <- fence(c(st[1], grep("^student", b, value = TRUE)))
  af <- rd("dev/olre-probe1-after.log")
  b2 <- blocks(af, "betad:sigma_\\(Intercept\\)|theta:theta_[12] ")
  fill$RESIG_TABLE <- fence(c(st[1], grep("\\(1\\|h\\)", b, value = TRUE),
                              af[1], grep("\\(1\\|h\\)", b2, value = TRUE)))
}
mn <- rd("dev/olre-probe1-mo-nl-before.log")
af <- rd("dev/olre-probe1-after.log")
if (length(mn) && length(af)) {
  b1 <- blocks(mn, "theta:theta_1 ")
  b2 <- blocks(af, "theta:theta_1 ")
  nl <- "a \\+ b|exp\\(a"
  fill$PROBE_NL <- c("Probe (`dev/olre-probe1.R nl`, seed 4, n 200; sd on the log scale):", "",
                     fence(c(mn[1], grep(nl, b1, value = TRUE), af[1], grep(nl, b2, value = TRUE))))
}
acc <- function(case) {
  x <- c(rd("dev/olre-accept-before.log"), rd("dev/olre-accept-after.log"))
  hdr <- grep("^arm:", x, value = TRUE)
  cnt <- grep(paste0("^COUNT (", case, ") arm"), x, value = TRUE)
  c("20 ulp draws (`dev/olre-accept.R`, logs `dev/olre-accept-{before,after}.log`):", "",
    fence(c(hdr, cnt)))
}
if (file.exists("dev/olre-accept-after.log")) {
  fill$ACCEPT_MO <- acc("mo|mo_absent")
  fill$ACCEPT_RESIG <- acc("resig")
  fill$ACCEPT_NL <- acc("nl|nl_absent")
}
tm <- rd("dev/olre-timing.log")
if (length(tm)) fill$TIMING <- fence(tm)
sf <- rd("dev/olre-test-cert-before.log")
if (length(sf)) {
  fl <- grep("^FAILED", sf, value = TRUE)
  tl <- table(sub(" :: .*", "", fl))
  fill$SEEN_FAIL <- fence(c(grep("^lib:", sf, value = TRUE),
                            paste(as.integer(tl), names(tl)),
                            grep("^RESULT", sf, value = TRUE)))
}
lab_lines <- function(files, re) {
  unlist(lapply(files, function(f) {
    l <- rd(f)
    if (length(l)) paste0(basename(f), ": ", grep(re, l, value = TRUE))
  }))
}
ta <- lab_lines(c("dev/olre-test-cert.log", "dev/olre-ob0.3.26-test-cert.log",
                  "dev/olre-ob0.3.32-test-cert.log"), "^RESULT|^lib:")
if (length(ta)) {
  fill$TESTCERT_AFTER <- c("reference BLAS, then OpenBLAS 0.3.26 and 0.3.32 with LAPACK",
                           "(`dev/olre-ob-drive.sh`; an OpenBLAS log names its BLAS in its file):", "",
                           fence(ta))
}
ul <- lab_lines(c("dev/olre-ulp-tests-before.log", "dev/olre-ulp-tests-after.log",
                  "dev/olre-ob0.3.26-ulp.log", "dev/olre-ob0.3.32-ulp.log"), "^ULPCOUNT")
if (length(ul)) fill$ULP_TESTS <- fence(ul)
br <- rd("dev/olre-brms.log")
if (any(grepl("^#### nl absent", br))) fill$BRMS <- fence(br)
for (k in names(fill)) {
  i <- which(txt == k)
  if (length(i) == 1L) txt <- c(txt[seq_len(i - 1L)], fill[[k]], txt[-seq_len(i)])
}
writeLines(txt, fnd)
cat("filled:", paste(names(fill), collapse = " "), "\n")
cat("left:", paste(grep("^[A-Z_]+$", txt, value = TRUE), collapse = " "), "\n")
