# Lane dcond: fill the generated blocks of dev/dcond-findings.md in
# place. A line "<!-- INSERT name -->", or an existing
# "<!-- BEGIN name -->" ... "<!-- END name -->" block, is replaced by
# the block of that name from dev/dcond-out/report.md
# (dev/dcond-report.R), markers included; every other line is kept.
# Run again after the report is regenerated.
rep <- readLines("dev/dcond-out/report.md")
tpl <- readLines("dev/dcond-findings.md")
get_block <- function(nm) {
  a <- which(rep == sprintf("<!-- BEGIN %s -->", nm))
  b <- which(rep == sprintf("<!-- END %s -->", nm))
  if (length(a) != 1L || length(b) != 1L) stop("no block ", nm)
  rep[a:b]
}
out <- character(0)
skip <- NULL
for (l in tpl) {
  if (!is.null(skip)) {
    if (identical(l, sprintf("<!-- END %s -->", skip))) skip <- NULL
    next
  }
  m1 <- regmatches(l, regexec("^<!-- INSERT (.*) -->$", l))[[1L]]
  m2 <- regmatches(l, regexec("^<!-- BEGIN (.*) -->$", l))[[1L]]
  if (length(m1) == 2L) {
    out <- c(out, get_block(m1[2L]))
  } else if (length(m2) == 2L) {
    out <- c(out, get_block(m2[2L]))
    skip <- m2[2L]
  } else {
    out <- c(out, l)
  }
}
writeLines(out, "dev/dcond-findings.md")
cat("wrote dev/dcond-findings.md,", length(out), "lines\n")
