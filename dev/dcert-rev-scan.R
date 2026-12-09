# Reviewer's independent scan (dcert review, 2026-12-09). Parses every
# R file of core and extension R/ and walks the call tree with the
# language objects (not getParseData), so it shares no code with the
# lane's dcert-classes-scan.R.
.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
files <- c(Sys.glob("R/*.R"), Sys.glob("extensions/*/R/*.R"))
cat("files:", length(files), "\n")
raisers <- c("frm_stop", "frm_warning", "frm_message", "stop", "warning",
             "message", "signalCondition", "warningCondition",
             "errorCondition", "simpleCondition", "structure")
rows <- list()
add <- function(...) rows[[length(rows) + 1L]] <<- data.frame(..., stringsAsFactors = FALSE)
fname <- function(e) {
  f <- e[[1L]]
  if (is.name(f)) return(as.character(f))
  if (is.call(f) && identical(f[[1L]], as.name("::")) ) return(as.character(f[[3L]]))
  ""
}
lits <- function(e) {
  if (is.character(e)) return(e)
  if (is.call(e)) return(unlist(lapply(as.list(e)[-1L], lits)))
  character(0)
}
walk <- function(e, file, line) {
  if (is.call(e)) {
    fn <- fname(e)
    if (fn %in% raisers) {
      a <- as.list(e)[-1L]
      nm <- names(a) %||% rep("", length(a))
      cl <- if ("class" %in% nm) a[["class"]] else NULL
      add(file = file, line = line, fn = fn,
          has_class = !is.null(cl),
          class_lits = paste(grep("^[A-Za-z]", lits(cl), value = TRUE), collapse = ";"),
          class_expr = if (is.null(cl)) "" else paste(deparse(cl, width.cutoff = 500L), collapse = ""))
    }
    for (x in as.list(e)) if (!missing(x)) walk(x, file, line)
  }
}
`%||%` <- function(a, b) if (is.null(a)) b else a
for (f in files) {
  ex <- parse(f, keep.source = TRUE)
  sr <- attr(ex, "srcref")
  for (i in seq_along(ex)) {
    # line numbers: walk nested srcrefs is costly; record top-level line
    # then refine by deparse-free search below
    walk(ex[[i]], f, sr[[i]][1L])
  }
}
d <- do.call(rbind, rows)
write.table(d, "dev/dcert-rev-raisers.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
tab <- table(d$fn, d$has_class)
print(tab)
cat("frm_stop calls:", sum(d$fn == "frm_stop"), " with class:",
    sum(d$fn == "frm_stop" & d$has_class), "\n")
wm <- d$fn %in% c("frm_warning", "frm_message")
cat("frm_warning/frm_message calls:", sum(wm), " no class arg:",
    sum(wm & !d$has_class), "\n")
print(table(d$fn[wm & !d$has_class]))
cat("bare stop/warning/message/signalCondition:",
    sum(d$fn %in% c("stop", "warning", "message", "signalCondition")), "\n")
cls <- unique(unlist(strsplit(d$class_lits[d$fn != "structure" & nzchar(d$class_lits)], ";")))
cls <- sort(unique(cls))
cat("distinct class literals in raise calls (not structure):", length(cls), "\n")
writeLines(cls, "dev/dcert-rev-raise-classes.txt")
cat("non-literal class args (expressions):\n")
ne <- d[d$has_class & !nzchar(d$class_lits), c("file", "fn", "class_expr")]
print(unique(ne))
st <- d[d$fn == "structure" & grepl("condition|error|warning|message", d$class_lits), ]
cat("structure() with condition-like classes:\n"); print(st[, c("file", "class_lits")])
