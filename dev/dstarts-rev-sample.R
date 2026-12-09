# Reviewer: random sample of 25 functions that act on the outer problem
# (optimizer/fit call, start assignment, convergence set, objective
# evaluation; strings and comments stripped), against the lane's triage.
root <- "C:/Users/adf44/source/r/frmtmb-wt-dstarts"
files <- c(list.files(file.path(root, "R"), "\\.R$", full.names = TRUE),
           list.files(file.path(root, "extensions"), "\\.R$", recursive = TRUE, full.names = TRUE))
files <- files[grepl("/R/[^/]+\\.R$", files)]
rows <- list()
for (f in files) {
  ex <- parse(f, keep.source = TRUE); sr <- attr(ex, "srcref")
  pkg <- if (grepl("extensions/", f)) sub(".*extensions/([^/]+)/R/.*", "\\1", f) else "frmtmb"
  src <- readLines(f)
  for (i in seq_along(ex)) {
    e <- ex[[i]]
    if (is.call(e) && (identical(e[[1]], as.name("<-")) || identical(e[[1]], as.name("="))) &&
        is.name(e[[2]]) && is.call(e[[3]]) && identical(e[[3]][[1]], as.name("function"))) {
      b <- src[sr[[i]][1]:sr[[i]][3]]
      b <- gsub('"([^"\\\\]|\\\\.)*"', '""', b, perl = TRUE); b <- gsub("#.*$", "", b)
      rows[[length(rows) + 1]] <- data.frame(key = paste0(pkg, "::", as.character(e[[2]])),
        file = sub(paste0(root, "/"), "", f), line = sr[[i]][1], l2 = sr[[i]][3],
        body = paste(b, collapse = "\n"), stringsAsFactors = FALSE)
    }
  }
}
fx <- do.call(rbind, rows)
act <- paste0("\\b(nlminb|optim|optimize|uniroot|bobyqa|nloptr|optimHess)\\s*\\(|",
  "\\b(optimize_obj|run_optimizer|fit_assembled|frm|nl_fit_probed)\\s*\\(|",
  "\\$par\\s*(\\[[^]]*\\])?\\s*<-|\\bstart(_par)?\\s*(\\[[^]]*\\])?\\s*<-|last\\.par|",
  "\\$convergence\\s*<-|\\$(fn|gr|he)\\(")
A <- fx[grepl(act, fx$body, perl = TRUE), ]
tri <- read.delim(file.path(root, "dev/design-d089/dstarts-triage.tsv"), stringsAsFactors = FALSE)
m <- match(A$key, tri$key)
A$role <- tri$role[m]; A$group <- tri$group[m]; A$parent <- tri$parent[m]; A$reason <- tri$reason[m]
cat("active functions (reviewer rule):", nrow(A), "\n"); print(table(A$role, useNA = "always"))
cat("\nactive, not triaged:\n"); print(A[is.na(A$role), c("key", "file", "line")], row.names = FALSE)
set.seed(20261209)
smp <- A[sample(nrow(A), 25), ]
cat("\nSAMPLE (seed 20261209, 25 of active):\n")
for (j in seq_len(nrow(smp))) {
  r <- smp[j, ]
  cat(sprintf("%-42s %s:%d-%d -> %s %s %s | %s\n", r$key, r$file, r$line, r$l2,
              r$role, r$group, r$parent, r$reason))
}
