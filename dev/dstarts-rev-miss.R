# Print the matching lines of the reviewer's set S that the lane's triage
# never saw, with string literals stripped, to separate real hits from
# names inside messages.
root <- "C:/Users/adf44/source/r/frmtmb-wt-dstarts"
S <- read.delim(file.path(root, "dev/dstarts-rev-S.tsv"), stringsAsFactors = FALSE)
miss <- S[is.na(S$role), ]
re <- "\\b(nlminb|optim|optimize|optimise|uniroot|bobyqa|nloptr|nlm|optimize_obj|run_optimizer|fit_assembled|frm|nl_fit_probed|update|refit)\\s*\\(|\\$par\\s*(\\[[^]]*\\])?\\s*<-|\\bstart(_par)?\\s*(\\[[^]]*\\])?\\s*<-|last\\.par|par_template\\s*<-|\\btemplate\\s*<-|start_par\\s*=|\\$convergence\\s*<-|convergence\\s*=\\s*[0-9A-Za-z]|\\$message\\s*<-"
for (j in seq_len(nrow(miss))) {
  r <- miss[j, ]
  ex <- parse(file.path(root, r$file), keep.source = TRUE)
  pd <- getParseData(ex)
  # find the function's line range via srcref
  sr <- attr(ex, "srcref")
  st <- vapply(sr, function(s) s[1], 1L)
  k <- which(st == r$line)[1]
  l1 <- sr[[k]][1]; l2 <- sr[[k]][3]
  src <- readLines(file.path(root, r$file))[l1:l2]
  nos <- gsub('"([^"\\\\]|\\\\.)*"', '""', src, perl = TRUE)
  nos <- gsub("#.*$", "", nos)
  hit <- grep(re, nos, perl = TRUE)
  cat(sprintf("== %s %s:%d  (%d lines) code hits: %d\n", r$key, r$file, l1, l2 - l1 + 1, length(hit)))
  for (h in hit) cat(sprintf("   %d: %s\n", l1 + h - 1, trimws(src[h])))
}
