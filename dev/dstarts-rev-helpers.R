# Reviewer: direct callees of each inventory path and helper that the
# triage never decided (helper completeness), and whether the callee is
# itself active on the outer problem.
root <- "C:/Users/adf44/source/r/frmtmb-wt-dstarts"
files <- c(list.files(file.path(root, "R"), "\\.R$", full.names = TRUE),
           list.files(file.path(root, "extensions"), "\\.R$", recursive = TRUE, full.names = TRUE))
files <- files[grepl("/R/[^/]+\\.R$", files)]
defs <- list(); calls <- list()
for (f in files) {
  pkg <- if (grepl("extensions/", f)) sub(".*extensions/([^/]+)/R/.*", "\\1", f) else "frmtmb"
  ex <- parse(f, keep.source = TRUE); sr <- attr(ex, "srcref")
  pd <- getParseData(ex)
  src <- readLines(f)
  for (i in seq_along(ex)) {
    e <- ex[[i]]
    if (is.call(e) && (identical(e[[1]], as.name("<-")) || identical(e[[1]], as.name("="))) &&
        is.name(e[[2]]) && is.call(e[[3]]) && identical(e[[3]][[1]], as.name("function"))) {
      k <- paste0(pkg, "::", as.character(e[[2]]))
      l1 <- sr[[i]][1]; l2 <- sr[[i]][3]
      tk <- pd[pd$line1 >= l1 & pd$line2 <= l2 & pd$token %in% c("SYMBOL_FUNCTION_CALL", "SYMBOL"), "text"]
      b <- src[l1:l2]
      b <- gsub('"([^"\\\\]|\\\\.)*"', '""', b, perl = TRUE); b <- gsub("#.*$", "", b)
      defs[[k]] <- data.frame(key = k, pkg = pkg, name = as.character(e[[2]]),
                              file = sub(paste0(root, "/"), "", f), line = l1, n = l2 - l1 + 1,
                              body = paste(b, collapse = "\n"), stringsAsFactors = FALSE)
      calls[[k]] <- unique(tk)
    }
  }
}
D <- do.call(rbind, defs)
tri <- read.delim(file.path(root, "dev/design-d089/dstarts-triage.tsv"), stringsAsFactors = FALSE)
inv <- tri$key[tri$role %in% c("path", "helper")]
act <- paste0("\\b(nlminb|optim|optimize|uniroot|bobyqa|nloptr|optimHess)\\s*\\(|",
  "\\b(optimize_obj|run_optimizer|fit_assembled|frm|nl_fit_probed)\\s*\\(|",
  "\\$par\\s*(\\[[^]]*\\])?\\s*<-|\\bstart(_par)?\\s*(\\[[^]]*\\])?\\s*<-|last\\.par|",
  "\\$convergence\\s*<-|\\$(fn|gr|he)\\(")
res <- list()
for (k in inv) {
  pkg <- sub("::.*", "", k)
  for (nm in calls[[k]]) {
    ck <- paste0(pkg, "::", nm)
    if (!ck %in% D$key) ck <- paste0("frmtmb::", nm)
    if (!ck %in% D$key || ck == k) next
    if (ck %in% tri$key) next
    res[[length(res) + 1]] <- data.frame(from = k, callee = ck,
      file = D$file[D$key == ck], line = D$line[D$key == ck], n = D$n[D$key == ck],
      active = grepl(act, D$body[D$key == ck], perl = TRUE), stringsAsFactors = FALSE)
  }
}
R <- do.call(rbind, res)
U <- R[!duplicated(R$callee), ]
cat("direct callees of inventory paths/helpers never triaged:", nrow(U),
    " lines:", sum(U$n), "\n")
cat("of which active on the outer problem (reviewer rule):", sum(U$active), "\n")
print(R[R$active & !duplicated(R$callee), c("from", "callee", "file", "line", "n")], row.names = FALSE)
cat("\ncallees whose name says start/swap/escape/refit/polish/search/scan/settle (untriaged):\n")
sel <- grepl("start|swap|escape|refit|polish|search|scan|settle|restart|jitter|best|pick|cand", sub(".*::", "", U$callee))
print(U[sel, c("from", "callee", "file", "line", "n", "active")], row.names = FALSE)
