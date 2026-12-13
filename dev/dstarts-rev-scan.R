# Reviewer's independent scan (lane dstarts review, d089). Base R only.
# Finds functions that (a) call an outer optimizer or a fit entry,
# (b) assign an outer start, (c) set a convergence code or decide a stop.
# Then draws a random sample and checks it against the lane's triage.
root <- "C:/Users/adf44/source/r/frmtmb-wt-dstarts"
files <- c(list.files(file.path(root, "R"), "\\.R$", full.names = TRUE),
           list.files(file.path(root, "extensions"), "\\.R$", recursive = TRUE,
                      full.names = TRUE))
files <- files[grepl("/R/[^/]+\\.R$", files)]
cat("files:", length(files), "\n")
rows <- list()
for (f in files) {
  ex <- parse(f, keep.source = TRUE)
  sr <- attr(ex, "srcref")
  pkg <- if (grepl("extensions/", f)) sub(".*extensions/([^/]+)/R/.*", "\\1", f) else "frmtmb"
  for (i in seq_along(ex)) {
    e <- ex[[i]]
    if (is.call(e) && (identical(e[[1]], as.name("<-")) || identical(e[[1]], as.name("="))) &&
        is.name(e[[2]]) && is.call(e[[3]]) && identical(e[[3]][[1]], as.name("function"))) {
      txt <- paste(as.character(sr[[i]]), collapse = "\n")
      # strip comments
      txt <- gsub("#[^\n]*", "", txt)
      rows[[length(rows) + 1]] <- data.frame(
        key = paste0(pkg, "::", as.character(e[[2]])), file = sub(paste0(root, "/"), "", f),
        line = sr[[i]][1], body = txt, stringsAsFactors = FALSE)
    }
  }
}
fx <- do.call(rbind, rows)
cat("functions:", nrow(fx), " dup keys:", sum(duplicated(fx$key)), "\n")
nm <- sub(".*::", "", fx$key)
# a: optimizer or fit entry
re_opt <- "\\b(nlminb|optim|optimize|optimise|uniroot|bobyqa|nloptr|nlm)\\s*\\("
re_fit <- "\\b(optimize_obj|run_optimizer|fit_assembled|frm|nl_fit_probed|update|refit)\\s*\\("
# b: start assignment (obj par, start, par_template, last.par)
re_st <- "(\\$par\\s*(\\[[^]]*\\])?\\s*<-|\\bstart(_par)?\\s*(\\[[^]]*\\])?\\s*<-|last\\.par(\\.best)?\\s*(\\[[^]]*\\])?\\s*<-|par_template\\s*<-|\\btemplate\\s*<-|start_par\\s*=)"
# c: convergence decision
re_cv <- "(\\$convergence\\s*<-|convergence\\s*=\\s*[0-9A-Za-z]|\\$message\\s*<-)"
fx$a_opt <- grepl(re_opt, fx$body, perl = TRUE)
fx$a_fit <- grepl(re_fit, fx$body, perl = TRUE)
fx$b_st <- grepl(re_st, fx$body, perl = TRUE)
fx$c_cv <- grepl(re_cv, fx$body, perl = TRUE)
# exclude self-recursion on the name for frm/update false hits: crude
S <- fx[fx$a_opt | fx$a_fit | fx$b_st | fx$c_cv, c("key", "file", "line", "a_opt", "a_fit", "b_st", "c_cv")]
cat("my set S:", nrow(S), " opt:", sum(S$a_opt), " fit:", sum(S$a_fit),
    " start:", sum(S$b_st), " conv:", sum(S$c_cv), "\n")
tri <- read.delim(file.path(root, "dev/design-d089/dstarts-triage.tsv"), stringsAsFactors = FALSE)
S$role <- tri$role[match(S$key, tri$key)]
S$group <- tri$group[match(S$key, tri$key)]
S$parent <- tri$parent[match(S$key, tri$key)]
S$reason <- tri$reason[match(S$key, tri$key)]
cat("S by lane role:\n"); print(table(S$role, useNA = "always"))
cat("\nS not in lane triage at all (not a candidate):\n")
miss <- S[is.na(S$role), ]
print(miss[, c("key", "file", "line", "a_opt", "a_fit", "b_st", "c_cv")], row.names = FALSE)
write.table(S, file.path(root, "dev/dstarts-rev-S.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
set.seed(20261209)
smp <- S[sample(nrow(S), 30), ]
cat("\nRANDOM SAMPLE (seed 20261209, 30 of S):\n")
for (j in seq_len(nrow(smp))) {
  r <- smp[j, ]
  cat(sprintf("%-45s %s:%d [%s%s%s%s] -> %s %s %s | %s\n", r$key, r$file, r$line,
              if (r$a_opt) "O" else "-", if (r$a_fit) "F" else "-",
              if (r$b_st) "S" else "-", if (r$c_cv) "C" else "-",
              r$role, r$group, r$parent, r$reason))
}
