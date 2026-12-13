# Lane dcert (design round d089): every string literal "frmtmb_*" and every
# handler argument named frmtmb_* in the R/ code of core and of each
# extension, with the chain of calls it sits in. The classifier in
# dev/dcert-classes.R reads this scan; keeping the scan separate lets a
# reviewer rebuild the raw list without the manual notes.
#
# Run from the worktree root:
#   Rscript dev/dcert-classes-scan.R
# Writes dev/dcert-out/scan-literals.tsv and dev/dcert-out/scan-handlers.tsv.

.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")

root <- normalizePath(".", winslash = "/")
stopifnot(file.exists(file.path(root, "R", "conditions.R")))
out_dir <- file.path(root, "dev", "dcert-out")
dir.create(out_dir, showWarnings = FALSE)

files <- c(Sys.glob(file.path(root, "R", "*.R")),
           Sys.glob(file.path(root, "extensions", "*", "R", "*.R")))
files <- sub(paste0(root, "/"), "", files, fixed = TRUE)
cat("files scanned:", length(files), "\n")

pkg_of <- function(f) {
  if (startsWith(f, "extensions/")) strsplit(f, "/")[[1]][2] else "frmtmb"
}

scan_file <- function(f) {
  ex <- parse(file.path(root, f), keep.source = TRUE)
  pd <- utils::getParseData(ex, includeText = TRUE)
  pd <- pd[order(pd$line1, pd$col1, -pd$line2, -pd$col2), ]
  rownames(pd) <- as.character(pd$id)
  kids <- split(pd$id, pd$parent)
  txt <- function(id) pd[as.character(id), "text"]
  tok <- function(id) pd[as.character(id), "token"]
  # the call name of an expr node, or NA when the node is not a call
  call_name <- function(id) {
    ch <- kids[[as.character(id)]]
    if (length(ch) < 2L || tok(ch[2]) != "'('") return(NA_character_)
    first <- ch[1]
    if (tok(first) != "expr") return(NA_character_)
    fc <- kids[[as.character(first)]]
    nm <- txt(fc[tok(fc) == "SYMBOL_FUNCTION_CALL"])
    if (!length(nm)) return(NA_character_)
    nm[length(nm)]
  }
  # the argument name (or position) under which child `c` sits in call `a`
  arg_of <- function(a, c) {
    ch <- kids[[as.character(a)]]
    i <- match(c, ch)
    if (i >= 3L && tok(ch[i - 1L]) == "EQ_SUB" &&
        tok(ch[i - 2L]) == "SYMBOL_SUB") return(txt(ch[i - 2L]))
    # positional: count expr children after '(' up to i
    pos <- sum(tok(ch[seq_len(i)]) == "expr") - 1L
    paste0("#", pos)
  }
  top_name <- function(id) {
    # walk to the top-level expr and read `name <-`
    cur <- id
    while (pd[as.character(cur), "parent"] > 0) {
      cur <- pd[as.character(cur), "parent"]
    }
    ch <- kids[[as.character(cur)]]
    if (length(ch) >= 3L && tok(ch[2]) %in% c("LEFT_ASSIGN", "EQ_ASSIGN")) {
      gsub("\\s+", "", txt(ch[1]))
    } else "<top>"
  }
  chain_of <- function(id, depth = 6L) {
    out <- character()
    child <- id
    cur <- pd[as.character(id), "parent"]
    raiser <- NA_character_
    raiser_id <- NA
    while (cur > 0 && length(out) < depth) {
      cn <- call_name(cur)
      ch <- kids[[as.character(cur)]]
      if (!is.na(cn)) {
        a <- arg_of(cur, child)
        out <- c(out, paste0(cn, "[", a, "]"))
      } else if (length(ch) == 3L &&
                 tok(ch[2]) %in% c("LEFT_ASSIGN", "EQ_ASSIGN") &&
                 identical(ch[3], child)) {
        out <- c(out, paste0("<-", gsub("\\s+", "", txt(ch[1]))))
      }
      child <- cur
      cur <- pd[as.character(cur), "parent"]
    }
    paste(out, collapse = " > ")
  }
  raiser_text <- function(id) {
    cur <- pd[as.character(id), "parent"]
    while (cur > 0) {
      cn <- call_name(cur)
      if (!is.na(cn) && cn %in% c("frm_stop", "frm_warning", "frm_message",
                                  "warningCondition", "errorCondition",
                                  "simpleCondition", "stop", "warning",
                                  "message")) {
        s <- gsub("\\s+", " ", txt(cur))
        return(substr(s, 1L, 400L))
      }
      cur <- pd[as.character(cur), "parent"]
    }
    NA_character_
  }
  lit <- pd[pd$token == "STR_CONST" &
              grepl("^[\"']frmtmb_", pd$text), , drop = FALSE]
  L <- if (nrow(lit)) {
    data.frame(
      package = pkg_of(f), file = f, line = lit$line1,
      literal = gsub("^[\"']|[\"']$", "", lit$text),
      top = vapply(lit$id, top_name, ""),
      chain = vapply(lit$id, chain_of, ""),
      raiser_text = vapply(lit$id, raiser_text, ""),
      stringsAsFactors = FALSE)
  }
  hs <- pd[pd$token == "SYMBOL_SUB" & grepl("^frmtmb_", pd$text), ,
           drop = FALSE]
  H <- if (nrow(hs)) {
    data.frame(
      package = pkg_of(f), file = f, line = hs$line1, handler = hs$text,
      top = vapply(hs$id, top_name, ""),
      call = vapply(hs$parent, function(p) {
        cn <- call_name(p); if (is.na(cn)) "" else cn }, ""),
      stringsAsFactors = FALSE)
  }
  # every call that raises a condition, with its class argument as text
  raisers <- c("frm_stop", "frm_warning", "frm_message", "stop", "warning",
               "message", "signalCondition", "warningCondition",
               "errorCondition", "simpleCondition", "simpleWarning",
               "simpleError", "simpleMessage", "se_boundary_act")
  fc <- pd[pd$token == "SYMBOL_FUNCTION_CALL" & pd$text %in% raisers, ,
           drop = FALSE]
  # a method of an object, such as a hazard function's `hz$stop()`, is not
  # base R's stop() (punch round 1: R/thres.R:753 was counted)
  if (nrow(fc)) {
    member <- vapply(fc$parent, function(p) {
      any(tok(kids[[as.character(p)]]) %in% c("'$'", "'@'"))
    }, NA)
    fc <- fc[!member, , drop = FALSE]
  }
  R <- if (nrow(fc)) {
    do.call(rbind, lapply(seq_len(nrow(fc)), function(i) {
      callnode <- pd[as.character(fc$parent[i]), "parent"]
      ch <- kids[[as.character(callnode)]]
      cls <- NA_character_
      j <- which(tok(ch) == "SYMBOL_SUB" & txt(ch) == "class")
      if (length(j)) cls <- gsub("\\s+", " ", txt(ch[j[1] + 2L]))
      s <- gsub("\\s+", " ", txt(callnode))
      data.frame(package = pkg_of(f), file = f, line = fc$line1[i],
                 fn = fc$text[i], top = top_name(callnode),
                 class_arg = cls, text = substr(s, 1L, 300L),
                 stringsAsFactors = FALSE)
    }))
  }
  list(L = L, H = H, R = R)
}

res <- lapply(files, scan_file)
L <- do.call(rbind, lapply(res, `[[`, "L"))
H <- do.call(rbind, lapply(res, `[[`, "H"))
RS <- do.call(rbind, lapply(res, `[[`, "R"))
# a tab or newline inside the text would break the TSV
RS$text <- gsub("[\t\r\n]", " ", RS$text)
write.table(RS, file.path(out_dir, "scan-raisers.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
cat("raise calls:", nrow(RS), "\n")
print(table(RS$fn, is.na(RS$class_arg), dnn = c("fn", "no_class_arg")))
# S3 methods defined on frmtmb_* classes (a method name is evidence that
# the literal is an object class)
meth <- unlist(lapply(files, function(f) {
  x <- readLines(file.path(root, f), warn = FALSE)
  m <- regmatches(x, regexpr("^[A-Za-z_.0-9]+[.]frmtmb_[A-Za-z0-9_]+(?= *<- *function)",
                             x, perl = TRUE))
  sub("^.*?[.](frmtmb_[A-Za-z0-9_]+)$", "\\1", m, perl = TRUE)
}))
S3M <- data.frame(class = sort(unique(meth)), stringsAsFactors = FALSE)

write.table(L, file.path(out_dir, "scan-literals.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
write.table(H, file.path(out_dir, "scan-handlers.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
write.table(S3M, file.path(out_dir, "scan-s3methods.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
cat("literal occurrences:", nrow(L), " distinct:", length(unique(L$literal)),
    "\n")
cat("handler-name occurrences:", nrow(H), " distinct:",
    length(unique(H$handler)), "\n")
cat("classes with S3 methods:", nrow(S3M), "\n")
cat("DONE scan\n")
