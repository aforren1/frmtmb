# Lane dstarts, phase 1a: join the triage (dev/dstarts-triage.R) with the
# rows read from the code (dev/design-d089/dstarts-rows-*.tsv) and with the columns
# a script can measure: lines, callers, condition classes raised, test
# files that name the path or a helper, the commit that added it, and open
# backlog items that name it. Writes dev/design-d089/dstarts-inventory.tsv
# and dev/design-d089/dstarts-groups.tsv, and prints the tables the
# findings quote.
# Run: Rscript dev/dstarts-merge.R  (after dev/dstarts-triage.R)

Sys.setenv(GIT_OPTIONAL_LOCKS = "0")
tri <- read.delim("dev/design-d089/dstarts-triage.tsv", stringsAsFactors = FALSE)
edges <- read.delim("dev/dstarts-out/edges.tsv", stringsAsFactors = FALSE)
rf <- list.files("dev/design-d089", pattern = "^dstarts-rows-.*[.]tsv$",
                 full.names = TRUE)
rows <- do.call(rbind, lapply(rf, function(f) {
  x <- read.delim(f, stringsAsFactors = FALSE, quote = "", comment.char = "",
                  colClasses = "character")
  x$src <- basename(f); x
}))
cat("row files:", paste(basename(rf), collapse = ", "), " rows:", nrow(rows),
    "\n")
paths <- tri[tri$role == "path", ]
stopifnot(!anyDuplicated(rows$key))
miss <- setdiff(paths$key, rows$key); extra <- setdiff(rows$key, paths$key)
cat("paths without a row:", length(miss), " rows that are not paths:",
    length(extra), "\n")
if (length(miss)) print(miss)
if (length(extra)) print(extra)
stopifnot(!length(miss), !length(extra))

short <- function(k) sub("^frmtmb::", "", k)
helpers_of <- function(k) tri$key[tri$role == "helper" &
                                  tri$parent == short(k)]

# condition classes named in a function's body: string constants
# "frmtmb_<x>" (frm_stop/frm_warning/frm_message take class = "...")
cls_cache <- list()
classes_in <- function(k) {
  r <- tri[tri$key == k, ]
  f <- r$file
  if (is.null(cls_cache[[f]])) {
    pd <- getParseData(parse(f, keep.source = TRUE))
    cls_cache[[f]] <<- pd[pd$token == "STR_CONST", c("line1", "text")]
  }
  s <- cls_cache[[f]]
  s <- s$text[s$line1 >= r$line1 & s$line1 <= r$line2]
  s <- gsub("^[\"']|[\"']$", "", s)
  # frmtmb_warning / frmtmb_error / frmtmb_message are the base classes
  # every frm_* condition carries; they name no claim
  unique(s[grepl("^frmtmb_[a-z0-9_]+$", s) &
           !s %in% c("frmtmb_warning", "frmtmb_error", "frmtmb_message",
                     "frmtmb_condition", "frmtmb_fit", "frmtmb_formula",
                     "frmtmb_family", "frmtmb_frame", "frmtmb_draws",
                     "frmtmb_mvformula", "frmtmb_multiple")])
}

# test files that name a function (word match)
tdirs <- c("tests/testthat", file.path(list.dirs("extensions", recursive = FALSE),
                                       "tests", "testthat"))
tfiles <- unlist(lapply(tdirs, list.files, pattern = "[.]R$", full.names = TRUE))
ttext <- setNames(lapply(tfiles, function(f) paste(readLines(f, warn = FALSE),
                                                   collapse = "\n")), tfiles)
tests_naming <- function(names) {
  rx <- paste0("\\b(", paste(gsub(".", "[.]", names, fixed = TRUE),
                              collapse = "|"), ")\\b")
  basename(tfiles[vapply(ttext, function(t) grepl(rx, t, perl = TRUE), NA)])
}
tests_class <- function(cls) {
  if (!length(cls)) return(character(0))
  rx <- paste0("\\b(", paste(cls, collapse = "|"), ")\\b")
  basename(tfiles[vapply(ttext, function(t) grepl(rx, t, perl = TRUE), NA)])
}

# open backlog items: "- SEVERITY. ..." to the next item or heading;
# open when the text carries none of the closing words (approximate:
# a closing word in a quoted passage closes an item it should not)
# the backlog as of the base commit, so that line numbers match the rows
# read from it and this lane's own filings do not count
bl <- system2("git", c("show", "bb39de74:dev/test-backlog.md"), stdout = TRUE)
# every top-level bullet is an item, whatever its severity spelling
st <- grep("^- ", bl)
bound <- sort(c(grep("^(- |#)", bl), length(bl) + 1L))
heads <- grep("^#", bl)
items <- lapply(st, function(s) {
  e <- bound[bound > s][1] - 1L
  sv <- regmatches(bl[s], regexpr(
    "BLOCKER|HIGH|MEDIUM|LOW|[(](high|medium|low)[)]", bl[s]))
  h <- heads[heads < s]
  list(line = s, sev = if (length(sv)) toupper(gsub("[()]", "", sv)) else "NA",
       head = if (length(h)) bl[max(h)] else "",
       text = paste(bl[s:e], collapse = " "))
})
closed_rx <- "CLOSED|Closed in|Closed by|FIXED|Fixed in|Fixed by|WITHDRAWN|[Ss]uperseded|SUPERSEDED|RESOLVED|DONE"
closed_head_rx <- "Closed|Fixed|Done|Addressed|Already worked"
open_items <- Filter(function(it) !grepl(closed_rx, it$text) &&
                       !grepl(closed_head_rx, it$head), items)
cat("backlog items:", length(items), " open by the text rule:",
    length(open_items), "\n")
backlog_naming <- function(names) {
  rx <- paste0("\\b(", paste(gsub(".", "[.]", names, fixed = TRUE),
                              collapse = "|"), ")\\b")
  hit <- Filter(function(it) grepl(rx, it$text, perl = TRUE), open_items)
  vapply(hit, function(it) paste0(it$line, ":", it$sev), "")
}

added_in <- function(name, pkg) {
  where <- if (pkg == "frmtmb") "R/" else "extensions/"
  out <- system2("git", c("log", shQuote(paste0("-S", name, " <- function")),
                          "--reverse", "--format=%h", "--", "R/",
                          "extensions/"), stdout = TRUE)
  if (length(out)) out[1] else NA_character_
}

inv <- list()
for (i in seq_len(nrow(paths))) {
  k <- paths$key[i]; r <- rows[rows$key == k, ]
  hk <- helpers_of(k)
  allk <- c(k, hk)
  nl_all <- sum(tri$nlines[tri$key %in% allk])
  cls <- unique(unlist(lapply(allk, classes_in)))
  nms <- unique(c(short(k), short(hk), sub("^.*::", "", c(k, hk))))
  callers <- sort(unique(short(edges$from[edges$to_key == k])))
  tn <- unique(c(tests_naming(nms), tests_class(cls)))
  bn <- backlog_naming(nms)
  inv[[i]] <- data.frame(
    group = paths$group[i], key = k,
    file_line = sprintf("%s:%d-%d", paths$file[i], paths$line1[i],
                        paths$line2[i]),
    lines = paths$nlines[i], helpers = length(hk),
    lines_with_helpers = nl_all,
    helper_names = paste(short(hk), collapse = "; "),
    callers = paste(callers, collapse = "; "),
    trigger_code = r$trigger_code, trigger_words = r$trigger_words,
    searches = r$searches, concludes = r$concludes, reports = r$reports,
    classes_raised = paste(sort(cls), collapse = "; "),
    n_classes = length(cls),
    model_classes = r$model_classes,
    tests_by_grep = paste(sort(tn), collapse = "; "), n_test_files = length(tn),
    tests_read = r$tests,
    added_in = added_in(sub("^.*::", "", k), paths$pkg[i]),
    origin = r$origin,
    open_backlog_by_grep = paste(bn, collapse = "; "),
    open_residues_read = r$open_residues,
    assumes = r$assumes, undoes = r$undoes, notes = r$notes,
    stringsAsFactors = FALSE)
}
inv <- do.call(rbind, inv)
inv <- inv[order(as.integer(sub("G", "", inv$group)), inv$key), ]
write.table(inv, "dev/design-d089/dstarts-inventory.tsv", sep = "\t",
            row.names = FALSE, quote = FALSE)

gname <- c(
  G1 = "cold start from the data", G2 = "warm start through a change of scale",
  G3 = "recovery after an optimizer failure",
  G4 = "same-point restart, second descent, Newton polish",
  G5 = "directional escape (stationary point, boundary)",
  G6 = "dispersed multi-start", G7 = "family-specific global search",
  G8 = "integration-rule re-anchoring", G9 = "stop acceptance",
  G10 = "fit-end probe that reports only")
grp <- do.call(rbind, lapply(names(gname), function(g) {
  p <- inv[inv$group == g, ]
  allk <- c(p$key, unlist(lapply(p$key, helpers_of)))
  cls <- unique(unlist(lapply(allk, classes_in)))
  data.frame(group = g, mechanism = gname[[g]], paths = nrow(p),
             helpers = length(allk) - nrow(p),
             lines = sum(tri$nlines[tri$key %in% allk]),
             classes = length(cls),
             members = paste(short(p$key), collapse = ", "),
             stringsAsFactors = FALSE)
}))
write.table(grp, "dev/design-d089/dstarts-groups.tsv", sep = "\t",
            row.names = FALSE, quote = FALSE)
hooks <- read.delim("dev/dstarts-out/hooks.tsv", stringsAsFactors = FALSE)
hk_fns <- tri[tri$role == "hook", ]

cat("\nGROUP TABLE (markdown)\n")
cat("| group | mechanism | paths | helpers | lines | classes | paths |\n")
cat("|---|---|---|---|---|---|---|\n")
for (j in seq_len(nrow(grp)))
  cat(sprintf("| %s | %s | %d | %d | %d | %d | %s |\n", grp$group[j],
              grp$mechanism[j], grp$paths[j], grp$helpers[j], grp$lines[j],
              grp$classes[j], grp$members[j]))
allk <- tri$key[tri$role %in% c("path", "helper")]
cat(sprintf("| total | | %d | %d | %d | %d | |\n", nrow(inv),
            sum(grp$helpers), sum(tri$nlines[tri$key %in% allk]),
            length(unique(unlist(lapply(allk, classes_in))))))
cat("\nstart hook functions:", nrow(hk_fns), " lines:", sum(hk_fns$nlines),
    "\nstart slots in tables (hooks.tsv):", nrow(hooks), "\n")
print(table(hooks$slot))
cat("\nPER PATH (group key lines lines+helpers classes tests backlog-open)\n")
for (j in seq_len(nrow(inv)))
  cat(sprintf("%s %s %d %d %d %d %d\n", inv$group[j], short(inv$key[j]),
              inv$lines[j], inv$lines_with_helpers[j], inv$n_classes[j],
              inv$n_test_files[j],
              if (nzchar(inv$open_backlog_by_grep[j]))
                length(strsplit(inv$open_backlog_by_grep[j], "; ")[[1]]) else 0L))
cat("\npaths with no test file by grep:",
    paste(short(inv$key[inv$n_test_files == 0]), collapse = ", "), "\n")
cat("paths whose added_in differs from the origin column's hash:\n")
d <- inv[!is.na(inv$added_in) &
         substr(inv$origin, 1, 8) != substr(inv$added_in, 1, 8), c("key", "added_in")]
d$origin8 <- substr(inv$origin[match(d$key, inv$key)], 1, 8)
print(d, row.names = FALSE)
