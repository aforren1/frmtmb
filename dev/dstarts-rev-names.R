# Reviewer: names the lane's seed regex does not use, and closure-call /
# objective-evaluation sites, checked against the lane's triage.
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
        file = sub(paste0(root, "/"), "", f), line = sr[[i]][1], n = length(b),
        body = paste(b, collapse = "\n"), stringsAsFactors = FALSE)
    }
  }
}
fx <- do.call(rbind, rows)
tri <- read.delim(file.path(root, "dev/design-d089/dstarts-triage.tsv"), stringsAsFactors = FALSE)
fx$role <- tri$role[match(fx$key, tri$key)]
nm <- sub(".*::", "", fx$key)
lane_re <- "start|restart|retry|escape|settle|multi|jitter|probe|refit|second|anchor|pole|wall"
my_re <- "polish|descen|search|scan|rescue|recover|fallback|reanchor|best|keep|choose|pick|trial|grid|global|kick|perturb|nudge|retape|reopt|refine|newton|converg|stationar|saddle|flat|ridge|boundary|limit|sawtooth|basis_desc|finish|alt"
cand <- fx[grepl(my_re, nm) & !grepl(lane_re, nm), ]
cat("names matching reviewer regex, not lane regex:", nrow(cand), "\n")
cat("of which not in lane triage:", sum(is.na(cand$role)), "\n")
# of those not in triage, which touch the objective, optimizer, a start or a code
act <- "\\$fn\\(|\\$gr\\(|\\$he\\(|optimize_obj\\(|run_optimizer\\(|fit_assembled\\(|nlminb\\(|optim\\(|\\$par\\s*(\\[[^]]*\\])?\\s*<-|convergence|last\\.par"
nc <- cand[is.na(cand$role), ]
nc$active <- grepl(act, nc$body, perl = TRUE)
cat("not in triage and touch objective/optimizer/start/convergence:", sum(nc$active), "\n")
print(nc[nc$active, c("key", "file", "line", "n")], row.names = FALSE)
# every function evaluating the objective (fn/gr/he) - are they all triaged?
ev <- fx[grepl("\\$(fn|gr|he)\\(", fx$body, perl = TRUE), ]
cat("\nfunctions evaluating x$fn/gr/he (strings stripped):", nrow(ev), " not in triage:", sum(is.na(ev$role)), "\n")
print(ev[is.na(ev$role), c("key", "file", "line", "n")], row.names = FALSE)
# closure calls of common refit names
cl <- fx[grepl("(^|[^A-Za-z0-9_.$])(run|fit_of|refit_fn|restart|refit|fit_fn|do_fit|fitter)\\(", fx$body, perl = TRUE), ]
cat("\nfunctions calling run()/fit_of()/restart()/refit() closures:", nrow(cl), " not in triage:", sum(is.na(cl$role)), "\n")
print(cl[is.na(cl$role), c("key", "file", "line", "n")], row.names = FALSE)
cat("\nfunctions total (reviewer parse):", nrow(fx), "\n")
