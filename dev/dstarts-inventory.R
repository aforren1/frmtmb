# Lane dstarts, phase 1a: static inventory of start, restart and escape
# paths. Parses every R file of core and of the eight extensions, lists
# every top-level function with its line range, builds a call graph, and
# marks the seeds the candidate list is built from. Writes
#   dev/dstarts-out/functions.tsv   one row per top-level function
#   dev/dstarts-out/edges.tsv       caller -> callee (same package first)
#   dev/dstarts-out/sites.tsv       optimizer calls, start assignments,
#                                   objective evaluations, one per site
#   dev/dstarts-out/candidates.tsv  every function that meets a seed rule
# and prints the counts the findings quote.
# Run: Rscript dev/dstarts-inventory.R  (from the worktree root)

root <- normalizePath(".", winslash = "/")
out <- file.path(root, "dev", "dstarts-out")
dir.create(out, showWarnings = FALSE)

pkg_dirs <- c(frmtmb = "R",
              setNames(file.path(list.dirs("extensions", recursive = FALSE),
                                 "R"),
                       basename(list.dirs("extensions", recursive = FALSE))))
files <- do.call(rbind, lapply(names(pkg_dirs), function(p) {
  f <- list.files(pkg_dirs[[p]], pattern = "[.][Rr]$", full.names = TRUE)
  data.frame(pkg = rep(p, length(f)), file = f, stringsAsFactors = FALSE)
}))
cat("header: R", R.version.string, " files parsed:", nrow(files), "\n")
cat("per package:\n"); print(table(files$pkg))

# Outer optimizers and one-dimensional searches. A call to any of these is
# an optimizer site; uniroot is a root search, kept because a limit probe
# can use it.
opt_fns <- c("nlminb", "optim", "optimize", "optimise", "nloptr", "bobyqa",
             "newuoa", "uobyqa", "nlm", "uniroot", "ucminf")
# optimHess is a Hessian by differences, not a search; kept as its own kind
# so that every post-fit caller of a Hessian does not join the closure.
hess_fns <- c("optimHess")
# A name says start, restart, escape and the like (the brief's regex).
name_rx <- paste0("start|restart|retry|escape|settle|multi|jitter|probe|",
                  "refit|second|anchor|pole|wall")
# An assignment whose target is a start or an outer parameter vector.
start_lhs_rx <- paste0("^(par|par0|par1|p0|start|starts|start0|init|inits|",
                       "init0|best_par|bestpar|last[.]par|last[.]par[.]best|",
                       "theta0|x0|q0|.*_start|start_.*|.*[.]start|",
                       "outer_start|parameters)$")

fun_rows <- list(); site_rows <- list(); call_rows <- list()

for (i in seq_len(nrow(files))) {
  f <- files$file[i]; p <- files$pkg[i]
  ex <- parse(f, keep.source = TRUE)
  pd <- getParseData(ex, includeText = TRUE)
  top <- pd[pd$parent == 0 & pd$token == "expr", ]
  for (k in seq_len(nrow(top))) {
    id <- top$id[k]
    kids <- pd[pd$parent == id, ]
    kids <- kids[order(kids$line1, kids$col1), ]
    if (nrow(kids) < 3 ||
        !kids$token[2] %in% c("LEFT_ASSIGN", "EQ_ASSIGN")) next
    lhs <- kids[1, ]; rhs <- kids[3, ]
    rk <- pd[pd$parent == rhs$id, ]
    if (!"FUNCTION" %in% rk$token) next
    nm <- gsub("[`\"]", "", lhs$text)
    l1 <- top$line1[k]; l2 <- top$line2[k]
    # all tokens of this definition
    sub <- pd[pd$line1 >= l1 & pd$line2 <= l2 & pd$terminal, ]
    sub <- sub[order(sub$line1, sub$col1), ]
    fun_key <- paste0(p, "::", nm)
    fun_rows[[length(fun_rows) + 1]] <- data.frame(
      key = fun_key, pkg = p, name = nm, file = f, line1 = l1, line2 = l2,
      nlines = l2 - l1 + 1, stringsAsFactors = FALSE)
    calls <- sub[sub$token == "SYMBOL_FUNCTION_CALL", ]
    # A call of a formal argument is a call of a closure the caller built
    # (nl_fit_probed(run, ...) refits through run()); the call graph cannot
    # see where it goes, so it is a site of its own.
    formals_k <- rk$text[rk$token == "SYMBOL_FORMALS"]
    hc2 <- calls[calls$text %in% formals_k, ]
    if (nrow(hc2))
      site_rows[[length(site_rows) + 1]] <- data.frame(
        key = fun_key, file = f, line = hc2$line1, kind = "closure_call",
        what = hc2$text, stringsAsFactors = FALSE)
    # A function passed by name (lapply(x, f), do.call("f", ...)) also counts
    # as an edge; resolved against the known names below.
    syms <- sub[sub$token %in% c("SYMBOL", "STR_CONST"), ]
    syms$text <- gsub("^[\"']|[\"']$", "", syms$text)
    if (nrow(calls))
      call_rows[[length(call_rows) + 1]] <- data.frame(
        from = fun_key, pkg = p, to = calls$text, kind = "call",
        line = calls$line1, stringsAsFactors = FALSE)
    if (nrow(syms))
      call_rows[[length(call_rows) + 1]] <- data.frame(
        from = fun_key, pkg = p, to = syms$text, kind = "ref",
        line = syms$line1, stringsAsFactors = FALSE)
    # optimizer sites
    oc <- calls[calls$text %in% opt_fns, ]
    if (nrow(oc))
      site_rows[[length(site_rows) + 1]] <- data.frame(
        key = fun_key, file = f, line = oc$line1, kind = "optimizer",
        what = oc$text, stringsAsFactors = FALSE)
    hc <- calls[calls$text %in% hess_fns, ]
    if (nrow(hc))
      site_rows[[length(site_rows) + 1]] <- data.frame(
        key = fun_key, file = f, line = hc$line1, kind = "hessian",
        what = hc$text, stringsAsFactors = FALSE)
    # tape builds: MakeADFun takes the outer start as its parameter list
    mk <- calls[calls$text == "MakeADFun", ]
    if (nrow(mk))
      site_rows[[length(site_rows) + 1]] <- data.frame(
        key = fun_key, file = f, line = mk$line1, kind = "tape",
        what = "MakeADFun", stringsAsFactors = FALSE)
    # objective evaluations: x$fn( x$gr( x$he(
    tt <- sub$text; tk <- sub$token
    for (j in which(tk == "SYMBOL_FUNCTION_CALL" &
                    tt %in% c("fn", "gr", "he"))) {
      if (j > 1 && tt[j - 1] == "$")
        site_rows[[length(site_rows) + 1]] <- data.frame(
          key = fun_key, file = f, line = sub$line1[j], kind = "objective",
          what = paste0("$", tt[j]), stringsAsFactors = FALSE)
    }
    # start assignments: LEFT_ASSIGN / EQ_ASSIGN whose target's root symbol
    # or last $ / [[ ]] field matches start_lhs_rx
    asg <- pd[pd$line1 >= l1 & pd$line2 <= l2 &
              pd$token %in% c("LEFT_ASSIGN", "EQ_ASSIGN"), ]
    for (a in seq_len(nrow(asg))) {
      par_id <- asg$parent[a]
      ch <- pd[pd$parent == par_id, ]
      ch <- ch[order(ch$line1, ch$col1), ]
      if (nrow(ch) < 3 || ch$id[2] != asg$id[a]) next
      lt <- ch$text[1]
      # fields named in the target: obj$par, x[["start"]], start[i]
      fld <- regmatches(lt, gregexpr("[$][A-Za-z_.][A-Za-z0-9_.]*|\\[\\[\"[^\"]+\"\\]\\]|^[A-Za-z_.][A-Za-z0-9_.]*", lt))[[1]]
      fld <- gsub("^[$]|\\[\\[\"|\"\\]\\]", "", fld)
      hit <- fld[grepl(start_lhs_rx, fld)]
      if (length(hit))
        site_rows[[length(site_rows) + 1]] <- data.frame(
          key = fun_key, file = f, line = asg$line1[a], kind = "start_assign",
          what = substr(gsub("\\s+", " ", lt), 1, 60),
          stringsAsFactors = FALSE)
      # a stop's code or route (b)'s reported point written: x$convergence,
      # x[["convergence"]], x$prefit_point
      if (any(fld %in% c("convergence", "prefit_point")) &&
          grepl("[$]|\\[\\[", lt))
        site_rows[[length(site_rows) + 1]] <- data.frame(
          key = fun_key, file = f, line = asg$line1[a], kind = "code_set",
          what = substr(gsub("\\s+", " ", lt), 1, 60),
          stringsAsFactors = FALSE)
    }
    # the same written inside a constructor: list(..., convergence = 1L)
    cs <- which(sub$token == "SYMBOL_SUB" &
                sub$text %in% c("convergence", "prefit_point"))
    for (j in cs)
      site_rows[[length(site_rows) + 1]] <- data.frame(
        key = fun_key, file = f, line = sub$line1[j], kind = "code_set",
        what = paste0(sub$text[j], " ="), stringsAsFactors = FALSE)
  }
}
fns <- do.call(rbind, fun_rows)

# Coverage of the parse: every FUNCTION keyword of every file must lie in
# a listed top-level definition, or the list misses a function.
unlisted <- 0L; unlisted_where <- character(0)
hook_slots <- c("start", "init_dpars", "start_spread", "start_degenerate",
                "start_swaps", "settle", "restart", "starts", "inits",
                "stationary")
hook_rows <- list()
for (i in seq_len(nrow(files))) {
  f <- files$file[i]
  pd <- getParseData(parse(f, keep.source = TRUE))
  fl <- pd$line1[pd$token == "FUNCTION"]
  rr <- fns[fns$file == f, c("line1", "line2")]
  inside <- vapply(fl, function(l) any(l >= rr$line1 & l <= rr$line2), NA)
  # an optimizer call or a tape build outside every listed definition
  # would be a site the inventory cannot attribute
  oc <- pd[pd$token == "SYMBOL_FUNCTION_CALL" &
           pd$text %in% c(opt_fns, hess_fns, "MakeADFun"), "line1"]
  oin <- vapply(oc, function(l) any(l >= rr$line1 & l <= rr$line2), NA)
  if (any(!oin)) cat("UNATTRIBUTED optimizer/tape site:", f, oc[!oin], "\n")
  # A start slot of a registry entry or a family (`start = function(blk)`,
  # `init_dpars = list(mu = ...)`): a start chosen by a table, not by a
  # call the graph sees. One row per slot, inside a function or not.
  hk <- which(pd$token == "SYMBOL_SUB" & pd$text %in% hook_slots)
  for (h in hk) {
    hl <- pd$line1[h]
    owner <- fns$key[fns$file == f & fns$line1 <= hl & fns$line2 >= hl]
    hook_rows[[length(hook_rows) + 1]] <- data.frame(
      file = f, line = hl, slot = pd$text[h],
      owner = if (length(owner)) owner[1] else "(top-level table)",
      stringsAsFactors = FALSE)
  }
  unlisted <- unlisted + sum(!inside)
  if (any(!inside))
    unlisted_where <- c(unlisted_where, paste0(f, ":", fl[!inside]))
}
cat("FUNCTION keywords outside any listed definition:", unlisted, "\n")
if (length(unlisted_where)) {
  cat("by file:\n")
  print(table(sub(":[0-9]+$", "", unlisted_where)))
}
if (length(unlisted_where)) writeLines(unlisted_where,
                                       file.path(out, "unlisted.txt"))
hooks <- do.call(rbind, hook_rows)
write.table(hooks, file.path(out, "hooks.tsv"), sep = "\t",
            row.names = FALSE, quote = FALSE)
cat("start slots named in a call (slot = ...):", nrow(hooks), "\n")
print(table(hooks$slot))
cat("by package directory:\n")
print(table(sub("/R/.*$", "", hooks$file)))
sites <- do.call(rbind, site_rows)
cr <- do.call(rbind, call_rows)

dups <- fns$key[duplicated(fns$key)]
cat("functions:", nrow(fns), " duplicated keys:", length(unique(dups)), "\n")
if (length(dups)) print(fns[fns$key %in% dups, c("key", "file", "line1")])
fns <- fns[!duplicated(fns$key), ]

# Resolve an edge: a name defined in the caller's own package wins, then
# core's (extensions call core via frmtmb:::name or an import).
core_names <- fns$name[fns$pkg == "frmtmb"]
resolve <- function(pkg, to) {
  own <- paste0(pkg, "::", to)
  ifelse(own %in% fns$key, own,
         ifelse(to %in% core_names, paste0("frmtmb::", to), NA_character_))
}
cr$to_key <- resolve(cr$pkg, cr$to)
edges <- unique(cr[!is.na(cr$to_key) & cr$to_key != cr$from,
                   c("from", "to_key", "kind")])
# one edge per pair, "call" wins over "ref"
edges <- edges[order(edges$from, edges$to_key, edges$kind), ]
edges <- edges[!duplicated(edges[, c("from", "to_key")]), ]
cat("edges:", nrow(edges), " (call", sum(edges$kind == "call"), ", ref",
    sum(edges$kind == "ref"), ")\n")

# Reachability.
adj <- split(edges$to_key, edges$from)
radj <- split(edges$from, edges$to_key)
bfs <- function(seed, g) {
  seen <- seed; fr <- seed
  while (length(fr)) {
    nx <- unique(unlist(g[fr], use.names = FALSE))
    nx <- setdiff(nx, seen); seen <- c(seen, nx); fr <- nx
  }
  seen
}
opt_direct <- unique(sites$key[sites$kind == "optimizer"])
# Every function from which an optimizer call can be reached without a
# whole-model refit: the closure of callers of the direct sites, cut at
# frm() and fit_assembled(). Their callers are a seed of their own.
full_fit <- c("frmtmb::frm", "frmtmb::fit_assembled")
keep <- !edges$to_key %in% full_fit
radj_cut <- split(edges$from[keep], edges$to_key[keep])
opt_callers <- bfs(opt_direct, radj_cut)
refitters <- unique(edges$from[edges$to_key %in% full_fit])
cat("callers of frm() or fit_assembled():", length(refitters), "\n")
from_frm <- bfs("frmtmb::frm", adj)
fit_path_opt <- intersect(opt_callers, from_frm)
cat("direct optimizer-site functions:", length(opt_direct), "\n")
cat("functions that reach an optimizer site:", length(opt_callers), "\n")
cat("reachable from frm():", length(from_frm), "\n")
cat("reachable from frm() and reaching an optimizer site:",
    length(fit_path_opt), "\n")

fns$name_match <- grepl(name_rx, fns$name, ignore.case = TRUE)
agg <- function(kind) {
  s <- sites[sites$kind == kind, ]
  tb <- table(s$key); out <- integer(nrow(fns))
  out[match(names(tb), fns$key)] <- as.integer(tb); out
}
fns$n_opt <- agg("optimizer")
fns$n_obj <- agg("objective")
fns$n_tape <- agg("tape")
fns$n_start_asg <- agg("start_assign")
fns$reaches_opt <- fns$key %in% opt_callers
fns$from_frm <- fns$key %in% from_frm
fns$n_callers <- as.integer(table(factor(edges$to_key,
                                         levels = fns$key)))
fns$callers <- vapply(fns$key, function(k) {
  x <- sort(unique(sub("^[^:]+::", "", edges$from[edges$to_key == k])))
  if (length(x) > 6) x <- c(x[1:6], sprintf("+%d", length(x) - 6))
  paste(x, collapse = ",")
}, "")

# Seed rules. A candidate meets at least one; the manual triage in
# dev/design-d089/dstarts-triage.tsv decides in or out for each.
fns$seed_name <- fns$name_match
fns$seed_opt <- fns$n_opt > 0
fns$seed_optcaller <- fns$reaches_opt & !fns$seed_opt
fns$seed_start <- fns$n_start_asg > 0
fns$seed_obj <- fns$n_obj > 0
fns$seed_tape <- fns$n_tape > 0
fns$seed_refit <- fns$key %in% refitters
fns$n_closure <- agg("closure_call")
fns$seed_closure <- fns$n_closure > 0
fns$n_code <- agg("code_set")
fns$seed_code <- fns$n_code > 0
fns$candidate <- fns$seed_name | fns$seed_opt | fns$seed_optcaller |
  fns$seed_start | fns$seed_obj | fns$seed_tape | fns$seed_refit |
  fns$seed_closure | fns$seed_code

write.table(fns, file.path(out, "functions.tsv"), sep = "\t",
            row.names = FALSE, quote = FALSE)
write.table(edges, file.path(out, "edges.tsv"), sep = "\t",
            row.names = FALSE, quote = FALSE)
write.table(sites, file.path(out, "sites.tsv"), sep = "\t",
            row.names = FALSE, quote = FALSE)
cand <- fns[fns$candidate, ]
write.table(cand, file.path(out, "candidates.tsv"), sep = "\t",
            row.names = FALSE, quote = FALSE)

cat("\nCOUNTS\n")
cat("functions total:", nrow(fns), "\n")
cat("seed name regex:", sum(fns$seed_name), "\n")
cat("seed direct optimizer call:", sum(fns$seed_opt), "\n")
cat("seed reaches optimizer (not direct):", sum(fns$seed_optcaller), "\n")
cat("seed start assignment:", sum(fns$seed_start), "\n")
cat("seed objective evaluation:", sum(fns$seed_obj), "\n")
cat("seed tape build (MakeADFun):", sum(fns$seed_tape), "\n")
cat("seed calls frm() or fit_assembled():", sum(fns$seed_refit), "\n")
cat("seed calls a function-valued formal:", sum(fns$seed_closure), "\n")
cat("seed writes a stop code or route (b)'s point:", sum(fns$seed_code), "\n")
cat("candidates (union):", nrow(cand), "\n")
cat("candidates by package:\n"); print(table(cand$pkg))
cat("sites by kind:\n"); print(table(sites$kind))
