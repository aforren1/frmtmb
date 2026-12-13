# Reviewer of lane dsynth (design round d089), punch verification: the
# start check's gate recomputed from each case's spec alone, by code of
# the reviewer's, then compared with the lane's dev/design-d089/dsynth-gate.tsv.
#   Rscript dev/dsynth-rev-gate.R > dev/dsynth-rev-gate.log
# No fit (dry_run = "spec", draw 0). Writes dev/dsynth-rev-out/gate.tsv.
# The rule as the design states it: a core nonlinear body, a gp() term,
# any random slope, or a family of tier T3 or T4. Here:
#   nl     any response whose spec carries nlpars;
#   ode    the spec itself holds an object from frmtmb.ode: a function
#          whose environment chain reaches the frmtmb.ode namespace, or
#          an object with a class or attribute naming "ode" (searched
#          recursively); NOT the case's package list;
#   gp     any parameter with gpterms;
#   slope  any random-effect term whose left side, deparsed, is anything
#          other than "1" (the reviewer's reading of "any random slope");
#   fam    the family name looked up in lane dcert's family tiers.
source("C:/Users/adf44/source/r/frmtmb-wt-dsynth/dev/dsynth-lib.R")
cat("frmtmb", format(packageVersion("frmtmb")), "at", find.package("frmtmb"), "\n")
tiers <- read.delim("C:/Users/adf44/source/r/frmtmb-wt-dcert/dev/design-d089/dcert-tiers.tsv",
                    stringsAsFactors = FALSE)
fam_tier <- function(f) {
  r <- tiers[tiers$kind == "family" & tiers$name == f, ]
  if (nrow(r)) r$tier[1] else "U"
}
env_ns <- function(e) {
  for (i in 1:50) {
    if (is.null(e) || identical(e, emptyenv())) return("")
    if (isNamespace(e)) return(getNamespaceName(e))
    e <- parent.env(e)
  }
  ""
}
seen_ns <- character(0); seen_cls <- character(0)
walk <- function(x, depth = 0) {
  if (depth > 12) return(invisible())
  if (is.function(x)) { seen_ns <<- c(seen_ns, env_ns(environment(x))); return(invisible()) }
  cl <- class(x); seen_cls <<- c(seen_cls, cl)
  at <- attributes(x); if (length(at)) seen_cls <<- c(seen_cls, names(at))
  if (is.environment(x)) return(invisible())
  if (is.list(x)) for (el in x) walk(el, depth + 1)
  invisible()
}
cases <- fc_load_cases("all")
rows <- lapply(cases, function(cs) {
  for (p in cs$packages) suppressPackageStartupMessages(library(p, character.only = TRUE))
  d <- fc_draw_data(cs, 0)
  sp <- tryCatch(cs$fit(d, dry_run = "spec"), error = function(e) e)
  if (inherits(sp, "error")) return(data.frame(id = cs$id, kind = cs$kind, err = conditionMessage(sp)))
  resp <- sp$responses
  fams <- unique(vapply(resp, function(x) as.character(x$family[["family"]] %||% NA), ""))
  pars <- Filter(is.list, unlist(lapply(resp, function(x) c(x$dpars, x$nlpars)), recursive = FALSE))
  re <- unlist(lapply(pars, function(dp) dp$re), recursive = FALSE)
  lhs <- vapply(re, function(t) paste(deparse(t$bar[[2]]), collapse = ""), "")
  seen_ns <<- character(0); seen_cls <<- character(0)
  walk(sp)
  data.frame(id = cs$id, kind = cs$kind, err = "",
             fam = paste(fams, collapse = ";"),
             ft = paste(unique(vapply(fams, fam_tier, "")), collapse = ";"),
             nl = any(vapply(resp, function(x) length(x$nlpars) > 0, NA)),
             gp = any(vapply(pars, function(dp) length(dp$gpterms) > 0, NA)),
             slope = any(lhs != "1"), lhs = paste(unique(lhs), collapse = " ; "),
             ode = "frmtmb.ode" %in% seen_ns || any(grepl("ode", seen_cls, ignore.case = TRUE) &
                                                      !grepl("node|mode|code|encode|decode", seen_cls, ignore.case = TRUE)),
             ode_ns = "frmtmb.ode" %in% seen_ns,
             ns = paste(setdiff(unique(seen_ns), c("", "base", "stats", "frmtmb")), collapse = ";"),
             stringsAsFactors = FALSE)
})
cn <- unique(unlist(lapply(rows, names)))
G <- do.call(rbind, lapply(rows, function(x) { for (c in setdiff(cn, names(x))) x[[c]] <- NA; x[cn] }))
G$famg <- vapply(strsplit(ifelse(is.na(G$ft), "", G$ft), ";"), function(v) any(v %in% c("T3", "T4")), NA)
G$gate_rev <- (G$nl & !G$ode) | G$gp | G$slope | G$famg
dir.create(file.path(ds_tree, "dev/dsynth-rev-out"), showWarnings = FALSE)
fc_write_tsv(G, file.path(ds_tree, "dev/dsynth-rev-out/gate.tsv"))
L <- read.delim(file.path(ds_tree, "dev/design-d089/dsynth-gate.tsv"), stringsAsFactors = FALSE)
m <- merge(G, L[, c("id", "gate", "ode", "slope", "nl")], by = "id", suffixes = c("", ".lane"))
cat("cases", nrow(G), "| spec errors", sum(nzchar(G$err)), "| merged", nrow(m), "\n")
cat("gate (reviewer) by kind:\n"); print(table(G$kind, G$gate_rev))
cat("disagreements with the lane's gate:", sum(m$gate_rev != m$gate), "\n")
print(m[m$gate_rev != m$gate, c("id", "kind", "nl", "ode", "gp", "slope", "lhs", "fam", "ft", "gate")], row.names = FALSE)
cat("ODE read from the spec against the lane's package proxy: equal on",
    sum(m$ode == m$ode.lane), "of", nrow(m), "\n")
print(m[m$nl | m$ode | m$ode.lane, c("id", "nl", "ode", "ode_ns", "ode.lane", "ns")], row.names = FALSE)
cat("slope disagreements:", sum(m$slope != m$slope.lane), "\n")
print(m[m$slope != m$slope.lane, c("id", "lhs", "slope", "slope.lane")], row.names = FALSE)
cat("random-effect left sides of gated slope cases:\n")
print(table(m$lhs[m$slope]))
cat("\nDSYNTH REV GATE DONE\n")

# ODE read from the body's calls: every name in a language object or
# formula anywhere in the spec, resolved as a function from the global
# environment (attached packages), reported by namespace
cat("\n== functions named in the spec's formulas and calls (nonlinear cases), by namespace\n")
lang_names <- function(x, depth = 0) {
  if (depth > 14) return(character(0))
  if (is.language(x) || inherits(x, "formula")) return(all.names(x))
  if (is.list(x) && !is.environment(x)) return(unlist(lapply(x, lang_names, depth = depth + 1)))
  character(0)
}
for (cs in cases[vapply(cases, function(cs) cs$id %in% G$id[G$nl], NA)]) {
  d <- fc_draw_data(cs, 0)
  sp <- cs$fit(d, dry_run = "spec")
  nm <- unique(lang_names(unclass(sp)))
  fs <- vapply(nm, function(n) {
    g <- tryCatch(get(n, envir = globalenv(), mode = "function"), error = function(e) NULL)
    if (is.null(g)) "" else env_ns(environment(g))
  }, "")
  ext <- nm[fs %in% c("frmtmb.ode", "frmtmb.eam", "frmtmb.latent", "frmtmb.learn", "frmtmb.coupling")]
  cat(sprintf("%-26s extension functions: %s\n", cs$id, paste(paste0(ext, "@", fs[match(ext, nm)]), collapse = " ")))
}
cat("\nDSYNTH REV GATE PART 2 DONE\n")
