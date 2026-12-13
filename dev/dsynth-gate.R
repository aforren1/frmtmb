# Lane dsynth (design round d089), punch list item 1: the start check's
# gate as a rule frm() can evaluate from the model, computed for every
# corpus case from the case's own spec (dry_run = "spec", draw 0). No
# fit.  From the worktree root:  Rscript dev/dsynth-gate.R
# Writes dev/design-d089/dsynth-gate.tsv.
#
# The rule (design section 5): a model is gated when any of these holds,
# each read from the spec that frm() builds before it fits:
#   nl     a nonlinear body (a response with nlpars);
#   gp     a gp() term in any distributional or nonlinear parameter;
#   slope  a random-effect term whose left side has a column other than
#          the intercept (the terms of `lhs | g` have a label): any
#          random slope, whatever the data;
#   (nl excludes a body of a tier-U extension, frmtmb.ode: column ode;
#   gate_all keeps it)
#   (nl, gp and slope count only for a family that is not of tier U)
#   fam    the family's tier is T3 or T4 in lane dcert's family table
#          (dev/design-d089/dcert-tiers.tsv, kind "family"; a registry
#          field in the implementation).
# Columns also give lane dcert's tier (dcert-tiers-v2.tsv), whose slope
# rows came from the corpus's mechanism label, for comparison, and the
# case's reference tape (meta `tape`), read from the reference files.
source("C:/Users/adf44/source/r/frmtmb-wt-dsynth/dev/dsynth-lib.R")
tiers <- read.delim("C:/Users/adf44/source/r/frmtmb-wt-dcert/dev/design-d089/dcert-tiers.tsv",
                    stringsAsFactors = FALSE)
t2 <- read.delim("C:/Users/adf44/source/r/frmtmb-wt-dcert/dev/design-d089/dcert-tiers-v2.tsv",
                 stringsAsFactors = FALSE)
fam_tier <- function(f) {
  r <- tiers[tiers$kind == "family" & tiers$name == f, ]
  if (nrow(r)) r$tier[1] else "U"
}
has_slope <- function(re) {
  any(vapply(re, function(t) {
    lhs <- t$bar[[2]]
    tl <- attr(stats::terms(stats::as.formula(call("~", lhs))), "term.labels")
    length(tl) > 0
  }, NA))
}
cases <- fc_load_cases("all")
rows <- lapply(cases, function(cs) {
  for (p in cs$packages) suppressPackageStartupMessages(
    library(p, character.only = TRUE))
  d <- fc_draw_data(cs, 0)
  sp <- tryCatch(cs$fit(d, dry_run = "spec"), error = function(e) e)
  r <- list(id = cs$id, kind = cs$kind)
  if (inherits(sp, "error")) {
    r$note <- substr(conditionMessage(sp), 1, 80)
  } else {
    resp <- sp$responses
    r$family <- paste(unique(vapply(resp, function(x)
      as.character(x$family[["family"]] %||% NA), "")), collapse = ";")
    r$fam_tier <- paste(unique(vapply(strsplit(r$family, ";")[[1]], fam_tier, "")),
                        collapse = ";")
    pars <- unlist(lapply(resp, function(x) c(x$dpars, x$nlpars)),
                   recursive = FALSE)
    pars <- Filter(is.list, pars)
    r$nl <- any(vapply(resp, function(x) length(x$nlpars) > 0, NA))
    r$gp <- any(vapply(pars, function(dp) length(dp$gpterms) > 0, NA))
    r$slope <- any(vapply(pars, function(dp) length(dp$re) > 0 &&
                            has_slope(dp$re), NA))
    r$re <- any(vapply(pars, function(dp) length(dp$re) > 0, NA))
    r$note <- ""
    r$ode <- "frmtmb.ode" %in% cs$packages
  }
  ref <- read_ref(cs$id)
  r$ref_tape <- if (is.null(ref)) NA else as.character(ref$meta$tape %||% "user")
  r$dcert_tier <- t2$tier[match(cs$id, t2$id)]
  as.data.frame(lapply(r, function(v) if (is.null(v)) NA else v),
                stringsAsFactors = FALSE)
})
cn <- unique(unlist(lapply(rows, names)))
G <- do.call(rbind, lapply(rows, function(x) { for (c in setdiff(cn, names(x)))
  x[[c]] <- NA; x[cn] }))
ft <- vapply(strsplit(ifelse(is.na(G$fam_tier), "", G$fam_tier), ";"),
             function(v) any(v %in% c("T3", "T4")), NA)
# punch verification N1: the structure clauses (nl, gp, slope) apply only
# to a family that is not of tier U; a tier-U family (mixture, hmm, lca,
# the extension families) opts in after its extension declares a tier
# and an admissible region (round R4)
nonU <- vapply(strsplit(ifelse(is.na(G$fam_tier), "U", G$fam_tier), ";"),
               function(v) !any(v %in% "U"), NA)
G$nonU <- nonU
G$gate_all <- (nonU & (G$nl | G$gp | G$slope)) | ft
# the recommended gate: a nonlinear body supplied by an extension of tier
# U (frmtmb.ode; read here from the case's packages, a proxy for the
# body's class, which frm() reads from the body object) waits for that
# extension to declare its tier (round R4)
G$gate <- (nonU & ((G$nl & !G$ode) | G$gp | G$slope)) | ft
G$gate_T3only <- (nonU & ((G$nl & !G$ode) | G$gp | G$slope)) |
  vapply(strsplit(ifelse(is.na(G$fam_tier), "", G$fam_tier), ";"),
         function(v) any(v %in% "T3"), NA)
G$why <- apply(cbind(ifelse(G$nl, "nl", ""), ifelse(G$gp, "gp", ""),
                     ifelse(G$slope, "slope", ""),
                     ifelse(ft, paste0("family ", G$fam_tier), "")), 1,
               function(v) paste(v[nzchar(v)], collapse = "+"))
fc_write_tsv(G, file.path(ds_tree, "dev/design-d089/dsynth-gate.tsv"))
cat("cases", nrow(G), "| spec errors", sum(nzchar(G$note) & !is.na(G$note)), "\n")
cat("gated (T3 or T4 rule) by kind:\n"); print(table(G$kind, G$gate, useNA = "ifany"))
cat("gated by the T3-only rule:\n"); print(table(G$kind, G$gate_T3only, useNA = "ifany"))
cat("rule against lane dcert's tier (T3 = gated there):\n")
print(table(rule = G$gate, dcert = G$dcert_tier, useNA = "ifany"))
cat("gated here, not T3 in dcert's table:\n")
x <- G[G$gate & !G$dcert_tier %in% "T3", c("id", "kind", "dcert_tier", "why")]
print(x, row.names = FALSE)
cat("T3 in dcert's table, not gated here:\n")
print(G[!G$gate & G$dcert_tier %in% "T3", c("id", "kind", "why")], row.names = FALSE)
cat("gate_all (ODE bodies gated too) by kind:
"); print(table(G$kind, G$gate_all))
cat("centered-reference cases (meta tape):",
    paste(G$id[G$ref_tape %in% "centered"], collapse = ", "), "\n")
cat("DSYNTH GATE DONE\n")
