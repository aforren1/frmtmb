# The certificate tier of each corpus case and the T3 rules that select it
# (lane r2cases, round R2, scope 1): fits draw 0 of each case on <lib> and
# reads cert_tier() and the clauses it is built from (a T3 or T4 family, a
# nonlinear body of the core, a gp() or hsgp() block, a random slope, a mo()
# term), each on a family that is not of tier U.
#   bash dev/fitcorpus/rscript.sh dev/r2cases-classes.R <lib> <out.tsv> [subset]
# Run from the worktree root. <subset> as in run.R (default CONTROL).
a <- commandArgs(TRUE)
lib <- a[1]
out <- a[2]
subset <- if (length(a) >= 3) a[3] else "CONTROL"
source("dev/fitcorpus/lib.R")
fc_setup(lib)
ns <- asNamespace("frmtmb")
cases <- fc_load_cases(subset)

rules_of <- function(fit) {
  frame <- fit$frame
  fams <- lapply(fit$spec$responses, function(r) r$family)
  ftier <- vapply(fams, ns$cert_family_tier, "")
  lps <- frame[["linpreds"]] %||% list()
  bodies <- Filter(Negate(is.null), lapply(lps, `[[`, "nl_body"))
  blocks <- frame[["re_blocks"]] %||% list()
  list(
    ftier = paste(unique(ftier), collapse = "+"),
    family = paste(unique(vapply(fams, function(f) f[["family"]] %||% "?",
                                 "")), collapse = "+"),
    fam34 = any(ftier %in% c("T3", "T4")),
    nl = length(bodies) > 0L &&
      !any(vapply(bodies, ns$cert_body_extension, NA)),
    gp = any(vapply(blocks, function(bk) {
      isTRUE(bk[["covstruct"]] %in% c("gp", "hsgp"))
    }, NA)),
    slope = any(vapply(blocks, function(bk) {
      !is.null(bk[["levels"]]) && any(bk[["cnms"]] != "(Intercept)")
    }, NA)),
    mo = any(vapply(lps, function(lp) length(lp[["mo"]]) > 0L, NA)))
}

rows <- list()
for (cs in cases) {
  for (p in cs$packages) suppressPackageStartupMessages(
    library(p, character.only = TRUE))
  d <- fc_draw_data(cs, 0L)
  cap <- fc_capture(cs$fit(d))
  fit <- cap$value
  r <- list(id = cs$id, kind = cs$kind, extension = cs$extension,
            tier = NA_character_, family = NA_character_, ftier = NA_character_,
            fam34 = NA, nl = NA, gp = NA, slope = NA, mo = NA, error = "")
  if (inherits(fit, "error")) {
    r$error <- substr(conditionMessage(fit), 1, 120)
  } else {
    r$tier <- tryCatch(ns$cert_tier(fit), error = function(e) "ERR")
    rl <- tryCatch(rules_of(fit), error = function(e) NULL)
    if (!is.null(rl)) r[names(rl)] <- rl
  }
  cat(sprintf("%s %s tier %s fam %s(%s) fam34 %s nl %s gp %s slope %s mo %s %s\n",
              r$id, r$kind, r$tier, r$family, r$ftier, r$fam34, r$nl, r$gp,
              r$slope, r$mo, r$error))
  rows[[cs$id]] <- as.data.frame(r, stringsAsFactors = FALSE)
}
tab <- do.call(rbind, rows)
fc_write_tsv(tab, out)

# The class table: a T3 case counts under each rule that selects it; a
# rule on a tier-U family selects nothing (the tier is U).
t3 <- tab[tab$tier %in% "T3", ]
cls <- c(fam34 = "T3 or T4 family", nl = "nonlinear body", gp = "gp() block",
         slope = "random slope", mo = "mo() term")
cat("\nTIERS by kind\n")
print(table(tier = tab$tier, kind = tab$kind, useNA = "ifany"))
cat("\nT3 CLASSES by kind (a case counts under each rule that fires)\n")
ct <- do.call(rbind, lapply(names(cls), function(k) {
  data.frame(class = cls[[k]], t(vapply(sort(unique(tab$kind)), function(kd) {
    sum(t3[[k]] %in% TRUE & t3$kind == kd)
  }, 0L)), check.names = FALSE)
}))
print(ct, row.names = FALSE)
cat("\nCLASSES DONE", nrow(tab), "cases;", sum(tab$tier %in% "T3"), "T3;",
    sum(nzchar(tab$error)), "errors\n")
