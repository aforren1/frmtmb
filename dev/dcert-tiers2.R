# Lane dcert (design round d089), phase 1b, item 8: support tiers, second
# draft. Puts every corpus case in a tier (dev/design-d089/dcert-tiers.tsv,
# the first draft) and counts the baseline outcomes per tier.
#
# Run from the worktree root:  Rscript dev/dcert-tiers2.R
# Reads the corpus cases (read-only, from frmtmb-wt-dcorpus), its baseline,
# and dev/design-d089/dcert-tiers.tsv.
# Writes dev/design-d089/dcert-tiers-v2.tsv (one row per case) and
#        dev/dcert-out/tiers2-summary.txt (pasted into the findings).
#
# A case's family and link come from its own call with dry_run = "spec"
# (no data fitted). Its structures come from the case file's text (a
# token rule, listed in `tok` below), the corpus's `re` and `mechanism`
# columns, and the spec (nonlinear parameters, distributional
# submodels). Tier of a case = the worst of its family's tier (at its
# link) and its structures' tiers, in the order T1 < T2 < T3 < T4 < U;
# NC (no convergence criterion) is a flag of its own.

out_root <- normalizePath(".", winslash = "/")
corpus <- "C:/Users/adf44/source/r/frmtmb-wt-dcorpus"
setwd(corpus)
source("dev/fitcorpus/lib.R")
fc_setup("C:/Users/adf44/source/r/rellib-r29")
`%||%` <- function(a, b) if (is.null(a)) b else a
rd <- function(f) utils::read.delim(f, quote = "", stringsAsFactors = FALSE,
                                    na.strings = "NA", comment.char = "")
b <- rd("dev/fitcorpus/data/baseline-088.tsv")
tiers <- rd(file.path(out_root, "dev", "design-d089", "dcert-tiers.tsv"))
cases <- fc_load_cases("all")
for (p in unique(unlist(lapply(cases, `[[`, "packages")))) {
  suppressPackageStartupMessages(library(p, character.only = TRUE))
}

ord <- c("T1", "T2", "T3", "T4", "U")
worst <- function(x) {
  x <- x[x %in% ord]
  if (!length(x)) return(NA_character_)
  ord[max(match(x, ord))]
}
st_tier <- function(name) tiers$tier[tiers$kind == "structure" &
                                       tiers$name == name]
tok <- list(
  "gp() exact" = "gp\\(",
  "mo() term" = "mo\\(",
  "autocorrelation (ar, ma, arma, cosy, car, sar, fcor)" =
    "\\b(ar|ma|arma|cosy|car|sar|fcor)\\(",
  "smooth (s(), t2(), ps())" = "\\b(s|t2|ps)\\(",
  "mi() or me()" = "\\b(mi|me)\\(",
  "nonlinear body (nlf, nl = TRUE)" = "nl = TRUE|nlf\\(",
  "REML or profile = TRUE" = "REML = TRUE|profile = TRUE",
  "ODE body (frmtmb.ode)" = "frm_ode\\(|frm_lincmt\\(")

rows <- lapply(cases, function(cs) {
  src <- paste(readLines(file.path("dev/fitcorpus/cases",
                                   paste0(cs$id, ".R"))), collapse = "\n")
  d <- tryCatch(cs$data(cs$seed), error = function(e) NULL)
  sp <- if (!is.null(d)) tryCatch(suppressWarnings(suppressMessages(
    cs$fit(d, dry_run = "spec"))), error = function(e) NULL)
  fam <- link <- NA_character_
  nl <- FALSE
  dpar_sub <- FALSE
  if (!is.null(sp) && length(sp$responses)) {
    r1 <- sp$responses[[1]]
    fam <- r1$family[["family"]] %||% NA_character_
    prim <- r1$primary_dpars %||% r1$family[["primary_dpars"]] %||% "mu"
    # the link of the first primary dpar, as the spec resolved it
    lk <- r1$dpars[[prim[1]]]$link %||% r1$family[["links"]][["mu"]]
    link <- if (is.list(lk)) lk$name %||% NA_character_ else
      if (is.character(lk)) lk[1] else NA_character_
    # an ordinal or categorical family keeps its link on the family (its
    # mu is the linear predictor itself, on the identity)
    fl0 <- r1$family[["link"]]
    if (is.character(fl0) && length(fl0) == 1L) link <- fl0
    nl <- any(vapply(sp$responses, function(r) length(r$nlpars) > 0, NA))
    # a distributional parameter other than the primary ones with a
    # predictor: a fixed formula with a variable, or any term
    dp_has <- function(dp) {
      length(all.vars(dp$fixed %||% ~1)) > 0 || length(dp$re) > 0 ||
        length(dp$smooth) > 0 || length(dp$gpterms) > 0
    }
    dpar_sub <- any(vapply(sp$responses, function(r) {
      pr <- r$primary_dpars %||% "mu"
      any(vapply(r$dpars[setdiff(names(r$dpars), pr)], dp_has, NA))
    }, NA))
    # structures from the spec, beside the case file's text
    any_dp <- function(slot) any(vapply(sp$responses, function(r) {
      any(vapply(r$dpars, function(dp) length(dp[[slot]]) > 0, NA))
    }, NA))
    spec_st <- c(
      if (any_dp("gpterms")) "gp() exact",
      if (any_dp("mo")) "mo() term",
      if (any_dp("smooth")) "smooth (s(), t2(), ps())",
      if (any_dp("acterms") || any(vapply(sp$responses, function(r)
        !is.null(r$autocor), NA)))
        "autocorrelation (ar, ma, arma, cosy, car, sar, fcor)",
      if (any_dp("miterms") || any_dp("meterms")) "mi() or me()",
      if (any_dp("re")) "random effects (Laplace)")
  } else spec_st <- character(0)
  st <- character(0)
  for (nm in names(tok)) if (grepl(tok[[nm]], src, perl = TRUE)) {
    st <- c(st, nm)
  }
  st <- union(st, spec_st)
  if (nl) st <- union(st, "nonlinear body (nlf, nl = TRUE)")
  if (grepl("prior", src)) st <- c(st, "prior (MAP)")
  if (grepl("\\blb = |\\bub = |lower = |upper = ", src, perl = TRUE)) {
    st <- c(st, "bounds (lb, ub)")
  }
  if (grepl("hsgp|k = ", src) && "gp() exact" %in% st) {
    st <- union(setdiff(st, "gp() exact"), "gp() approximate (k =)")
  }
  if (!identical(cs$re, "none") && nzchar(cs$re %||% "")) {
    st <- c(st, "random effects (Laplace)")
  }
  if (grepl("importance", src)) st <- c(st, "random effects, importance =")
  if (grepl("quadrature = TRUE", src)) {
    st <- c(st, "random effects, quadrature = TRUE")
  }
  if (grepl("random slope far from 0", cs$mechanism %||% "")) {
    st <- c(st, "random slope on a column far from zero")
  }
  if (grepl("pole", cs$mechanism %||% "")) st <- c(st, "nonlinear body with poles")
  if (dpar_sub) st <- c(st, "distributional submodel (dpar ~ x)")
  st <- unique(st)
  # the family's tier at its link
  ft <- NA_character_
  if (!is.na(fam)) {
    fl <- tiers[tiers$kind == "family-link" &
                  tiers$name == paste0(fam, "(link = \"", link, "\")"), ]
    fr <- tiers[tiers$kind == "family" & tiers$name == fam, ]
    ft <- if (nrow(fl)) fl$tier[1] else if (nrow(fr)) fr$tier[1] else "U"
    if (fam == "asym_laplace" && !grepl("quantile|sigma ~|sigma~", src)) {
      ft <- "T1"
    }
  }
  stt <- vapply(st, function(s) { t <- st_tier(s); if (length(t)) t else "U" },
                "")
  nc <- any(stt == "NC")
  data.frame(id = cs$id, kind = cs$kind, extension = cs$extension %||% "",
             family = fam, link = link, family_tier = ft,
             structures = paste(st, collapse = "; "),
             structure_tiers = paste(stt, collapse = ";"),
             tier = worst(c(ft, stt[stt != "same"])),
             nc = nc, stringsAsFactors = FALSE)
})
T2 <- do.call(rbind, rows)

# baseline outcomes per case
out_case <- function(id) {
  o <- b$outcome[b$id == id]
  c(draws = length(o),
    wrong = sum(o %in% c("SHORT-WARNED", "SHORT-SILENT", "SE-WRONG-WARNED",
                         "SE-WRONG-SILENT")),
    silent = sum(o %in% c("SHORT-SILENT", "SE-WRONG-SILENT")),
    right = sum(o %in% c("CORRECT-QUIET", "CORRECT-WARNED")),
    false_alarm = sum(o == "CORRECT-WARNED"),
    unscored = sum(o %in% c("UNSCORED", "ERROR", "REF-BEATEN")))
}
oc <- t(vapply(T2$id, out_case, numeric(6)))
T2 <- cbind(T2, oc)
utils::write.table(T2, file.path(out_root, "dev", "design-d089",
                                 "dcert-tiers-v2.tsv"),
                   sep = "\t", quote = FALSE, row.names = FALSE, na = "")

sink(file.path(out_root, "dev", "dcert-out", "tiers2-summary.txt"))
cat("cases:", nrow(T2), "; with a family from dry_run = \"spec\":",
    sum(!is.na(T2$family)), "; tier NA (no family read):",
    sum(is.na(T2$tier)), "\n")
cat("cases by tier and kind:\n"); print(table(T2$tier, T2$kind,
                                              useNA = "ifany"))
cat("\nper tier: cases, DEFECT cases with a wrong draw, with a silent",
    "draw, CONTROL cases, control draws warned (false alarm)\n")
for (t in c(ord, NA)) {
  s <- if (is.na(t)) is.na(T2$tier) else T2$tier %in% t
  cat(sprintf("  %-3s cases %3d | DEFECT %2d, wrong %2d, silent %2d | CONTROL %3d, draws %4d, false alarms %d | NOREPRO %d\n",
              if (is.na(t)) "NA" else t, sum(s), sum(s & T2$kind == "DEFECT"),
              sum(s & T2$kind == "DEFECT" & T2$wrong > 0),
              sum(s & T2$kind == "DEFECT" & T2$silent > 0),
              sum(s & T2$kind == "CONTROL"),
              sum(T2$draws[s & T2$kind == "CONTROL"]),
              sum(T2$false_alarm[s & T2$kind == "CONTROL"]),
              sum(s & T2$kind == "NOREPRO")))
}
cat("\nNC (importance =) cases:", sum(T2$nc), "\n")
cat("\nDEFECT cases by tier (id: wrong/silent of draws):\n")
for (t in ord) {
  s <- T2$tier %in% t & T2$kind == "DEFECT"
  if (!any(s)) next
  cat(" ", t, ":", paste0(T2$id[s], " ", T2$wrong[s], "/", T2$silent[s],
                           collapse = ", "), "\n")
}
cat("\nT1 cases (all kinds):", paste(T2$id[T2$tier %in% "T1"],
                                     collapse = ", "), "\n")
cat("\nfamilies of the corpus by family tier:\n")
print(table(T2$family_tier, useNA = "ifany"))
sink()
cat(readLines(file.path(out_root, "dev", "dcert-out", "tiers2-summary.txt")),
    sep = "\n")
cat("DONE tiers2\n")
