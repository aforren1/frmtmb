# Lane dcert (design round d089): the frmtmb_* condition classes of core
# and every extension, one row each, joined to the manual notes.
#
# Run from the worktree root, after dev/dcert-classes-scan.R:
#   Rscript dev/dcert-classes.R
# Reads  dev/dcert-out/scan-*.tsv and dev/design-d089/dcert-class-notes.tsv
# Writes dev/design-d089/dcert-classes.tsv, dev/dcert-out/classes-work.txt
#        and dev/dcert-out/classes-summary.txt (pasted into the findings).
#
# Completeness: every string literal of the form frmtmb_<identifier> in the
# scanned R/ files is put in exactly one bucket below (a condition class
# or a named non-condition use); the script stops if one is left over.

.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")

root <- normalizePath(".", winslash = "/")
od <- file.path(root, "dev", "dcert-out")
rd <- function(f) utils::read.delim(file.path(od, f), quote = "",
                                    stringsAsFactors = FALSE,
                                    comment.char = "")
L <- rd("scan-literals.tsv")
H <- rd("scan-handlers.tsv")
RS <- rd("scan-raisers.tsv")
S3M <- rd("scan-s3methods.tsv")$class

ident <- "^frmtmb_[A-Za-z0-9_]+$"
L <- L[grepl(ident, L$literal), ]
cat("identifier literal occurrences:", nrow(L), " distinct:",
    length(unique(L$literal)), "\n")

raise_fn <- "(frm_stop|frm_warning|frm_message|se_boundary_act)"
first_meaningful <- function(ch) {
  p <- strsplit(ch, " > ", fixed = TRUE)[[1]]
  p <- p[!grepl("^(c|if|unique)\\[", p)]
  if (length(p)) p[1] else ""
}
L$first <- vapply(L$chain, first_meaningful, "")

# ---- condition classes, by the route that raises them -------------------
# 1. a literal in the class argument of a raising call
r1 <- grepl(paste0("^", raise_fn, "\\[class\\]$"), L$first)
# 2. a classed condition object built with structure() and raised whole
r2 <- grepl("structure\\[class\\] > (c\\[#[0-9]+\\] > )?frm_(stop|warning)\\[#1\\]",
            L$chain) | (L$first == "structure[class]" &
                        grepl("frm_(stop|warning)\\[#1\\]", L$chain))
# 3. a list(class = ) entry that gp-start.R raises as gm$class
r3 <- L$first == "list[class]"
# 4. the default of se_boundary_act(class = )
r4 <- L$first == "" & grepl("^<-se_boundary_act$", L$chain)
cond_lit <- unique(L$literal[r1 | r2 | r3 | r4])
# 5. names of the msgs vector in check_convergence(), raised as
#    class = names(msgs)[i]
cond_sub <- unique(H$handler[H$call == "c"])

# generic classes made by frm_condition_class(): frmtmb_<kind> and
# frmtmb_<pkg>_<kind> for each extension
exts <- basename(Sys.glob(file.path(root, "extensions", "*")))
generic <- c(paste0("frmtmb_", c("error", "warning", "message")),
             as.vector(outer(paste0(gsub(".", "_", exts, fixed = TRUE), "_"),
                             c("error", "warning", "message"), paste0)))

cond <- sort(unique(c(cond_lit, cond_sub)))
cond <- setdiff(cond, generic)

# ---- non-condition uses, each with the evidence that says so -------------
rest <- setdiff(unique(L$literal), c(cond, generic))
why <- setNames(rep(NA_character_, length(rest)), rest)
for (cl in rest) {
  ctx <- unique(L$first[L$literal == cl])
  chn <- L$chain[L$literal == cl]
  why[cl] <- if (cl %in% S3M) {
    "S3 object class (methods defined)"
  } else if (any(ctx == "structure[class]") || any(grepl("^<-class\\(", ctx))) {
    "S3 object class (structure/class<-, no condition raise)"
  } else if (all(ctx == "attr[#2]")) {
    "attribute name"
  } else if (all(ctx == "list[registries]")) {
    "registry name"
  } else if (all(grepl("^(inherits|vapply|any|startsWith|setdiff)\\[", ctx))) {
    "read only (inherits/any), never raised"
  } else if (all(ctx %in% c("linkfun[#1]"))) {
    "link function name"
  } else NA_character_
}
left <- names(why)[is.na(why)]
if (length(left)) {
  print(L[L$literal %in% left, c("file", "line", "literal", "chain")])
}
# reviewed by hand: the uses below are not conditions (see findings)
manual <- c(
  frmtmb_fit = "S3 object class (fit); also an emmeans/marginaleffects registration",
  frmtmb_gev_xi = "link function name",
  frmtmb_conv_ = "prefix read by gp_stop_doubted(); not a class")
for (m in names(manual)) if (m %in% names(why) && is.na(why[m])) why[m] <- manual[m]
left <- names(why)[is.na(why)]
if (length(left)) stop("unclassified literals: ", paste(left, collapse = ", "))

# read-only names that look like conditions: handled or tested but never
# raised by any scanned code
readonly <- names(why)[why == "read only (inherits/any), never raised"]

# ---- sites ---------------------------------------------------------------
tokre <- function(cl) paste0("(^|[^A-Za-z0-9_])", cl, "([^A-Za-z0-9_]|$)")
site_rows <- function(cl) {
  hit <- !is.na(RS$class_arg) & grepl(tokre(cl), RS$class_arg)
  s <- RS[hit, c("file", "line", "fn", "top", "text")]
  # classes raised through a variable
  if (cl %in% cond_sub) {
    s <- rbind(s, RS[RS$top == "check_convergence" & RS$fn == "frm_warning" &
                       grepl("names\\(msgs\\)", RS$text) |
                       (RS$top == "check_convergence" & RS$fn == "frm_warning" &
                          grepl("class = if \\(isTRUE\\(nzchar\\(cl", RS$text)),
                     c("file", "line", "fn", "top", "text")])
  }
  if (any(L$literal == cl & L$first == "list[class]")) {
    s <- rbind(s, RS[RS$top == "gp_end_condition" |
                       (grepl("gm\\$class", RS$text %||% "")),
                     c("file", "line", "fn", "top", "text")])
  }
  if (cl == "frmtmb_boundary_fit") {
    s <- rbind(s, RS[RS$fn == "frm_message" & RS$top == "se_boundary_act",
                     c("file", "line", "fn", "top", "text")])
  }
  if (any(L$literal == cl & r2)) {
    ll <- L[L$literal == cl & r2, ]
    s <- rbind(s, data.frame(file = ll$file, line = ll$line, fn = "frm_stop",
                             top = ll$top, text = ll$raiser_text))
  }
  s <- unique(s)
  s[order(s$file, s$line), ]
}
`%||%` <- function(a, b) if (is.null(a)) b else a
kind_of <- c(frm_stop = "error", frm_warning = "warning",
             frm_message = "message", se_boundary_act = "message")

# ---- tests that name the class -------------------------------------------
tfiles <- c(Sys.glob(file.path(root, "tests", "testthat", "*.R")),
            Sys.glob(file.path(root, "extensions", "*", "tests", "testthat",
                               "*.R")))
tlines <- lapply(tfiles, readLines, warn = FALSE)
names(tlines) <- sub(paste0(root, "/"), "", tfiles, fixed = TRUE)
tests_of <- function(cl) {
  re <- tokre(cl)
  hit <- vapply(tlines, function(x) sum(grepl(re, x)), 0L)
  hit <- hit[hit > 0]
  if (!length(hit)) return("")
  paste0(sub("^.*/", "", names(hit)), "(", hit, ")", collapse = ";")
}

# ---- the commit that added it --------------------------------------------
Sys.setenv(GIT_OPTIONAL_LOCKS = "0")
added_by <- function(cl) {
  out <- system2("git", c("log", "--reverse", "--format=%h_%ad",
                          "--date=short", "--pickaxe-regex",
                          shQuote(paste0("-S", cl, "([^A-Za-z0-9_]|$)")),
                          "--", "R", "extensions"),
                 stdout = TRUE, stderr = FALSE)
  if (length(out)) out[1] else ""
}

# ---- the table -----------------------------------------------------------
notes_f <- file.path(root, "dev", "design-d089", "dcert-class-notes.tsv")
notes <- if (file.exists(notes_f)) {
  utils::read.delim(notes_f, quote = "", stringsAsFactors = FALSE,
                    comment.char = "#")
} else data.frame(class = character())

# Per class, not per site (punch round 1). gp_end_warn() raises a gp class
# as a message through se_boundary_act() when its list carries
# `message = TRUE`, else as a warning; read by hand from the list()
# literals of gp_end_messages(), gp_basis_message() and
# gp_exact_white_message() (R/gp-start.R). frmtmb_boundary_fit and
# frmtmb_limit_fit reach the user only through se_boundary_act().
kind_by_hand <- c(
  frmtmb_gp_laplace = "warning",
  frmtmb_gp_basis = "message,warning",
  frmtmb_gp_white = "message,warning",
  frmtmb_boundary_fit = "message",
  frmtmb_limit_fit = "message")
rows <- lapply(cond, function(cl) {
  s <- site_rows(cl)
  pk <- unique(ifelse(startsWith(s$file, "extensions/"),
                      sub("^extensions/([^/]+)/.*$", "\\1", s$file),
                      "frmtmb"))
  k <- paste(sort(unique(kind_of[s$fn])), collapse = ",")
  if (cl %in% names(kind_by_hand)) k <- kind_by_hand[[cl]]
  # se_boundary_act(): under check_se = "stop" an frm_stop() with no
  # class of its own, so the class is lost (R/se-check.R:3786)
  via_act <- cl %in% c("frmtmb_boundary_fit", "frmtmb_limit_fit",
                       "frmtmb_gp_basis", "frmtmb_gp_white")
  data.frame(
    class = cl,
    package = paste(pk, collapse = ","),
    kind = k,
    check_se_stop = if (via_act) "unclassed error (class lost)" else "",
    n_sites = nrow(s),
    sites = paste0(s$file, ":", s$line, collapse = ";"),
    functions = paste(unique(s$top), collapse = ";"),
    tests = tests_of(cl),
    added = added_by(cl),
    stringsAsFactors = FALSE)
})
tab <- do.call(rbind, rows)
if (nrow(notes)) {
  tab <- merge(tab, notes, by = "class", all.x = TRUE, sort = FALSE)
  extra <- setdiff(notes$class, cond)
  if (length(extra)) cat("NOTE rows with no class:", extra, "\n")
}
tab <- tab[order(tab$class), ]
write.table(tab, file.path(root, "dev", "design-d089", "dcert-classes.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE, na = "")

# the work list: every raise text of every class, for writing the notes
con <- file(file.path(od, "classes-work.txt"), "w")
for (cl in cond) {
  s <- site_rows(cl)
  writeLines(c(paste0("== ", cl), paste0("  ", s$file, ":", s$line, " [",
                                         s$fn, " in ", s$top, "] ",
                                         substr(s$text, 1, 300)), ""), con)
}
close(con)

# ---- warnings and messages with no class of their own --------------------
# group by the raising function; read from the code (see the findings)
ugroup <- c(
  check_convergence = "convergence (Hessian not PD; importance capped)",
  autoscale_prefit_verdict = "convergence (pre-fit did not converge)",
  autoscale_choose = "local optimum (autoscale start choice)",
  autoscale_starts = "local optimum (autoscale start choice)",
  open_end_hold = "boundary (open end held)",
  check_map_unbounded = "boundary (prior end, not shown unbounded)",
  fit_assembled = "identifiability (nonlinear flat directions)",
  make_start = "start values",
  nl_domain_start = "start values",
  imp_ess_warning = "approximation (importance ESS)",
  imp_profile_ess_warn = "approximation (importance ESS)",
  frm_ode = "fit failure (ODE solve)",
  hmm_warn_symmetric_start = "local optimum (symmetric start)",
  re_check_act = "SE (lost standard errors: the main SE warning)",
  warn_nonfinite_cov = "SE (vcov/summary non-finite)",
  solve_joint_precision = "SE (joint precision singular)",
  vcov_estimated = "SE (vcov full alignment)",
  vcov_brms_block = "SE (vcov block alignment)",
  confint_varcorr = "SE (interval of a variance component)",
  interop_vcov_checked = "SE (user vcov)",
  predict_par_drawer = "SE (prediction draws at estimates)",
  predict_b_drawer = "SE (prediction draws of group effects)",
  ordbeta_fit_check = "identifiability (family fit check)",
  zoi_beta_fit_check = "identifiability (family fit check)",
  xbeta_fit_check = "identifiability (family fit check)",
  ord_fit_check = "identifiability (family fit check)",
  mixture_ord_ident_check = "identifiability (family fit check)",
  thres_fit_check = "identifiability (family fit check)",
  sv_rp_family = "family range (fit check)",
  rp_floored = "family range (fit check)",
  cmp_limit_warning = "family range (numerics)",
  com_poisson_support = "family range (numerics)",
  cmp_lpmf = "data",
  sar_warn_repeated = "family range (fit check)",
  fit_end_checks = "check failure (a fit-end check errored)",
  fit_end_deferred_checks = "check failure (a fit-end check errored)")
U <- RS[is.na(RS$class_arg) & RS$fn %in% c("frm_warning", "frm_message"),
        c("package", "file", "line", "fn", "top", "text")]
U$group <- ifelse(U$top %in% names(ugroup), ugroup[U$top],
                  ifelse(grepl("deprecated", U$text), "deprecation",
                         "other (input, post-fit, progress)"))
U$text <- substr(U$text, 1L, 200L)
U <- U[order(U$group, U$file, U$line), ]
write.table(U, file.path(root, "dev", "design-d089", "dcert-unclassed.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE, na = "")

# ---- summary ------------------------------------------------------------
sink(file.path(od, "classes-summary.txt"))
cat("frmtmb", format(packageVersion("frmtmb")), "base commit",
    system2("git", c("rev-parse", "--short", "HEAD"), stdout = TRUE), "\n")
cat("scanned R files:", length(unique(RS$file)), "with raise calls;",
    "identifier literals distinct:", length(unique(L$literal)), "\n")
cat("specific condition classes raised:", length(cond), "\n")
cat("  by route: class-arg literal", length(setdiff(cond_lit, generic)),
    "; check_convergence msgs names", length(setdiff(cond_sub, cond_lit)),
    "(not also literal)\n")
cat("generic classes from frm_condition_class():", length(generic), "\n")
cat("non-condition frmtmb_* names:", length(why), "\n")
print(table(why))
cat("read-only, never raised:", paste(readonly, collapse = ", "), "\n")
cat("classes by package:\n"); print(table(tab$package))
cat("classes by kind (per class; gp and boundary classes set by hand):\n")
print(table(tab$kind))
cat("classes whose class is lost under check_se = \"stop\":",
    sum(tab$check_se_stop != ""), "\n ",
    paste(tab$class[tab$check_se_stop != ""], collapse = ", "), "\n")
# condition classes that do not start with frmtmb_: a class literal of a
# signalCondition() or a condition constructor
oth <- RS[RS$fn %in% c("signalCondition", "warningCondition",
                       "errorCondition", "simpleCondition"), ]
cat("raise calls of signalCondition() or a constructor:", nrow(oth), "\n")
for (i in seq_len(nrow(oth))) {
  cat(" ", oth$file[i], ":", oth$line[i], " in ", oth$top[i], ": ",
      substr(oth$text[i], 1L, 110L), "\n", sep = "")
}
cat("classes with no test naming them:", sum(tab$tests == ""), "\n")
cat(" ", paste(tab$class[tab$tests == ""], collapse = ", "), "\n")
cat("classes with no site found:", sum(tab$n_sites == 0), "\n")
cat(" ", paste(tab$class[tab$n_sites == 0], collapse = ", "), "\n")
if ("group" %in% names(tab)) {
  cat("classes by group:\n"); print(table(tab$group, useNA = "ifany"))
  cat("classes by scope:\n"); print(table(tab$scope, useNA = "ifany"))
  cat("group x kind:\n"); print(table(tab$group, tab$kind, useNA = "ifany"))
  cat("group x evidence_kind:\n")
  print(table(tab$group, tab$evidence_kind, useNA = "ifany"))
  cat("scope x evidence_kind:\n")
  print(table(tab$scope, tab$evidence_kind, useNA = "ifany"))
  cat("scope x raised_as:\n")
  print(table(tab$scope, tab$raised_as, useNA = "ifany"))
  cat("classes about the fit (scope fit or approx):",
      sum(tab$scope %in% c("fit", "approx")), " of which no test names:",
      sum(tab$scope %in% c("fit", "approx") & tab$tests == ""), "\n")
  rd <- tab$scope %in% c("fit", "approx") & startsWith(tab$evidence_kind, "R-")
  cat("fit/approx classes whose evidence is a reading, not a measurement:",
      sum(rd), "\n ", paste0(tab$class[rd], " (", tab$evidence_kind[rd], ")",
                             collapse = ", "), "\n")
  lo <- tab$group == "local optimum"
  cat("local optimum classes:", sum(lo), " raised as message:",
      sum(lo & tab$kind == "message"), "\n")
  cat("out of certificate scope (input, api, postfit, cost):",
      sum(tab$scope %in% c("input", "api", "postfit", "cost")), "\n")
}
# raise calls with no class argument, by kind and file
nocl <- RS[is.na(RS$class_arg) & RS$fn %in% c("frm_warning", "frm_message"), ]
cat("frm_warning/frm_message calls with no class argument:", nrow(nocl), "\n")
print(table(nocl$fn))
cat("unclassed warning/message sites by group:\n")
print(table(U$group, U$fn))
cat("frm_stop calls:", sum(RS$fn == "frm_stop"), " with class:",
    sum(RS$fn == "frm_stop" & !is.na(RS$class_arg)), "\n")
cat("bare base raisers (stop/warning/message/signalCondition):",
    sum(RS$fn %in% c("stop", "warning", "message", "signalCondition")), "\n")
sink()
cat(readLines(file.path(od, "classes-summary.txt")), sep = "\n")
cat("DONE classes\n")
