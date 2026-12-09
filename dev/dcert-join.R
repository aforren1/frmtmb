# Lane dcert (design round d089), phase 1b, item 6: the join of the
# condition classes and convergence verdicts to lane dcorpus's baseline.
#
# Reads (read-only) the corpus baseline
#   C:/Users/adf44/source/r/frmtmb-wt-dcorpus/dev/fitcorpus/data/baseline-088.tsv
# and this lane's class table dev/design-d089/dcert-classes.tsv.
# Writes dev/design-d089/dcert-join-classes.tsv and
#        dev/dcert-out/join-summary.txt (pasted into the findings).
# Run from the worktree root:  Rscript dev/dcert-join.R
#
# Truth of a draw, from its baseline outcome (README of the corpus):
#   wrong    SHORT-WARNED, SHORT-SILENT, SE-WRONG-WARNED, SE-WRONG-SILENT
#            (a fit was returned and it is short or its SEs are wrong)
#   right    CORRECT-QUIET, CORRECT-WARNED
#   refused  CORRECT-REFUSED, WRONG-REFUSED-RIGHTLY (no fit returned)
#   excluded UNSCORED, ERROR, REF-BEATEN
# A class "fires" on a draw when it is in wcls, mcls, policy_wcls or
# err_class. The baseline records each condition by fc_cond_class(): an
# unclassed frmtmb warning reads "frmtmb_warning", an unclassed message
# "frmtmb_message".

.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
root <- normalizePath(".", winslash = "/")
od <- file.path(root, "dev", "dcert-out")
bf <- paste0("C:/Users/adf44/source/r/frmtmb-wt-dcorpus/dev/fitcorpus/",
             "data/baseline-088.tsv")
b <- utils::read.delim(bf, quote = "", stringsAsFactors = FALSE,
                       na.strings = "NA", comment.char = "")
cat("baseline rows:", nrow(b), " md5:", tools::md5sum(bf), "\n")

truth <- ifelse(b$outcome %in% c("SHORT-WARNED", "SHORT-SILENT",
                                 "SE-WRONG-WARNED", "SE-WRONG-SILENT"),
                "wrong",
         ifelse(b$outcome %in% c("CORRECT-QUIET", "CORRECT-WARNED"), "right",
         ifelse(b$outcome %in% c("CORRECT-REFUSED", "WRONG-REFUSED-RIGHTLY"),
                "refused", "excluded")))
b$truth <- truth
b$wrong_kind <- ifelse(grepl("^SHORT", b$outcome), "short",
                ifelse(grepl("^SE-WRONG", b$outcome), "se", ""))
split_cls <- function(x) {
  x[is.na(x)] <- ""
  strsplit(x, ";", fixed = TRUE)
}
fired <- mapply(function(...) unique(setdiff(c(...), "")),
                split_cls(b$wcls), split_cls(b$mcls), split_cls(b$policy_wcls),
                split_cls(b$err_class), SIMPLIFY = FALSE)

cp <- function(x, n) {
  if (n == 0) return(c(NA, NA))
  as.numeric(stats::binom.test(x, n)$conf.int)
}
fmt <- function(x, n) {
  ci <- cp(x, n)
  sprintf("%d/%d (%.3f; %.3f-%.3f)", x, n, if (n) x / n else NA, ci[1], ci[2])
}

coh <- list(
  defect_wrong = b$kind == "DEFECT" & b$truth == "wrong",
  defect_wrong_short = b$kind == "DEFECT" & b$truth == "wrong" &
    b$wrong_kind == "short",
  defect_wrong_se = b$kind == "DEFECT" & b$truth == "wrong" &
    b$wrong_kind == "se",
  defect_right = b$kind == "DEFECT" & b$truth == "right",
  control = b$kind == "CONTROL" & b$truth == "right",
  norepro = b$kind == "NOREPRO" & b$truth %in% c("right", "wrong"))
ncoh <- vapply(coh, sum, 0L)

all_cls <- sort(unique(unlist(fired)))
tab <- do.call(rbind, lapply(all_cls, function(cl) {
  f <- vapply(fired, function(z) cl %in% z, NA)
  per <- vapply(coh, function(m) sum(f & m), 0L)
  cases_dw <- unique(b$id[f & coh$defect_wrong])
  cases_c <- unique(b$id[f & coh$control])
  data.frame(
    class = cl,
    fired_defect_wrong = fmt(per[["defect_wrong"]], ncoh[["defect_wrong"]]),
    fired_short = per[["defect_wrong_short"]],
    fired_se_wrong = per[["defect_wrong_se"]],
    fired_defect_right = fmt(per[["defect_right"]], ncoh[["defect_right"]]),
    fired_control = fmt(per[["control"]], ncoh[["control"]]),
    fired_norepro = per[["norepro"]],
    fired_refused = sum(f & b$truth == "refused"),
    fired_excluded = sum(f & b$truth == "excluded"),
    defect_cases_wrong = length(cases_dw),
    control_cases = length(cases_c),
    defect_case_ids = paste(cases_dw, collapse = ";"),
    stringsAsFactors = FALSE)
}))
# the class table's group and scope, where the class is one of the 94
ct <- utils::read.delim(file.path(root, "dev", "design-d089",
                                  "dcert-classes.tsv"),
                        quote = "", stringsAsFactors = FALSE)
tab$group <- ct$group[match(tab$class, ct$class)]
tab$scope <- ct$scope[match(tab$class, ct$class)]
tab$group[is.na(tab$group)] <- ifelse(
  tab$class[is.na(tab$group)] %in% c("frmtmb_warning", "frmtmb_message",
                                     "frmtmb_error"),
  "unclassed (generic)", "not a frmtmb class")
utils::write.table(tab, file.path(root, "dev", "design-d089",
                                  "dcert-join-classes.tsv"),
                   sep = "\t", quote = FALSE, row.names = FALSE, na = "")

# classes of the 94 that never fired anywhere in the baseline
never <- setdiff(ct$class, all_cls)

# convergence verdicts against the reference gap, on scored draws with a
# returned fit (truth right or wrong)
sc <- b$truth %in% c("right", "wrong") & b$kind %in% c("DEFECT", "CONTROL")
short <- b$truth == "wrong" & b$wrong_kind == "short"
conv_cls <- c("frmtmb_conv_code", "frmtmb_conv_gradient",
              "frmtmb_conv_gradient_nonfinite")
has <- function(cls) vapply(fired, function(z) any(cls %in% z), NA)
dg <- b$diag
num_of <- function(key) {
  suppressWarnings(as.numeric(sub(paste0("^.*", key, "=([^;]*).*$"), "\\1",
                                  dg)))
}
verdicts <- list(
  "optimizer code not 0" = suppressWarnings(as.numeric(b$conv)) != 0,
  "a convergence class (conv_code, conv_gradient, conv_gradient_nonfinite)" =
    has(conv_cls),
  "any warning (warned)" = b$warned %in% c("TRUE", TRUE),
  "any warning or message" = b$warned %in% c("TRUE", TRUE) |
    (!is.na(b$mcls) & nzchar(b$mcls)),
  "diagnose(): pdHess FALSE" = grepl("pd=FALSE", dg, fixed = TRUE),
  "diagnose(): headroom > 1e-3" = is.finite(num_of("headroom")) &
    num_of("headroom") > 1e-3,
  "diagnose(): projected gradient > 1e-3" = is.finite(num_of("gproj")) &
    num_of("gproj") > 1e-3,
  "diagnose(): a bad SE" = is.finite(num_of("bad_se")) & num_of("bad_se") > 0,
  "a lost SE (se_lost not empty)" = !is.na(b$se_lost) & nzchar(b$se_lost))
vt <- do.call(rbind, lapply(names(verdicts), function(v) {
  x <- verdicts[[v]] %in% TRUE
  data.frame(
    verdict = v,
    on_short = fmt(sum(x & sc & short), sum(sc & short)),
    on_se_wrong = fmt(sum(x & sc & b$wrong_kind == "se"),
                      sum(sc & b$wrong_kind == "se")),
    on_defect_right = fmt(sum(x & sc & b$kind == "DEFECT" & b$truth == "right"),
                          sum(sc & b$kind == "DEFECT" & b$truth == "right")),
    on_control = fmt(sum(x & sc & b$kind == "CONTROL"),
                     sum(sc & b$kind == "CONTROL")),
    stringsAsFactors = FALSE)
}))

sink(file.path(od, "join-summary.txt"))
cat("baseline:", bf, "\n")
cat("draws by kind x truth:\n"); print(table(b$kind, b$truth))
cat("cohort sizes (draws):", paste(names(ncoh), ncoh, sep = "=",
                                   collapse = ", "), "\n")
cat("classes that fired anywhere:", length(all_cls), "; of the 94 specific",
    "classes, fired:", sum(ct$class %in% all_cls), ", never fired:",
    length(never), "\n")
cat("\nper class: fired on wrong DEFECT draws (true alarm), on right DEFECT",
    "draws and on CONTROL draws (false alarm), 95% Clopper-Pearson\n")
print(tab[order(-as.numeric(sub("/.*$", "", tab$fired_defect_wrong))),
          c("class", "group", "fired_defect_wrong", "fired_short",
            "fired_se_wrong", "fired_defect_right", "fired_control",
            "defect_cases_wrong", "control_cases")], row.names = FALSE,
      right = FALSE)
cat("\nconvergence and SE verdicts against the reference (scored draws with",
    "a fit):\n")
print(vt, row.names = FALSE, right = FALSE)

# silent wrong draws: what did reach the user (messages), per case
sil <- b$truth == "wrong" & b$warned %in% c("FALSE", FALSE) &
  b$kind == "DEFECT"
cat("\nsilent wrong DEFECT draws:", sum(sil), "in",
    length(unique(b$id[sil])), "cases; messages they carried:\n")
for (id in unique(b$id[sil])) {
  m <- b$mcls[sil & b$id == id]
  m[is.na(m) | !nzchar(m)] <- "(none)"
  tt <- table(m)
  cat(sprintf("  %-26s %-14s %s\n", id, b$mechanism[b$id == id][1],
              paste(names(tt), tt, sep = "=", collapse = "; ")))
}
cat("\nspecific classes never fired in the baseline (", length(never), "):\n ",
    paste(never, collapse = ", "), "\n")
cat("\nby group of the never-fired classes:\n")
print(table(ct$group[ct$class %in% never]))
sink()
cat(readLines(file.path(od, "join-summary.txt")), sep = "\n")
cat("DONE join\n")
