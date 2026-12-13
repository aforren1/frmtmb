# rel089 flat fix: the corpus counts from dev/rel089-flatfix/out/accept/
# (accept.R) with the cohorts of lane dcert's dev/dcert-rev-1b-alt.R on
# baseline-088.tsv, the fixed verdict (wired) against the before-fix
# function on the same fits, draw by draw; the SE NaN of the named
# parameters; and the cost from out/timing/. No fit.
#   Rscript dev/rel089-flatfix/join.R [accept dir] > dev/rel089-flatfix/join.log
args <- commandArgs(TRUE)
adir <- if (length(args)) args[1] else "dev/rel089-flatfix/out/accept"
n <- function(x) suppressWarnings(as.numeric(x))
base <- read.delim("dev/fitcorpus/data/baseline-088.tsv", stringsAsFactors = FALSE)
PL <- lapply(Sys.glob(file.path(adir, "*.tsv")), read.delim,
             stringsAsFactors = FALSE, colClasses = "character", quote = "",
             na.strings = "NA")
# rows of an earlier accept.R have no new_evals column
cn <- unique(unlist(lapply(PL, names)))
P <- do.call(rbind, lapply(PL, function(x) {
  for (m in setdiff(cn, names(x))) x[[m]] <- NA_character_
  x[cn]
}))
P$k <- n(P$k)
cat("rows", nrow(P), "cases", length(unique(P$id)), " status:",
    paste(names(table(P$status)), table(P$status), collapse = " "), "\n")
M <- merge(P, base[, c("id", "kind", "k", "outcome", "warned")],
           by = c("id", "kind", "k"))
F <- M[M$status == "fit", ]
wrong <- F$kind == "DEFECT" & grepl("^SHORT|^SE-WRONG", F$outcome)
silent <- wrong & F$warned == "FALSE"
right <- F$kind == "DEFECT" & grepl("^CORRECT-(QUIET|WARNED)", F$outcome)
ctl <- F$kind == "CONTROL"
new <- F$new_flat %in% "TRUE"
old <- F$old_flat %in% "TRUE"
cnt <- function(x, m) sprintf("%d/%d", sum(x[m]), sum(m))
cat("cohorts: wrong", sum(wrong), "silent", sum(silent), "right", sum(right),
    "control", sum(ctl), "\n")
for (nm in c("new", "old")) {
  x <- if (nm == "new") new else old
  cat(sprintf("%-4s silent %-8s cases %d  right %-6s control %-7s wrong %s\n", nm,
              cnt(x, silent), length(unique(F$id[silent & x])), cnt(x, right),
              cnt(x, ctl), cnt(x, wrong)))
}
gp <- F$id %in% c("d-gp-hbypois", "d-gp-hsgp-sigz")
cat(sprintf("without the two gp cases (40 silent draws): new silent %s, old %s\n",
            cnt(new, silent & !gp), cnt(old, silent & !gp)))
cat("gp_basis_undetermined among the reasons, fitted draws:",
    sum(grepl("gp_basis_undetermined", F$reasons)), "\n")
cat("silent flags by case (new / old):\n")
for (cid in sort(unique(F$id[silent & (new | old)]))) {
  m <- silent & F$id == cid
  cat(sprintf("  %-26s %2d / %2d of %2d\n", cid, sum(new[m]), sum(old[m]), sum(m)))
}
cat("new vs old, every fitted draw:\n")
print(table(new = new, old = old))
lost <- old & !new
if (any(lost)) {
  cat("flags the fix drops, by case, with the reasons the certificate gives:\n")
  print(table(paste(F$id[lost], F$outcome[lost], F$new_coords[lost], F$reasons[lost])))
}
gain <- new & !old
if (any(gain)) {
  cat("flags the fix adds:\n")
  print(table(paste(F$id[gain], F$outcome[gain])))
}
cat("levels of the silent draws the old function flagged, under the fix:\n")
print(table(paste(F$id[silent & old], F$level[silent & old])))
cat("coords of the fixed reading, flagged by the old function:\n")
print(table(F$new_coords[old], useNA = "ifany"))
cat("\n== SE of the named parameters (fixed build)\n")
for (cid in c("d-alias-ri-reml", "d-nl-ridge-weakprior")) {
  m <- F$id == cid & F$k <= 4
  x <- F[m, ]
  cat(sprintf("%s draws 0-4: flagged %d, named SEs not finite %s of %s named, other SEs finite %s of %s\n",
              cid, sum(x$new_flat == "TRUE"), paste(x$new_pars_se_nan, collapse = ","),
              paste(lengths(strsplit(x$new_pars, ";")), collapse = ","),
              paste(x$other_se_finite, collapse = ","), paste(x$other_n, collapse = ",")))
}
cat("\n== cost\n")
T <- do.call(rbind, lapply(Sys.glob("dev/rel089-flatfix/out/timing/*.tsv"),
                           read.delim, stringsAsFactors = FALSE))
T <- T[is.finite(T$new) & is.finite(T$old), ]
fit <- pmin(T$frm_a, T$frm_b) - T$new
cat("controls", nrow(T), " timing control frm_a/frm_b summed",
    round(sum(T$frm_a) / sum(T$frm_b), 3), " median", round(median(T$control), 3), "\n")
cat(sprintf("fixed test:  (fit + test)/fit summed %.3f median %.3f\n",
            sum(fit + T$new) / sum(fit), median(T$cost_new)))
cat(sprintf("before fix:  (fit + test)/fit summed %.3f median %.3f\n",
            sum(fit + T$old) / sum(fit), median(T$cost_old)))
cat("JOIN DONE\n")
