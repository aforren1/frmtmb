# Reviewer of lane flat: join dev/flat-rev-out/accept/*.tsv to the
# corpus baseline (cohorts by lane dcert's dev/dcert-rev-1b-alt.R rules),
# and compare draw by draw with dcert's probe rows and the lane's rows.
#   Rscript dev/flat-rev-join.R > dev/flat-rev-join.log
rd <- function(g) do.call(rbind, lapply(Sys.glob(g), read.delim,
                                        stringsAsFactors = FALSE,
                                        colClasses = "character"))
n <- function(x) suppressWarnings(as.numeric(x))
R <- rd("C:/Users/adf44/source/r/frmtmb-wt-flat/dev/flat-rev-out/accept/*.tsv")
B <- read.delim("C:/Users/adf44/source/r/frmtmb-wt-dcorpus/dev/fitcorpus/data/baseline-088.tsv",
                stringsAsFactors = FALSE)
P <- rd("C:/Users/adf44/source/r/frmtmb-wt-dcert/dev/dcert-1b/probe/*.tsv")
L <- rd("C:/Users/adf44/source/r/frmtmb-wt-flat/dev/flat-out/accept/*.tsv")
cat("rows", nrow(R), " cases", length(unique(R$id)), " status:",
    paste(names(table(R$status)), table(R$status)), "\n")
R$k <- n(R$k); P$k <- n(P$k); L$k <- n(L$k)
M <- merge(R, B[, c("id", "kind", "k", "outcome", "warned")],
           by = c("id", "kind", "k"), all.x = TRUE)
cat("no baseline row:", sum(is.na(M$outcome)), "\n")
F <- M[M$status == "fit", ]
wrong <- F$kind == "DEFECT" & grepl("^SHORT|^SE-WRONG", F$outcome)
silent <- wrong & F$warned == "FALSE"
right <- F$kind == "DEFECT" & grepl("^CORRECT-(QUIET|WARNED)", F$outcome)
ctl <- F$kind == "CONTROL"
fl6 <- function(r) !is.na(r) & r >= -1e-6 & r < 1e-6
ref <- fl6(n(F$ref_ratio))
own <- F$own_flat == "TRUE"
cat("cohorts: wrong", sum(wrong), "silent", sum(silent), "right", sum(right),
    "control", sum(ctl), "\n")
for (nm in c("ref", "own")) {
  x <- get(nm)
  cat(sprintf("%-4s silent %d/%d cases %d  right %d/%d  control %d/%d  wrong %d/%d\n",
              nm, sum(x[silent]), sum(silent),
              length(unique(F$id[silent & x])), sum(x[right]), sum(right),
              sum(x[ctl]), sum(ctl), sum(x[wrong]), sum(wrong)))
}
cat("silent cases flagged (own):", paste(sort(unique(F$id[silent & own])),
                                         collapse = ", "), "\n")
cat("silent cases (all):", paste(sort(unique(F$id[silent])), collapse = ", "),
    "\n")
cat("\nown vs my reading, draw by draw:\n")
print(table(own = own, ref = ref))
cat("own vs my reading, ratio both finite: max |log10(own/ref)|",
    signif(max(abs(log10(n(F$own_ratio) / n(F$ref_ratio))[
      is.finite(n(F$own_ratio)) & is.finite(n(F$ref_ratio)) &
        sign(n(F$own_ratio)) == sign(n(F$ref_ratio))]), na.rm = TRUE), 3),
    "; sign differs:", sum(sign(n(F$own_ratio)) != sign(n(F$ref_ratio)),
                           na.rm = TRUE), "\n")
cat("-Inf own", sum(F$own_ratio == "-Inf"), " ref", sum(F$ref_ratio == "-Inf"),
    "; NA own", sum(is.na(n(F$own_ratio)) & F$own_ratio != "-Inf"),
    " ref", sum(is.na(n(F$ref_ratio)) & F$ref_ratio != "-Inf"), "\n")
cat("source own:", paste(names(table(F$own_source)), table(F$own_source)),
    " ref:", paste(names(table(F$ref_src)), table(F$ref_src)), "\n")
dis <- F[own != ref, c("id", "k", "own_ratio", "ref_ratio", "own_source",
                       "ref_src")]
if (nrow(dis)) print(dis, row.names = FALSE)
cat("pars own == my reading's on flagged draws:",
    sum(F$own_pars[own & ref] == F$ref_pars[own & ref]), "of",
    sum(own & ref), "\n")
# against dcert's probe rows
D <- merge(F[, c("id", "kind", "k", "own_flat", "own_ratio")],
           P[P$status == "fit", c("id", "kind", "k", "eig_min_rel")],
           by = c("id", "kind", "k"))
dflat <- fl6(n(D$eig_min_rel))
cat("\nvs dcert eig_flat6 (", nrow(D), "draws ): \n")
print(table(own = D$own_flat == "TRUE", dcert = dflat))
# against the lane's rows
E <- merge(F[, c("id", "kind", "k", "own_flat", "own_ratio", "own_pars")],
           L[L$status == "fit", c("id", "kind", "k", "own_flat", "own_ratio",
                                  "own_pars")],
           by = c("id", "kind", "k"), suffixes = c("", ".lane"))
cat("\nvs the lane's own rows (", nrow(E), "draws ): verdict agree",
    sum(E$own_flat == E$own_flat.lane), " pars agree",
    sum(E$own_pars == E$own_pars.lane), "\n")
cat("\n== d-alias-ri-reml pars\n")
a <- F[F$id == "d-alias-ri-reml", ]
print(table(a$own_pars))
cat("\n== side effects\n")
cat("own errors:", sum(!is.na(F$own_err)), " warnings raised by the check:",
    sum(n(F$own_nw) > 0, na.rm = TRUE), " messages:",
    sum(n(F$own_nm) > 0, na.rm = TRUE), "\n")
cat("env changed (non-function objects of obj$env):\n")
print(table(ifelse(is.na(F$env_changed) | F$env_changed == "", "(none)",
                   F$env_changed)))
cat("fit$cache changed:\n")
print(table(ifelse(is.na(F$cache_changed) | F$cache_changed == "", "(none)",
                   F$cache_changed)))
cat("fit$opt identical after:", sum(F$opt_same == "TRUE"), "of", nrow(F), "\n")
cat("names ok:", sum(F$names_ok == "TRUE"), "of", nrow(F), " duplicated:",
    sum(F$names_dup == "TRUE"), "\n")
if (any(F$names_dup == "TRUE")) print(unique(F$id[F$names_dup == "TRUE"]))
cat("\n== state dependence (draws 0, 1)\n")
z <- F[!is.na(F$zero_ratio), ]
zv <- fl6(n(z$zero_ratio))
cat("inner start at 0: draws", nrow(z), " verdict differs",
    sum(zv != (z$own_flat == "TRUE")), "\n")
zr <- n(z$zero_ratio) / n(z$own_ratio)
ok <- is.finite(zr) & zr > 0
cat("  |log10(zero/own)| quantiles:\n")
print(signif(quantile(abs(log10(zr[ok])), c(0, .5, .9, .99, 1)), 3))
big <- z[ok & abs(log10(zr)) > 0.1, c("id", "k", "own_ratio", "zero_ratio")]
if (nrow(big)) print(head(big[order(-abs(log10(n(big$zero_ratio) / n(big$own_ratio)))), ], 15),
                     row.names = FALSE)
if (any(zv != (z$own_flat == "TRUE"))) {
  print(z[zv != (z$own_flat == "TRUE"), c("id", "k", "own_ratio", "zero_ratio")],
        row.names = FALSE)
}
af <- F[!is.na(F$after_ratio), ]
av <- fl6(n(af$after_ratio))
cat("after summary(): draws", nrow(af), " verdict differs",
    sum(av != (af$own_flat == "TRUE")), " ratio identical",
    sum(af$after_ratio == af$own_ratio), "\n")
if (any(av != (af$own_flat == "TRUE"))) {
  print(af[av != (af$own_flat == "TRUE"), c("id", "k", "own_ratio",
                                            "after_ratio")], row.names = FALSE)
}
cat("\n== time: own check summed", round(sum(n(F$own_sec)), 1), "s; frm summed",
    round(sum(n(F$fit_sec)), 1), "s\n")
cat("REV JOIN DONE\n")
