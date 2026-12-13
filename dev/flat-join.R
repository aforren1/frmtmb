# Lane flat (round R1): joins dev/flat-out/accept/*.tsv (dev/flat-accept.R)
# to the corpus baseline (baseline-088.tsv) and to lane dcert's probe rows
# (frmtmb-wt-dcert/dev/dcert-1b/probe/, read-only), with the cohorts of
# lane dcert's dev/dcert-rev-1b-alt.R. No fit.
#   Rscript dev/flat-join.R > dev/flat-join.log
wt <- "C:/Users/adf44/source/r/frmtmb-wt-flat"
setwd(wt)
n <- function(x) suppressWarnings(as.numeric(x))
tol <- 1e-6
base <- read.delim("dev/flat-corpus/data/baseline-088.tsv",
                   stringsAsFactors = FALSE)
P <- do.call(rbind, lapply(Sys.glob("dev/flat-out/accept/*.tsv"), read.delim,
                           stringsAsFactors = FALSE, colClasses = "character",
                           quote = "", na.strings = "NA"))
P$k <- n(P$k)
cat("rows", nrow(P), "cases", length(unique(P$id)), " status:",
    paste(names(table(P$status)), table(P$status), collapse = " "), "\n")
DC <- do.call(rbind, lapply(
  Sys.glob("C:/Users/adf44/source/r/frmtmb-wt-dcert/dev/dcert-1b/probe/*.tsv"),
  function(f) read.delim(f, stringsAsFactors = FALSE, colClasses = "character",
                         quote = "", na.strings = "NA")[
                           , c("id", "kind", "k", "status", "eig_min_rel")]))
DC$k <- n(DC$k)
names(DC)[4:5] <- c("dc_status", "dc_emr")
M <- merge(P, base[, c("id", "kind", "k", "outcome", "warned")],
           by = c("id", "kind", "k"))
M <- merge(M, DC, by = c("id", "kind", "k"), all.x = TRUE)
cat("joined", nrow(M), "\n")
errs <- M[!is.na(M$own_err) | !is.na(M$se_err), c("id", "k", "own_err", "se_err")]
cat("check errors:", nrow(errs), "\n")
if (nrow(errs)) print(errs)
cat("fn_same FALSE:", sum(M$fn_same %in% "FALSE"), "of", sum(M$status == "fit"), "\n")
F <- M[M$status == "fit", ]
cat("status fit here and not in dcert:", sum(F$dc_status != "fit" | is.na(F$dc_status)),
    "; dcert fit and not here:", sum(M$status != "fit" & M$dc_status %in% "fit"), "\n")
F <- F[F$dc_status %in% "fit", ]
wrong <- F$kind == "DEFECT" & grepl("^SHORT|^SE-WRONG", F$outcome)
silent <- wrong & F$warned == "FALSE"
right <- F$kind == "DEFECT" & grepl("^CORRECT-(QUIET|WARNED)", F$outcome)
ctl <- F$kind == "CONTROL"
own <- F$own_flat %in% "TRUE"
se <- F$se_flat %in% "TRUE"
emr <- n(F$dc_emr)
dcf <- emr >= -tol & emr < tol
dcf[is.na(dcf)] <- FALSE
cnt <- function(x, m) sprintf("%d/%d", sum(x[m]), sum(m))
cat("\n== Acceptance ([CERT 6.4] draws)\n")
cat("cohorts: wrong", sum(wrong), "silent", sum(silent), "right", sum(right),
    "control", sum(ctl), "\n")
for (nm in c("own", "se", "dcert")) {
  x <- switch(nm, own = own, se = se, dcert = dcf)
  cat(sprintf("%-6s silent %-8s silent cases %d  right %-6s control %-7s control cases %d  wrong %s\n",
              nm, cnt(x, silent), length(unique(F$id[silent & x])),
              cnt(x, right), cnt(x, ctl), length(unique(F$id[ctl & x])),
              cnt(x, wrong)))
}
cat("own silent cases hit:", paste(sort(unique(F$id[silent & own])), collapse = ", "), "\n")
cat("own flagged draws by case and outcome:\n")
print(table(paste(F$id[own], F$outcome[own], F$warned[own])))
cat("\nown vs dcert, draw by draw (all fit draws):\n")
print(table(own = own, dcert = dcf))
dd <- F[own != dcf, c("id", "k", "outcome", "own_ratio", "dc_emr", "own_source")]
if (nrow(dd)) print(dd)
r1 <- n(F$own_ratio)
both <- is.finite(r1) & is.finite(emr) & abs(emr) > 0
cat("ratio own/dcert on", sum(both), "draws with both finite: log10 |own/dcert| quantiles\n")
print(signif(quantile(abs(log10(abs(r1[both] / emr[both]))), c(0, .5, .9, .99, 1)), 3))
cat("ratio NA here vs dcert:", sum(is.na(r1) & !is.na(emr)), " NA in dcert not here:",
    sum(!is.na(r1) & is.na(emr)), " -Inf here:", sum(r1 == -Inf, na.rm = TRUE),
    " -Inf dcert:", sum(emr == -Inf, na.rm = TRUE), "\n")
cat("source:", paste(names(table(F$own_source)), table(F$own_source), collapse = " "), "\n")

cat("\n== pars\n")
al <- F[F$id == "d-alias-ri-reml", ]
cat("d-alias-ri-reml draws", nrow(al), "flat", sum(al$own_flat == "TRUE"),
    "pars == sd_g__Intercept;sd_g2__Intercept:",
    sum(al$own_pars == "sd_g__Intercept;sd_g2__Intercept"), "\n")
fl <- F[own, ]
cat("flagged draws", nrow(fl), "; pars per case:\n")
print(table(paste(fl$id, fl$own_pars)))
cat("loading margin on flagged draws: min named", signif(min(n(fl$own_load_in), na.rm = TRUE), 3),
    " max not named", signif(max(n(fl$own_load_out), na.rm = TRUE), 3),
    " flat eigenvectors per draw:", paste(names(table(fl$own_nflat)), table(fl$own_nflat), collapse = " "), "\n")
for (cid in unique(fl$id)) {
  x <- fl[fl$id == cid, ]
  cat(sprintf("  %-24s named min %.3g  others max %.3g\n", cid,
              min(n(x$own_load_in), na.rm = TRUE), max(n(x$own_load_out), na.rm = TRUE)))
}

cat("\n== Hessian reuse (own vs the SE check's Hessian as hess =), all fit draws\n")
ok <- F$own_run == "TRUE" & F$se_run == "TRUE"
cat("both run", sum(ok), "of", nrow(F), "; own run only", sum(F$own_run == "TRUE" & F$se_run != "TRUE"),
    "; se run only", sum(F$own_run != "TRUE" & F$se_run == "TRUE"), "\n")
for (src in c("ad", "richardson")) {
  m <- ok & F$own_source == src
  cat(sprintf("source %-10s draws %4d  verdict agree %d  flat own %d se %d  own-only %d se-only %d\n",
              src, sum(m), sum(own[m] == se[m]), sum(own[m]), sum(se[m]),
              sum(own[m] & !se[m]), sum(se[m] & !own[m])))
}
dis <- F[ok & own != se, c("id", "k", "kind", "outcome", "warned", "own_ratio", "se_ratio", "own_source")]
cat("verdict disagreements:\n")
if (nrow(dis)) print(dis) else cat("  none\n")
for (coh in c("silent", "right", "control")) {
  m <- switch(coh, silent = silent, right = right, control = ctl)
  cat(sprintf("se Hessian, %s: own %s  se %s\n", coh, cnt(own, m), cnt(se, m)))
}
ro <- n(F$own_ratio); rs <- n(F$se_ratio)
m <- ok & is.finite(ro) & is.finite(rs) & F$own_source == "richardson"
cat("richardson draws with both ratios finite:", sum(m), "; -Inf own", sum(ok & ro == -Inf),
    " -Inf se", sum(ok & rs == -Inf), "\n")
cat("  |se - own| / max(|own|, 1e-12) quantiles:\n")
print(signif(quantile(abs(rs[m] - ro[m]), c(0, .5, .9, .99, 1)), 3))
cat("  on own-flat draws, se/own ratio quantiles:\n")
mm <- m & own
print(signif(quantile(rs[mm] / ro[mm], c(0, .25, .5, .75, 1)), 3))
cat("  per case on own-flat draws: own max ratio, se max ratio\n")
for (cid in unique(F$id[mm])) {
  x <- mm & F$id == cid
  cat(sprintf("  %-24s own [%.3g, %.3g]  se [%.3g, %.3g]\n", cid, min(ro[x]), max(ro[x]),
              min(rs[x]), max(rs[x])))
}
a <- n(F$own_sec); b <- n(F$se_sec) + n(F$sehess_sec); kept <- F$se_kept == "TRUE"
fs <- n(F$fit_sec)
cat("\ntime, summed over both-run draws (s): own", signif(sum(a[ok]), 4), " se (hess + check)",
    signif(sum(b[ok]), 4), " frm", signif(sum(fs[ok]), 4), "\n")
for (src in c("ad", "richardson")) {
  m <- ok & F$own_source == src
  cat(sprintf("  %-10s own %.4g  se %.4g  saved %.4g  (kept at fit time %d of %d)  own/frm summed %.3f se/frm %.3f\n",
              src, sum(a[m]), sum(b[m]), sum(a[m]) - sum(b[m]), sum(kept[m]), sum(m),
              sum(a[m]) / sum(fs[m]), sum(b[m]) / sum(fs[m])))
  for (kp in c(TRUE, FALSE)) {
    mk <- m & kept == kp
    if (!any(mk)) next
    cat(sprintf("      kept=%-5s draws %4d own %.4g se %.4g\n", kp, sum(mk), sum(a[mk]), sum(b[mk])))
  }
}
cc <- ok & ctl
cat(sprintf("controls (5 draws each): (frm+own)/frm summed %.3f median %.3f; (frm+se)/frm summed %.3f median %.3f\n",
            sum(fs[cc] + a[cc]) / sum(fs[cc]), median((fs[cc] + a[cc]) / fs[cc]),
            sum(fs[cc] + b[cc]) / sum(fs[cc]), median((fs[cc] + b[cc]) / fs[cc])))

cat("\n== Nearest the threshold (own ratio)\n")
show <- function(m, lab, ord) {
  x <- F[m, c("id", "k", "kind", "outcome", "own_ratio", "se_ratio", "own_source")]
  x <- x[order(ord[m]), ]
  cat(lab, "\n")
  print(utils::head(x, 6), row.names = FALSE)
}
fin <- is.finite(ro)
show(ctl & fin & ro >= tol, "controls, smallest ratio at or above 1e-6:", ro)
show(ctl & fin & ro < -tol, "controls, ratio below -1e-6, nearest -1e-6:", -ro)
show(F$kind == "DEFECT" & !own & fin & ro >= tol, "DEFECT not flagged, smallest ratio at or above 1e-6:", ro)
show(own, "flagged draws, largest ratio (nearest 1e-6 from below):", -ro)
show(own, "flagged draws, smallest ratio (nearest -1e-6 from above):", ro)
cat("JOIN DONE\n")
