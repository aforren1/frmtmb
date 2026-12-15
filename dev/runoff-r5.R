# Re-review R5: decay as an allow-list. For every link an ordinal family
# takes, the old rule (not cauchit) against the new (se_runoff_decay_links),
# and each tail 1 - F(t), F(-t) at t = 10, 20, 40: a tail that falls off
# as a power keeps the strict test. ordbeta(): every xi and kappa link.
.libPaths(c("C:/Users/adf44/source/r/wt-runoff-lib",
            "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), "RTMB",
    format(packageVersion("RTMB")), "brms", format(packageVersion("brms")),
    "lib:", find.package("frmtmb"), "\n")
ns <- asNamespace("frmtmb")
L <- ns$frmtmb_links
for (lk in c("logit", "probit", "probit_approx", "cloglog", "cauchit", "softit")) {
  F <- L[[lk]]$linkinv
  up <- vapply(c(10, 20, 40), function(t) 1 - F(t), 0)
  lo <- vapply(c(10, 20, 40), function(t) F(-t), 0)
  cat(sprintf("%-14s old %-5s new %-5s | 1-F(10,20,40) %s | F(-10,-20,-40) %s\n", lk,
              !identical(lk, "cauchit"), isTRUE(lk %in% ns$se_runoff_decay_links),
              paste(signif(up, 3), collapse = " "), paste(signif(lo, 3), collapse = " ")))
}
for (xl in c("identity", "log1p")) for (kl in ns$dpar_links_positive) {
  for (no0 in c(TRUE, FALSE)) {
    old <- !no0 || identical(xl, "identity")
    new <- (!no0 || isTRUE(xl %in% ns$se_runoff_decay_xi)) &&
      isTRUE(kl %in% ns$se_runoff_decay_kappa)
    cat(sprintf("ordbeta xi %-8s kappa %-10s no0 %-5s old %-5s new %-5s %s\n", xl, kl,
                no0, old, new, if (old == new) "same" else "CHANGED"))
  }
}
